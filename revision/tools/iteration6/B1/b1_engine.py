"""Iteration 6, analysis B1 - family-wise error control (Westfall-Young max-T) across the nine networks, Freedman-Lane
permutation, beside the paper's Benjamini-Hochberg families and Benjamini-Yekutieli (rules: SPEC_B1.md / SPEC_B1.json here).

    python -I b1_engine.py reproduce     observed statistics on the real labels only: whole-brain delta / p / q must equal Phase 1's
                                         condition C2, the length slopes must equal Phase 2's P2 slopes (no permutation is run).
    python -I b1_engine.py dev [B]       shuffled diagnosis labels, the whole permutation machinery with B permutations.
    python -I b1_engine.py run           real labels; refuses to start unless sha256(SPEC_B1.md), sha256(SPEC_B1.json) equal the
                                         B1 line of ../FREEZE_it6.md.

Families
  whole brain   12 = 4 measures (FA, MD, RD, AxD) x 3 contrasts, each over the nine networks (WB|<network>|<measure>), primary
                sample after QC adjusted for age, sex and education exactly as Phase 1's C2 (value ~ group + covariates on CN+MCI+AD,
                covariate part subtracted), Brunner-Munzel per network.
                Freedman-Lane: within the two compared groups, value ~ 1 + age + sex + education; the residuals are permuted with
                one permutation of the pair's participants shared by every network (and measure) of the contrast; fitted + permuted
                residuals replace the pair's values (the third group keeps its own), the C2 adjustment is re-run on all three groups
                and Brunner-Munzel recomputed; family-wise p by Westfall-Young step-down max |BM statistic| (n equal across the
                nine networks; min-P on the Brunner-Munzel p values otherwise, also reported).
  length slope  the paper's slope families: per region (whole brain, limbic), the 12 tests of four measures in three contrasts
                (Phase 2's primary statistic I_delta, the slope of signed delta on log2 bin length over the ten bins).
                Freedman-Lane under the family's complete null: per bin, value ~ 1 + age + sex + education on all three groups;
                residual rows permuted across all participants, one permutation shared by every bin, measure and region; Phase 2's
                adjustment re-run with the true labels; family-wise p by Westfall-Young step-down min-P (permutation p values).
No participant identifiers are written to the outputs.
"""
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
import json as _json
SPEC = _json.load(open(HERE / "SPEC_B1.json"))
for _k, _v in SPEC["environment"].items():
    os.environ[_k] = str(_v)

import hashlib, json, time, warnings
import numpy as np, pandas as pd
from joblib import Parallel, delayed
from scipy import stats, special
from scipy.stats import rankdata

warnings.filterwarnings("ignore")
MODE = sys.argv[1] if len(sys.argv) > 1 else ""
if MODE not in ("reproduce", "dev", "run"):
    raise SystemExit(__doc__)
SPEC_MD, SPEC_JS, FREEZE = HERE / "SPEC_B1.md", HERE / "SPEC_B1.json", HERE.parent / "FREEZE_it6.md"


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest() if Path(p).is_file() else "(missing)"


def gate():
    rows = [l.split() for l in FREEZE.read_text().splitlines() if l.startswith("B1 ")]
    if len(rows) != 1 or len(rows[0]) < 4:
        raise SystemExit(f"REFUSED: {FREEZE} has no single 'B1 <UTC> <sha md> <sha json>' line")
    _, t, h_md, h_js = rows[0][:4]
    if (sha(SPEC_MD), sha(SPEC_JS)) != (h_md, h_js):
        raise SystemExit("REFUSED: SPEC_B1.md / SPEC_B1.json differ from the frozen sha256 in FREEZE_it6.md")
    return t


FROZEN_AT = gate() if MODE == "run" else None
IN = SPEC["inputs"]; P1, P2 = Path(IN["phase1_dir"]), Path(IN["phase2_dir"])
OUT = Path(SPEC["outputs"]["root"]) / {"reproduce": "reproduce", "dev": "dev_shuffled", "run": "run"}[MODE]
NPERM = int(sys.argv[2]) if (MODE == "dev" and len(sys.argv) > 2) else SPEC["permutation"]["nperm"]
NJOBS = SPEC["cpu"]["workers"]
CONTRASTS = [tuple(c) for c in SPEC["contrasts"]]
MEAS = SPEC["measures"]; COVS = SPEC["covariates"]; ALPHA = SPEC["alpha"]
LABELS = "shuffled" if MODE == "dev" else "real"

# ------------------------------------------------------------------------------------------------ Phase 1 / Phase 2 helpers (verbatim logic)
def cliff(a, b):
    a = a[np.isfinite(a)]; b = b[np.isfinite(b)]
    if len(a) < 3 or len(b) < 3: return np.nan
    r = rankdata(np.concatenate([a, b])); u = r[:len(a)].sum() - len(a) * (len(a) + 1) / 2
    return 2 * u / (len(a) * len(b)) - 1


def bm(a, b):
    a = a[np.isfinite(a)]; b = b[np.isfinite(b)]
    if len(a) < 3 or len(b) < 3: return np.nan
    with np.errstate(all="ignore"):
        p = stats.brunnermunzel(a, b, alternative="two-sided").pvalue
    return float(p) if np.isfinite(p) else np.nan


def bm_stat(a, b):
    a = a[np.isfinite(a)]; b = b[np.isfinite(b)]
    with np.errstate(all="ignore"):
        return float(stats.brunnermunzel(a, b, alternative="two-sided").statistic)


def bh(p):
    p = np.asarray(p, float); q = np.full_like(p, np.nan); ok = np.isfinite(p)
    if ok.sum():
        pv = p[ok]; o = np.argsort(pv); n = len(pv)
        r = pv[o] * n / np.arange(1, n + 1); r = np.minimum.accumulate(r[::-1])[::-1]
        out = np.empty(n); out[o] = np.minimum(r, 1); q[ok] = out
    return q


def by(p):
    """Benjamini-Yekutieli: BH with the harmonic factor sum_{i<=m} 1/i (valid under any dependence)."""
    p = np.asarray(p, float); ok = np.isfinite(p); m = ok.sum()
    q = bh(np.where(ok, p * np.sum(1.0 / np.arange(1, m + 1)), np.nan)) if m else p
    return np.minimum(q, 1)


def adjust_p1(X, groups, Z):
    """Phase 1's adjust(): value ~ group + covariates per feature (complete cases); covariate part subtracted."""
    Zc = Z - Z.mean(); G = pd.get_dummies(groups, drop_first=True).astype(float); out = X.copy()
    for c in X.columns:
        ok = X[c].notna() & Zc.notna().all(1)
        if ok.sum() < 20: out[c] = np.nan; continue
        D = np.column_stack([np.ones(ok.sum()), G[ok].values, Zc[ok].values])
        beta, *_ = np.linalg.lstsq(D, X.loc[ok, c].values, rcond=None)
        out[c] = np.where(ok, X[c].values - (Zc.fillna(0).values @ beta[1 + G.shape[1]:]), np.nan)
    return out


# ------------------------------------------------------------------------------------------------ vectorised statistics (permutations)
def bm_cols(xa, xb):
    """Brunner-Munzel statistic and two-sided t p value for every column (no missing values), as scipy.stats.brunnermunzel."""
    nx, ny = xa.shape[0], xb.shape[0]
    rc = rankdata(np.vstack([xa, xb]), axis=0); rcx, rcy = rc[:nx], rc[nx:]
    rx, ry = rankdata(xa, axis=0), rankdata(xb, axis=0)
    Sx = np.sum((rcx - rx - rcx.mean(0) + rx.mean(0)) ** 2, 0) / (nx - 1)
    Sy = np.sum((rcy - ry - rcy.mean(0) + ry.mean(0)) ** 2, 0) / (ny - 1)
    w = nx * ny * (rcy.mean(0) - rcx.mean(0)) / ((nx + ny) * np.sqrt(nx * Sx + ny * Sy))
    df = (nx * Sx + ny * Sy) ** 2 / ((nx * Sx) ** 2 / (nx - 1) + (ny * Sy) ** 2 / (ny - 1))
    return w, 2 * special.stdtr(df, -np.abs(w))


def stepdown_maxT(t_obs, t_null):
    """Westfall-Young step-down max-T (larger = more extreme). t_obs (m,), t_null (B, m). Returns (step-down, single-step) p."""
    B, m = t_null.shape; o = np.argsort(-t_obs, kind="stable")
    succ = np.maximum.accumulate(t_null[:, o][:, ::-1], axis=1)[:, ::-1]           # max over hypotheses ranked j..m
    p_sd = (1 + (succ >= t_obs[o][None, :]).sum(0)) / (B + 1)
    p_sd = np.maximum.accumulate(p_sd); out = np.empty(m); out[o] = p_sd
    p_ss = (1 + (t_null.max(1)[:, None] >= t_obs[None, :]).sum(0)) / (B + 1)
    return out, p_ss


def perm_pvalues(t_obs, t_null):
    """per-test permutation p of the observed statistic and of every permuted one (rank among the B+1 values; larger = extreme)."""
    B, m = t_null.shape; p_obs = np.empty(m); p_null = np.empty((B, m))
    for j in range(m):
        s = np.sort(t_null[:, j])
        ge = lambda v: B - np.searchsorted(s, v, side="left")                       # number of permuted values >= v
        p_obs[j] = (1 + ge(t_obs[j])) / (B + 1)
        p_null[:, j] = (ge(t_null[:, j]) + (t_obs[j] >= t_null[:, j])) / (B + 1)
    return p_obs, p_null


def stepdown_minP(p_obs, p_null):
    """Westfall-Young step-down min-P on per-test permutation (or parametric) p values. Returns (step-down, single-step)."""
    p_sd, p_ss = stepdown_maxT(-p_obs, -p_null)
    return p_sd, p_ss


# ------------------------------------------------------------------------------------------------ data: Phase 1 C2
cov = pd.read_csv(P1 / "covariates.csv").set_index("subject_id")
qcd = pd.read_csv(P1 / "qc.csv", index_col=0).reindex(cov.index)
a34 = cov.phase.isin(SPEC["sample"]["primary_phases"]) & (qcd.qc_fail == 0) & cov.group.isin(["CN", "MCI", "AD"])
cv = cov[a34].copy(); cv = cv[cv[COVS].notna().all(1)]
if LABELS == "shuffled":                                  # development: diagnosis shuffled between the C2 participants
    cv["group"] = cv.group.values[np.random.default_rng(SPEC["dev"]["shuffle_seed"]).permutation(len(cv))]
SHUF = cv.group                                            # labels used by both analyses (same participants)
X = pd.read_csv(P1 / "features_qc.csv", index_col=0).reindex(cv.index)
NETS = SPEC["networks"]
WB = [f"WB|{n}|{m}" for m in MEAS for n in NETS]
g = cv.group
elig = [c for c in WB if min(X.loc[g == k, c].notna().sum() for k in ("CN", "MCI", "AD")) >= 5]
if elig != WB: raise SystemExit(f"whole-brain features not all eligible: {sorted(set(WB) - set(elig))}")
Xc = X[WB]
Zdf = cv[COVS].astype(float)
Xa = adjust_p1(Xc, g, Zdf)


def wb_observed():
    rows = []
    for a, b in CONTRASTS:
        A, Bm = (g == a).values, (g == b).values
        for c in WB:
            xa, xb = Xa.loc[A, c].values.astype(float), Xa.loc[Bm, c].values.astype(float)
            _, net, meas = c.split("|")
            rows.append(dict(measure=meas, contrast=f"{a}-{b}", network=net, feature=c, delta=cliff(xa, xb), bm_stat=bm_stat(xa, xb),
                             p=bm(xa, xb), n_first=int(np.isfinite(xa).sum()), n_second=int(np.isfinite(xb).sum())))
    df = pd.DataFrame(rows)
    df["q_paper_bh"] = np.nan                               # the paper's family: the three contrasts of each network x measure
    for f, idx in df.groupby("feature").groups.items():
        df.loc[idx, "q_paper_bh"] = bh(df.loc[idx, "p"])
    return df


# ------------------------------------------------------------------------------------------------ whole-brain permutations
Yraw = Xc.values.astype(float); Zm = Zdf.values; Zc = Zm - Zm.mean(0)
Gd = pd.get_dummies(g, drop_first=True).astype(float).values
Dfull = np.column_stack([np.ones(len(g)), Gd, Zc]); Pz = np.linalg.pinv(Dfull)[1 + Gd.shape[1]:]   # covariate rows of the solution


def adjust_fast(Y):
    return Y - Zc @ (Pz @ Y)


def wb_perm_chunk(ci, perms):
    a, b = CONTRASTS[ci]; ab = np.flatnonzero(g.isin([a, b]).values)
    Zab = np.column_stack([np.ones(len(ab)), Zm[ab]])
    fitted = Zab @ np.linalg.lstsq(Zab, Yraw[ab], rcond=None)[0]; resid = Yraw[ab] - fitted
    A, Bm = (g == a).values, (g == b).values
    W, Pv = np.empty((len(perms), Yraw.shape[1])), np.empty((len(perms), Yraw.shape[1]))
    for i, pp in enumerate(perms):
        Y = Yraw.copy(); Y[ab] = fitted + resid[pp]
        Ya = adjust_fast(Y)
        W[i], Pv[i] = bm_cols(Ya[A], Ya[Bm])
    return ci, W, Pv


# ------------------------------------------------------------------------------------------------ data: Phase 2 P2 (length slopes)
E = np.load(P2 / "edges_uniform_v3.npz", allow_pickle=True)
covE = cov.loc[E["sid"]]; qcE = qcd.reindex(covE.index)
a34E = covE.phase.isin(SPEC["sample"]["primary_phases"]) & (qcE.qc_fail == 0)
keepE = (a34E & covE.group.isin(["CN", "MCI", "AD"])).values
cvE = covE[keepE].copy(); cvE = cvE.dropna(subset=COVS)
rowsE = np.flatnonzero(np.isin(covE.index, cvE.index))
if not cvE.index.equals(pd.Index(covE.index[rowsE])): raise SystemExit("slope rows out of order")
gE = SHUF.reindex(cvE.index).values                        # the same labels as the whole-brain analysis
if pd.isna(gE).any(): raise SystemExit("slope sample is not the whole-brain sample")
MK = {"FA": "fa", "MD": "md", "RD": "rd", "AxD": "ad"}; SIGN = {"FA": -1, "MD": 1, "RD": 1, "AxD": 1}
VAL = {m: E[k][rowsE].astype(float) for m, k in MK.items()}
for m in VAL:
    VAL[m][(VAL[m] > 3e-3) if m != "FA" else ((VAL["FA"] > 1) | (VAL["FA"] < 0.05))] = np.nan
L = E["len"].astype(float); LEN = L[rowsE]; ni, nj = E["net_i"], E["net_j"]
cn_all = (covE.group.values == "CN") & (qcE.in_cohort == 1).values      # Phase 2 under a chain root: in-cohort controls shape the bins
pool = L[cn_all & a34E.values]
edges_q = np.nanpercentile(pool[np.isfinite(pool)], np.linspace(0, 100, 11)); edges_q[0], edges_q[-1] = 0, np.inf
centres = np.array([np.nanmedian(pool[(pool > edges_q[k]) & (pool <= edges_q[k + 1])]) for k in range(10)])
REGIONS = {"Whole brain": np.ones(len(ni), bool), "Limbic": (ni == "Limbic") | (nj == "Limbic")}
RAWBIN = {}
for reg, emask in REGIONS.items():
    for m in MEAS:
        Xb = np.full((len(rowsE), 10), np.nan)
        for k in range(10):
            inb = (LEN > edges_q[k]) & (LEN <= edges_q[k + 1]) & emask[None, :]
            v = np.where(inb, VAL[m], np.nan); cntk = np.isfinite(v).sum(1)
            Xb[:, k] = np.where(cntk >= 3, np.nansum(v, 1) / np.maximum(cntk, 1), np.nan)
        RAWBIN[(reg, m)] = Xb
del VAL, L, LEN, E
ZE = cvE[COVS].values.astype(float); ZEc = ZE - ZE.mean(0)
GE = pd.get_dummies(pd.Series(gE), drop_first=True).values.astype(float)
lx = np.log2(centres); lx = lx - lx.mean()


def adjust_p2(Xm):
    """Phase 2's adjust(): per bin column, complete cases; covariate part subtracted."""
    out = Xm.copy()
    for c in range(Xm.shape[1]):
        ok = np.isfinite(Xm[:, c])
        if ok.sum() < 20: out[:, c] = np.nan; continue
        D = np.column_stack([np.ones(ok.sum()), GE[ok], ZEc[ok]])
        beta = np.linalg.lstsq(D, Xm[ok, c], rcond=None)[0]
        out[ok, c] = Xm[ok, c] - ZEc[ok] @ beta[1 + GE.shape[1]:]
    return out


def cliff_cols(A, Bm):
    out = np.full(A.shape[1], np.nan)
    for c in range(A.shape[1]):
        a, b = A[:, c], Bm[:, c]; a, b = a[np.isfinite(a)], b[np.isfinite(b)]
        if len(a) < 5 or len(b) < 5: continue
        r = rankdata(np.concatenate([a, b])); u = r[:len(a)].sum() - len(a) * (len(a) + 1) / 2
        out[c] = 2 * u / (len(a) * len(b)) - 1
    return out


def eslope(dv, m):
    e = -SIGN[m] * dv; okb = np.isfinite(e)
    return np.polyfit(lx[okb], e[okb], 1)[0] if okb.sum() >= 5 else np.nan


SLOPE_TESTS = [(reg, m, f"{a}-{b}") for reg in REGIONS for m in MEAS for a, b in CONTRASTS]


def slopes(binmats):
    out = []
    for reg in REGIONS:
        for m in MEAS:
            Xm = adjust_p2(binmats[(reg, m)])
            for a, b in CONTRASTS:
                out.append(eslope(cliff_cols(Xm[gE == a], Xm[gE == b]), m))
    return np.array(out)


# reduced model of the slope families' complete null: per bin, value ~ 1 + covariates over all three groups
ZE1 = np.column_stack([np.ones(len(gE)), ZE]); SFIT, SRES = {}, {}
for kk, Xm in RAWBIN.items():
    fit = np.full_like(Xm, np.nan)
    for c in range(10):
        ok = np.isfinite(Xm[:, c])
        fit[:, c] = ZE1 @ np.linalg.lstsq(ZE1[ok], Xm[ok, c], rcond=None)[0]
    SFIT[kk], SRES[kk] = fit, Xm - fit


def slope_perm_chunk(perms):
    return np.vstack([slopes({kk: SFIT[kk] + SRES[kk][pp] for kk in RAWBIN}) for pp in perms])


# ------------------------------------------------------------------------------------------------ main
def reproduce():
    OUT.mkdir(parents=True, exist_ok=True)
    W = wb_observed()
    E1 = pd.read_csv(P1 / "effects_long.csv"); E1 = E1[(E1.condition == SPEC["reference"]["phase1_condition"]) & (E1.kind == "WB")]
    m = W.merge(E1[["feature", "contrast", "delta", "p", "q", "n_first", "n_second"]], on=["feature", "contrast"], suffixes=("", "_p1"))
    I2 = pd.read_csv(P2 / "results" / "interaction_uniform_v3_P2.csv")
    sl = pd.DataFrame(SLOPE_TESTS, columns=["region", "measure", "contrast"]).assign(I_delta=slopes(RAWBIN))
    ms = sl.merge(I2[["region", "measure", "contrast", "I_delta"]], on=["region", "measure", "contrast"], suffixes=("", "_p2"))
    notes2 = json.load(open(P2 / "results" / "notes_uniform_v3_P2.json"))
    # vectorised statistics used inside the permutations, against the observed ones
    A, Bm = (g == "CN").values, (g == "AD").values
    w_fast, p_fast = bm_cols(adjust_fast(Yraw)[A], adjust_fast(Yraw)[Bm])
    wo = W[W.contrast == "CN-AD"].set_index("feature").reindex(WB)
    rep = dict(wb_rows=len(m), wb_rows_expected=108,
               wb_max_abs_diff_delta=float((m.delta - m.delta_p1).abs().max()), wb_max_abs_diff_p=float((m.p - m.p_p1).abs().max()),
               wb_max_rel_diff_p=float(((m.p - m.p_p1).abs() / m.p_p1).max()), wb_max_abs_diff_q=float((m.q_paper_bh - m.q).abs().max()),
               wb_n_equal=bool(((m.n_first == m.n_first_p1) & (m.n_second == m.n_second_p1)).all()),
               wb_n_per_network_constant=bool(W.groupby(["measure", "contrast"])[["n_first", "n_second"]].nunique().max().max() == 1),
               wb_paper_counts_q05=W.assign(s=W.q_paper_bh < ALPHA).groupby(["measure", "contrast"]).s.sum().astype(int).to_dict(),
               fast_vs_scipy_max_abs_diff_stat=float(np.max(np.abs(w_fast - wo.bm_stat.values))),
               fast_vs_scipy_max_rel_diff_p=float(np.max(np.abs(p_fast - wo.p.values) / wo.p.values)),
               slope_rows=len(ms), slope_max_abs_diff_I_delta=float((ms.I_delta - ms.I_delta_p2).abs().max()),
               slope_bins_max_abs_diff_mm=float(np.max(np.abs(np.array(notes2["bins_mm"][:-1]) - edges_q[:-1]))),
               slope_centres_max_abs_diff_mm=float(np.max(np.abs(np.array(notes2["centres_mm"]) - centres))),
               n={k: int(v) for k, v in g.value_counts().items()},
               slope_missing_bin_values={f"{k[0]}|{k[1]}": int(np.isnan(v).sum()) for k, v in RAWBIN.items()})
    rep["wb_paper_counts_q05"] = {f"{k[0]}|{k[1]}": v for k, v in rep["wb_paper_counts_q05"].items()}
    rep["pass"] = bool(rep["wb_rows"] == 108 and rep["wb_max_abs_diff_delta"] < 1e-12 and rep["wb_max_rel_diff_p"] < 1e-9
                       and rep["wb_max_abs_diff_q"] < 1e-9 and rep["wb_n_equal"] and rep["slope_rows"] == 24
                       and rep["slope_max_abs_diff_I_delta"] < 1e-12 and rep["fast_vs_scipy_max_rel_diff_p"] < 1e-8)
    json.dump(rep, open(OUT / "reproduce_check.json", "w"), indent=1, default=str)
    print(json.dumps(rep, indent=1, default=str))


def run():
    t0 = time.time()
    if MODE == "run" and (OUT / "DONE.json").exists():
        raise SystemExit(f"REFUSED: {OUT} already holds a finished run (run once)")
    OUT.mkdir(parents=True, exist_ok=True)
    W = wb_observed()
    PS = SPEC["permutation"]; CH = PS["chunk"]
    wb_perms = {}
    for ci, (a, b) in enumerate(CONTRASTS):
        ab = np.flatnonzero(g.isin([a, b]).values)
        rng = np.random.default_rng(np.random.SeedSequence([PS["seed"], ci]))
        wb_perms[ci] = [rng.permutation(len(ab)) for _ in range(NPERM)]
    rngS = np.random.default_rng(np.random.SeedSequence([PS["seed"], PS["slope_stream"]]))
    s_perms = [rngS.permutation(len(gE)) for _ in range(NPERM)]
    jobs = [("wb", ci, c0) for ci in wb_perms for c0 in range(0, NPERM, CH)] + [("sl", None, c0) for c0 in range(0, NPERM, CH)]
    calls = [delayed(wb_perm_chunk)(j[1], wb_perms[j[1]][j[2]:j[2] + CH]) if j[0] == "wb" else delayed(slope_perm_chunk)(s_perms[j[2]:j[2] + CH])
             for j in jobs]
    res = list(zip(jobs, Parallel(n_jobs=NJOBS, backend="loky", batch_size=1, verbose=2)(calls)))
    t1 = time.time()
    # ---- whole brain
    rows = []
    for ci, (a, b) in enumerate(CONTRASTS):
        parts = sorted([(j[2], r) for j, r in res if j[0] == "wb" and j[1] == ci], key=lambda x: x[0])
        Wn = np.vstack([r[1] for _, r in parts]); Pn = np.vstack([r[2] for _, r in parts])
        for m in MEAS:
            cols = [WB.index(f"WB|{n}|{m}") for n in NETS]
            f = W[(W.contrast == f"{a}-{b}") & (W.measure == m)].set_index("network").reindex(NETS).copy()
            t_obs = np.abs(f.bm_stat.values); t_null = np.abs(Wn[:, cols])
            p_sd, p_ss = stepdown_maxT(t_obs, t_null)
            pm_sd, pm_ss = stepdown_minP(f.p.values, Pn[:, cols])
            f["p_perm_unadjusted"] = (1 + (t_null >= t_obs[None, :]).sum(0)) / (NPERM + 1)
            f["p_fwer_maxT_stepdown"], f["p_fwer_maxT_singlestep"], f["p_fwer_minP_stepdown"] = p_sd, p_ss, pm_sd
            f["q_bh_9networks"], f["q_by_9networks"] = bh(f.p.values), by(f.p.values)
            f["n_equal_across_networks"] = bool(f.n_first.nunique() == 1 and f.n_second.nunique() == 1)
            f["primary_method"] = "maxT" if f.n_equal_across_networks.iloc[0] else "minP"
            f["p_fwer_primary"] = p_sd if f.n_equal_across_networks.iloc[0] else pm_sd
            rows.append(f.reset_index())
    N = pd.concat(rows, ignore_index=True)
    N["q_by_paper"] = np.nan
    for feat, idx in N.groupby("feature").groups.items():
        N.loc[idx, "q_by_paper"] = by(N.loc[idx, "p"].values)
    N["null_check_identity_bm"] = np.nan
    cnt = N.groupby(["measure", "contrast"], sort=False).agg(
        networks=("network", "size"), paper_bh=("q_paper_bh", lambda s: int((s < ALPHA).sum())),
        by_paper=("q_by_paper", lambda s: int((s < ALPHA).sum())), bh_9=("q_bh_9networks", lambda s: int((s < ALPHA).sum())),
        by_9=("q_by_9networks", lambda s: int((s < ALPHA).sum())), fwer_primary=("p_fwer_primary", lambda s: int((s < ALPHA).sum())),
        fwer_maxT_singlestep=("p_fwer_maxT_singlestep", lambda s: int((s < ALPHA).sum())),
        fwer_minP_stepdown=("p_fwer_minP_stepdown", lambda s: int((s < ALPHA).sum())),
        uncorrected=("p", lambda s: int((s < ALPHA).sum())), primary_method=("primary_method", "first")).reset_index()
    cnt["paper_networks_losing_fwer"] = [", ".join(N[(N.measure == r.measure) & (N.contrast == r.contrast) & (N.q_paper_bh < ALPHA)
                                                     & (N.p_fwer_primary >= ALPHA)].network) for r in cnt.itertuples()]
    cnt["fwer_but_not_paper_bh"] = [", ".join(N[(N.measure == r.measure) & (N.contrast == r.contrast) & (N.q_paper_bh >= ALPHA)
                                                  & (N.p_fwer_primary < ALPHA)].network) for r in cnt.itertuples()]
    N.drop(columns=["null_check_identity_bm", "feature"]).to_csv(OUT / "b1_networks.csv", index=False)
    cnt.to_csv(OUT / "b1_families.csv", index=False)
    # ---- slopes
    Sn = np.vstack([r for _, r in sorted([(j[2], r) for j, r in res if j[0] == "sl"], key=lambda x: x[0])])
    S = pd.DataFrame(SLOPE_TESTS, columns=["region", "measure", "contrast"]).assign(I_delta=slopes(RAWBIN))
    I2 = pd.read_csv(P2 / "results" / "interaction_uniform_v3_P2.csv")[["region", "measure", "contrast", "I_delta", "I_delta_p"]]
    if MODE == "run":
        S = S.merge(I2.drop(columns="I_delta").rename(columns={"I_delta_p": "p_phase2"}), on=["region", "measure", "contrast"], how="left")
    else:
        S["p_phase2"] = np.nan                       # Phase 2's p belongs to the real labels
    srows = []
    for reg in REGIONS:
        idx = np.flatnonzero(S.region.values == reg)
        t_obs, t_null = np.abs(S.I_delta.values[idx]), np.abs(Sn[:, idx])
        ok = np.isfinite(t_null).all(0)
        if not ok.all(): raise SystemExit(f"slope permutations with missing values in {reg}")
        p_obs, p_null = perm_pvalues(t_obs, t_null)
        p_sd, p_ss = stepdown_minP(p_obs, p_null)
        f = S.iloc[idx].copy()
        f["p_perm_fl_unadjusted"], f["p_fwer_minP_stepdown"], f["p_fwer_minP_singlestep"] = p_obs, p_sd, p_ss
        f["q_paper_bh_12"] = bh(f.p_phase2.values) if MODE == "run" else np.nan
        f["q_by_12"] = by(f.p_phase2.values) if MODE == "run" else np.nan
        f["q_bh_12_fl"], f["q_by_12_fl"] = bh(p_obs), by(p_obs)
        srows.append(f)
    S = pd.concat(srows, ignore_index=True)
    S.to_csv(OUT / "b1_slopes.csv", index=False)
    scnt = S.groupby("region", sort=False).agg(tests=("I_delta", "size"), uncorrected_phase2=("p_phase2", lambda s: int((s < ALPHA).sum())),
                                               paper_bh_12=("q_paper_bh_12", lambda s: int((s < ALPHA).sum())),
                                               by_12=("q_by_12", lambda s: int((s < ALPHA).sum())),
                                               uncorrected_fl=("p_perm_fl_unadjusted", lambda s: int((s < ALPHA).sum())),
                                               fwer_minP_stepdown=("p_fwer_minP_stepdown", lambda s: int((s < ALPHA).sum())),
                                               fwer_minP_singlestep=("p_fwer_minP_singlestep", lambda s: int((s < ALPHA).sum()))).reset_index()
    scnt.to_csv(OUT / "b1_slope_families.csv", index=False)
    notes = dict(mode=MODE, labels=LABELS, frozen_at=FROZEN_AT, nperm=NPERM, spec_md_sha256=sha(SPEC_MD), spec_json_sha256=sha(SPEC_JS),
                 engine_sha256=sha(__file__), n={k: int(v) for k, v in g.value_counts().items()}, seconds_perm=round(t1 - t0),
                 seconds_total=round(time.time() - t0), workers=NJOBS,
                 null_mean_abs_bm={f"{a}-{b}": float(np.mean(np.abs(np.vstack([r[1] for j, r in res if j[0] == 'wb' and j[1] == ci]))))
                                   for ci, (a, b) in enumerate(CONTRASTS)})
    json.dump(notes, open(OUT / "notes.json", "w"), indent=1, default=str)
    if MODE == "run":
        json.dump({"finished_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}, open(OUT / "DONE.json", "w"))
    print(cnt.to_string(index=False)); print(scnt.to_string(index=False)); print(f"done in {time.time() - t0:.0f} s -> {OUT}")


if __name__ == "__main__":
    reproduce() if MODE == "reproduce" else run()
