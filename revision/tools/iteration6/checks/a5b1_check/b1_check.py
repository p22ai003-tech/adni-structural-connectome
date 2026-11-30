"""B1 independent re-analysis: family-wise control across the nine networks (Freedman-Lane, Westfall-Young) and the
length-slope families. Written from SPEC_B1.md/.json and the Phase 1 / Phase 2 engine definitions only.

Usage: python b1_check.py <B> <seed> [tag]
  B      permutations per family stream (spec: 10,000)
  seed   integer; streams SeedSequence([seed, contrast 0/1/2]) and SeedSequence([seed, 99]) for the slopes.
         seed = 20261118 with draw scheme 'seq' is a guess at the original stream (one rng.permutation per permutation,
         drawn in order); any other seed gives an independent Monte Carlo replicate.
Own code: Cliff's delta by sorted searches, a vectorised Brunner-Munzel (checked against scipy), own covariate adjustment
(CN-reference dummies instead of Phase 1's AD-reference; same column space), own step-down max-T / min-P.
"""
import sys, json, time
import chk_env as E
import numpy as np, pandas as pd
from scipy import stats
from scipy.stats import rankdata
from joblib import Parallel, delayed

NETS = ["Visual", "Somatomotor", "DorsalAttention", "Salience_VAN", "Limbic", "Frontoparietal", "DMN", "Subcortical", "Cerebellar"]
MEAS = ["FA", "MD", "RD", "AxD"]
CONTRASTS = [("CN", "MCI"), ("CN", "AD"), ("MCI", "AD")]
COVS = ["age", "female", "education"]
LAB = ["CN", "MCI", "AD"]
SIGN = {"FA": -1, "MD": 1, "RD": 1, "AxD": 1}
VKEY = {"FA": "fa", "MD": "md", "RD": "rd", "AxD": "ad"}


# ------------------------------------------------------------------ statistics (own)
def cliff(a, b):
    """delta(a, b) = P(a > b) - P(a < b), NaN-aware, by sorted searches."""
    a = a[np.isfinite(a)]; b = np.sort(b[np.isfinite(b)])
    lt = np.searchsorted(b, a, "left"); gt = len(b) - np.searchsorted(b, a, "right")
    return (lt.sum() - gt.sum()) / (len(a) * len(b))


def bm_vec(A, B):
    """Brunner-Munzel statistic and two-sided t p value for every column (no missing values); scipy's sign convention
    (statistic > 0 when the second sample tends to be larger)."""
    na, nb = A.shape[0], B.shape[0]
    rc = rankdata(np.vstack([A, B]), axis=0); rcx, rcy = rc[:na], rc[na:]
    rx, ry = rankdata(A, axis=0), rankdata(B, axis=0)
    mx, my = rcx.mean(0), rcy.mean(0)
    sx = ((rcx - rx - mx + (na + 1) / 2) ** 2).sum(0) / (na - 1)
    sy = ((rcy - ry - my + (nb + 1) / 2) ** 2).sum(0) / (nb - 1)
    t = na * nb * (my - mx) / ((na + nb) * np.sqrt(na * sx + nb * sy))
    df = (na * sx + nb * sy) ** 2 / ((na * sx) ** 2 / (na - 1) + (nb * sy) ** 2 / (nb - 1))
    p = 2 * np.minimum(stats.t.cdf(t, df), stats.t.sf(t, df))
    return t, np.minimum(p, 1.0)


def bh(p):
    p = np.asarray(p, float); m = len(p); o = np.argsort(p)
    r = p[o] * m / np.arange(1, m + 1); r = np.minimum.accumulate(r[::-1])[::-1]
    q = np.empty(m); q[o] = np.minimum(r, 1); return q


def by(p):
    m = len(p); return np.minimum(bh(p) * np.sum(1 / np.arange(1, m + 1)), 1.0)


def stepdown_maxT(t_obs, t_perm):
    B = t_perm.shape[0]; o = np.argsort(-t_obs, kind="stable")
    q = np.maximum.accumulate(t_perm[:, o][:, ::-1], axis=1)[:, ::-1]
    p = (1 + (q >= t_obs[o][None, :]).sum(0)) / (B + 1); p = np.maximum.accumulate(p)
    out = np.empty_like(p); out[o] = p; return out


def singlestep_maxT(t_obs, t_perm):
    mx = t_perm.max(1); return (1 + (mx[:, None] >= t_obs[None, :]).sum(0)) / (t_perm.shape[0] + 1)


def stepdown_minP(p_obs, p_perm, include_obs_row=False):
    """Westfall-Young step-down min-P. p_perm: B x m permutation-world p values."""
    B = p_perm.shape[0]; o = np.argsort(p_obs, kind="stable")
    q = np.minimum.accumulate(p_perm[:, o][:, ::-1], axis=1)[:, ::-1]
    p = (1 + (q <= p_obs[o][None, :]).sum(0)) / (B + 1); p = np.maximum.accumulate(p)
    out = np.empty_like(p); out[o] = p; return out


def singlestep_minP(p_obs, p_perm):
    mn = p_perm.min(1); return (1 + (mn[:, None] <= p_obs[None, :]).sum(0)) / (p_perm.shape[0] + 1)


# ------------------------------------------------------------------ whole-brain data
def load_wb():
    cov = pd.read_csv(E.P1 / "covariates.csv").set_index("subject_id")
    qc = pd.read_csv(E.P1 / "qc.csv", index_col=0).reindex(cov.index)
    keep = (cov.phase == "ADNI-3") & (qc.qc_fail == 0) & cov.group.isin(LAB) & cov[COVS].notna().all(1)
    cv = cov[keep]
    F = pd.read_csv(E.P1 / "features_qc.csv", index_col=0).reindex(cv.index)
    cols = [(n, m) for m in MEAS for n in NETS]
    X = F[[f"WB|{n}|{m}" for n, m in cols]].values.astype(float)
    assert np.isfinite(X).all()
    return cv.group.values, cv[COVS].values.astype(float), X, cols


def adjust_operator(g, Z):
    """A with A @ X = X - Zc @ beta_cov, beta from X ~ 1 + MCI + AD dummies + centred covariates (complete data)."""
    Zc = Z - Z.mean(0)
    D = np.column_stack([np.ones(len(g)), (g == "MCI"), (g == "AD"), Zc]).astype(float)
    M = np.linalg.pinv(D)[3:]
    return np.eye(len(g)) - Zc @ M


def wb_chunk(perms, App, Fp, Rp, const, fa, sb):
    T = np.empty((len(perms), Fp.shape[1])); P = np.empty_like(T)
    for k, pm in enumerate(perms):
        Xa = App @ (Fp + Rp[pm]) + const
        T[k], P[k] = bm_vec(Xa[fa], Xa[sb])
    return T, P


def gen_perms(seed, stream, n, B, chunk):
    """yield chunks of permutations; one generator per stream, drawn in order (one permutation call each)."""
    rng = np.random.default_rng(np.random.SeedSequence([seed, stream]))
    for s in range(0, B, chunk):
        yield np.array([rng.permutation(n) for _ in range(min(chunk, B - s))])


def whole_brain(B, seed, pool):
    g, Z, X, cols = load_wb()
    n = {k: int((g == k).sum()) for k in LAB}
    A = adjust_operator(g, Z); Xa = A @ X
    # observed statistics
    obs = []
    for ci, (a, b) in enumerate(CONTRASTS):
        t, p = bm_vec(Xa[g == a], Xa[g == b])
        for j, (net, m) in enumerate(cols):
            xa, xb = Xa[g == a, j], Xa[g == b, j]
            obs.append(dict(network=net, measure=m, contrast=f"{a}-{b}", delta=cliff(xa, xb), bm_stat=t[j], p=p[j],
                            p_scipy=stats.brunnermunzel(xa, xb).pvalue, bm_stat_scipy=stats.brunnermunzel(xa, xb).statistic,
                            n_first=len(xa), n_second=len(xb)))
    obs = pd.DataFrame(obs)
    # Freedman-Lane per contrast
    perm_T, perm_P = {}, {}
    for ci, (a, b) in enumerate(CONTRASTS):
        pair = np.flatnonzero(np.isin(g, [a, b])); third = np.flatnonzero(~np.isin(g, [a, b]))
        Zp = np.column_stack([np.ones(len(pair)), Z[pair]])
        Fp = Zp @ np.linalg.lstsq(Zp, X[pair], rcond=None)[0]; Rp = X[pair] - Fp
        App = A[np.ix_(pair, pair)]; const = A[np.ix_(pair, third)] @ X[third]
        fa, sb = g[pair] == a, g[pair] == b
        # identity permutation reproduces the observed adjusted values
        t0, _ = bm_vec((App @ (Fp + Rp) + const)[fa], (App @ (Fp + Rp) + const)[sb])
        assert np.allclose(t0, obs[obs.contrast == f"{a}-{b}"].bm_stat.values, rtol=0, atol=1e-10)
        res = pool(delayed(wb_chunk)(pc, App, Fp, Rp, const, fa, sb) for pc in gen_perms(seed, ci, len(pair), B, 250))
        perm_T[ci] = np.vstack([r[0] for r in res]); perm_P[ci] = np.vstack([r[1] for r in res])
    # family-wise p
    rows = []
    for ci, (a, b) in enumerate(CONTRASTS):
        ct = f"{a}-{b}"
        for m in MEAS:
            sel = np.flatnonzero((obs.contrast == ct).values & (obs.measure == m).values)
            jj = [cols.index((obs.network.values[s], m)) for s in sel]
            to = np.abs(obs.bm_stat.values[sel]); tp = np.abs(perm_T[ci][:, jj])
            po = obs.p.values[sel]; pp = perm_P[ci][:, jj]
            f = obs.iloc[sel][["network", "measure", "contrast"]].copy()
            f["p_perm_unadjusted"] = (1 + (tp >= to[None, :]).sum(0)) / (B + 1)
            f["p_fwer_maxT_stepdown"] = stepdown_maxT(to, tp)
            f["p_fwer_maxT_singlestep"] = singlestep_maxT(to, tp)
            f["p_fwer_minP_stepdown"] = stepdown_minP(po, pp)
            f["q_bh_9networks"] = bh(po); f["q_by_9networks"] = by(po)
            rows.append(f)
    fw = pd.concat(rows)
    out = obs.merge(fw, on=["network", "measure", "contrast"])
    out["q_paper_bh"] = np.nan; out["q_by_paper"] = np.nan
    for (net, m), idx in out.groupby(["network", "measure"]).groups.items():
        out.loc[idx, "q_paper_bh"] = bh(out.loc[idx, "p"].values); out.loc[idx, "q_by_paper"] = by(out.loc[idx, "p"].values)
    null_mean = {f"{a}-{b}": float(np.abs(perm_T[ci]).mean()) for ci, (a, b) in enumerate(CONTRASTS)}
    return out, n, null_mean


# ------------------------------------------------------------------ slopes
def load_slopes():
    cov = pd.read_csv(E.P1 / "covariates.csv").set_index("subject_id")
    qc = pd.read_csv(E.P1 / "qc.csv", index_col=0)
    Ed = np.load(E.P2 / "edges_uniform_v3.npz", allow_pickle=True)
    sid = Ed["sid"]; cv = cov.reindex(sid); q = qc.reindex(sid)
    a3 = ((cv.phase == "ADNI-3") & (q.qc_fail == 0)).values
    keep = a3 & cv.group.isin(LAB).values & cv[COVS].notna().all(1).values
    rows = np.flatnonzero(keep); g = cv.group.values[rows]; Z = cv[COVS].values[rows].astype(float)
    L = Ed["len"].astype(float)
    cn = (cv.group.values == "CN") & (q.in_cohort.values == 1) & a3
    pool = L[cn]; pool = pool[np.isfinite(pool)]
    eq = np.percentile(pool, np.linspace(0, 100, 11)); eq[0], eq[-1] = 0, np.inf
    centres = np.array([np.median(pool[(pool > eq[k]) & (pool <= eq[k + 1])]) for k in range(10)])
    LEN = L[rows]
    region = {"Whole brain": np.ones(len(Ed["i"]), bool), "Limbic": (Ed["net_i"] == "Limbic") | (Ed["net_j"] == "Limbic")}
    bins = {}
    for m in MEAS:
        V = Ed[VKEY[m]][rows].astype(float)
        bad = (V > 3e-3) if m != "FA" else ((V > 1) | (V < 0.05))
        V[bad] = np.nan
        for reg, em in region.items():
            Xb = np.full((len(rows), 10), np.nan)
            for k in range(10):
                inb = (LEN > eq[k]) & (LEN <= eq[k + 1]) & em[None, :]
                v = np.where(inb, V, np.nan); c = np.isfinite(v).sum(1)
                Xb[:, k] = np.where(c >= 3, np.nansum(v, 1) / np.maximum(c, 1), np.nan)
            bins[(reg, m)] = Xb
    return g, Z, bins, eq, centres


def adjust_cols(X, g, Z):
    """per column, complete cases: value ~ 1 + MCI + AD + centred covariates (centred over all rows); covariate part out."""
    Zc = Z - Z.mean(0); D = np.column_stack([np.ones(len(g)), (g == "MCI"), (g == "AD"), Zc]).astype(float)
    out = np.full_like(X, np.nan); full = np.isfinite(X).all(0)
    if full.any():
        bz = np.linalg.lstsq(D, X[:, full], rcond=None)[0][3:]; out[:, full] = X[:, full] - Zc @ bz
    for c in np.flatnonzero(~full):
        ok = np.isfinite(X[:, c])
        if ok.sum() < 20: continue
        bz = np.linalg.lstsq(D[ok], X[ok, c], rcond=None)[0][3:]; out[ok, c] = X[ok, c] - Zc[ok] @ bz
    return out


def slopes_of(Xadj, g, lx, keys):
    """I_delta for every (region, measure) block x contrast; Xadj columns = blocks of 10 bins in `keys` order."""
    out = np.full((len(keys), 3), np.nan)
    for bi, (reg, m) in enumerate(keys):
        Xb = Xadj[:, bi * 10:(bi + 1) * 10]
        for ci, (a, b) in enumerate(CONTRASTS):
            A, Bm = Xb[g == a], Xb[g == b]; d = np.full(10, np.nan)
            for k in range(10):
                fa, fb = np.isfinite(A[:, k]).sum(), np.isfinite(Bm[:, k]).sum()
                if fa >= 5 and fb >= 5: d[k] = cliff(A[:, k], Bm[:, k])
            e = -SIGN[m] * d; ok = np.isfinite(e)
            if ok.sum() >= 5:
                x = lx[ok]; out[bi, ci] = np.sum((x - x.mean()) * (e[ok] - e[ok].mean())) / np.sum((x - x.mean()) ** 2)
    return out


def slope_chunk(perms, Fit, Res, g, Z, lx, keys):
    return np.array([slopes_of(adjust_cols(Fit + Res[pm], g, Z), g, lx, keys) for pm in perms])


def slopes(B, seed, pool):
    g, Z, bins, eq, centres = load_slopes()
    keys = [(reg, m) for reg in ("Whole brain", "Limbic") for m in MEAS]
    Xall = np.column_stack([bins[k] for k in keys])
    lx = np.log2(centres); lx = lx - lx.mean()
    I_obs = slopes_of(adjust_cols(Xall, g, Z), g, lx, keys)
    # Freedman-Lane reduced model on all three groups: value ~ 1 + age + female + education, complete cases per column
    Z1 = np.column_stack([np.ones(len(g)), Z]); Fit = np.empty_like(Xall); Res = np.empty_like(Xall)
    for c in range(Xall.shape[1]):
        ok = np.isfinite(Xall[:, c]); be = np.linalg.lstsq(Z1[ok], Xall[ok, c], rcond=None)[0]
        Fit[:, c] = Z1 @ be; Res[:, c] = Xall[:, c] - Fit[:, c]
    chk = slopes_of(adjust_cols(Fit + Res, g, Z), g, lx, keys); assert np.allclose(chk, I_obs, atol=1e-12, equal_nan=True)
    res = pool(delayed(slope_chunk)(pc, Fit, Res, g, Z, lx, keys) for pc in gen_perms(seed, 99, len(g), B, 250))
    Iperm = np.concatenate(res)                       # B x blocks x 3
    nan_perm = int(np.isnan(Iperm).sum())
    p2 = pd.read_csv(E.P2 / "results" / "interaction_uniform_v3_P2.csv")
    rows, fam = [], []
    for reg in ("Whole brain", "Limbic"):
        bis = [i for i, k in enumerate(keys) if k[0] == reg]
        to = np.abs(np.array([I_obs[bi, ci] for bi in bis for ci in range(3)]))
        tp = np.abs(np.stack([Iperm[:, bi, ci] for bi in bis for ci in range(3)], 1))
        allv = np.vstack([to[None, :], tp])          # (B+1) x 12, row 0 = observed
        # permutation-world p of every row: rank of |I| among the B + 1 values
        pw = np.empty_like(allv)
        for j in range(allv.shape[1]):
            s = np.sort(allv[:, j]); pw[:, j] = (len(s) - np.searchsorted(s, allv[:, j], "left")) / len(s)
        p_obs = pw[0]; p_pm = pw[1:]
        sd = stepdown_minP(p_obs, p_pm); ss = singlestep_minP(p_obs, p_pm)
        lab = [(m, ci) for bi in bis for ci in range(3) for m in [keys[bi][1]]]
        ph2 = np.array([p2[(p2.region == reg) & (p2.measure == m) & (p2.contrast == "-".join(CONTRASTS[ci]))].I_delta_p.iloc[0] for m, ci in lab])
        ph2I = np.array([p2[(p2.region == reg) & (p2.measure == m) & (p2.contrast == "-".join(CONTRASTS[ci]))].I_delta.iloc[0] for m, ci in lab])
        for j, (m, ci) in enumerate(lab):
            rows.append(dict(region=reg, measure=m, contrast="-".join(CONTRASTS[ci]), I_delta=I_obs[keys.index((reg, m)), ci],
                             I_delta_phase2=ph2I[j], p_phase2=ph2[j], p_perm_fl_unadjusted=p_obs[j],
                             p_fwer_minP_stepdown=sd[j], p_fwer_minP_singlestep=ss[j], q_paper_bh_12=bh(ph2)[j], q_by_12=by(ph2)[j],
                             q_bh_12_fl=bh(p_obs)[j], q_by_12_fl=by(p_obs)[j]))
        fam.append(dict(region=reg, tests=12, uncorrected_phase2=int((ph2 < .05).sum()), paper_bh_12=int((bh(ph2) < .05).sum()),
                        by_12=int((by(ph2) < .05).sum()), uncorrected_fl=int((p_obs < .05).sum()),
                        fwer_minP_stepdown=int((sd < .05).sum()), fwer_minP_singlestep=int((ss < .05).sum())))
    return pd.DataFrame(rows), pd.DataFrame(fam), dict(bins_mm=eq.tolist(), centres_mm=centres.tolist(), n=len(g), nan_in_perm=nan_perm)


def families(net):
    rows = []
    for (m, ct), d in net.groupby(["measure", "contrast"], sort=False):
        lose = d[(d.q_paper_bh < .05) & (d.p_fwer_maxT_stepdown >= .05)].network.tolist()
        gain = d[(d.q_paper_bh >= .05) & (d.p_fwer_maxT_stepdown < .05)].network.tolist()
        rows.append(dict(measure=m, contrast=ct, networks=len(d), paper_bh=int((d.q_paper_bh < .05).sum()), by_paper=int((d.q_by_paper < .05).sum()),
                         bh_9=int((d.q_bh_9networks < .05).sum()), by_9=int((d.q_by_9networks < .05).sum()),
                         fwer_primary=int((d.p_fwer_maxT_stepdown < .05).sum()), fwer_maxT_singlestep=int((d.p_fwer_maxT_singlestep < .05).sum()),
                         fwer_minP_stepdown=int((d.p_fwer_minP_stepdown < .05).sum()), uncorrected=int((d.p < .05).sum()),
                         paper_networks_losing_fwer=";".join(lose), fwer_but_not_paper_bh=";".join(gain)))
    return pd.DataFrame(rows)


if __name__ == "__main__":
    B = int(sys.argv[1]); seed = int(sys.argv[2]); tag = sys.argv[3] if len(sys.argv) > 3 else f"B{B}_s{seed}"
    t0 = time.time()
    with Parallel(n_jobs=E.WORKERS, batch_size=1) as pool:
        net, n, null_mean = whole_brain(B, seed, pool)
        sl, slf, sn = slopes(B, seed, pool)
    fam = families(net)
    net.to_csv(E.OUT / f"b1_networks_{tag}.csv", index=False); fam.to_csv(E.OUT / f"b1_families_{tag}.csv", index=False)
    sl.to_csv(E.OUT / f"b1_slopes_{tag}.csv", index=False); slf.to_csv(E.OUT / f"b1_slope_families_{tag}.csv", index=False)
    json.dump(dict(B=B, seed=seed, n=n, null_mean_abs_bm=null_mean, slopes=sn, seconds=round(time.time() - t0)),
              open(E.OUT / f"b1_notes_{tag}.json", "w"), indent=1)
    print(fam.to_string()); print(slf.to_string()); print(f"{time.time() - t0:.0f} s")
