"""A2 - core-coverage modelling (iteration 6; post hoc). Spec: SPEC_A2.md/.json.
  1. beta regression of coverage (logit; squeeze), average marginal effects (AMEs) of diagnosis with and without edge density
     and log total SIFT2; 2,000 group-stratified bootstrap; robustness: fractional logit, controls-only core (500 splits)
  2. mediation: diagnosis -> (edge density, log total SIFT2) -> coverage, by plug-in g-computation from the beta outcome model
     and linear mediator models, checked against the linear product of coefficients; 5,000 stratified bootstrap; sensitivity
     models (mediator-outcome confounders; mu x total SIFT2 as mediator)
  3. expected-coverage null: exception labels redistributed within each participant's own length bins (exact)
  4. within site (extra column): least squares with site fixed effects and HC3 SEs, as Phase 7
Usage:
  python -I a2_run.py shuffled<seed>   development on shuffled labels (outputs CH/iteration6/A2/dev_shuffled<seed>/)
  python -I a2_run.py real             the one run on the real labels (freeze gate; outputs CH/iteration6/A2/results/)
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "A1"))
import w1_common as C

MODE = sys.argv[1] if len(sys.argv) > 1 else ""
SPEC_MD, SPEC_JSON = HERE / "SPEC_A2.md", HERE / "SPEC_A2.json"
SPEC = json.loads(SPEC_JSON.read_text())
if MODE == "real":
    gate = C.check_gate("A2", SPEC_MD, SPEC_JSON)
    OUT = C.out_dir("A2", "real")
    if (OUT / "RUN_RECORD.json").exists():
        raise SystemExit(f"REFUSED: a real run already exists ({OUT / 'RUN_RECORD.json'}); the spec allows one run")
elif MODE.startswith("shuffled"):
    gate = None
    OUT = C.out_dir("A2", MODE)
else:
    raise SystemExit(__doc__)
S = SPEC["settings"]
B, BM, R, WORKERS = S["bootstrap_B"], S["mediation_B"], S["controls_only_splits"], S["workers"]
T0 = time.time()

# ------------------------------------------------------------------------------------------------ data
D = C.load()
g_all = C.groups(D, MODE)
d671 = np.flatnonzero(D.D671)
X, PB, PD = C.exceptions(D.L, D.W, S["k_sd"], S["min_bin_edges"], S["max_bins"], with_bins=True)
CORE = C.core_of(X, d671)
ref = pd.read_csv(C.INPUTS["core_reference"])
key = {(int(a), int(b)): e for e, (a, b) in enumerate(zip(D.i + 1, D.j + 1))}
refm = np.zeros(D.NE, bool); refm[[key[(int(a), int(b))] for a, b in zip(ref.i, ref.j)]] = True
if not np.array_equal(CORE, refm):
    raise SystemExit("REFUSED: the core is not the 193-edge reference core")
ix = np.flatnonzero(C.primary(D, g_all)); g = g_all[ix]; n = len(ix)
Xp, PBp, PDp = X[ix], PB[ix], PD[ix]
y = C.coverage(Xp, CORE)
VEND = D.vendor[ix]
BASE = np.column_stack([D.age, D.female, D.education])[ix]
CONN = np.column_stack([D.density, D.log_total])[ix]
CONF = np.column_stack([D.etiv, D.mtl_ratio, D.wm_dice])[ix]
CONN_MU = np.column_stack([D.density, D.log_mu_total])[ix]
Zc2 = BASE
assert np.isfinite(np.column_stack([BASE, CONN, CONF, CONN_MU, y])).all()


def chunks(total, seed):
    seeds = np.random.SeedSequence(seed).spawn(WORKERS)
    per = [total // WORKERS + (1 if w < total % WORKERS else 0) for w in range(WORKERS)]
    return [(int(s.generate_state(1)[0]), k) for s, k in zip(seeds, per)]


def pmap(fn, total, seed):
    with ProcessPoolExecutor(WORKERS) as ex:
        out = [r for chunk in ex.map(fn, chunks(total, seed)) for r in chunk]
    assert len(out) == total
    return out


# ================================================================================================ 1. beta regression AMEs
MODELS = [("beta", "M0 without connectivity"), ("beta", "M1 with connectivity"),
          ("fractional_logit", "M0 without connectivity"), ("fractional_logit", "M1 with connectivity")]


def ame_fit(idx, yv=None, with_se=False):
    """AMEs (coverage scale) of the 4 models x 3 contrasts for rows idx of the primary sample; NaN where a fit failed."""
    yv = y if yv is None else yv
    gi, yi, ni = g[idx], yv[idx], len(idx)
    out = np.full((4, 3), np.nan); se = np.full((4, 3), np.nan)
    for m, cont in enumerate((BASE[idx], np.column_stack([BASE[idx], CONN[idx]]))):
        Xd = C.design_a2(gi, cont, VEND[idx])
        b, V, ok = C.beta_fit(C.squeeze(yi, ni), Xd)
        if ok:
            for c_, (a, bb) in enumerate(C.CT):
                r = C.ame(b, Xd, a, bb, ni / (ni - 1), V if with_se else None)
                out[m, c_], se[m, c_] = (r if with_se else (r, np.nan))
        bf, Vf, okf = C.fraclogit_fit(yi, Xd)
        if okf:
            for c_, (a, bb) in enumerate(C.CT):
                r = C.ame(bf, Xd, a, bb, 1.0, Vf if with_se else None)
                out[2 + m, c_], se[2 + m, c_] = (r if with_se else (r, np.nan))
    return (out, se) if with_se else out


def boot_ame(args):
    seed, k = args
    rng = np.random.default_rng(seed)
    return [ame_fit(C.boot_index(g, rng)) for _ in range(k)]


PT, PSE = ame_fit(np.arange(n), with_se=True)
BT = np.stack(pmap(boot_ame, B, S["seed_bootstrap"]))
rows = []
for m, (fam, mod) in enumerate(MODELS):
    for c_, ct in enumerate(C.CTN):
        v = BT[:, m, c_]; ok = np.isfinite(v)
        rows.append(dict(model=fam, terms=mod, contrast=ct, n_first=int((g == C.CT[c_][0]).sum()), n_second=int((g == C.CT[c_][1]).sum()),
                         ame_pp=100 * PT[m, c_], boot_lo_pp=100 * np.percentile(v[ok], 2.5), boot_hi_pp=100 * np.percentile(v[ok], 97.5),
                         delta_method_se_pp=100 * PSE[m, c_], boot_failed=int((~ok).sum()), B=B))
T_AME = pd.DataFrame(rows)


def ci_call(lo, hi):
    return "below 0" if hi < 0 else ("above 0" if lo > 0 else "includes 0")


def beta_reading(r0, r1):
    c0, c1 = ci_call(r0.boot_lo_pp, r0.boot_hi_pp), ci_call(r1.boot_lo_pp, r1.boot_hi_pp)
    if c0 == "below 0":
        return {"includes 0": "lower coverage in the later group, accounted for by edge density and total SIFT2 in this model",
                "below 0": "lower coverage in the later group, not accounted for by the connectivity terms",
                "above 0": "lower coverage in the later group; higher after the connectivity terms"}[c1]
    base = "no coverage difference shown" if c0 == "includes 0" else "higher coverage in the later group"
    if c1 != "includes 0":
        base += f"; with the connectivity terms the AME is {c1}"
    return base


READ = {}
for fam in ("beta", "fractional_logit"):
    for ct in C.CTN:
        r0 = T_AME[(T_AME.model == fam) & (T_AME.terms.str.startswith("M0")) & (T_AME.contrast == ct)].iloc[0]
        r1 = T_AME[(T_AME.model == fam) & (T_AME.terms.str.startswith("M1")) & (T_AME.contrast == ct)].iloc[0]
        READ[(fam, ct)] = beta_reading(r0, r1)
T_AME["reading"] = [READ[(r.model, r.contrast)] for r in T_AME.itertuples()]
T_AME["role"] = np.where(T_AME.model == "beta", "main", "robustness")


# controls-only core: 500 splits; AMEs with delta-method p in the compared participants
def split_ame(args):
    seed, k = args
    rng = np.random.default_rng(seed)
    res = []
    for _ in range(k):
        disc, test = C.split_cn(g, rng)
        cc = C.core_of(Xp, disc)
        yv = np.zeros(n); yv[test] = C.coverage(Xp[test], cc)
        a, s = ame_fit(test, yv, with_se=True)
        res.append((a, s, int(cc.sum())))
    return res


SPL = pmap(split_ame, R, S["seed_controls_only"])
A_ = np.stack([r[0] for r in SPL]); S_ = np.stack([r[1] for r in SPL])
from scipy import stats as _st
P_ = 2 * _st.norm.sf(np.abs(A_ / S_))
rows = []
for m, (fam, mod) in enumerate(MODELS):
    for c_, ct in enumerate(C.CTN):
        v, p = A_[:, m, c_], P_[:, m, c_]; ok = np.isfinite(v) & np.isfinite(p)
        rows.append(dict(model=fam, terms=mod, contrast=ct, ame_median_pp=100 * np.median(v[ok]), ame_lo_pp=100 * np.percentile(v[ok], 2.5),
                         ame_hi_pp=100 * np.percentile(v[ok], 97.5), share_p_below_05=float((p[ok] < 0.05).mean()),
                         share_p_below_05_and_negative=float(((p[ok] < 0.05) & (v[ok] < 0)).mean()),
                         supported=bool((p[ok] < 0.05).mean() > 0.5), core_size_median=float(np.median([r[2] for r in SPL])),
                         failed=int((~ok).sum()), splits=R))
T_AME_CO = pd.DataFrame(rows)
C.write_csv(T_AME, OUT / "A2_beta_ame.csv")
C.write_csv(T_AME_CO, OUT / "A2_beta_ame_controls_only.csv")
print(f"[{time.time() - T0:.0f}s] section 1 done", flush=True)

# ================================================================================================ 2. mediation
VARIANTS = {"main": (BASE, CONN), "confounders_eTIV_MTLratio_WMDice": (np.column_stack([BASE, CONF]), CONN),
            "mediator_mu_x_total_SIFT2": (BASE, CONN_MU)}
VNAMES = list(VARIANTS)
QTY = ["TE", "NDE", "NIE_joint", "IE_density", "IE_sift2", "TE_lin", "NDE_lin", "NIE_lin", "IE_density_lin", "IE_sift2_lin",
       "a_density", "a_sift2", "b_density_lin", "b_sift2_lin", "b_density_beta_logit", "b_sift2_beta_logit"]


def mediation(idx, var):
    """All quantities x 3 contrasts for rows idx (NaN on a failed beta fit). Units: coverage share; a-paths in the mediator's
    own unit; b-paths per mediator unit (linear: coverage share; beta: logit)."""
    Cc, Mm = VARIANTS[var]
    gi, yi, ni = g[idx], y[idx], len(idx)
    Xc = C.design_a2(gi, Cc[idx], VEND[idx])
    M = Mm[idx]; mmu, msd = M.mean(0), M.std(0)
    Mz = (M - mmu) / msd
    A = np.linalg.lstsq(Xc, Mz, rcond=None)[0]                 # mediator models (OLS, per SD of the mediator)
    E = Mz - Xc @ A                                            # residual pairs: the empirical joint mediator distribution
    Xo = np.column_stack([Xc, Mz])
    bo, _, ok = C.beta_fit(C.squeeze(yi, ni), Xo)
    bl = np.linalg.lstsq(Xo, yi, rcond=None)[0]                # linear outcome model
    pc = Xc.shape[1]
    out = np.full((len(QTY), 3), np.nan)
    Mhat = {x: C.set_group(Xc, x) @ A for x in C.GROUPS}
    if ok:
        eta = {x: C.set_group(Xc, x) @ bo[:pc] for x in C.GROUPS}
        Rj = E @ bo[pc:]
        cache = {}

        def Q(x, x1, x2):
            if (x, x1, x2) not in cache:
                lin = eta[x] + bo[pc] * Mhat[x1][:, 0] + bo[pc + 1] * Mhat[x2][:, 1]
                q = float(C.expit(lin[:, None] + Rj[None, :]).mean())
                cache[(x, x1, x2)] = (ni * q - 0.5) / (ni - 1)        # undo the squeeze
            return cache[(x, x1, x2)]
    for c_, (a, b) in enumerate(C.CT):
        if ok:
            out[0, c_] = Q(b, b, b) - Q(a, a, a)
            out[1, c_] = Q(b, a, a) - Q(a, a, a)
            out[2, c_] = Q(b, b, b) - Q(b, a, a)
            out[3, c_] = Q(b, b, a) - Q(b, a, a)
            out[4, c_] = Q(b, a, b) - Q(b, a, a)
        cvec = np.zeros(pc); cvec[1:3] = [float(b == "MCI") - float(a == "MCI"), float(b == "AD") - float(a == "AD")]
        az = cvec @ A                                          # a-paths per SD of each mediator
        cdir = cvec @ bl[:pc]
        ind = az * bl[pc:]
        out[5:10, c_] = [cdir + ind.sum(), cdir, ind.sum(), ind[0], ind[1]]
        out[10:12, c_] = az * msd
        out[12:14, c_] = bl[pc:] / msd
        out[14:16, c_] = (bo[pc:] / msd) if ok else np.nan
    return out


def boot_med(args):
    seed, k = args
    rng = np.random.default_rng(seed)
    res = []
    for _ in range(k):
        idx = C.boot_index(g, rng)
        res.append(np.stack([mediation(idx, v) for v in VNAMES]))
    return res


MPT = np.stack([mediation(np.arange(n), v) for v in VNAMES])
MBT = np.stack(pmap(boot_med, BM, S["seed_mediation"]))      # BM x variants x QTY x 3
rows = []
for v_, var in enumerate(VNAMES):
    for c_, ct in enumerate(C.CTN):
        for q_, qn in enumerate(QTY):
            bt = MBT[:, v_, q_, c_]; ok = np.isfinite(bt)
            rows.append(dict(variant=var, contrast=ct, quantity=qn, estimate=MPT[v_, q_, c_], boot_lo=np.percentile(bt[ok], 2.5),
                             boot_hi=np.percentile(bt[ok], 97.5), boot_failed=int((~ok).sum()), B=BM))
        for fam, te, nie in (("beta", 0, 2), ("linear", 5, 7)):
            pm = MBT[:, v_, nie, c_] / MBT[:, v_, te, c_]; ok = np.isfinite(pm)
            rows.append(dict(variant=var, contrast=ct, quantity=f"proportion_mediated_{fam}", estimate=MPT[v_, nie, c_] / MPT[v_, te, c_],
                             boot_lo=np.percentile(pm[ok], 2.5), boot_hi=np.percentile(pm[ok], 97.5), boot_failed=int((~ok).sum()), B=BM))
T_MED = pd.DataFrame(rows)
T_MED["ci_call"] = [ci_call(r.boot_lo, r.boot_hi) for r in T_MED.itertuples()]
T_MED["reported"] = True
# proportion mediated is reported only where the total effect's interval excludes 0
for fam, te in (("beta", "TE"), ("linear", "TE_lin")):
    for (var, ct), grp in T_MED.groupby(["variant", "contrast"]):
        call = grp[grp.quantity == te].ci_call.iloc[0]
        sel = (T_MED.variant == var) & (T_MED.contrast == ct) & (T_MED.quantity == f"proportion_mediated_{fam}")
        T_MED.loc[sel, "reported"] = call != "includes 0"
C.write_csv(T_MED, OUT / "A2_mediation.csv")
rows = []
for var in VNAMES:
    for ct in C.CTN:
        t = T_MED[(T_MED.variant == var) & (T_MED.contrast == ct)].set_index("quantity")
        agree = {}
        for qb, ql in (("TE", "TE_lin"), ("NDE", "NDE_lin"), ("NIE_joint", "NIE_lin")):
            agree[qb] = bool(np.sign(t.loc[qb, "estimate"]) == np.sign(t.loc[ql, "estimate"]) and t.loc[qb, "ci_call"] == t.loc[ql, "ci_call"])
        rows.append(dict(variant=var, contrast=ct, **{f"{k}_call": t.loc[k, "ci_call"] for k in ("TE", "NDE", "NIE_joint", "IE_density", "IE_sift2")},
                         **{f"agree_beta_linear_{k}": v for k, v in agree.items()},
                         proportion_mediated_reported=bool(t.loc["TE", "ci_call"] != "includes 0")))
C.write_csv(pd.DataFrame(rows), OUT / "A2_mediation_reading.csv")
print(f"[{time.time() - T0:.0f}s] section 2 done", flush=True)

# ================================================================================================ 3. expected-coverage null
NULLQ = ["observed", "expected_bins", "observed_minus_expected_bins", "expected_bins_x_decile", "observed_minus_expected_bins_x_decile"]


def null_values(core, rows_):
    O = Xp[rows_][:, core].mean(1)
    Eb = PBp[rows_][:, core].mean(1)
    Ed = PDp[rows_][:, core].mean(1)
    return [O, Eb, O - Eb, Ed, O - Ed]


rows = []
vals = null_values(CORE, np.arange(n))
for q_, qn in enumerate(NULLQ):
    d_, p_, qq = C.c2(vals[q_], g, Zc2)
    for c_, (a, b) in enumerate(C.CT):
        rows.append(dict(core="pooled 193 (defined on the 671; circular for observed - expected)", quantity=qn, contrast=f"{a}-{b}",
                         mean_first=vals[q_][g == a].mean(), mean_second=vals[q_][g == b].mean(), delta=d_[c_], p=p_[c_], q=qq[c_]))
T_NULL = pd.DataFrame(rows)


def split_null(args):
    seed, k = args
    rng = np.random.default_rng(seed)
    res = []
    for _ in range(k):
        disc, test = C.split_cn(g, rng)
        cc = C.core_of(Xp, disc)
        v = null_values(cc, test)
        st = [C.c2(x, g[test], Zc2[test]) for x in v]
        means = [[x[g[test] == k_].mean() for k_ in C.GROUPS] for x in v]
        res.append((np.array([s[0] for s in st]), np.array([s[1] for s in st]), np.array(means)))
    return res


SN = pmap(split_null, R, S["seed_null"])
dN = np.stack([r[0] for r in SN]); pN = np.stack([r[1] for r in SN]); mN = np.stack([r[2] for r in SN])
rows = []
for q_, qn in enumerate(NULLQ):
    for c_, (a, b) in enumerate(C.CT):
        rows.append(dict(core="controls-only (half of the CN; 500 splits)", quantity=qn, contrast=f"{a}-{b}",
                         mean_first=np.median(mN[:, q_, C.GROUPS.index(a)]), mean_second=np.median(mN[:, q_, C.GROUPS.index(b)]),
                         delta=np.median(dN[:, q_, c_]), delta_lo=np.percentile(dN[:, q_, c_], 2.5), delta_hi=np.percentile(dN[:, q_, c_], 97.5),
                         p=np.median(pN[:, q_, c_]), share_p_below_05=float((pN[:, q_, c_] < 0.05).mean()),
                         supported=bool((pN[:, q_, c_] < 0.05).mean() > 0.5), splits=R))
T_NULL = pd.concat([T_NULL, pd.DataFrame(rows)], ignore_index=True)
C.write_csv(T_NULL, OUT / "A2_expected_coverage_null.csv")


def null_reading(t, ct, alt=""):
    sub = t[(t.core.str.startswith("controls-only")) & (t.contrast == ct)].set_index("quantity")
    sup = {k: bool(sub.loc[k, "supported"]) for k in sub.index}
    o, e, dd = "observed", f"expected_bins{alt}", f"observed_minus_expected_bins{alt}"
    if not sup[o]:
        return "no coverage difference supported in this contrast; nothing to decompose"
    if sup[dd] and not sup[e]:
        return "the difference lies in which edges carry the exceptions, not in how many exceptions the length bins hold"
    if sup[e] and not sup[dd]:
        return "the difference follows how many exceptions the length bins hold (and which core edges are present)"
    if sup[e] and sup[dd]:
        return "both: fewer expected exceptions on core edges and fewer than expected"
    return "neither part alone is supported"


NREAD = [dict(contrast=ct, null=nm, reading=null_reading(T_NULL, ct, alt)) for ct in C.CTN
         for nm, alt in (("bins (primary)", ""), ("bins x weight decile (alternative)", "_x_decile"))]
C.write_csv(pd.DataFrame(NREAD), OUT / "A2_expected_coverage_reading.csv")
print(f"[{time.time() - T0:.0f}s] section 3 done", flush=True)

# ================================================================================================ 4. within site
rows = []
for lv, extra in (("cov", None), ("cov_conn", CONN)):
    r = C.within_site(y, g, BASE, D.site[ix], extra)
    for ct in C.CTN:
        rows.append(dict(quantity="coverage (pooled 193 core)", level=lv, contrast=ct, unit="percentage points (later - earlier)",
                         est=100 * r[ct]["est"], lo=100 * r[ct]["lo"], hi=100 * r[ct]["hi"], p=r[ct]["p"]))
C.write_csv(pd.DataFrame(rows), OUT / "A2_within_site.csv")

# ================================================================================================ per participant, record
C.write_csv(pd.DataFrame({"row_in_edges_npz": ix, "group": g, "coverage": y, "density": D.density[ix], "log_total_sift2": D.log_total[ix],
                          "log_mu_total_sift2": D.log_mu_total[ix], "expected_bins": vals[1], "expected_bins_x_decile": vals[3]}),
            OUT / "A2_per_participant.csv")
record = dict(analysis="A2", mode=MODE, utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), seconds=round(time.time() - T0),
              gate=gate["freeze_line"] if gate else "not checked (development on shuffled labels)",
              code_sha256=C.code_hashes(SPEC["code_files"]), input_sha256=C.input_hashes() if MODE == "real" else "not computed",
              n_primary={k: int((g == k).sum()) for k in C.GROUPS}, core_size=int(CORE.sum()), B=B, mediation_B=BM, R=R,
              beta_reading={ct: READ[("beta", ct)] for ct in C.CTN}, fraclogit_reading={ct: READ[("fractional_logit", ct)] for ct in C.CTN},
              null_reading=NREAD,
              boot_failures=dict(ame=int(T_AME.boot_failed.sum()), mediation=int(T_MED[T_MED.quantity == "TE"].boot_failed.sum())))
C.save_json(record, OUT / "RUN_RECORD.json")
print(json.dumps(record, indent=1, default=float))
