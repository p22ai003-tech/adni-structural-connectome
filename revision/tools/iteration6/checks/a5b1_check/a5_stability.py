"""Seed stability of the A5 reading-rule verdicts (R1, R2, R3, R5, R6): the frozen run uses one bootstrap stream
(Phase 4's, replayed); here the same 2,000-resample percentile interval is recomputed under 200 other seeds on the same
repeat-averaged out-of-fold predictions (this check's a5_main.pkl), and the share of seeds that give the run's verdict
is reported. Not part of the spec: a robustness note only."""
import json, pickle
import chk_env as E
import numpy as np, pandas as pd
from scipy.stats import rankdata

O = E.OUT; NSEED, BOOT = 200, 2000
main = pickle.load(open(O / "a5_main.pkl", "rb")); Cm = pd.read_csv(O / "a5_comparisons.csv")
D = pd.read_csv(E.P4 / "p4_data.csv", index_col=0); D = D[D.group.isin(["CN", "MCI", "AD"]) & (D.phase == "ADNI-3")]
KIND = {"cdrsb": "reg", "adas13": "reg", "phc_mem": "reg", "phc_exf": "reg", "mmse": "reg", "faq": "reg", "cdr_impaired": "clf"}


def scores(kind, Y, Pm):
    if kind == "reg":
        return 1 - ((Y - Pm) ** 2).sum(1) / ((Y - Y.mean(1, keepdims=True)) ** 2).sum(1)
    r = rankdata(Pm, axis=1); pos = Y == 1; n1 = pos.sum(1); n0 = Y.shape[1] - n1
    with np.errstate(all="ignore"):
        a = ((r * pos).sum(1) - n1 * (n1 + 1) / 2) / (n1 * n0)
    a[(n1 == 0) | (n0 == 0)] = np.nan
    return a


def verdict(lo, hi): return "above zero" if lo > 0 else ("below zero" if hi < 0 else "includes zero")


sel = []
for t in KIND:
    sel += [(t, "all", "ridge|combat|C+Dx+F1-4", "ridge|none|C+Dx", "R1"), (t, "all", "ridge|combat|C+F1-4", "ridge|none|C", "R2"),
            (t, "all", "ridge|raw|C+Dx+V+F1-4", "ridge|none|C+Dx+V", "R5"), (t, "all", "ridge|none|C+Dx+V", "ridge|none|C+Dx", "R5")]
    for g in ("CN", "MCI", "AD"):
        sel += [(t, g, "ridge|combat|C+F1-4", "ridge|none|C", "R3"), (t, g, "ridge|raw|C+F1-4", "ridge|none|C", "R3 (Phase 4)")]
for t in KIND:
    for b in ("ridge|none|C+Dx", "et|none|C+Dx"):
        sel.append((t, "all", "et|combat|C+Dx+F1-4", b, "R6"))
def one(t, g, a, b, rule):
    rr = Cm[(Cm.target == t) & (Cm.group == g) & (Cm.model == a) & (Cm.versus == b)]
    if rr.empty: return None
    rr = rr.iloc[0]; kind = KIND[t]
    d = D if g == "all" else D[D.group == g]; d = d[d[t].notna()]; y = d[t].values.astype(float)
    if kind == "reg": strata = d.group.values if g == "all" else (y > np.median(y)).astype(int).astype(str)
    else: strata = d.group.values + "|" + y.astype(int).astype(str) if g == "all" else y.astype(int).astype(str)
    P = main[(t, g)]; pa = P[tuple(a.split("|"))].mean(0); pb = P[tuple(b.split("|"))].mean(0)
    grp = [np.flatnonzero(strata == s) for s in np.unique(strata)]
    v0 = verdict(rr.diff_lo, rr.diff_hi); same = 0; los, his = [], []
    for s in range(NSEED):
        rng = np.random.default_rng(np.random.SeedSequence([5150, s]))
        I = np.hstack([g_[rng.integers(0, len(g_), (BOOT, len(g_)))] for g_ in grp])
        dd = scores(kind, y[I], pa[I]) - scores(kind, y[I], pb[I])
        lo, hi = np.nanpercentile(dd, [2.5, 97.5]); los.append(lo); his.append(hi); same += verdict(lo, hi) == v0
    return dict(rule=rule, target=t, group=g, model=a, versus=b, diff=rr["diff"], lo_run=rr.diff_lo, hi_run=rr.diff_hi, verdict_run=v0,
                share_seeds_same_verdict=same / NSEED, lo_seed_median=np.median(los), hi_seed_median=np.median(his),
                lo_seed_sd=np.std(los, ddof=1), hi_seed_sd=np.std(his, ddof=1))


from joblib import Parallel, delayed
rows = [r for r in Parallel(n_jobs=E.WORKERS, batch_size=1)(delayed(one)(*x) for x in sel) if r is not None]
R = pd.DataFrame(rows); R.to_csv(O / "a5_stability.csv", index=False)
print(R[R.share_seeds_same_verdict < 0.95].to_string())
