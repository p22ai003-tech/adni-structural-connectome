"""Independent check 4, Phase 2 P2 (ADNI-3, QC passed, adjusted for age/sex/education): rank-based length slope I_delta
for whole-brain FA, CN-AD (and limbic MD CN-AD), own code: labels from dx_at_scan.csv, deciles of CN edge length, bin
means (>= 3 edges), statsmodels OLS adjustment, Cliff's delta by pairwise signs, own permutation p and bootstrap interval.
Aggregate output only."""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
import statsmodels.api as sm

CH = Path("/data/derivatives/recipe_v4/chains")
DXF = pd.read_csv("/data/derivatives/recipe_v4/cohort/dx_at_scan/dx_at_scan.csv").set_index("subject_id")
ROOT, LABELS = sys.argv[1], sys.argv[2]
NP = int(sys.argv[3]) if len(sys.argv) > 3 else 2000
R = CH / ROOT
E = np.load(R / "phase2/edges_uniform_v3.npz", allow_pickle=True)
sid = E["sid"]
cov = pd.read_csv(R / "phase1/covariates.csv").set_index("subject_id").loc[sid]
qc = pd.read_csv(R / "phase1/qc.csv", index_col=0).reindex(cov.index)
if LABELS == "scan":
    g_all = cov.index.to_series().map(DXF.dx).where(cov.group != "(outside the master cohort)")
else:
    g_all = cov.group
g_all = g_all.where(g_all.isin(["CN", "MCI", "AD"]))
COVS = ["age", "female", "education"]
a34 = ((cov.phase == "ADNI-3") & (qc.qc_fail == 0)).values
keep = a34 & g_all.notna().values & cov[COVS].notna().all(1).values
rows = np.flatnonzero(keep); g = g_all.values[rows]
L = E["len"].astype(float)
cn_pool = (g_all.values == "CN") & (qc.in_cohort == 1).values & a34
pool = L[cn_pool]; pool = pool[np.isfinite(pool)]
qs = np.percentile(pool, np.linspace(0, 100, 11)); qs[0], qs[-1] = 0, np.inf
centres = np.array([np.median(pool[(pool > qs[k]) & (pool <= qs[k + 1])]) for k in range(10)])
lx = np.log2(centres); lx -= lx.mean()
LEN = L[rows]; Z = cov[COVS].values[rows].astype(float)
limbic = (E["net_i"] == "Limbic") | (E["net_j"] == "Limbic")


def binmeans(meas, region):
    V = E[meas][rows].astype(float)
    if meas == "fa":
        V[(V > 1) | (V < 0.05)] = np.nan
    else:
        V[V > 3e-3] = np.nan
    X = np.full((len(rows), 10), np.nan)
    for k in range(10):
        inb = (LEN > qs[k]) & (LEN <= qs[k + 1])
        if region == "Limbic":
            inb &= limbic[None, :]
        v = np.where(inb, V, np.nan); c = np.isfinite(v).sum(1)
        X[:, k] = np.where(c >= 3, np.nansum(v, 1) / np.maximum(c, 1), np.nan)
    D = pd.get_dummies(pd.Series(g), drop_first=True).astype(float).values
    for k in range(10):
        ok = np.isfinite(X[:, k])
        fit = sm.OLS(X[ok, k], np.column_stack([np.ones(ok.sum()), D[ok], Z[ok]])).fit()
        X[ok, k] = X[ok, k] - (Z[ok] - Z.mean(0)) @ fit.params[-3:]
    return X


def cliff(a, b):
    a = a[np.isfinite(a)]; b = b[np.isfinite(b)]
    if len(a) < 5 or len(b) < 5:
        return np.nan
    return np.sign(a[:, None] - b[None, :]).mean()


def slope(X, ia, ib, sign):
    d = np.array([cliff(X[ia, k], X[ib, k]) for k in range(10)])
    e = -sign * d; ok = np.isfinite(e)
    xx = lx[ok] - lx[ok].mean()
    return float((xx * (e[ok] - e[ok].mean())).sum() / (xx ** 2).sum())


out = {"root": ROOT, "labels": LABELS, "n": pd.Series(g).value_counts().to_dict(), "bins_mm": [round(x, 2) for x in qs[1:-1]]}
rng = np.random.default_rng(11)
for region, meas, sign, a, b in [("Whole brain", "fa", -1, "CN", "AD"), ("Limbic", "md", 1, "CN", "AD")]:
    X = binmeans(meas, region)
    ia, ib = np.flatnonzero(g == a), np.flatnonzero(g == b)
    obs = slope(X, ia, ib, sign)
    pool_ab = np.concatenate([ia, ib]); perm = np.empty(NP)
    for t in range(NP):
        p = rng.permutation(pool_ab); perm[t] = slope(X, p[:len(ia)], p[len(ia):], sign)
    boot = np.array([slope(X, rng.choice(ia, len(ia)), rng.choice(ib, len(ib)), sign) for _ in range(NP)])
    out[f"{region} {meas} {a}-{b}"] = dict(I_delta=round(obs, 4), perm_p=round(float((np.sum(np.abs(perm) >= abs(obs)) + 1) / (NP + 1)), 4),
                                         ci=[round(float(x), 4) for x in np.percentile(boot, [2.5, 97.5])])
print(json.dumps(out, indent=1))
