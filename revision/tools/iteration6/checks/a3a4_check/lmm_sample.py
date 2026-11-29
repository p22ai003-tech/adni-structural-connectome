"""Mixed-model reference slope (reported, not read in A3): a sample of cells per ruler, refitted from this check's own P2 bin values
(statsmodels mixedlm, random intercept and slope on centred log2 bin length, REML, lbfgs - the engine's stated model), compared
with a3_slopes.csv lmm_coef / lmm_p.
"""
import sys
import chk_common as K
import numpy as np, pandas as pd
import warnings; warnings.filterwarnings("ignore")
import statsmodels.formula.api as smf

CELLS = [("Whole brain", "FA", "CN-AD"), ("Whole brain", "AxD", "CN-AD"), ("Limbic", "MD", "CN-AD"), ("Limbic", "RD", "CN-MCI"),
         ("Limbic", "FA", "MCI-AD")]
KEY = {"FA": "fa", "MD": "md", "RD": "rd", "AxD": "ad"}; SIGN = {"FA": -1, "MD": 1, "RD": 1, "AxD": 1}
AS = K.rcsv(K.A3T / "a3_slopes.csv")
out = []
for RUL in ("MNI", "PP", "CTRL"):
    E = np.load(K.RUN[RUL] / "phase2/edges_uniform_v3.npz", allow_pickle=True)
    cov, qc = K.covariates(RUL); cov = cov.loc[E["sid"]]; qc = qc.reindex(cov.index)
    keep = (cov.phase.values == "ADNI-3") & (qc.qc_fail.values == 0) & cov.group.isin(K.LABELLED).values
    rows = np.flatnonzero(keep); g = cov.group.values[rows]; Z = cov.iloc[rows][K.COVS].values.astype(float)
    L = E["len"].astype(float); LEN = L[rows]
    cn_all = (cov.group.values == "CN") & (qc.in_cohort.values == 1)
    pool = L[cn_all & (cov.phase.values == "ADNI-3") & (qc.qc_fail.values == 0)]; pool = pool[np.isfinite(pool)]
    cuts = np.percentile(pool, np.linspace(0, 100, 11)); cuts[0], cuts[-1] = 0, np.inf
    centres = np.array([np.median(pool[(pool > cuts[k]) & (pool <= cuts[k + 1])]) for k in range(10)])
    lx = np.log2(centres); lx = lx - lx.mean()
    for reg, m, ct in CELLS:
        em = np.ones(L.shape[1], bool) if reg == "Whole brain" else ((E["net_i"] == "Limbic") | (E["net_j"] == "Limbic"))
        V = E[KEY[m]][rows].astype(float)
        V[((V > 1) | (V < 0.05)) if m == "FA" else (V > 3e-3)] = np.nan
        X = np.full((len(rows), 10), np.nan)
        for k in range(10):
            v = np.where((LEN > cuts[k]) & (LEN <= cuts[k + 1]) & em[None, :], V, np.nan); n = np.isfinite(v).sum(1)
            X[:, k] = np.where(n >= 3, np.nansum(v, 1) / np.maximum(n, 1), np.nan)
        X = K.adjust_cols(X, g, Z)
        Xcn = X[g == "CN"]; Zs = (X - np.nanmean(Xcn, 0)) / np.nanstd(Xcn, 0, ddof=1)
        a, b = ct.split("-"); sub = np.concatenate([np.flatnonzero(g == a), np.flatnonzero(g == b)])
        df = pd.DataFrame({"z": Zs[sub].ravel(), "lx": np.tile(lx, len(sub)), "grp": np.repeat((g[sub] == b).astype(float), 10),
                           "pid": np.repeat(sub, 10)}).dropna()
        fit = smf.mixedlm("z ~ grp * lx", df, groups=df.pid, re_formula="~lx").fit(method="lbfgs", reml=True)
        coef, p = SIGN[m] * fit.params["grp:lx"], fit.pvalues["grp:lx"]
        a3 = AS[(AS.ruler == RUL) & (AS.region == reg) & (AS.measure == m) & (AS.contrast == ct)].iloc[0]
        out.append(dict(ruler=RUL, region=reg, measure=m, contrast=ct, coef=coef, p=p, coef_A3=a3.lmm_coef, p_A3=a3.lmm_p,
                        abs_diff_coef=abs(coef - a3.lmm_coef), rel_diff_p=abs(p - a3.lmm_p) / a3.lmm_p))
        print(out[-1], flush=True)
pd.DataFrame(out).to_csv(K.OUT / "lmm_sample.csv", index=False)
