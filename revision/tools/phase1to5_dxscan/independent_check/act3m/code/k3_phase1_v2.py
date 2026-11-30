"""Independent check, item 3 (Phase 1, condition C2), own implementation.

Inputs only (no result tables): <run>/phase1/covariates.csv, qc.csv, features_qc.csv.
C2 = ADNI-3 primary sample, qc_fail 0, labelled CN/MCI/AD, age/female/education present.
Adjustment: per feature, OLS (statsmodels) value ~ group dummies + age + female + education on rows with the value;
the covariate part (Z - mean Z) @ b is subtracted (centering is a constant shift: no effect on rank statistics).
Cliff's delta by sorting (ties half), Brunner-Munzel from my own formula (t distribution from scipy), BH my own.
Families: WB = 3 contrasts of each feature; TR/EX = networks within (kind, measure, contrast); COV = 3 contrasts.
SR-LR: mean |delta| over cells (network x measure with both SR and LR eligible), subject-level bootstrap within groups.

  k3_phase1.py effects <run_dir> <out.csv>                     all C2 effects
  k3_phase1.py srlr <run_dir> <seed> <B> <out.json>            TR + EX short-minus-long with my own seed
"""
import json, sys
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import t as tdist

LAB = ["CN", "MCI", "AD"]
CONTRASTS = [("CN", "MCI"), ("CN", "AD"), ("MCI", "AD")]
MEAS = ["FA", "MD", "RD", "AxD"]
COVS = ["age", "female", "education"]


def load(run):
    run = Path(run)
    cov = pd.read_csv(run / "phase1/covariates.csv").set_index("subject_id")
    qc = pd.read_csv(run / "phase1/qc.csv", index_col=0).reindex(cov.index)
    X = pd.read_csv(run / "phase1/features_qc.csv", index_col=0)
    keep = (cov.phase == "ADNI-3") & (qc.qc_fail == 0) & cov.group.isin(LAB) & cov[COVS].notna().all(1)
    cv = cov[keep]
    Xc = X.reindex(cv.index)
    g = cv.group
    elig = [c for c in Xc.columns if min(Xc.loc[g == k, c].notna().sum() for k in LAB) >= 5]
    return cv, Xc[elig], g, len(Xc.columns)


def adjust(Xc, cv, g):
    Z = cv[COVS].astype(float)
    Zc = Z - Z.mean()
    D = pd.get_dummies(g, drop_first=True).astype(float)
    out = pd.DataFrame(np.nan, index=Xc.index, columns=Xc.columns)
    for c in Xc.columns:
        ok = Xc[c].notna()
        if ok.sum() < 20:
            continue
        design = sm.add_constant(pd.concat([D[ok], Zc[ok]], axis=1), has_constant="add")
        fit = sm.OLS(Xc.loc[ok, c].astype(float), design).fit()
        b = fit.params[COVS].values
        out.loc[ok, c] = Xc.loc[ok, c].values - Zc[ok].values @ b
    return out


def cliff(a, b):
    a = a[np.isfinite(a)]; b = b[np.isfinite(b)]
    if len(a) < 3 or len(b) < 3:
        return np.nan
    bs = np.sort(b)
    lt = np.searchsorted(bs, a, "left"); le = np.searchsorted(bs, a, "right")
    gt_pairs = lt.sum(); ties = (le - lt).sum(); lt_pairs = len(a) * len(b) - gt_pairs - ties
    return (gt_pairs - lt_pairs) / (len(a) * len(b))


def ranks(x):
    """average ranks (1-based) with ties."""
    o = np.argsort(x, kind="mergesort"); xs = x[o]
    r = np.empty(len(x)); i = 0; n = len(x)
    while i < n:
        j = i
        while j + 1 < n and xs[j + 1] == xs[i]:
            j += 1
        r[o[i:j + 1]] = (i + j) / 2 + 1
        i = j + 1
    return r


def brunner_munzel(a, b):
    a = a[np.isfinite(a)]; b = b[np.isfinite(b)]
    n1, n2 = len(a), len(b)
    if n1 < 3 or n2 < 3:
        return np.nan
    rc = ranks(np.concatenate([a, b])); r1, r2 = rc[:n1], rc[n1:]
    w1, w2 = ranks(a), ranks(b)
    m1, m2 = r1.mean(), r2.mean()
    s1 = ((r1 - w1 - m1 + (n1 + 1) / 2) ** 2).sum() / (n1 - 1)      # Brunner & Munzel (2000) S_1^2
    s2 = ((r2 - w2 - m2 + (n2 + 1) / 2) ** 2).sum() / (n2 - 1)
    den = n1 * s1 + n2 * s2
    if den <= 0:
        return np.nan
    W = n1 * n2 * (m2 - m1) / ((n1 + n2) * np.sqrt(den))
    df = den ** 2 / ((n1 * s1) ** 2 / (n1 - 1) + (n2 * s2) ** 2 / (n2 - 1))
    return float(2 * min(tdist.cdf(W, df), tdist.sf(W, df)))


def bh(p):
    p = np.asarray(p, float); q = np.full(len(p), np.nan); ok = np.isfinite(p)
    if ok.any():
        pv = p[ok]; m = len(pv); o = np.argsort(pv)
        adj = pv[o] * m / (np.arange(m) + 1)
        adj = np.minimum(1, np.minimum.accumulate(adj[::-1])[::-1])
        tmp = np.empty(m); tmp[o] = adj; q[ok] = tmp
    return q


def all_effects(Xa, g):
    rows = []
    for a, b in CONTRASTS:
        A = (g == a).values; B = (g == b).values
        for c in Xa.columns:
            x = Xa[c].values.astype(float)
            rows.append(dict(feature=c, contrast=f"{a}-{b}", delta=cliff(x[A], x[B]), p=brunner_munzel(x[A], x[B]),
                             n_first=int(np.isfinite(x[A]).sum()), n_second=int(np.isfinite(x[B]).sum())))
    E = pd.DataFrame(rows)
    E[["kind", "network", "measure"]] = E.feature.str.split("|", expand=True)
    E["q"] = np.nan
    for f, ix in E[E.kind == "WB"].groupby("feature").groups.items():
        E.loc[ix, "q"] = bh(E.loc[ix, "p"].values)
    for k, ix in E[E.kind.isin(["TR", "EX"])].groupby(["kind", "measure", "contrast"]).groups.items():
        E.loc[ix, "q"] = bh(E.loc[ix, "p"].values)
    ix = E.index[E.kind == "COV"]
    E.loc[ix, "q"] = bh(E.loc[ix, "p"].values)
    return E


def cells(Xa, kind):
    pre = ("SR-", "LR-") if kind == "TR" else ("SRexc-", "LRexc-")
    nets = sorted({c.split("|")[1] for c in Xa.columns if c.startswith(kind + "|")})
    out = []
    for n in nets:
        for m in MEAS:
            s, l = f"{kind}|{n}|{pre[0]}{m}", f"{kind}|{n}|{pre[1]}{m}"
            if s in Xa.columns and l in Xa.columns:
                out.append((list(Xa.columns).index(s), list(Xa.columns).index(l)))
    return out


def srlr_stat(M, ia, ib, cl):
    ds, dl = [], []
    for s, l in cl:
        d1 = cliff(M[ia, s], M[ib, s]); d2 = cliff(M[ia, l], M[ib, l])
        if np.isfinite(d1) and np.isfinite(d2):
            ds.append(abs(d1)); dl.append(abs(d2))
    ds, dl = np.array(ds), np.array(dl)
    return ds.mean() - dl.mean(), ds.mean(), dl.mean(), int((ds > dl).sum()), len(ds)


def srlr(Xa, g, seed, B):
    rng = np.random.default_rng(seed)
    M = Xa.values.astype(float)
    res = {}
    for kind in ("TR", "EX"):
        cl = cells(Xa, kind)
        for a, b in CONTRASTS:
            ia = np.flatnonzero((g == a).values); ib = np.flatnonzero((g == b).values)
            d, sm_, lm_, gt, nc = srlr_stat(M, ia, ib, cl)
            boots = np.empty(B)
            for k in range(B):
                boots[k] = srlr_stat(M, rng.choice(ia, len(ia)), rng.choice(ib, len(ib)), cl)[0]
            lo, hi = np.percentile(boots, [2.5, 97.5])
            res[f"{kind} {a}-{b}"] = dict(diff=d, sr_mean=sm_, lr_mean=lm_, sr_gt_lr=gt, n_cells=nc, ci_lo=lo, ci_hi=hi,
                                          n_first=len(ia), n_second=len(ib), seed=seed, B=B)
    return res


if __name__ == "__main__":
    mode, run = sys.argv[1], sys.argv[2]
    cv, Xc, g, nfeat = load(run)
    Xa = adjust(Xc, cv, g)
    if mode == "effects":
        E = all_effects(Xa, g)
        E.to_csv(sys.argv[3], index=False)
        print("n", g.value_counts().to_dict(), "features eligible", Xc.shape[1], "of", nfeat)
    else:
        seed, B = int(sys.argv[3]), int(sys.argv[4])
        r = srlr(Xa, g, seed, B)
        Path(sys.argv[5]).write_text(json.dumps(r, indent=1))
        for k, v in r.items():
            print(k, {kk: (round(vv, 4) if isinstance(vv, float) else vv) for kk, vv in v.items()})
