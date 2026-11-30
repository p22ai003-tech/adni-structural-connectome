"""Independent check (code2), item 3: Phase 1 condition C2 recomputed from the inputs (covariates.csv, qc.csv, features_qc.csv),
not from the result tables. Own code:
  - C2 sample: phase ADNI-3 (chain_settings primary_sample adni3), qc_fail 0, group in CN/MCI/AD, age/female/education present
  - feature eligibility: >= 5 non-missing per group (published rule)
  - covariate adjustment: per feature, statsmodels OLS value ~ 1 + group dummies + age + female + education on the rows with the
    value (>= 20 rows); the covariate part Z @ b is subtracted (group part kept)
  - Cliff's delta by full pairwise sign matrix; Brunner-Munzel own formula, t reference (checked against scipy); BH own
  - families: WB = 3 contrasts of a feature; TR/EX = networks within (kind, measure, contrast); COV = its 3 contrasts
  - SR - LR: mean |delta| over cells (network x measure with SR and LR both eligible and finite), subject-level bootstrap
    within each group, percentile 95% interval, own seed
  c3_phase1.py effects <run_dir> <out.csv>
  c3_phase1.py srlr <run_dir> <seed> <B> <out.json> [kinds e.g. EX or TR,EX]
"""
import json, sys, time
from pathlib import Path
import numpy as np, pandas as pd
import statsmodels.api as sm
from scipy import stats

LAB = ["CN", "MCI", "AD"]; CT = [("CN", "MCI"), ("CN", "AD"), ("MCI", "AD")]; MEAS = ["FA", "MD", "RD", "AxD"]
COVS = ["age", "female", "education"]


def load(run):
    run = Path(run)
    cov = pd.read_csv(run / "phase1/covariates.csv").set_index("subject_id")
    qc = pd.read_csv(run / "phase1/qc.csv", index_col=0).reindex(cov.index)
    X = pd.read_csv(run / "phase1/features_qc.csv", index_col=0)
    keep = (cov.phase == "ADNI-3") & (qc.qc_fail == 0) & cov.group.isin(LAB) & cov[COVS].notna().all(axis=1)
    cv = cov.loc[keep]; Xc = X.reindex(cv.index); g = cv.group
    elig = [c for c in Xc.columns if all(Xc.loc[g == k, c].notna().sum() >= 5 for k in LAB)]
    return cv, Xc[elig], g, X.shape[1]


def adjust(Xc, cv, g):
    Z = cv[COVS].astype(float); D = pd.get_dummies(g, drop_first=True).astype(float)
    out = pd.DataFrame(np.nan, index=Xc.index, columns=Xc.columns)
    for c in Xc.columns:
        ok = Xc[c].notna().values
        if ok.sum() < 20:
            continue
        design = sm.add_constant(pd.concat([D[ok], Z[ok]], axis=1), has_constant="add")
        b = sm.OLS(Xc.loc[ok, c].astype(float), design).fit().params[COVS].values
        out.loc[ok, c] = Xc.loc[ok, c].values - Z[ok].values @ b
    return out


def cliff_exact(a, b):
    a = a[np.isfinite(a)]; b = b[np.isfinite(b)]
    if len(a) < 3 or len(b) < 3:
        return np.nan
    return float(np.sign(a[:, None] - b[None, :]).mean())


def cliff_fast(a, b):
    a = a[np.isfinite(a)]; b = b[np.isfinite(b)]
    if len(a) < 3 or len(b) < 3:
        return np.nan
    bs = np.sort(b); lo = np.searchsorted(bs, a, "left"); hi = np.searchsorted(bs, a, "right")
    gt = lo.sum(); lt = (len(b) - hi).sum()
    return (gt - lt) / (len(a) * len(b))


def bm_own(a, b):
    a = a[np.isfinite(a)]; b = b[np.isfinite(b)]
    n1, n2 = len(a), len(b)
    if n1 < 3 or n2 < 3:
        return np.nan
    r = stats.rankdata(np.concatenate([a, b])); r1, r2 = r[:n1], r[n1:]
    w1, w2 = stats.rankdata(a), stats.rankdata(b)
    m1, m2 = r1.mean(), r2.mean()
    v1 = np.sum((r1 - w1 - m1 + (n1 + 1) / 2) ** 2) / (n1 - 1)
    v2 = np.sum((r2 - w2 - m2 + (n2 + 1) / 2) ** 2) / (n2 - 1)
    den = n1 * v1 + n2 * v2
    if den <= 0:
        return np.nan
    W = n1 * n2 * (m2 - m1) / ((n1 + n2) * np.sqrt(den))
    df = den ** 2 / ((n1 * v1) ** 2 / (n1 - 1) + (n2 * v2) ** 2 / (n2 - 1))
    return float(2 * stats.t.sf(abs(W), df))


def bh(p):
    p = np.asarray(p, float); q = np.full(p.shape, np.nan); ok = np.isfinite(p)
    if ok.any():
        v = p[ok]; m = len(v); o = np.argsort(v)
        adj = np.minimum.accumulate((v[o] * m / np.arange(1, m + 1))[::-1])[::-1]
        t = np.empty(m); t[o] = np.minimum(adj, 1); q[ok] = t
    return q


def effects(Xa, g):
    rows = []
    for a, b in CT:
        A, B = (g == a).values, (g == b).values
        for c in Xa.columns:
            x = Xa[c].values.astype(float)
            pa = bm_own(x[A], x[B])
            with np.errstate(all="ignore"):
                xa, xb = x[A][np.isfinite(x[A])], x[B][np.isfinite(x[B])]
                ps = float(stats.brunnermunzel(xa, xb).pvalue) if min(len(xa), len(xb)) >= 3 else np.nan
            rows.append(dict(feature=c, contrast=f"{a}-{b}", delta=cliff_exact(x[A], x[B]), p=pa, p_scipy=ps,
                             n_first=int(np.isfinite(x[A]).sum()), n_second=int(np.isfinite(x[B]).sum())))
    E = pd.DataFrame(rows)
    E[["kind", "network", "measure"]] = E.feature.str.split("|", expand=True)
    E["q"] = np.nan
    for _, ix in E[E.kind == "WB"].groupby("feature").groups.items():
        E.loc[ix, "q"] = bh(E.loc[ix, "p"].values)
    for _, ix in E[E.kind.isin(["TR", "EX"])].groupby(["kind", "measure", "contrast"]).groups.items():
        E.loc[ix, "q"] = bh(E.loc[ix, "p"].values)
    ix = E.index[E.kind == "COV"]; E.loc[ix, "q"] = bh(E.loc[ix, "p"].values)
    return E


def cell_pairs(cols, kind):
    pre = ("SR-", "LR-") if kind == "TR" else ("SRexc-", "LRexc-")
    nets = sorted({c.split("|")[1] for c in cols if c.startswith(kind + "|")}); idx = {c: i for i, c in enumerate(cols)}
    return [(idx[f"{kind}|{n}|{pre[0]}{m}"], idx[f"{kind}|{n}|{pre[1]}{m}"]) for n in nets for m in MEAS
            if f"{kind}|{n}|{pre[0]}{m}" in idx and f"{kind}|{n}|{pre[1]}{m}" in idx]


def stat(M, ia, ib, pairs):
    s, l = [], []
    for i, j in pairs:
        d1 = cliff_fast(M[ia, i], M[ib, i]); d2 = cliff_fast(M[ia, j], M[ib, j])
        if np.isfinite(d1) and np.isfinite(d2):
            s.append(abs(d1)); l.append(abs(d2))
    s, l = np.array(s), np.array(l)
    return s.mean() - l.mean(), s.mean(), l.mean(), int((s > l).sum()), len(s)


if __name__ == "__main__":
    mode, run = sys.argv[1], sys.argv[2]
    cv, Xc, g, nf = load(run); Xa = adjust(Xc, cv, g)
    if mode == "effects":
        E = effects(Xa, g); E.to_csv(sys.argv[3], index=False)
        print("n", g.value_counts().to_dict(), "eligible", Xc.shape[1], "of", nf,
              "max |p own - p scipy|", float(np.nanmax(np.abs(E.p - E.p_scipy))))
    else:
        seed, B, outp = int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
        kinds = sys.argv[6].split(",") if len(sys.argv) > 6 else ["TR", "EX"]
        rng = np.random.default_rng(seed); M = Xa.values.astype(float); res = {}; t0 = time.time()
        for kind in kinds:
            pairs = cell_pairs(list(Xa.columns), kind)
            for a, b in CT:
                ia, ib = np.flatnonzero((g == a).values), np.flatnonzero((g == b).values)
                d, sm_, lm_, gt, nc = stat(M, ia, ib, pairs)
                bo = np.array([stat(M, rng.choice(ia, len(ia)), rng.choice(ib, len(ib)), pairs)[0] for _ in range(B)])
                lo, hi = np.percentile(bo, [2.5, 97.5])
                res[f"{kind} {a}-{b}"] = dict(diff=d, sr_mean=sm_, lr_mean=lm_, sr_gt_lr=gt, n_cells=nc, ci_lo=float(lo),
                                              ci_hi=float(hi), share_boot_ge0=float((bo >= 0).mean()), n_first=len(ia),
                                              n_second=len(ib), seed=seed, B=B)
                print(kind, a, b, {k: (round(v, 5) if isinstance(v, float) else v) for k, v in res[f"{kind} {a}-{b}"].items()},
                      f"{time.time() - t0:.0f}s", flush=True)
        Path(outp).write_text(json.dumps(res, indent=1))
