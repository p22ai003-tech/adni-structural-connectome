"""Independent check 4, Phase 1 (C2 = ADNI-3, QC passed, adjusted for age, sex, education), own code:
labels from dx_at_scan.csv; covariate adjustment by statsmodels OLS (value ~ group dummies + covariates, covariate part
subtracted); Cliff's delta by full pairwise sign matrix; Brunner-Munzel written out (t approximation); BH written out.
Also F3 SR-LR (exception edges) with my own bootstrap under several seeds. Aggregate output only."""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
import statsmodels.api as sm
from scipy.stats import t as tdist

CH = Path("/data/derivatives/recipe_v4/chains")
DXF = pd.read_csv("/data/derivatives/recipe_v4/cohort/dx_at_scan/dx_at_scan.csv").set_index("subject_id")
ROOT = sys.argv[1] if len(sys.argv) > 1 else "act10m_r2"
LABELS = sys.argv[2] if len(sys.argv) > 2 else "scan"           # scan | enrolment (enrolment + frozen features = iteration 4)
NB = int(sys.argv[3]) if len(sys.argv) > 3 else 2000
R = CH / ROOT
P1 = R / ("phase1to5_dxscan/scan/phase1" if LABELS == "scan" else "phase1"); LABELS = "scan" if LABELS == "scan_oldthr" else LABELS
cov = pd.read_csv(R / "phase1/covariates.csv").set_index("subject_id")      # label-free columns (identical in the scan run)
qc = pd.read_csv(R / "phase1/qc.csv", index_col=0).reindex(cov.index)
X = pd.read_csv(P1 / "features_qc.csv", index_col=0)
if LABELS == "scan":
    g = cov.index.to_series().map(DXF.dx)
    g[cov.group == "(outside the master cohort)"] = np.nan       # SMC (and flagged) participants stay out, as iteration 4
else:
    g = cov.group
g = g.where(g.isin(["CN", "MCI", "AD"]))
COVS = ["age", "female", "education"]
keep = (cov.phase == "ADNI-3") & (qc.qc_fail == 0) & g.notna() & cov[COVS].notna().all(1)
ids = cov.index[keep]
G = g[ids]; Z = cov.loc[ids, COVS].astype(float); X = X.reindex(ids)
n = G.value_counts().to_dict()


def cliff(a, b):
    a = a[np.isfinite(a)]; b = b[np.isfinite(b)]
    s = np.sign(a[:, None] - b[None, :])
    return s.mean()


def ranks(v):
    return pd.Series(v).rank(method="average").to_numpy()


def brunner_munzel(x, y):
    x = x[np.isfinite(x)]; y = y[np.isfinite(y)]; nx, ny = len(x), len(y)
    rc = ranks(np.concatenate([x, y])); rcx, rcy = rc[:nx], rc[nx:]
    rx, ry = ranks(x), ranks(y)
    sx = ((rcx - rx - rcx.mean() + rx.mean()) ** 2).sum() / (nx - 1)
    sy = ((rcy - ry - rcy.mean() + ry.mean()) ** 2).sum() / (ny - 1)
    w = nx * ny * (rcy.mean() - rcx.mean()) / ((nx + ny) * np.sqrt(nx * sx + ny * sy))
    df = (nx * sx + ny * sy) ** 2 / ((nx * sx) ** 2 / (nx - 1) + (ny * sy) ** 2 / (ny - 1))
    return 2 * tdist.sf(abs(w), df)


def bh(p):
    p = np.asarray(p, float); m = len(p); o = np.argsort(p); q = np.empty(m)
    prev = 1.0
    for k in range(m - 1, -1, -1):
        prev = min(prev, p[o[k]] * m / (k + 1)); q[o[k]] = prev
    return q


def adjust(col):
    y = X[col]; ok = y.notna()
    D = pd.concat([pd.get_dummies(G[ok], drop_first=True).astype(float), Z[ok]], axis=1)
    fit = sm.OLS(y[ok].values, sm.add_constant(D).values).fit()
    bz = fit.params[-len(COVS):]
    return pd.Series(np.where(ok, y - (Z.values @ bz), np.nan), index=ids)


CT = [("CN", "MCI"), ("CN", "AD"), ("MCI", "AD")]
out = {"root": ROOT, "labels": LABELS, "n": n}
for feat in ["WB|DMN|FA", "COV|core|coverage", "TR|Limbic|SR-AxD", "WB|Limbic|AxD"]:
    xa = adjust(feat); ps, ds = [], []
    for a, b in CT:
        va, vb = xa[G == a].values, xa[G == b].values
        ds.append(cliff(va, vb)); ps.append(brunner_munzel(va, vb))
    q = bh(ps)
    out[feat] = {f"{a}-{b}": dict(delta=round(ds[i], 4), p=float(f"{ps[i]:.4g}"), q=float(f"{q[i]:.4g}")) for i, (a, b) in enumerate(CT)}

# F3, exception edges: mean |delta| SR minus LR over network x measure cells; eligibility >= 5 per group
MEAS = ["FA", "MD", "RD", "AxD"]
nets = sorted({c.split("|")[1] for c in X.columns if c.startswith("EX|")})
pairs = [(f"EX|{nt}|SRexc-{m}", f"EX|{nt}|LRexc-{m}") for nt in nets for m in MEAS]
pairs = [(s, l) for s, l in pairs if s in X and l in X]
elig = lambda c: min(X.loc[G == k, c].notna().sum() for k in ("CN", "MCI", "AD")) >= 5
pairs = [(s, l) for s, l in pairs if elig(s) and elig(l)]
A = {c: adjust(c).values for c in {x for p in pairs for x in p}}
gv = G.values


def f3(a, b, ia=None, ib=None):
    ia = np.flatnonzero(gv == a) if ia is None else ia; ib = np.flatnonzero(gv == b) if ib is None else ib
    s_, l_ = [], []
    for s, l in pairs:
        ds_, dl_ = cliff(A[s][ia], A[s][ib]), cliff(A[l][ia], A[l][ib])
        if np.isfinite(ds_) and np.isfinite(dl_):
            s_.append(abs(ds_)); l_.append(abs(dl_))
    s_, l_ = np.array(s_), np.array(l_)
    return s_.mean() - l_.mean(), int((s_ > l_).sum()), len(s_)


for a, b in [("MCI", "AD"), ("CN", "AD")]:
    d0, k, nc = f3(a, b)
    rec = dict(diff=round(d0, 4), sr_gt_lr=k, cells=nc, seeds={})
    ia0, ib0 = np.flatnonzero(gv == a), np.flatnonzero(gv == b)
    for seed in (1, 2, 3, 4, 5):
        rng = np.random.default_rng(seed); bs = np.empty(NB)
        for t_ in range(NB):
            bs[t_] = f3(a, b, rng.choice(ia0, len(ia0)), rng.choice(ib0, len(ib0)))[0]
        lo, hi = np.percentile(bs, [2.5, 97.5]); rec["seeds"][seed] = [round(lo, 4), round(hi, 4)]
    out[f"F3 EX {a}-{b}"] = rec
print(json.dumps(out, indent=1))
