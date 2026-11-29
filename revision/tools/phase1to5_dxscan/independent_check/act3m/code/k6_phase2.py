"""Independent check, item 3e: Phase 2 condition P2 from the edge cache (phase2/edges_uniform_v3.npz) + covariates/qc.
 (1) quartile short-minus-long (mean |delta| over network x measure cells; SR = len <= Q1, LR = len > Q3 of the tree's CN),
     subject-level bootstrap with my own seed;
 (2) whole-brain rank-based length slope per doubling of length (effect e_k = -sign * delta_k regressed on centred log2 bin
     centre over ten CN-decile bins), bootstrap interval and permutation p with my own seed.
  k6_phase2.py <run_dir> <seed> <B> <out.json>"""
import json, sys
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.api as sm

run = Path(sys.argv[1]); seed = int(sys.argv[2]); B = int(sys.argv[3])
rng = np.random.default_rng(seed)
LAB = ["CN", "MCI", "AD"]; CT = [("CN", "MCI"), ("CN", "AD"), ("MCI", "AD")]; COVS = ["age", "female", "education"]
MEAS = {"FA": "fa", "MD": "md", "RD": "rd", "AxD": "ad"}; SIGN = {"FA": -1, "MD": 1, "RD": 1, "AxD": 1}
E = np.load(run / "phase2/edges_uniform_v3.npz", allow_pickle=True)
cov = pd.read_csv(run / "phase1/covariates.csv").set_index("subject_id").loc[E["sid"]]
qc = pd.read_csv(run / "phase1/qc.csv", index_col=0).reindex(cov.index)
prim = (cov.phase == "ADNI-3") & (qc.qc_fail == 0)
keep = prim & cov.group.isin(LAB) & cov[COVS].notna().all(1)
rows = np.flatnonzero(keep.values); g = cov.group.values[rows]
L = E["len"].astype(float)
LEN = L[rows]
VAL = {m: E[k][rows].astype(float) for m, k in MEAS.items()}
for m in VAL:
    bad = (VAL[m] > 3e-3) if m != "FA" else ((VAL[m] > 1) | (VAL[m] < 0.05))
    VAL[m][bad] = np.nan
Z = cov.iloc[rows][COVS].astype(float); Zc = (Z - Z.mean()).values
G = pd.get_dummies(pd.Series(g), drop_first=True).values.astype(float)


def adjust(X):
    out = np.full_like(X, np.nan)
    for c in range(X.shape[1]):
        ok = np.isfinite(X[:, c])
        if ok.sum() < 20:
            continue
        D = sm.add_constant(np.column_stack([G[ok], Zc[ok]]), has_constant="add")
        b = sm.OLS(X[ok, c], D).fit().params[1 + G.shape[1]:]
        out[ok, c] = X[ok, c] - Zc[ok] @ b
    return out


def cliff(a, b, nmin=5):
    a = a[np.isfinite(a)]; b = b[np.isfinite(b)]
    if len(a) < nmin or len(b) < nmin:
        return np.nan
    bs = np.sort(b); lt = np.searchsorted(bs, a, "left"); le = np.searchsorted(bs, a, "right")
    gt = lt.sum(); ti = (le - lt).sum()
    return (gt - (len(a) * len(b) - gt - ti)) / (len(a) * len(b))


def cliff_cols(A, Bm):
    return np.array([cliff(A[:, c], Bm[:, c]) for c in range(A.shape[1])])


out = {"n": pd.Series(g).value_counts().to_dict(), "seed": seed, "B": B}
# ---- (1) quartile short - long
th = pd.read_csv(run / "scratch_tree/17_edr_exceptions/edr_exception_thresholds.csv").iloc[0] if (run / "scratch_tree").exists() \
    else pd.read_csv(run.parent.parent / "analysis_tree/17_edr_exceptions/edr_exception_thresholds.csv").iloc[0]
smax, lmin = float(th.short_max_mm), float(th.long_min_mm)
out["thresholds"] = [smax, lmin]
ei, ej, ni, nj = E["i"], E["j"], E["net_i"], E["net_j"]
nets = sorted(set(ni) | set(nj))


def netvals(mask):
    cols, names = [], []
    for m in MEAS:
        v = VAL[m]; ok = np.isfinite(v) & mask
        for n in nets:
            w = (ni == n).astype(float) + (nj == n).astype(float)      # endpoints of the edge in network n
            s = (np.where(ok, v, 0) * w[None, :]).sum(1); c = (ok * w[None, :]).sum(1)
            cols.append(np.where(c > 0, s / np.maximum(c, 1), np.nan)); names.append((n, m))
    return np.column_stack(cols), names


Xs, names = netvals(LEN <= smax); Xl, _ = netvals(LEN > lmin)
Xs, Xl = adjust(Xs), adjust(Xl)
elig = [c for c in range(len(names)) if all(np.isfinite(Xs[g == k, c]).sum() >= 5 and np.isfinite(Xl[g == k, c]).sum() >= 5 for k in LAB)]
Xs, Xl = Xs[:, elig], Xl[:, elig]
out["quartile_cells"] = len(elig)
res = {}
for a, b in CT:
    ia, ib = np.flatnonzero(g == a), np.flatnonzero(g == b)
    ds, dl = np.abs(cliff_cols(Xs[ia], Xs[ib])), np.abs(cliff_cols(Xl[ia], Xl[ib])); ok = np.isfinite(ds) & np.isfinite(dl)
    bs = np.empty(B)
    for t in range(B):
        pa, pb = rng.choice(ia, len(ia)), rng.choice(ib, len(ib))
        s_, l_ = np.abs(cliff_cols(Xs[pa], Xs[pb])), np.abs(cliff_cols(Xl[pa], Xl[pb])); o = np.isfinite(s_) & np.isfinite(l_)
        bs[t] = s_[o].mean() - l_[o].mean()
    res[f"{a}-{b}"] = dict(diff=float(ds[ok].mean() - dl[ok].mean()), sr=float(ds[ok].mean()), lr=float(dl[ok].mean()),
                           lo=float(np.percentile(bs, 2.5)), hi=float(np.percentile(bs, 97.5)), cells=int(ok.sum()), sr_gt_lr=int((ds[ok] > dl[ok]).sum()))
out["quartile_sr_minus_lr"] = res
# ---- (2) whole-brain slopes
cn = (cov.group.values == "CN") & (qc.in_cohort == 1).values & prim.values
pool = L[cn]; pool = pool[np.isfinite(pool)]
eq = np.percentile(pool, np.linspace(0, 100, 11)); eq[0], eq[-1] = 0, np.inf
cen = np.array([np.median(pool[(pool > eq[k]) & (pool <= eq[k + 1])]) for k in range(10)])
lx = np.log2(cen); lx = lx - lx.mean()
out["bin_edges_mm"] = eq.tolist(); out["centres_mm"] = cen.tolist()
sl = {}
for m in MEAS:
    X = np.full((len(rows), 10), np.nan)
    for k in range(10):
        inb = (LEN > eq[k]) & (LEN <= eq[k + 1])
        v = np.where(inb, VAL[m], np.nan); n_ = np.isfinite(v).sum(1)
        X[:, k] = np.where(n_ >= 3, np.nansum(v, 1) / np.maximum(n_, 1), np.nan)
    X = adjust(X)

    def eslope(d):
        e = -SIGN[m] * d; ok = np.isfinite(e)
        return np.polyfit(lx[ok], e[ok], 1)[0] if ok.sum() >= 5 else np.nan
    for a, b in CT:
        ia, ib = np.flatnonzero(g == a), np.flatnonzero(g == b)
        Id = eslope(cliff_cols(X[ia], X[ib]))
        boot = np.array([eslope(cliff_cols(X[rng.choice(ia, len(ia))], X[rng.choice(ib, len(ib))])) for _ in range(B)])
        both = np.concatenate([ia, ib]); perm = np.empty(B)
        for t in range(B):
            p = rng.permutation(both); perm[t] = eslope(cliff_cols(X[p[:len(ia)]], X[p[len(ia):]]))
        pv = (np.sum(np.abs(perm[np.isfinite(perm)]) >= abs(Id)) + 1) / (np.isfinite(perm).sum() + 1)
        sl[f"{m} {a}-{b}"] = dict(slope=float(Id), lo=float(np.nanpercentile(boot, 2.5)), hi=float(np.nanpercentile(boot, 97.5)), p=float(pv))
out["wholebrain_slopes"] = sl
Path(sys.argv[4]).write_text(json.dumps(out, indent=1))
print(json.dumps({k: v for k, v in out.items() if k not in ("bin_edges_mm",)}, indent=1))
