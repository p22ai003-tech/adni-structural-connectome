"""Independent check (code2), item 3e: Phase 2 condition P2 recomputed from the edge cache (phase2/edges_uniform_v3.npz),
covariates.csv and qc.csv of a run; own code, own seed.
  - P2 sample: phase ADNI-3, qc_fail 0, CN/MCI/AD, age/female/education present
  - edge QC: MD/RD/AxD > 3e-3 and FA outside [0.05, 1] set missing
  - quartile short - long: short = length <= CN Q1, long = length > CN Q3 (the run's tree thresholds; checked in c2);
    network value of a participant = sum over edges of w*v / sum of w over valid edges, w = number of the edge's endpoints in
    the network (= node-mean recipe, node-count weighted); adjusted (statsmodels OLS, group kept); cells with >= 5 per group in
    SR and LR; mean |delta| SR - mean |delta| LR; subject-level bootstrap interval
  - whole-brain slope per doubling of length (rank-based I_delta): ten bins = deciles of the CN edge lengths (CN in the cohort,
    ADNI-3, QC passed), bin value = mean over >= 3 valid edges, adjusted; e_k = +delta (FA) or -delta (MD/RD/AxD);
    slope of e on centred log2 bin centre (median CN length in the bin); bootstrap interval; permutation p (labels permuted)
  c5_phase2.py <run_dir> <seed> <B> <out.json>
"""
import hashlib, json, sys, time
from pathlib import Path
import numpy as np, pandas as pd
import statsmodels.api as sm

run, seed, B, outp = Path(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
rng = np.random.default_rng(seed)
LAB = ["CN", "MCI", "AD"]; CT = [("CN", "MCI"), ("CN", "AD"), ("MCI", "AD")]; COVS = ["age", "female", "education"]
MK = {"FA": "fa", "MD": "md", "RD": "rd", "AxD": "ad"}; SIGN = {"FA": -1, "MD": 1, "RD": 1, "AxD": 1}
NETS = ["Visual", "Somatomotor", "DorsalAttention", "Salience_VAN", "Limbic", "Frontoparietal", "DMN", "Subcortical", "Cerebellar", "Brainstem"]
t0 = time.time()
E = np.load(run / "phase2/edges_uniform_v3.npz", allow_pickle=True)
cov = pd.read_csv(run / "phase1/covariates.csv").set_index("subject_id").loc[E["sid"]]
qc = pd.read_csv(run / "phase1/qc.csv", index_col=0).reindex(cov.index)
prim = ((cov.phase == "ADNI-3") & (qc.qc_fail == 0)).values
keep = prim & cov.group.isin(LAB).values & cov[COVS].notna().all(axis=1).values
g = cov.group.values[keep]; Z = cov.loc[keep, COVS].values.astype(float)
L = E["len"].astype(float)
VAL = {}
for m, k in MK.items():
    v = E[k][keep].astype(float)
    bad = (v > 3e-3) if m != "FA" else ((v > 1) | (v < 0.05))
    v[bad] = np.nan; VAL[m] = v
LEN = L[keep]
tree = run / "scratch_tree" if (run / "scratch_tree").exists() else run.parent.parent / "analysis_tree"
th = pd.read_csv(tree / "17_edr_exceptions/edr_exception_thresholds.csv").iloc[0]
smax, lmin = float(th.short_max_mm), float(th.long_min_mm)


def adjust(X):
    D = pd.get_dummies(pd.Series(g), drop_first=True).values.astype(float)
    out = np.full_like(X, np.nan)
    for c in range(X.shape[1]):
        ok = np.isfinite(X[:, c])
        if ok.sum() < 20:
            continue
        des = sm.add_constant(np.column_stack([D[ok], Z[ok]]), has_constant="add")
        b = sm.OLS(X[ok, c], des).fit().params
        out[ok, c] = X[ok, c] - Z[ok] @ b[1 + D.shape[1]:]
    return out


def cliff(a, b):
    a = a[np.isfinite(a)]; b = b[np.isfinite(b)]
    if len(a) < 5 or len(b) < 5:
        return np.nan
    bs = np.sort(b); lo = np.searchsorted(bs, a, "left"); hi = np.searchsorted(bs, a, "right")
    return (lo.sum() - (len(b) - hi).sum()) / (len(a) * len(b))


def cliffs(A, Bm):
    return np.array([cliff(A[:, c], Bm[:, c]) for c in range(A.shape[1])])


# ---------------------------------------------------------------- quartile short - long
ni, nj = E["net_i"], E["net_j"]
W = {n: (ni == n).astype(float) + (nj == n).astype(float) for n in NETS}


def netvals(cls):
    cols, keys = [], []
    for m in MK:
        v = VAL[m]; ok = np.isfinite(v) & cls
        v0 = np.where(ok, v, 0.0)
        for n in NETS:
            w = W[n]; den = ok.astype(float) @ w
            cols.append(np.where(den > 0, (v0 @ w) / np.where(den > 0, den, 1), np.nan)); keys.append((n, m))
    return np.column_stack(cols), keys


Xs, keys = netvals(LEN <= smax); Xl, _ = netvals(LEN > lmin)
Xs, Xl = adjust(Xs), adjust(Xl)
elig = [c for c in range(len(keys)) if all(np.isfinite(Xs[g == k, c]).sum() >= 5 and np.isfinite(Xl[g == k, c]).sum() >= 5 for k in LAB)]
Xs, Xl = Xs[:, elig], Xl[:, elig]
res = {"n": pd.Series(g).value_counts().to_dict(), "thresholds": [smax, lmin], "n_cells_eligible": len(elig), "seed": seed, "B": B,
       "npz_sha256": hashlib.sha256((run / "phase2/edges_uniform_v3.npz").read_bytes()).hexdigest()}
q = {}
for a, b in CT:
    ia, ib = np.flatnonzero(g == a), np.flatnonzero(g == b)
    def st(pa, pb):
        s, l = np.abs(cliffs(Xs[pa], Xs[pb])), np.abs(cliffs(Xl[pa], Xl[pb])); o = np.isfinite(s) & np.isfinite(l)
        return s[o].mean() - l[o].mean(), int(o.sum()), int((s[o] > l[o]).sum())
    d, nc, gt = st(ia, ib)
    bo = np.array([st(rng.choice(ia, len(ia)), rng.choice(ib, len(ib)))[0] for _ in range(B)])
    q[f"{a}-{b}"] = dict(diff=d, lo=float(np.percentile(bo, 2.5)), hi=float(np.percentile(bo, 97.5)), n_cells=nc, sr_gt_lr=gt)
    print("quartile", a, b, q[f"{a}-{b}"], f"{time.time() - t0:.0f}s", flush=True)
res["quartile_short_minus_long"] = q

# ---------------------------------------------------------------- whole-brain slopes (I_delta)
cn_pool = (cov.group.values == "CN") & prim & ((qc.in_cohort == 1).values if "in_cohort" in qc else True)
pool = L[cn_pool]; pool = pool[np.isfinite(pool)]
edges = np.percentile(pool, np.arange(0, 101, 10)); edges[0], edges[-1] = 0, np.inf
cent = np.array([np.median(pool[(pool > edges[k]) & (pool <= edges[k + 1])]) for k in range(10)])
lx = np.log2(cent); lx = lx - lx.mean()
res["bins_mm"] = edges.tolist(); res["centres_mm"] = cent.tolist()
sl = {}
for m in MK:
    X = np.full((len(g), 10), np.nan)
    for k in range(10):
        inb = (LEN > edges[k]) & (LEN <= edges[k + 1]); v = np.where(inb, VAL[m], np.nan); c = np.isfinite(v).sum(1)
        X[:, k] = np.where(c >= 3, np.nansum(v, 1) / np.maximum(c, 1), np.nan)
    X = adjust(X)
    def slope(d):
        e = -SIGN[m] * d; o = np.isfinite(e)
        return np.polyfit(lx[o], e[o], 1)[0] if o.sum() >= 5 else np.nan
    for a, b in CT:
        ia, ib = np.flatnonzero(g == a), np.flatnonzero(g == b)
        s0 = slope(cliffs(X[ia], X[ib]))
        bo = np.array([slope(cliffs(X[rng.choice(ia, len(ia))], X[rng.choice(ib, len(ib))])) for _ in range(B)])
        both = np.concatenate([ia, ib]); pe = []
        for _ in range(B):
            p = rng.permutation(both); pe.append(slope(cliffs(X[p[:len(ia)]], X[p[len(ia):]])))
        pe = np.array(pe); pe = pe[np.isfinite(pe)]
        sl[f"{m} {a}-{b}"] = dict(slope=s0, lo=float(np.nanpercentile(bo, 2.5)), hi=float(np.nanpercentile(bo, 97.5)),
                                  p_perm=float((np.sum(np.abs(pe) >= abs(s0)) + 1) / (len(pe) + 1)))
        print("slope", m, a, b, {k: round(v, 4) for k, v in sl[f"{m} {a}-{b}"].items()}, f"{time.time() - t0:.0f}s", flush=True)
res["whole_brain_slopes"] = sl
Path(outp).write_text(json.dumps(res, indent=1, default=float))
