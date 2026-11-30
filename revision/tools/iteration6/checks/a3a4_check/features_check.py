"""Phase 1's network values on short / long edges (TR) and on short / long exception edges (EX), recomputed per ruler from this
check's own arrays, classes and exception flags (rulers_check.py), and compared with the root's features_published.csv
(the analysis tree's network tables, the input of Phase 1's TR / EX rows). Recipe (the paper's): per node, the mean of the measure
over the node's edges in the set (edges with a value > 0), then the network mean weighted by those edge counts
(= sum over the network's nodes of the node sums / sum of the counts). Also: features_qc.csv differs from features_published.csv
only by values set to missing (Phase 1's quality-control rule).
"""
import chk_common as K
import numpy as np, pandas as pd
from rulers_check import view_lengths

E = np.load(K.OUT / "edges_own.npz")
TH = K.json.load(open(K.OUT / "rulers_check.json"))
cov, qc = K.covariates("MNI")
sids = np.array(cov.index)
W = E["fd"]; ei, ej = E["i"], E["j"]
mp = pd.read_csv(K.RUN["MNI"] / "scratch_tree/19_network_analysis/network_mapping_used.csv")
net_of = dict(zip(mp.matrix_idx.astype(int), mp.functional_network))
inc = np.zeros((len(ei), 166)); inc[np.arange(len(ei)), ei] = 1; inc[np.arange(len(ei)), ej] = 1
netsel = {n: np.array([net_of.get(k + 1) == n for k in range(166)]) for n in K.NETS}
MIC = {"FA": "fa", "MD": "md", "RD": "rd", "AxD": "ad"}
rep = {}
for r in ("MNI", "PP", "CTRL"):
    LV = view_lengths(r)
    XF = np.load(K.OUT / f"exc_{r}.npz"); X, tree = XF["v64"], XF["in_tree"]
    valid = np.isfinite(LV) & (LV > 0) & np.isfinite(W) & (W > 0)
    q1, q3 = TH[r]["q1"], TH[r]["q3"]
    sets = {"SR-": valid & (LV <= q1), "LR-": valid & (LV > q3), "SRexc-": valid & X & (LV <= q1), "LRexc-": valid & X & (LV > q3)}
    mine = {}
    for pre, msk in sets.items():
        kind = "EX" if "exc" in pre else "TR"
        for m, k in MIC.items():
            v = E[k]; ok = msk & np.isfinite(v) & (v > 0)
            S = np.where(ok, v, 0.0) @ inc; C = ok.astype(float) @ inc
            for n in K.NETS:
                s_, c_ = S[:, netsel[n]].sum(1), C[:, netsel[n]].sum(1)
                mine[f"{kind}|{n}|{pre}{m}"] = np.where(c_ > 0, s_ / np.maximum(c_, 1), np.nan)
    mine = pd.DataFrame(mine, index=sids)
    pub = K.rcsv(K.RUN[r] / "phase1/features_published.csv", index_col=0)
    rows = sids[tree & np.isin(sids, pub.index)]
    out = {}
    for kind in ("TR", "EX"):
        cols = [c for c in mine.columns if c.startswith(kind + "|") and c in pub.columns]
        a, b = mine.loc[rows, cols].values, pub.loc[rows, cols].values.astype(float)
        both = np.isfinite(a) & np.isfinite(b)
        rel = np.abs(a[both] - b[both]) / np.maximum(np.abs(b[both]), 1e-300)
        out[kind] = dict(columns=len(cols), values=int(both.sum()), nan_pattern_equal=bool((np.isfinite(a) == np.isfinite(b)).all()),
                         nan_only_mine=int((~np.isfinite(a) & np.isfinite(b)).sum()),
                         nan_only_tree=int((np.isfinite(a) & ~np.isfinite(b)).sum()), max_rel_diff=float(rel.max()))
    pq = K.rcsv(K.RUN[r] / "phase1/features_qc.csv", index_col=0).reindex(pub.index)[pub.columns]
    A_, B_ = pub.values.astype(float), pq.values.astype(float)
    out["features_qc_only_sets_missing"] = bool(((A_ == B_) | np.isnan(B_)).all())
    out["features_qc_values_set_missing"] = int((np.isfinite(A_) & np.isnan(B_)).sum())
    rep[r] = out
    print(r, out, flush=True)
K.dump(rep, "features_check.json")
