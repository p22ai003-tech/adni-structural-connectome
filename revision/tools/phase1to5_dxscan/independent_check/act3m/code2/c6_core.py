"""Independent check (code2), item 3g: exception cores at 3M and 10M, own code, from two inputs:
  (a) own exception flags recomputed from the Phase 2 edge cache (fd weight, len): per participant, adaptive length bins
      (n_bins = clip(valid // 120, 3, 30), quantile edges), flag w > bin mean + 3 SD (bins with >= 20 edges);
  (b) the analysis tree's own stage-17 edge-level exception flags (label-free).
Core = edges flagged in > 50% of the set: label-free = the 671 of the tree cohort (in_cohort, with matrices); labels at scan =
those with a CN/MCI/AD label at the scan (Phase 3 P0 on labels at scan). Dice/shared against the Phase 3 core files; the
Phase 1 coverage feature (COV|core|coverage) recomputed from (b) and compared with features_qc.csv. Counts only.
  c6_core.py <out.json>
"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd

CH = Path("/data/derivatives/recipe_v4/chains")
DX = pd.read_csv("/data/derivatives/recipe_v4/cohort/dx_at_scan/dx_at_scan.csv").set_index("subject_id").dx
LAB = ("CN", "MCI", "AD")
RUNS = {"3M": (CH / "act3m/phase1to5_dxscan/scan", CH / "act3m/analysis_tree", CH / "act3m/phase3"),
        "10M": (CH / "act10m_r2/phase1to5_dxscan/scan", CH / "act10m_r2/analysis_tree", CH / "act10m_r2/phase3")}
o = {}; sets = {}


def own_flags(npz):
    E = np.load(npz, allow_pickle=True); L = E["len"].astype(float); W = E["fd"].astype(float)
    X = np.zeros(L.shape, bool)
    for p in range(L.shape[0]):
        l, w = L[p], W[p]; v = np.isfinite(l) & (l > 0) & np.isfinite(w) & (w > 0); nv = int(v.sum())
        if nv < 120:
            continue
        nb = int(min(max(nv // 120, 3), 30))
        ed = np.unique(np.quantile(l[v], np.linspace(0, 1, nb + 1)))
        if len(ed) < 3:
            continue
        b = np.searchsorted(ed[1:-1], l, side="right")
        for k in np.unique(b[v]):
            m = v & (b == k)
            if m.sum() < 20:
                continue
            X[p, m] = w[m] > w[m].mean() + 3 * w[m].std(ddof=1)
    pairs = [(int(i) + 1, int(j) + 1) for i, j in zip(E["i"], E["j"])]
    return X, list(E["sid"]), pairs, np.isfinite(L).any(1)


def core_from(X, sids, pairs, members):
    idx = [k for k, s in enumerate(sids) if s in members]
    f = X[idx].mean(0)
    return {pairs[e] for e in np.flatnonzero(f > 0.5)}, f, len(idx)


def p3core(path):
    d = pd.read_csv(path); return {(min(i, j), max(i, j)) for i, j in zip(d.i, d.j)}


for k, (run, tree, p3) in RUNS.items():
    qc = pd.read_csv(run / "phase1/qc.csv", index_col=0)
    X, sids, pairs, hasm = own_flags(run / "phase2/edges_uniform_v3.npz")
    inco = set(qc.index[qc.in_cohort == 1]); has = {s for s, h in zip(sids, hasm) if h}
    allm = inco & has; labm = {s for s in allm if DX.get(s) in LAB}
    cA, fA, nA = core_from(X, sids, pairs, allm); cL, fL, nL = core_from(X, sids, pairs, labm)
    sets[f"{k}_own_labelfree"], sets[f"{k}_own_labelled"] = cA, cL
    o[f"{k}_n_labelfree"], o[f"{k}_n_labelled"] = nA, nL
    o[f"{k}_own_labelfree_edges_within_1_participant_of_cut"] = int((np.abs(fA - 0.5) <= 1 / nA).sum())
    o[f"{k}_own_labelled_edges_within_1_participant_of_cut"] = int((np.abs(fL - 0.5) <= 1 / nL).sum())
    # (b) tree flags
    e = pd.read_csv(tree / "17_edr_exceptions/edr_exception_edge_level_fd_sum_len_mean.csv", usecols=["subject_id", "i", "j", "exception_flag"])
    e = e[e.exception_flag == 1]; e = e.assign(a=e[["i", "j"]].min(1), b=e[["i", "j"]].max(1)).drop_duplicates(["subject_id", "a", "b"])
    mast = set(pd.read_csv(tree / "00_master/master_cohort.csv", usecols=["subject_id"]).subject_id)
    for nm, mem in (("labelfree", mast), ("labelled", {s for s in mast if DX.get(s) in LAB})):
        fr = e[e.subject_id.isin(mem)].groupby(["a", "b"]).subject_id.nunique() / len(mem)
        sets[f"{k}_tree_{nm}"] = set(fr[fr > 0.5].index); o[f"{k}_tree_{nm}_n"] = len(mem)
    sets[f"{k}_p3_scan"] = p3core(run / "phase3/results/core_edges_uniform_v3.csv")
    sets[f"{k}_p3_frozen"] = p3core(p3 / "results/core_edges_uniform_v3.csv")
    if k == "3M":   # Phase 1 coverage feature from the tree's label-free core
        core = sets["3M_tree_labelfree"]
        hit = e[[(a, b) in core for a, b in zip(e.a, e.b)] & e.subject_id.isin(mast).values].groupby("subject_id").size() / len(core)
        covg = pd.Series(0.0, index=sorted(mast)).add(hit, fill_value=0)
        F = pd.read_csv(run / "phase1/features_qc.csv", index_col=0)["COV|core|coverage"].reindex(covg.index)
        o["3M_coverage_feature_own_vs_features_qc_maxabs"] = float((covg - F).abs().max()); o["3M_coverage_n"] = int(F.notna().sum())

o["sizes"] = {k: len(v) for k, v in sets.items()}
D = lambda a, b: 2 * len(a & b) / (len(a) + len(b))
cmp = [("3M_own_labelfree", "3M_p3_frozen"), ("3M_own_labelled", "3M_p3_scan"), ("3M_tree_labelfree", "3M_p3_frozen"),
       ("3M_tree_labelled", "3M_p3_scan"), ("10M_own_labelfree", "10M_p3_frozen"), ("10M_own_labelled", "10M_p3_scan"),
       ("10M_p3_scan", "10M_p3_frozen"),
       ("3M_p3_frozen", "10M_p3_frozen"), ("3M_p3_scan", "10M_p3_scan"), ("3M_p3_scan", "3M_p3_frozen"),
       ("3M_own_labelfree", "10M_own_labelfree"), ("3M_own_labelled", "10M_own_labelled"), ("3M_tree_labelfree", "10M_tree_labelfree")]
o["pairs"] = {f"{a} | {b}": dict(sizes=[len(sets[a]), len(sets[b])], shared=len(sets[a] & sets[b]), dice=round(D(sets[a], sets[b]), 4),
                                 equal=sets[a] == sets[b]) for a, b in cmp}
Path(sys.argv[1]).write_text(json.dumps(o, indent=1, default=str)); print(json.dumps(o, indent=1, default=str))
