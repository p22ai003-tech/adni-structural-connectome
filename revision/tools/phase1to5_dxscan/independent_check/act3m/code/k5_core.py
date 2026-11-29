"""Independent check, item 3f + coverage input: exception cores from the analysis trees' own stage-17 edge-level exception
flags (not from Phase 3's recomputation), label-free (all of the tree cohort) and labels-at-scan pooled (labelled only),
at 3M and 10M; Dice against each other and against the Phase 3 core files; coverage feature vs features_qc.csv.
  k5_core.py <out.json>"""
import json, sys
from pathlib import Path
import numpy as np
import pandas as pd

CH = Path("/data/derivatives/recipe_v4/chains")
DX = pd.read_csv("/data/derivatives/recipe_v4/cohort/dx_at_scan/dx_at_scan.csv").set_index("subject_id").dx
LAB = ("CN", "MCI", "AD")
TREES = {"3M": CH / "act3m/phase1to5_dxscan/scan/scratch_tree", "3M_frozen": CH / "act3m/analysis_tree",
         "10M": CH / "act10m_r2/analysis_tree"}
out = {}


def flags(tree):
    e = pd.read_csv(tree / "17_edr_exceptions/edr_exception_edge_level_fd_sum_len_mean.csv", usecols=["subject_id", "i", "j", "exception_flag"])
    e = e[e.exception_flag == 1]
    e["a"] = e[["i", "j"]].min(1); e["b"] = e[["i", "j"]].max(1)
    m = pd.read_csv(tree / "00_master/master_cohort.csv", usecols=["subject_id"]).subject_id
    return e, list(m)


def core(e, members):
    mem = set(members)
    s = e[e.subject_id.isin(mem)].drop_duplicates(["subject_id", "a", "b"])
    f = s.groupby(["a", "b"]).subject_id.nunique() / len(mem)
    return set(f[f > 0.5].index), f


def dice(A, B):
    return 2 * len(A & B) / (len(A) + len(B))


C = {}
for k, t in TREES.items():
    e, m = flags(t)
    lab = [s for s in m if DX.get(s) in LAB]
    C[f"{k}_labelfree"], f = core(e, m)
    C[f"{k}_labelled"], fl = core(e, lab)
    out[f"{k}_tree_n"] = len(m); out[f"{k}_labelled_n"] = len(lab)
    # how close to the 0.5 cut-off (edges within 1 participant of it)
    out[f"{k}_labelfree_edges_within_1pp_of_cut"] = int(((f - 0.5).abs() <= 1 / len(m)).sum())
    out[f"{k}_labelled_edges_within_1pp_of_cut"] = int(((fl - 0.5).abs() <= 1 / len(lab)).sum())
    if k == "3M":
        E3 = e; M3 = m
for k, v in C.items():
    out[f"size_{k}"] = len(v)


def p3core(path):
    d = pd.read_csv(path)
    return {(min(i, j), max(i, j)) for i, j in zip(d.i, d.j)}


P = {"3M_scan_p3": p3core(CH / "act3m/phase1to5_dxscan/scan/phase3/results/core_edges_uniform_v3.csv"),
     "3M_it4_p3": p3core(CH / "act3m/phase3/results/core_edges_uniform_v3.csv"),
     "10M_scan_p3": p3core(CH / "act10m_r2/phase1to5_dxscan/scan/phase3/results/core_edges_uniform_v3.csv"),
     "10M_it4_p3": p3core(CH / "act10m_r2/phase3/results/core_edges_uniform_v3.csv")}
for k, v in P.items():
    out[f"size_{k}"] = len(v)
pairs = [("3M_labelled", "3M_scan_p3"), ("3M_labelfree", "3M_it4_p3"), ("3M_frozen_labelfree", "3M_it4_p3"),
         ("10M_labelled", "10M_scan_p3"), ("10M_labelfree", "10M_it4_p3"),
         ("3M_labelled", "10M_labelled"), ("3M_labelfree", "10M_labelfree"), ("3M_labelled", "3M_labelfree"),
         ("10M_labelled", "10M_labelfree"), ("3M_scan_p3", "10M_scan_p3"), ("3M_it4_p3", "10M_it4_p3"), ("3M_scan_p3", "3M_it4_p3")]
allsets = {**C, **P}
out["pairs"] = {f"{a} vs {b}": dict(sizes=[len(allsets[a]), len(allsets[b])], shared=len(allsets[a] & allsets[b]),
                                    dice=round(dice(allsets[a], allsets[b]), 4), equal=allsets[a] == allsets[b]) for a, b in pairs}
# coverage feature (label-free core of the tree cohort) vs features_qc.csv of the scan run
core3 = C["3M_labelfree"]
s = E3[E3.subject_id.isin(set(M3))].drop_duplicates(["subject_id", "a", "b"])
hit = s[[ (a, b) in core3 for a, b in zip(s.a, s.b)]].groupby("subject_id").size() / len(core3)
cov = pd.Series(0.0, index=M3).add(hit, fill_value=0)
Xs = pd.read_csv(CH / "act3m/phase1to5_dxscan/scan/phase1/features_qc.csv", index_col=0)["COV|core|coverage"]
Xo = pd.read_csv(CH / "act3m/phase1to5_dxscan/off/phase1/features_qc.csv", index_col=0)["COV|core|coverage"]
j = pd.concat([cov.rename("own"), Xs.rename("scan"), Xo.rename("off")], axis=1).dropna(subset=["own"])
out["coverage_own_vs_scan_features_maxabs"] = float((j.own - j.scan).abs().max())
out["coverage_scan_vs_off_features_maxabs"] = float((j.scan - j.off).abs().max())
out["coverage_n_compared"] = int(j.scan.notna().sum())
Path(sys.argv[1]).write_text(json.dumps(out, indent=1, default=str))
print(json.dumps(out, indent=1, default=str))
