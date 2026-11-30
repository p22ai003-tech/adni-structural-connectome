"""Independent check (code2), item 2: the label switch on act3m. Counts only, no identifiers.
 - own mapping of dx_at_scan.csv (dx in CN/MCI/AD -> dx, else no label) vs scan/phase1/covariates.csv 'group', every row;
   every other column of scan covariates.csv vs off covariates.csv (text-equal); off covariates.csv vs frozen (bytes)
 - scratch-tree master 'group' vs own mapping ('none' for no label)
 - own C2 sample (phase ADNI-3, qc_fail 0, labelled, age/female/education present) vs effects_long C2 n and condition_notes;
   unlabelled participants: count in master, in the primary sample before the label filter, and in any C2 group n
 - same participants at 10M (act10m_r2 scan); the session QC removes at 10M only
 - P0/P2 n of Phase 3 summary vs own counts
 - CN-derived Q1/Q3 thresholds (rule of analysis_edr_exceptions._derive_q13_thresholds) from connectomes/matrices_qc len_mean
   of the CN in the scratch tree master; and for the frozen tree (enrolment CN)
  c2_labels.py <out.json>
"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd

CH = Path("/data/derivatives/recipe_v4/chains"); R = CH / "act3m"; RUN = R / "phase1to5_dxscan"
DX = Path("/data/derivatives/recipe_v4/cohort/dx_at_scan/dx_at_scan.csv")
LAB = ["CN", "MCI", "AD"]; NOL = "(no diagnosis at the scan)"
o = {}
dx = pd.read_csv(DX, usecols=["subject_id", "dx"]).drop_duplicates()
assert dx.subject_id.is_unique
dmap = dict(zip(dx.subject_id, dx.dx))
o["dx_file"] = dict(rows=len(dx), dx_values=dx.dx.fillna("<missing>").value_counts().to_dict())

S = pd.read_csv(RUN / "scan/phase1/covariates.csv", dtype=str, keep_default_na=False)
F = pd.read_csv(RUN / "off/phase1/covariates.csv", dtype=str, keep_default_na=False)
o["off_cov_bytes_equal_frozen"] = (RUN / "off/phase1/covariates.csv").read_bytes() == (R / "phase1/covariates.csv").read_bytes()
o["same_row_order"] = list(S.subject_id) == list(F.subject_id)
mine = np.array([dmap.get(s) if dmap.get(s) in LAB else NOL for s in S.subject_id], dtype=object)
o["cov_rows"] = len(S)
o["cov_group_equal_own_mapping"] = int((S.group.values == mine).sum())
o["cov_group_values_scan"] = S.group.value_counts().to_dict()
o["cov_group_values_off"] = F.group.value_counts().to_dict()
o["cov_other_columns_text_equal"] = {c: bool((S[c].values == F[c].values).all()) for c in S.columns if c != "group"}
o["cov_ids_absent_from_dx_file"] = int(sum(s not in dmap for s in S.subject_id))
o["crosstab_enrolment_x_scan"] = pd.crosstab(F.group, S.group).to_dict("index")

M = pd.read_csv(RUN / "scan/scratch_tree/00_master/master_cohort.csv", dtype=str, keep_default_na=False)
MF = pd.read_csv(R / "analysis_tree/00_master/master_cohort.csv", dtype=str, keep_default_na=False)
mm = np.array([dmap.get(s) if dmap.get(s) in LAB else "none" for s in M.subject_id], dtype=object)
o["master_rows"] = len(M); o["master_group_equal_own_mapping"] = int((M.group.values == mm).sum())
o["master_group_counts"] = M.group.value_counts().to_dict()
o["master_same_ids_as_frozen"] = list(M.subject_id) == list(MF.subject_id)
o["master_other_columns_text_differing_vs_frozen"] = [c for c in M.columns if c != "group" and not (M[c].values == MF[c].values).all()]
o["cov_ids_in_master"] = int(S.subject_id.isin(set(M.subject_id)).sum())

# C2 sample, own
def c2(run):
    c = pd.read_csv(run / "phase1/covariates.csv").set_index("subject_id")
    q = pd.read_csv(run / "phase1/qc.csv", index_col=0).reindex(c.index)
    base = (c.phase == "ADNI-3") & (q.qc_fail == 0) & c[["age", "female", "education"]].notna().all(1)
    return c, q, base
c, q, base = c2(RUN / "scan")
o["primary_before_label_filter"] = c[base].group.value_counts().to_dict()
sel = base & c.group.isin(LAB)
o["C2_own_n"] = c[sel].group.value_counts().to_dict()
el = pd.read_csv(RUN / "scan/phase1/effects_long.csv")
e2 = el[el.condition.str.startswith("C2 ")]
o["C2_effects_long_max_n"] = {ct: [int(g.n_first.max()), int(g.n_second.max())] for ct, g in e2.groupby("contrast")}
o["C2_effects_long_coverage_n"] = {r.contrast: [int(r.n_first), int(r.n_second)] for r in e2[e2.feature == "COV|core|coverage"].itertuples()}
notes = json.load(open(RUN / "scan/phase1/condition_notes.json"))
o["condition_notes_C2"] = {k: v for k, v in notes.items() if k.startswith("C2")}
o["any_C2_n_exceeds_own_group_n"] = bool(any(
    (g.n_first.max() > o["C2_own_n"][ct.split("-")[0]]) or (g.n_second.max() > o["C2_own_n"][ct.split("-")[1]]) for ct, g in e2.groupby("contrast")))
# every condition: largest n per group never exceeds labelled counts of the participants of that condition's base
o["conditions_group_n_from_notes"] = {k: v for k, v in notes.items() if k.endswith(" n")}
o["no_label_in_any_condition_n"] = bool(any(NOL in v for k, v in notes.items() if k.endswith(" n") and isinstance(v, dict)))

# 10M: same participants?
c10, q10, base10 = c2(CH / "act10m_r2/phase1to5_dxscan/scan")
sel10 = base10 & c10.group.isin(LAB)
s3, s10 = set(c.index[sel]), set(c10.index[sel10])
o["C2_10M_own_n"] = c10[sel10].group.value_counts().to_dict()
o["C2_3M_not_10M"] = len(s3 - s10); o["C2_10M_not_3M"] = len(s10 - s3)
o["C2_same_label_3M_10M"] = int(sum(c.group[s] == c10.group[s] for s in s3 & s10))
f3, f10 = set(q.index[q.qc_fail == 1]), set(q10.index[q10.qc_fail == 1])
o["qc_fail"] = dict(n_3M=len(f3), n_10M=len(f10), only_10M=len(f10 - f3), only_3M=len(f3 - f10),
                    only_10M_group_at_scan=c.group.reindex(sorted(f10 - f3)).value_counts().to_dict(),
                    only_10M_phase=c.phase.reindex(sorted(f10 - f3)).value_counts().to_dict(),
                    only_10M_enrolment=F.set_index("subject_id").group.reindex(sorted(f10 - f3)).value_counts().to_dict())
o["qc_csv_scan_equals_off_bytes"] = (RUN / "scan/phase1/qc.csv").read_bytes() == (RUN / "off/phase1/qc.csv").read_bytes()
# Phase 3 summary n vs own
s3j = json.load(open(RUN / "scan/phase3/results/summary_uniform_v3.json"))
inco = (q.in_cohort == 1) if "in_cohort" in q else pd.Series(True, index=q.index)
o["P3_summary_n"] = dict(P0=s3j.get("n_P0"), P2=s3j.get("n_P2"))
o["own_master_labelled_counts"] = pd.Series(mm).value_counts().to_dict()

# thresholds
conn = R / "connectomes/matrices_qc"
def q13(master, group):
    ids = list(master.subject_id[master.group == group]); iid = dict(zip(master.subject_id, master["Image ID"]))
    vals = []
    for s in ids:
        cand = sorted(conn.glob(f"SC_AAL166_{s}_I*_len_mean.csv"))
        want = [f for f in cand if f.name == f"SC_AAL166_{s}_I{str(iid[s]).split('.')[0]}_len_mean.csv"]
        f = (want or cand)[0]
        L = np.loadtxt(f, delimiter=","); iu = np.triu_indices(L.shape[1], 1); v = L[iu]
        vals.append(v[np.isfinite(v) & (v > 0)])
    v = np.concatenate(vals)
    a, b = np.nanpercentile(v, [25, 75])
    return dict(n_group=len(ids), n_values=int(v.size), short=float(a), long=float(b))
o["thr_scan_own"] = q13(M, "CN"); o["thr_off_own"] = q13(MF, "CN")
ts = pd.read_csv(RUN / "scan/scratch_tree/17_edr_exceptions/edr_exception_thresholds.csv").iloc[0].to_dict()
tf = pd.read_csv(R / "analysis_tree/17_edr_exceptions/edr_exception_thresholds.csv").iloc[0].to_dict()
o["thr_scan_file"] = ts; o["thr_frozen_file"] = tf
o["thr_scan_absdiff"] = [abs(o["thr_scan_own"]["short"] - ts["short_max_mm"]), abs(o["thr_scan_own"]["long"] - ts["long_min_mm"])]
o["thr_off_absdiff"] = [abs(o["thr_off_own"]["short"] - tf["short_max_mm"]), abs(o["thr_off_own"]["long"] - tf["long_min_mm"])]
nj = json.load(open(RUN / "scan/phase2/tables/notes_uniform_v3.json"))
o["p2_notes_threshold_mentions"] = {k: v for k, v in nj.items() if "uart" in str(k) or "thresh" in str(k).lower() or "cut" in str(k).lower()}
Path(sys.argv[1]).write_text(json.dumps(o, indent=1, default=str))
print(json.dumps(o, indent=1, default=str)[:6000])
