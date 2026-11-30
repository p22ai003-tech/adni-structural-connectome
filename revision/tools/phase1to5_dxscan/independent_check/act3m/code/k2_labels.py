"""Independent check, item 2: the label switch.
 - scan covariates.csv 'group' = own mapping of dx_at_scan.csv (CN/MCI/AD, else no label), all other columns = off run's
 - scratch tree master cohort carries the same labels (none for no label); every other column = frozen tree's master
 - C2 sample (primary = ADNI-3, qc_fail 0, labelled, age/female/education present) per group, vs effects_long C2 n
 - CN-derived Q1/Q3 thresholds recomputed from the tree's len_mean matrices (matrices_qc) of the CN in the master cohort
Counts only.  k2_labels.py <out.json>
"""
import json, sys
from pathlib import Path
import numpy as np
import pandas as pd

CH = Path("/data/derivatives/recipe_v4/chains")
R = CH / "act3m"; RUN = R / "phase1to5_dxscan"
DX = Path("/data/derivatives/recipe_v4/cohort/dx_at_scan/dx_at_scan.csv")
LAB = ("CN", "MCI", "AD")
out = {}

dx = pd.read_csv(DX).set_index("subject_id")
mapped = dx.dx.where(dx.dx.isin(LAB), "NOLABEL")
out["dx_file_rows"] = int(len(dx)); out["dx_counts_all"] = dx.dx.fillna("missing").value_counts().to_dict()

sc = pd.read_csv(RUN / "scan/phase1/covariates.csv", dtype=str, keep_default_na=False)
of = pd.read_csv(RUN / "off/phase1/covariates.csv", dtype=str, keep_default_na=False)
fz = pd.read_csv(R / "phase1/covariates.csv", dtype=str, keep_default_na=False)
out["off_cov_equals_frozen_cov_bytes"] = (RUN / "off/phase1/covariates.csv").read_bytes() == (R / "phase1/covariates.csv").read_bytes()
assert list(sc.subject_id) == list(of.subject_id)
master_sc = pd.read_csv(RUN / "scan/scratch_tree/00_master/master_cohort.csv", dtype=str, keep_default_na=False)
master_fz = pd.read_csv(R / "analysis_tree/00_master/master_cohort.csv", dtype=str, keep_default_na=False)
inm = sc.subject_id.isin(set(master_sc.subject_id))
exp = np.where(inm, sc.subject_id.map(mapped).fillna("NOLABEL").replace({"NOLABEL": "(no diagnosis at the scan)"}).values,
               "(outside the master cohort)")
out["cov_rows"] = int(len(sc)); out["cov_rows_in_master"] = int(inm.sum())
out["cov_group_equals_own_mapping"] = int((sc.group.values == exp).sum())
out["cov_group_mismatch"] = int((sc.group.values != exp).sum())
out["cov_group_counts_scan"] = sc.group.value_counts().to_dict()
out["cov_group_counts_off"] = of.group.value_counts().to_dict()
other = [c for c in sc.columns if c != "group"]
out["cov_other_columns_equal"] = {c: bool((sc[c] == of[c]).all()) for c in other}
out["cov_all_other_columns_equal"] = all(out["cov_other_columns_equal"].values())
# enrolment x at-scan (counts only)
out["enrolment_x_scan_in_master"] = pd.crosstab(of.group[inm], sc.group[inm]).to_dict("index")
out["outside_master_dx_at_scan"] = sc.subject_id[~inm].map(dx.dx).fillna("missing").value_counts().to_dict()

# master cohort of the scratch tree
ms = master_sc.set_index("subject_id"); mf = master_fz.set_index("subject_id")
assert list(ms.index) == list(mf.index)
expm = ms.index.map(mapped).fillna("NOLABEL").str.replace("NOLABEL", "none")
out["master_rows"] = int(len(ms)); out["master_group_equals_mapping"] = int((ms.group.values == np.asarray(expm)).sum())
out["master_group_counts"] = ms.group.value_counts().to_dict()
diffcols = [c for c in ms.columns if c != "group" and not (ms[c] == mf[c]).all()]
out["master_other_columns_differing_vs_frozen"] = diffcols
if "density" in diffcols:   # print precision only?
    a = pd.to_numeric(ms.density); b = pd.to_numeric(mf.density)
    out["master_density_max_abs_diff"] = float((a - b).abs().max())

# C2 sample
c = pd.read_csv(RUN / "scan/phase1/covariates.csv").set_index("subject_id")
q = pd.read_csv(RUN / "scan/phase1/qc.csv", index_col=0).reindex(c.index)
c2 = (c.phase == "ADNI-3") & (q.qc_fail == 0) & c.group.isin(LAB) & c[["age", "female", "education"]].notna().all(1)
out["C2_n_own"] = c[c2].group.value_counts().to_dict()
co = pd.read_csv(RUN / "off/phase1/covariates.csv").set_index("subject_id"); qo = pd.read_csv(RUN / "off/phase1/qc.csv", index_col=0).reindex(co.index)
c2o = (co.phase == "ADNI-3") & (qo.qc_fail == 0) & co.group.isin(LAB) & co[["age", "female", "education"]].notna().all(1)
out["C2_n_off_own"] = co[c2o].group.value_counts().to_dict()
out["qc_equal_scan_off"] = (RUN / "scan/phase1/qc.csv").read_bytes() == (RUN / "off/phase1/qc.csv").read_bytes()
# primary sample before label filter: labelled + unlabelled
prim = (c.phase == "ADNI-3") & (q.qc_fail == 0) & c[["age", "female", "education"]].notna().all(1)
out["C2_primary_all_groups_incl_unlabelled"] = c[prim].group.value_counts().to_dict()
out["C2_ids_same_as_10M"] = None
c10 = pd.read_csv(CH / "act10m_r2/phase1to5_dxscan/scan/phase1/covariates.csv").set_index("subject_id")
q10 = pd.read_csv(CH / "act10m_r2/phase1to5_dxscan/scan/phase1/qc.csv", index_col=0).reindex(c10.index)
c2_10 = (c10.phase == "ADNI-3") & (q10.qc_fail == 0) & c10.group.isin(LAB) & c10[["age", "female", "education"]].notna().all(1)
s3, s10 = set(c.index[c2]), set(c10.index[c2_10])
out["C2_n_10M_own"] = c10[c2_10].group.value_counts().to_dict()
out["C2_3M_minus_10M"] = len(s3 - s10); out["C2_10M_minus_3M"] = len(s10 - s3)
out["C2_same_group_label_both"] = int(sum(c.group[s] == c10.group[s] for s in s3 & s10))
# the session QC removes at 10M only
qf10 = set(q10.index[q10.qc_fail == 1]); qf3 = set(q.index[q.qc_fail == 1])
out["qc_fail_10M_not_3M"] = {"n": len(qf10 - qf3), "groups_at_scan": c.group.reindex(list(qf10 - qf3)).value_counts().to_dict(),
                             "phase": c.phase.reindex(list(qf10 - qf3)).value_counts().to_dict(),
                             "enrolment": co.group.reindex(list(qf10 - qf3)).value_counts().to_dict()}
out["qc_fail_3M_not_10M"] = len(qf3 - qf10)
out["qc_fail_counts"] = {"3M": int((q.qc_fail == 1).sum()), "10M": int((q10.qc_fail == 1).sum())}
out["qc_reason_3M"] = q.qc_reason.fillna("").value_counts().to_dict()
# C2 n in effects_long (coverage rows have n = full sample)
el = pd.read_csv(RUN / "scan/phase1/effects_long.csv")
e2 = el[el.condition.str.startswith("C2 ")]
cv = e2[e2.feature == "COV|core|coverage"][["contrast", "n_first", "n_second"]]
out["effects_long_C2_coverage_n"] = cv.to_dict("records")
out["effects_long_C2_max_n_by_contrast"] = e2.groupby("contrast")[["n_first", "n_second"]].max().to_dict("index")
notes = json.load(open(RUN / "scan/phase1/condition_notes.json"))
out["condition_notes_C2_n"] = {k: v for k, v in notes.items() if k.startswith("C2") and k.endswith(" n")}

# thresholds
conn = R / "connectomes/matrices_qc"
def thr(master, ids_cn):
    vals = []
    iid = master.set_index("subject_id")["Image ID"].astype(str).str.replace(r"\.0$", "", regex=True)
    for s in ids_cn:
        f = conn / f"SC_AAL166_{s}_I{iid[s]}_len_mean.csv"
        if not f.is_file():
            alts = sorted(conn.glob(f"SC_AAL166_{s}_I*_len_mean.csv")); f = alts[0]
        L = np.loadtxt(f, delimiter=",")
        iu = np.triu_indices(L.shape[0], 1); v = L[iu]; vals.append(v[np.isfinite(v) & (v > 0)])
    v = np.concatenate(vals)
    return [float(x) for x in np.nanpercentile(v, [25, 75])], int(len(v))
cn_scan = list(master_sc.subject_id[master_sc.group == "CN"])
cn_off = list(master_fz.subject_id[master_fz.group == "CN"])
(t1, t3), nv = thr(master_sc, cn_scan)
(o1, o3), nvo = thr(master_fz, cn_off)
ts = pd.read_csv(RUN / "scan/scratch_tree/17_edr_exceptions/edr_exception_thresholds.csv").iloc[0]
tf = pd.read_csv(R / "analysis_tree/17_edr_exceptions/edr_exception_thresholds.csv").iloc[0]
out["thresholds_scan_own"] = dict(n_cn=len(cn_scan), n_values=nv, short=t1, long=t3)
out["thresholds_scan_file"] = dict(short=float(ts.short_max_mm), long=float(ts.long_min_mm), src=str(ts.get("source_group")))
out["thresholds_off_own"] = dict(n_cn=len(cn_off), n_values=nvo, short=o1, long=o3)
out["thresholds_frozen_file"] = dict(short=float(tf.short_max_mm), long=float(tf.long_min_mm))
out["thresholds_scan_absdiff"] = [abs(t1 - float(ts.short_max_mm)), abs(t3 - float(ts.long_min_mm))]
out["thresholds_off_absdiff"] = [abs(o1 - float(tf.short_max_mm)), abs(o3 - float(tf.long_min_mm))]
# P2 notes json carry the same thresholds?
nj = json.load(open(RUN / "scan/phase2/tables/notes_uniform_v3.json"))
out["p2_notes_keys"] = list(nj)[:20]
Path(sys.argv[1]).write_text(json.dumps(out, indent=1, default=str))
print(json.dumps(out, indent=1, default=str))
