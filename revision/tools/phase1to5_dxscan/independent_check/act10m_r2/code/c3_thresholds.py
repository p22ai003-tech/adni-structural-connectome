"""Independent check 3: CN Q1 / Q3 of pooled upper-triangle len_mean (finite, > 0), recomputed from the connectome CSVs
with my own loader, for enrolment CN (must give iteration 4's) and CN at the scan. Tries the full 166 nodes and the first
154 (chain setting n_nodes). Aggregate output only."""
import json
from pathlib import Path
import numpy as np, pandas as pd

CH = Path("/data/derivatives/recipe_v4/chains")
DX = pd.read_csv("/data/derivatives/recipe_v4/cohort/dx_at_scan/dx_at_scan.csv").set_index("subject_id")
out = {}
for root in ("act10m_r2", "act10m_noflag_r2"):
    m = pd.read_csv(CH / root / "analysis_tree/00_master/master_cohort.csv", low_memory=False)
    conn = CH / root / "connectomes/matrices_qc"
    cache = {}; nfiles = []
    for sid in m.subject_id:
        hits = sorted(conn.glob(f"SC_AAL166_{sid}_I*_len_mean.csv"))
        nfiles.append(len(hits))
        if hits:
            cache[sid] = np.loadtxt(hits[0], delimiter=",")
    r = {"master": len(m), "with_len_file": len(cache), "files_per_subject": dict(pd.Series(nfiles).value_counts())}
    lab_enr = m.set_index("subject_id").group
    lab_scan = m.subject_id.map(DX.dx); lab_scan.index = m.subject_id
    for name, lab in (("enrolment_CN", lab_enr), ("scan_CN", lab_scan)):
        cn = [s for s in m.subject_id if lab.get(s) == "CN" and s in cache]
        for K in (166, 154):
            iu = np.triu_indices(K, 1)
            v = np.concatenate([cache[s][:K, :K][iu] for s in cn])
            v = v[np.isfinite(v) & (v > 0)]
            q1, q3 = np.percentile(v, [25, 75])
            r[f"{name}_K{K}"] = dict(n_cn=len(cn), q1=round(float(q1), 8), q3=round(float(q3), 8))
    th_f = pd.read_csv(CH / root / "analysis_tree/17_edr_exceptions/edr_exception_thresholds.csv").iloc[0]
    th_s = pd.read_csv(CH / root / "phase1to5_dxscan/scan/scratch_tree/17_edr_exceptions/edr_exception_thresholds.csv").iloc[0]
    r["frozen_tree"] = [float(th_f.short_max_mm), float(th_f.long_min_mm)]
    r["scan_scratch_tree"] = [float(th_s.short_max_mm), float(th_s.long_min_mm)]
    out[root] = r
print(json.dumps(out, indent=1, default=int))
