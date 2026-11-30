"""W1 sanity checks before any new result: reproduce, with this workstream's code, numbers the iteration-5 analyses already
published (labels at the scan). Computes nothing new about groups.

  1. exception counts = stage 17's n_exceptions; EDR fits (linregress of log w on MNI distance) = stage 17's
  2. the 193-edge core on the 671 not enrolled with SMC = Phase 3's core_edges_uniform_v3.csv, edge by edge; also on the
     656 with a diagnosis (Phase 3's own definition)
  3. coverage per participant = Phase 1's COV|core|coverage (features_qc.csv)
  4. C2 (primary sample, age, sex, education): delta, p, q of coverage = Phase 1 effects_long.csv (+0.059, +0.161, +0.102)
  5. Phase 3 A (core recomputed in the primary sample) and F (+ edge density + total weight) for P2
  6. Phase 7 H6 within site / across site: OLS share difference, HC3 CI (validation_simple/E_h6/E_core_coverage.csv)
  7. Phase 7 H6 quasi-binomial AME (no site, cov level), with this module's fractional-logit and AME code
  8. WM Dice = the recipe qc.json wm_dice; mu present for every session; site code = Phase 7's site column
  9. Phase 3 B (controls-only, P2), own seed: medians close to Phase 3's (+0.099, +0.250, +0.158)
Usage: python -I w1_repro.py   -> CH/iteration6/A1/repro/repro_checks.json (+ printed table)
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
import w1_common as C

OUT = C.out_dir("A1", "repro")
D = C.load()
g = C.groups(D, "repro")
res = {}

# 1 -------------------------------------------------------------------------------------------------- exceptions, EDR fits
X = C.exceptions(D.L, D.W, 3.0)
N = X.sum(1)
d671 = np.flatnonzero(D.D671)
res["1_exception_counts_equal_stage17"] = bool(np.array_equal(N[d671], D.stage17_n_exceptions[d671]))
fit_dev = []
for p in d671:
    v = D.valid[p]
    f = stats.linregress(D.L[p, v], np.log(D.W[p, v]))
    fit_dev.append(max(abs(f.intercept - D.edr_intercept[p]), abs(f.slope - D.edr_slope[p])))
res["1_edr_fit_max_abs_diff_vs_stage17"] = float(np.max(fit_dev))
res["1_exceptions_median_671"] = float(np.median(N[d671]))
res["1_exceptions_range_671"] = [int(N[d671].min()), int(N[d671].max())]

# 2 -------------------------------------------------------------------------------------------------- core
core = C.core_of(X, d671)
ref = pd.read_csv(C.INPUTS["core_reference"])
key = {(int(a), int(b)): e for e, (a, b) in enumerate(zip(D.i + 1, D.j + 1))}
refm = np.zeros(D.NE, bool); refm[[key[(int(a), int(b))] for a, b in zip(ref.i, ref.j)]] = True
lab656 = np.flatnonzero(D.D671 & np.isin(g, C.GROUPS))
res["2_core_size_671"] = int(core.sum())
res["2_core_equal_reference_edge_by_edge"] = bool(np.array_equal(core, refm))
res["2_core_656_equal_671"] = bool(np.array_equal(C.core_of(X, lab656), core))
res["2_n_671_n_656"] = [len(d671), len(lab656)]
res["2_length_classes"] = {k: int((D.edge_class[core] == k).sum()) for k in ("short", "mid", "long")}

# 3 -------------------------------------------------------------------------------------------------- coverage
covg = C.coverage(X, core)
fq = pd.read_csv(C.SCAN / "phase1/features_qc.csv", index_col=0, usecols=["subject_id", "COV|core|coverage"]).reindex(D.sid)
both = np.isfinite(fq.iloc[:, 0].values) & D.D671
res["3_coverage_max_abs_diff_vs_phase1"] = float(np.nanmax(np.abs(fq.iloc[:, 0].values[both] - covg[both])))

# 4 -------------------------------------------------------------------------------------------------- C2
p2 = C.primary(D, g)
ix = np.flatnonzero(p2); gp = g[ix]
Z = np.column_stack([D.age, D.female, D.education])[ix]
res["4_primary_n"] = {k: int((gp == k).sum()) for k in C.GROUPS}
d, p, q = C.c2(covg[ix], gp, Z)
eff = pd.read_csv(C.SCAN / "phase1/effects_long.csv")
e2 = eff[(eff.feature == "COV|core|coverage") & eff.condition.str.startswith("C2 ")].set_index("contrast").loc[C.CTN]
res["4_C2"] = {ct: dict(delta=d[k], p=p[k], q=q[k], phase1_delta=float(e2.delta.iloc[k]), phase1_q=float(e2.q.iloc[k]))
               for k, ct in enumerate(C.CTN)}
res["4_C2_max_abs_diff"] = float(max(np.max(np.abs(d - e2.delta.values)), np.max(np.abs(q - e2.q.values))))

# 5 -------------------------------------------------------------------------------------------------- Phase 3 A, F (P2)
A = pd.read_csv(C.SCAN / "phase3/results/A_core_coverage_uniform_v3.csv")
F = pd.read_csv(C.SCAN / "phase3/results/F_connectivity_adjusted_uniform_v3.csv")
coreP2 = C.core_of(X, ix)
cv2 = C.coverage(X, coreP2)[ix]
dA, pA, _ = C.c2(cv2, gp, Z)
dF, pF, _ = C.c2(cv2, gp, np.column_stack([Z, D.density[ix], D.log_total[ix]]))
a_ref = A[(A.condition == "P2") & (A.core == "all participants")].set_index("contrast").loc[C.CTN]
f_ref = F[(F.condition == "P2") & (F.adjustment == "+ edge density + total weight")].set_index("contrast").loc[C.CTN]
res["5_P2_core_size_shared_with_pooled"] = [int(coreP2.sum()), int((coreP2 & core).sum())]
res["5_A_P2_delta"] = dict(zip(C.CTN, dA)); res["5_A_P2_phase3"] = dict(zip(C.CTN, a_ref.delta.values))
res["5_F_P2_delta"] = dict(zip(C.CTN, dF)); res["5_F_P2_phase3"] = dict(zip(C.CTN, f_ref.delta.values))
res["5_max_abs_diff"] = float(max(np.max(np.abs(dA - a_ref.delta.values)), np.max(np.abs(dF - f_ref.delta.values)),
                                  np.max(np.abs(pF - f_ref.p.values))))

# 6 -------------------------------------------------------------------------------------------------- Phase 7 H6, OLS HC3
h6 = pd.read_csv(C.CH / "phase7_dxscan/validation_simple/E_h6/E_core_coverage.csv")
h6 = h6[h6["sample"] == "primary"]
dev6 = []; rows6 = []
for level, extra in (("cov", None), ("cov_conn", np.column_stack([D.density[ix], D.log_total[ix]]))):
    for site_fe in (False, True):
        site = D.site[ix] if site_fe else np.zeros(len(ix), int)
        r = C.within_site(covg[ix], gp, Z, site, extra)
        for ct in C.CTN:
            rr = h6[(h6.level == level) & (h6.site_fe == site_fe) & (h6.contrast == ct)].iloc[0]
            dev6.append(max(abs(r[ct]["est"] - rr.ols_diff), abs(r[ct]["lo"] - rr.ols_lo_hc3), abs(r[ct]["hi"] - rr.ols_hi_hc3)))
            rows6.append(dict(level=level, site_fe=site_fe, contrast=ct, est_pp=100 * r[ct]["est"], lo_pp=100 * r[ct]["lo"],
                              hi_pp=100 * r[ct]["hi"], phase7_est_pp=100 * rr.ols_diff))
res["6_H6_max_abs_diff"] = float(max(dev6))
res["6_H6_rows"] = rows6

# 7 -------------------------------------------------------------------------------------------------- quasi-binomial AME
Xq = np.column_stack([np.ones(len(ix)), (gp == "MCI").astype(float), (gp == "AD").astype(float), Z - Z.mean(0)])
bq, _, _ = C.fraclogit_fit(covg[ix], Xq)
dev7 = []
for a, b in C.CT:
    ct = f"{a}-{b}"
    rr = h6[(h6.level == "cov") & (~h6.site_fe) & (h6.contrast == ct)].iloc[0]
    dev7.append(abs(C.ame(bq, Xq, a, b) - rr.glm_ame))
res["7_quasibinomial_AME_max_abs_diff"] = float(max(dev7))

# 8 -------------------------------------------------------------------------------------------------- WM Dice, mu, site
wd = []
for s, iid in zip(D.sid, pd.read_csv(C.INPUTS["covariates"]).set_index("subject_id").loc[D.sid].image_id.values):
    wd.append(json.loads((C.QC_JSON_DIR / f"SC_AAL166_{s}_I{iid}_qc.json").read_text())["wm_dice"])
res["8_wm_dice_max_abs_diff_vs_qcjson"] = float(np.max(np.abs(np.array(wd) - D.wm_dice)))
res["8_mu_missing"] = int(np.isnan(D.mu).sum())
fr = pd.read_csv(C.CH / "phase7_dxscan/inputs/analysis_frame_rebuilt.csv", usecols=["subject_id", "site"]).set_index("subject_id")
res["8_site_equal_phase7"] = bool(np.array_equal(fr.site.reindex(D.sid[ix]).values, D.site[ix]))
res["8_density_equal_qc_density"] = float(np.nanmax(np.abs(D.density - pd.read_csv(C.INPUTS["qc"], index_col=0).reindex(D.sid).density.values)))

# 9 -------------------------------------------------------------------------------------------------- Phase 3 B, own seed
rng = np.random.default_rng(20261118)
ds, ps = [], []
for _ in range(500):
    disc, test = C.split_cn(gp, rng)
    cc = C.core_of(X[ix], disc)
    dd, pp, _ = C.c2(C.coverage(X[ix], cc)[test], gp[test], Z[test])
    ds.append(dd); ps.append(pp)
ds, ps = np.array(ds), np.array(ps)
B3 = pd.read_csv(C.SCAN / "phase3/results/B_controls_only_split_uniform_v3.csv")
b_ref = B3[B3.condition == "P2"].set_index("contrast").loc[C.CTN]
res["9_B_P2_median_delta"] = dict(zip(C.CTN, np.median(ds, 0))); res["9_B_P2_phase3"] = dict(zip(C.CTN, b_ref.delta_median.values))
res["9_B_P2_share_p05"] = dict(zip(C.CTN, (ps < 0.05).mean(0))); res["9_B_P2_share_phase3"] = dict(zip(C.CTN, b_ref.share_p_below_05.values))

C.save_json(res, OUT / "repro_checks.json")
print(json.dumps(res, indent=1, default=float))
