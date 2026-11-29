"""Aggregate the independent check's own numbers (outputs/k*.json/csv) into outputs/k10_summary.json. Counts/statistics only."""
import glob, json
from pathlib import Path
import numpy as np
import pandas as pd

O = Path("/data/derivatives/recipe_v4/chains/act3m/phase1to5_dxscan/independent_check/outputs")
S = {}
S["labels"] = {k: json.loads((O / "k2_labels.json").read_text())[k] for k in
               ("cov_group_mismatch", "cov_all_other_columns_equal", "master_group_equals_mapping", "C2_n_own", "C2_n_off_own",
                "C2_n_10M_own", "C2_3M_minus_10M", "C2_10M_minus_3M", "qc_fail_10M_not_3M", "thresholds_scan_own",
                "thresholds_scan_file", "thresholds_off_own", "thresholds_frozen_file")}
S["phase1_vs_tables"] = {k: v for k, v in json.loads((O / "k4_compare_p1.json").read_text()).items() if k.endswith("vs_table") or k.endswith("frozen_it4")}
k4 = json.loads((O / "k4_compare_p1.json").read_text())
S["key_effects"] = {k: k4[k] for k in ("key_sign_kept", "key_largest_abs_change_scan", "key_largest_abs_change_scan_network_values",
                                       "key_sig_changes_scan", "key_largest_abs_change_it4")}
S["network_counts"] = {k: {m: v[m] for m in ("AxD", "MD", "RD", "FA")} for k, v in k4["network_counts"].items()}
S["key_table"] = pd.read_csv(O / "k4_key_effects.csv").round(4).to_dict("records")
seeds = {}
for f in sorted(glob.glob(str(O / "k3_srlr_3M_scan_seed*.json"))):
    d = json.loads(Path(f).read_text())
    seeds[d["EX MCI-AD"]["seed"]] = {k: [round(v["diff"], 5), round(v["ci_lo"], 4), round(v["ci_hi"], 4), v["sr_gt_lr"]] for k, v in d.items()}
S["srlr_3M_scan_by_seed (diff, lo, hi, SR>LR cells)"] = seeds
for lab in ("3M_off_seed707", "10M_scan_seed808", "10M_scan_seed20261024"):
    d = json.loads((O / f"k3_srlr_{lab}.json").read_text())
    S[f"srlr_{lab}"] = {k: [round(v["diff"], 5), round(v["ci_lo"], 4), round(v["ci_hi"], 4), v["sr_gt_lr"]] for k, v in d.items()}
pool = {}
for lab in ("3M", "10M"):
    fs = sorted(glob.glob(str(O / f"k7_boot_{lab}_seed*.npz")))
    for c in ("CN-AD", "MCI-AD"):
        v = np.concatenate([np.load(f)[c] for f in fs])
        pool[f"{lab} {c}"] = dict(B=int(len(v)), lo=round(float(np.percentile(v, 2.5)), 4), hi=round(float(np.percentile(v, 97.5)), 4),
                                  share_ge_0=round(float((v >= 0).mean()), 4))
S["srlr_EX_pooled_bootstrap"] = pool
S["phase2"] = {lab: json.loads((O / f"k6_p2_{lab}_scan.json").read_text()) for lab in ("3M", "10M")}
for lab in S["phase2"]:
    S["phase2"][lab].pop("bin_edges_mm", None)
S["cores"] = json.loads((O / "k5_core.json").read_text())
S["tr_features_threshold_check"] = json.loads((O / "k9_tr_features.json").read_text())
S["s39a_cells"] = json.loads((O / "k8_s39a.json").read_text())
(O / "k10_summary.json").write_text(json.dumps(S, indent=1, default=str, ensure_ascii=False))
print("written", O / "k10_summary.json")
