"""Step 2b: the statistics layer of the original appendix reproduces from the original subject-level files.

Recomputes, with appx_stats (the original functions), every statistics file the original tables read, from the
subject-level files of the same published tree (/data/derivatives/qc/analysis_cohort, n = 530), and compares with the
stored files: Group A section-19 stats (graph, microstructure, coupling) and Groups B, C (range-restricted,
exception-restricted). The new appendix runs this same layer on the current inputs, so this is its check.
CSV inputs are parsed with float_precision="round_trip": pandas' default parser can land 1 ULP off, which breaks or makes
ties between within-network Spearman rhos (coupling) and moves Cliff's delta by up to 5e-4.

Writes <out>/reproduction_original/stats_layer.json (the folder made by repro_original.py).
  nice -n 15 /home/ec2-user/exp/.venv_connectome_app/bin/python -I repro_stats_layer.py [--out DIR] [--scratch DIR]
"""
from __future__ import annotations

import argparse
import json
import sys
import tempfile
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import appx_stats as ST   # noqa: E402

ORIG = Path("/data/derivatives/qc/analysis_cohort/19_network_analysis/functional")
OUT_DEFAULT = Path("/data/derivatives/recipe_v4/chains/act10m_r2/iteration5_latest/appendixA")
A_COLS = ["n", "mean_CN", "mean_MCI", "mean_AD", "kw_p"] + [f"{t}_{s}" for t in ("cn_mci", "cn_ad", "mci_ad")
                                                         for s in ("cliffs_delta", "bm_p", "bm_q")]
BC_COLS = ["mean_CN", "mean_MCI", "mean_AD", "kw_p", "n_CN", "n_MCI", "n_AD"] + [
    f"{t}_{s}" for t in ("cn_mci", "cn_ad", "mci_ad") for s in ("cliffs_delta", "bm_p", "bm_q")]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, default=OUT_DEFAULT)
    ap.add_argument("--scratch", type=Path, default=None)
    a = ap.parse_args()
    out = a.out / "reproduction_original"
    if not out.is_dir():
        raise SystemExit(f"run repro_original.py first ({out} missing)")
    target = out / "stats_layer.json"
    if target.exists():
        raise SystemExit(f"REFUSED: {target} exists")
    scratch = a.scratch or Path(tempfile.mkdtemp(prefix="appxA_brr_"))
    res = {}
    for fam in ("graph", "microstructure", "coupling"):
        sub = pd.read_csv(ORIG / f"network_{fam}_subject.csv", float_precision="round_trip")
        new = ST.stats_section19(sub)
        old = pd.read_csv(ORIG / f"network_{fam}_stats.csv", float_precision="round_trip")
        res[f"A_{fam}"] = ST.compare_frames(new, old, ["network", "metric"], A_COLS)
    for tag, f in (("B_range_restricted", "network_range_restricted"), ("C_exception_measures", "network_exception_measures")):
        sub = pd.read_csv(ORIG / f"{f}_subject.csv", float_precision="round_trip")
        new = ST.stats_ranges(sub, scratch)
        old = pd.read_csv(ORIG / f"{f}_stats.csv", float_precision="round_trip")
        res[tag] = ST.compare_frames(new, old, ["network", "measure"], BC_COLS)
    worst = max(v for r in res.values() for v in r["max_abs_diff"].values())
    nan_bad = sum(v for r in res.values() for v in r["nan_mismatch"].values())
    keys_bad = sum(r["keys_new_only"] + r["keys_old_only"] for r in res.values())
    res["_summary"] = dict(max_abs_diff_any=worst, nan_mismatches=nan_bad, key_mismatches=keys_bad,
                           note="perm_p of section 19 not recomputed (no table shows it)")
    target.write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps(res["_summary"], indent=1))
    for k, r in res.items():
        if k != "_summary":
            print(f"{k:24s} keys {r['keys_common']} (new-only {r['keys_new_only']}, old-only {r['keys_old_only']}); "
                  f"max |diff| {max(r['max_abs_diff'].values()):.3g}; NaN mismatches {sum(r['nan_mismatch'].values())}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
