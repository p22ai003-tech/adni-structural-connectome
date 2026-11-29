"""The statistics layer of Appendix A, through the original functions (no re-implementation of a test).

  Group A, nodal efficiency / strength / FA / MD / RD / AxD / coupling (section 19 of the analysis tree):
      connectome_analysis/analysis_network.py::_metric_group_stats, i.e. analysis_stats.group_descriptives (means),
      kruskal_summary (KW p), pairwise_robust_tests (Cliff's delta, Brunner-Munzel p, and bm_q = BH-FDR over the THREE
      pairwise contrasts of that network x measure). _metric_group_stats also runs a 999-permutation F test (perm_p);
      no table shows it, so it is not run here (stats_section19 asserts the remaining fields equal the stored ones).
  Group A, Exc-burden / Exc-strength: connectome_dashboard_core/network_ranked.py::_exception_network_stats (LR
      exceptions; BH-FDR over the networks within each measure and contrast; >= 5 per group).
  Groups B and C: hcp_analysis/build_range_restricted_networks.py::group_stats (BH-FDR over the networks within each
      measure and contrast; >= 5 per group).
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, "/home/ec2-user/exp")
sys.path.insert(0, "/home/ec2-user/exp/hcp_analysis")
from connectome_analysis.analysis_stats import (group_descriptives, kruskal_summary,   # noqa: E402
                                                 pairwise_robust_tests)

GROUPS = ("CN", "MCI", "AD")
PAIRS = (("CN", "MCI"), ("CN", "AD"), ("MCI", "AD"))


def _import_group_stats(scratch: Path):
    """Import build_range_restricted_networks.group_stats without letting its module-level path code touch the tree:
    sc_paths.resolve_for_script() parses argv and creates its output and figure folders, so point both at scratch."""
    saved = sys.argv
    scratch.mkdir(parents=True, exist_ok=True)
    sys.argv = [saved[0], "--analysis-root", str(scratch), "--out", str(scratch), "--figs", str(scratch)]
    try:
        import build_range_restricted_networks as BRR  # noqa: PLC0415
    finally:
        sys.argv = saved
    return BRR


def stats_section19(long_df: pd.DataFrame) -> pd.DataFrame:
    """Per (network, metric) the fields of analysis_network._metric_group_stats that the tables use, + n per group."""
    rows = []
    for (net, metric), sub in long_df.groupby(["network", "metric"]):
        s = sub[["subject_id", "group", "value"]].dropna(subset=["value"])
        row = {"network": net, "metric": metric, "n": int(len(s))}
        if s.empty:
            for g in GROUPS:
                row[f"mean_{g}"] = np.nan
                row[f"n_{g}"] = 0
            row["kw_p"] = np.nan
            for a, b in PAIRS:
                t = f"{a.lower()}_{b.lower()}"
                row.update({f"{t}_cliffs_delta": np.nan, f"{t}_bm_p": np.nan, f"{t}_bm_q": np.nan})
            rows.append(row)
            continue
        desc = group_descriptives(s, "value")
        means = dict(zip(desc["group"], desc["mean"]))
        ns = dict(zip(desc["group"], desc["n"]))
        for g in GROUPS:
            row[f"mean_{g}"] = means.get(g, np.nan)
            row[f"n_{g}"] = int(ns.get(g, 0))
        row["kw_p"] = kruskal_summary(s, "value").pvalue
        pw = pairwise_robust_tests(s, "value")
        for a, b in PAIRS:
            t = f"{a.lower()}_{b.lower()}"
            r = pw[(pw["group_a"] == a) & (pw["group_b"] == b)]
            if r.empty:
                row.update({f"{t}_cliffs_delta": np.nan, f"{t}_bm_p": np.nan, f"{t}_bm_q": np.nan})
            else:
                r = r.iloc[0]
                row.update({f"{t}_cliffs_delta": float(r["cliffs_delta"]), f"{t}_bm_p": float(r["bm_p"]),
                            f"{t}_bm_q": float(r["bm_q"])})
        rows.append(row)
    return pd.DataFrame(rows)


def stats_ranges(frame: pd.DataFrame, scratch: Path) -> pd.DataFrame:
    """group_stats of the B/C builder, unchanged, on a subject x network x measure long frame."""
    BRR = _import_group_stats(scratch)
    return BRR.group_stats(frame, "value", ["network", "measure"])


def compare_frames(new: pd.DataFrame, old: pd.DataFrame, keys: list[str], cols: list[str]) -> dict:
    """Max |difference| per column on the common keys, with NaN == NaN; counts of keys only in one."""
    a = new.set_index(keys)
    b = old.set_index(keys)
    common = a.index.intersection(b.index)
    out = {"keys_new_only": int(len(a.index.difference(b.index))), "keys_old_only": int(len(b.index.difference(a.index))),
           "keys_common": int(len(common)), "max_abs_diff": {}, "nan_mismatch": {}}
    for c in cols:
        x = pd.to_numeric(a.loc[common, c], errors="coerce").to_numpy(float)
        y = pd.to_numeric(b.loc[common, c], errors="coerce").to_numpy(float)
        both = np.isfinite(x) & np.isfinite(y)
        out["max_abs_diff"][c] = float(np.max(np.abs(x[both] - y[both]))) if both.any() else 0.0
        out["nan_mismatch"][c] = int((np.isfinite(x) != np.isfinite(y)).sum())
    return out
