"""The state of connectome_dashboard_core/network_ranked.py that produced the thesis's Appendix A, as two patches.

Found by reproducing the thesis cells (repro_original.py): the current reader reproduces every Group B and C cell and
every 'Significant signals' row, but not 2 things of Group A, which match only with these two earlier behaviours:

  L1  direction from group MEANS: 'down' when mean(first group) > mean(second group), else 'up' (the current reader takes
      the sign of Cliff's delta and keeps the means only as a fallback; its docstring says the means can disagree under
      skew - they do in 6 non-significant Group A cells of the original, e.g. somatomotor nodal efficiency CN-AD).
  L2  node -> network join for the Exc-burden / Exc-strength columns on the node-level file's 'atlas_label' text, which
      in the section-17 artifact of the published tree is shifted for matrix rows >= 35 (a stale AAL3_labels.csv
      upstream: AAL3 atlas values 35, 36, 81, 82 are unused, so row k carried the name of a different region). The
      current reader joins on the matrix index (correct). Only these two columns of Group A are affected.

Both are applied only inside `legacy()` (a context manager that restores the module afterwards); nothing on disk changes.
"""
from __future__ import annotations

from contextlib import contextmanager
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats as _sps

from connectome_dashboard_core import network_ranked as NR


def _direction_means(delta: float, mean_first: float, mean_second: float) -> str:   # L1
    return "down" if mean_first > mean_second else "up"


def _exception_network_stats_label_join(settings) -> dict:                           # L2 (else = NR's code verbatim)
    mapping_path = settings.analysis_root / "19_network_analysis/network_mapping_used.csv"
    node_path = settings.analysis_root / "17_edr_exceptions/edr_exception_node_level_fd_sum_len_mean.csv"
    if not mapping_path.is_file() or not node_path.is_file():
        return {}
    mapping = pd.read_csv(mapping_path)
    label2net = dict(zip(mapping["atlas_label"], mapping["functional_network"]))
    node = pd.read_csv(node_path)
    node["network"] = node["atlas_label"].map(label2net)
    node = node[node["network"].isin(NR._FUNCTIONAL_NETWORKS)].copy()
    node["_ec"] = pd.to_numeric(node["lr_exception_count"], errors="coerce").fillna(0.0)
    node["_tc"] = pd.to_numeric(node["lr_edge_count"], errors="coerce").fillna(0.0)
    node["_st"] = pd.to_numeric(node["lr_exception_strength"], errors="coerce")
    node["_sw"] = node["_st"].notna().astype(float) * node["_ec"]
    node["_sn"] = node["_st"].fillna(0.0) * node["_ec"]
    grouped = node.groupby(["subject_id", "group", "network"], dropna=False).agg(
        ec=("_ec", "sum"), tc=("_tc", "sum"), sn=("_sn", "sum"), sw=("_sw", "sum")).reset_index()
    grouped["burden"] = np.where(grouped["tc"] > 0, grouped["ec"] / grouped["tc"], np.nan)
    grouped["strength"] = np.where(grouped["sw"] > 0, grouped["sn"] / grouped["sw"], np.nan)
    out: dict[tuple[str, str], dict[str, Any]] = {}
    for metric_key, column in (("exc_burden", "burden"), ("exc_strength", "strength")):
        recs = []
        for network in NR._FUNCTIONAL_NETWORKS:
            sub = grouped[grouped["network"] == network]
            arrays = {g: sub.loc[sub["group"] == g, column].dropna().to_numpy(dtype=float) for g in ("CN", "MCI", "AD")}
            if min(len(arrays["CN"]), len(arrays["MCI"]), len(arrays["AD"])) < 5:
                continue
            rec = dict(network=network, mean_CN=float(np.mean(arrays["CN"])), mean_MCI=float(np.mean(arrays["MCI"])),
                       mean_AD=float(np.mean(arrays["AD"])),
                       kw_p=float(_sps.kruskal(arrays["CN"], arrays["MCI"], arrays["AD"]).pvalue))
            for prefix, (first, second) in NR._CONTRAST_GROUPS.items():
                try:
                    bm_p = float(_sps.brunnermunzel(arrays[first], arrays[second], alternative="two-sided").pvalue)
                except ValueError:
                    bm_p = float("nan")
                rec[f"{prefix}_cliffs_delta"] = NR._cliffs_delta(arrays[first], arrays[second])
                rec[f"{prefix}_bm_p"] = bm_p
            recs.append(rec)
        for prefix in NR._CONTRAST_GROUPS:
            qs = NR._bh_fdr([r[f"{prefix}_bm_p"] for r in recs])
            for rec, q in zip(recs, qs):
                rec[f"{prefix}_bm_q"] = q
        for rec in recs:
            out[(rec["network"], metric_key)] = rec
    return out


@contextmanager
def legacy(direction: bool = True, label_join: bool = True):
    saved = NR._direction_from, NR._exception_network_stats
    try:
        if direction:
            NR._direction_from = _direction_means
        if label_join:
            NR._exception_network_stats = _exception_network_stats_label_join
        yield NR
    finally:
        NR._direction_from, NR._exception_network_stats = saved
