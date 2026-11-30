"""Build the 18 tables of the thesis's Appendix A on the current data (APPX_PLAN.md v2).

Data: recipe v4 ACT 10M connectomes (chain act10m_r2, 154 analysed regions), groups = ADNI diagnosis at the scan.
  whole-connectome values (Group A, label-free)  act10m_r2/analysis_tree/19_network_analysis/functional/
                                                 network_{graph,microstructure,coupling}_subject.csv (their 'group'
                                                 column is the ENROLMENT group and is dropped)
  exceptions, SR/LR (CN at the scan)             act10m_r2/phase1to5_dxscan/scan/scratch_tree/ (stage 17 node file;
                                                 network_range_restricted_subject.csv, network_exception_measures_subject.csv)
  labels, phase, QC, covariates                  act10m_r2/phase1to5_dxscan/scan/phase1/{covariates.csv, qc.csv}
Statistics: the original functions (appx_stats.py); ranks, directions and cells: connectome_dashboard_core/network_ranked.py
::_build, unchanged, reading the statistics files written here (only its exception aggregation is replaced by the
verbatim copy below, which takes the sample's rows in memory and is checked against the original function at every run);
display: appx_common (the web page's rules) with the two fixes of the plan.

  nice -n 15 /home/ec2-user/exp/.venv_connectome_app/bin/python -I build_appendixA.py --sample primary|pooled
        [--adjust none|age_sex_education] [--out DIR]
Writes (new folder only) <out>/<sample>[_adjusted]/: tables/*.csv (one per table), tables.json, stats/ (the reader's
layout; network-level statistics only), checks.json, summary.json. No participant identifier is written anywhere.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
import time
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
from scipy import stats as _sps

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, "/home/ec2-user/exp")
import appx_common as C                                          # noqa: E402
import appx_stats as ST                                          # noqa: E402
from connectome_dashboard_core import network_ranked as NR        # noqa: E402

ROOT = Path("/data/derivatives/recipe_v4/chains/act10m_r2")
TREE_F = ROOT / "analysis_tree/19_network_analysis/functional"
SCRATCH = ROOT / "phase1to5_dxscan/scan/scratch_tree"
SCR_F = SCRATCH / "19_network_analysis/functional"
NODE_FILE = SCRATCH / "17_edr_exceptions/edr_exception_node_level_fd_sum_len_mean.csv"
MAPPING = SCRATCH / "19_network_analysis/network_mapping_used.csv"
THRESH = SCRATCH / "17_edr_exceptions/edr_exception_thresholds.csv"
P1 = ROOT / "phase1to5_dxscan/scan/phase1"
OUT_DEFAULT = ROOT / "iteration5_latest/appendixA"
THESIS = Path("/home/ec2-user/exp/docs/iit_dipanjan/iteration_5_Reviewed/iit_2_21_Sep_26_reviewed_rebuilt_it5.docx")

LABELS = ("CN", "MCI", "AD")
NETS9 = tuple(n for n in C.NETWORKS10 if n != "Brainstem")
SAMPLES = {
    "primary": dict(phases=("ADNI-3",), expect={"CN": 316, "MCI": 176, "AD": 97},
                    label="primary sample (ADNI-3)"),
    "pooled": dict(phases=None, expect={"CN": 324, "MCI": 186, "AD": 146}, label="pooled sample (all phases)"),
}
COVS = ["age", "female", "education"]
CON_ORDER = ("cn_ad", "cn_mci", "mci_ad")
GROUP_ORDER = ("all", "range", "exception_measures")
DASH = "–"
A_METRIC = {"nodal_eff": "Nodal-eff", "strength": "Strength", "fa_mean": "FA", "md_mean": "MD", "rd_mean": "RD",
            "ad_mean": "AxD", "strength__md_mean": "Coupling", "exc_burden": "Exc-burden", "exc_strength": "Exc-strength"}
SECTION19_LABELS = ("Nodal-eff", "Strength", "FA", "MD", "RD", "AxD", "Coupling")


def sha(p: Path) -> str:
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def read(p: Path, **kw) -> pd.DataFrame:
    """Files the original pipeline computed in memory and wrote: parse exactly (round trip), which gives its values."""
    return pd.read_csv(p, float_precision="round_trip", low_memory=False, **kw)


def read_as_reader(p: Path, **kw) -> pd.DataFrame:
    """Files the original code itself READ (the stage-17 node file, read by network_ranked and by the B/C builder):
    parse them the way that code did (pandas' default parser), so that the numbers are the ones it computed."""
    return pd.read_csv(p, low_memory=False, **kw)


# ------------------------------------------------------------------------------------------------ sample and labels
def load_labels(sample: str) -> pd.DataFrame:
    cov = read(P1 / "covariates.csv").set_index("subject_id")
    qc = read(P1 / "qc.csv", index_col=0)
    m = cov.join(qc[["qc_fail"]], how="left")
    keep = (m.qc_fail == 0) & m.group.isin(LABELS)
    phases = SAMPLES[sample]["phases"]
    if phases is not None:
        keep &= m.phase.isin(phases)
    lab = m.loc[keep, ["group", "phase", *COVS]].copy()
    got = lab.group.value_counts().to_dict()
    if got != SAMPLES[sample]["expect"]:
        raise SystemExit(f"REFUSED: sample {sample} counts {got} != {SAMPLES[sample]['expect']}")
    return lab


def relabel(df: pd.DataFrame, lab: pd.DataFrame) -> pd.DataFrame:
    """Drop the file's own 'group' (enrolment in the frozen tree) and take the diagnosis at the scan; sample rows only."""
    out = df.drop(columns=["group"]).merge(lab[["group"]], left_on="subject_id", right_index=True, how="inner")
    missing = set(lab.index) - set(out.subject_id)
    if missing:
        raise SystemExit(f"REFUSED: {len(missing)} sample participants have no rows in an input")
    assert set(out.group.unique()) <= set(LABELS)
    return out


# ------------------------------------------------------------------------------------------------ exception columns
def exc_subject(node: pd.DataFrame, mapping: pd.DataFrame) -> pd.DataFrame:
    """network_ranked._exception_network_stats, aggregation part, verbatim (LR exceptions; join on the matrix index)."""
    node2net = dict(zip(mapping["matrix_idx"].astype(int), mapping["functional_network"]))
    node = node.copy()
    node["network"] = pd.to_numeric(node["node"], errors="coerce").map(node2net)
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
    return grouped


def exc_stats(grouped: pd.DataFrame) -> dict:
    """network_ranked._exception_network_stats, test part, verbatim (+ n per group, which the reader does not keep)."""
    out: dict = {}
    for metric_key, column in (("exc_burden", "burden"), ("exc_strength", "strength")):
        recs = []
        for network in NR._FUNCTIONAL_NETWORKS:
            sub = grouped[grouped["network"] == network]
            arrays = {g: sub.loc[sub["group"] == g, column].dropna().to_numpy(dtype=float) for g in LABELS}
            if min(len(arrays["CN"]), len(arrays["MCI"]), len(arrays["AD"])) < 5:
                continue
            rec = dict(network=network, metric=metric_key, mean_CN=float(np.mean(arrays["CN"])),
                       mean_MCI=float(np.mean(arrays["MCI"])), mean_AD=float(np.mean(arrays["AD"])),
                       kw_p=float(_sps.kruskal(arrays["CN"], arrays["MCI"], arrays["AD"]).pvalue),
                       n_CN=len(arrays["CN"]), n_MCI=len(arrays["MCI"]), n_AD=len(arrays["AD"]))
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


def excrange_long(node: pd.DataFrame, mapping: pd.DataFrame) -> pd.DataFrame:
    """hcp_analysis/build_range_restricted_networks.py main(), 'Group C: SR/LR exceptions per network' block, verbatim
    (the reader's group D: SR/LR exception burden and strength; used for the Discussion's count, not a thesis table)."""
    label2net = dict(zip(mapping["matrix_idx"].astype(int), mapping["functional_network"]))
    node_lvl = node.copy()
    node_lvl["network"] = pd.to_numeric(node_lvl["node"], errors="coerce").map(label2net)
    node_lvl = node_lvl[node_lvl["network"].isin(list(C.NETWORKS10))]
    exc_rows = []
    for rng, prefix in (("SR", "sr"), ("LR", "lr")):
        frame = node_lvl.copy()
        frame["_ec"] = pd.to_numeric(frame[f"{prefix}_exception_count"], errors="coerce").fillna(0.0)
        frame["_tc"] = pd.to_numeric(frame[f"{prefix}_edge_count"], errors="coerce").fillna(0.0)
        frame["_st"] = pd.to_numeric(frame[f"{prefix}_exception_strength"], errors="coerce")
        frame["_sw"] = frame["_st"].notna().astype(float) * frame["_ec"]
        frame["_sn"] = frame["_st"].fillna(0.0) * frame["_ec"]
        agg = frame.groupby(["subject_id", "group", "network"], as_index=False).agg(
            ec=("_ec", "sum"), tc=("_tc", "sum"), sn=("_sn", "sum"), sw=("_sw", "sum"))
        agg["Burden"] = np.where(agg["tc"] > 0, agg["ec"] / agg["tc"], np.nan)
        agg["Strength"] = np.where(agg["sw"] > 0, agg["sn"] / agg["sw"], np.nan)
        long = agg.melt(id_vars=["subject_id", "group", "network"], value_vars=["Burden", "Strength"],
                        var_name="measure", value_name="value")
        long["measure"] = f"{rng}exc-" + long["measure"]
        exc_rows.append(long)
    return pd.concat(exc_rows, ignore_index=True)


# ------------------------------------------------------------------------------------------------ adjustment (option)
def adjust(X, groups, Z):
    """tools/phase1to5_dxscan/p1_engine.py::adjust, verbatim: subtract covariate effects estimated jointly with group
    (per feature, complete cases). Used only with --adjust age_sex_education (the main text's condition C2)."""
    if Z is None:
        return X
    Zc = Z - Z.mean()
    G = pd.get_dummies(groups, drop_first=True).astype(float)
    out = X.copy()
    for c in X.columns:
        ok = X[c].notna() & Zc.notna().all(1)
        if ok.sum() < 20:
            out[c] = np.nan; continue
        D = np.column_stack([np.ones(ok.sum()), G[ok].values, Zc[ok].values])
        beta, *_ = np.linalg.lstsq(D, X.loc[ok, c].values, rcond=None)
        bz = beta[1 + G.shape[1]:]
        out[c] = np.where(ok, X[c].values - (Zc.fillna(0).values @ bz), np.nan)
    return out


def adjust_long(long: pd.DataFrame, keys: list[str], lab: pd.DataFrame) -> pd.DataFrame:
    """Pivot subject x feature, adjust as Phase 1 C2 on the sample, melt back (rows without a value stay out)."""
    wide = long.pivot_table(index="subject_id", columns=keys, values="value", aggfunc="first", dropna=False)
    wide = wide.reindex(lab.index)
    adj = adjust(wide, lab.loc[wide.index, "group"], lab.loc[wide.index, COVS].astype(float))
    back = adj.stack(list(range(len(keys))), future_stack=True).rename("value").reset_index()
    back = back.dropna(subset=["value"]).merge(lab[["group"]], left_on="subject_id", right_index=True)
    return back


# ------------------------------------------------------------------------------------------------ self-checks
def self_checks(full_node: pd.DataFrame, mapping: pd.DataFrame, scratch: Path) -> dict:
    """The verbatim copies reproduce the original functions on the labels-at-scan tree (pooled labelled rows)."""
    res = {}
    orig = NR._exception_network_stats(SimpleNamespace(analysis_root=SCRATCH))
    mine = exc_stats(exc_subject(full_node, mapping))
    keys_ok = set(orig) == set(mine)
    diff = 0.0
    for k in orig:
        for f, v in orig[k].items():
            if isinstance(v, float):
                w = mine[k][f]
                if not (math.isnan(v) and math.isnan(w)):
                    diff = max(diff, abs(v - w))
    res["exception_columns_copy_vs_network_ranked"] = dict(keys_equal=keys_ok, max_abs_diff=diff, cells=len(orig))
    d_new = ST.stats_ranges(excrange_long(full_node, mapping), scratch)
    d_old = read(SCR_F / "network_exception_range_stats.csv")
    cols = [c for c in d_old.columns if c not in ("network", "measure")]
    r = ST.compare_frames(d_new, d_old, ["network", "measure"], cols)
    res["group_D_copy_vs_scratch_tree_file"] = dict(keys_common=r["keys_common"],
                                                    key_mismatch=r["keys_new_only"] + r["keys_old_only"],
                                                    max_abs_diff=max(r["max_abs_diff"].values()),
                                                    nan_mismatch=sum(r["nan_mismatch"].values()))
    ok = (keys_ok and diff == 0.0 and res["group_D_copy_vs_scratch_tree_file"]["key_mismatch"] == 0
          and res["group_D_copy_vs_scratch_tree_file"]["max_abs_diff"] == 0.0
          and res["group_D_copy_vs_scratch_tree_file"]["nan_mismatch"] == 0)
    if not ok:
        raise SystemExit(f"REFUSED: a verbatim copy does not reproduce the original: {res}")
    return res


# ------------------------------------------------------------------------------------------------ main computation
def compute(sample: str, adjust_mode: str, scratch: Path):
    lab = load_labels(sample)
    mapping = read(MAPPING)
    graph = read(TREE_F / "network_graph_subject.csv")
    micro = read(TREE_F / "network_microstructure_subject.csv")
    coup = read(TREE_F / "network_coupling_subject.csv")
    rr = read(SCR_F / "network_range_restricted_subject.csv")
    ex = read(SCR_F / "network_exception_measures_subject.csv")
    ncols = ["subject_id", "group", "node", "sr_edge_count", "sr_exception_count", "sr_exception_strength",
             "lr_edge_count", "lr_exception_count", "lr_exception_strength"]
    node_full = read_as_reader(NODE_FILE, usecols=ncols)
    checks = {"self_checks": self_checks(node_full, mapping, scratch)}

    # the frozen tree's mapping is the one the section-19 values were made with
    checks["mapping_same_as_frozen_tree"] = sha(MAPPING) == sha(ROOT / "analysis_tree/19_network_analysis/network_mapping_used.csv")
    # the brainstem has no data in the 154-region connectomes; its rows are structural zeros / empty
    bs = {"graph_brainstem_values": sorted(set(np.round(graph.loc[graph.network == "Brainstem", "value"], 12)))[:3],
          "micro_brainstem_rows": int((micro.network == "Brainstem").sum()),
          "coupling_brainstem_rows": int((coup.network == "Brainstem").sum()),
          "range_brainstem_nonzero": int((rr.loc[rr.network == "Brainstem", "value"].fillna(0) != 0).sum()),
          "exc_brainstem_nonzero": int((ex.loc[ex.network == "Brainstem", "value"].fillna(0) != 0).sum())}
    if bs["graph_brainstem_values"] != [0.0] or bs["range_brainstem_nonzero"] or bs["exc_brainstem_nonzero"] \
            or bs["micro_brainstem_rows"] or bs["coupling_brainstem_rows"]:
        raise SystemExit(f"REFUSED: brainstem rows are not structurally empty: {bs}")
    checks["brainstem_structurally_empty"] = bs

    g = relabel(graph, lab); g = g[g.network != "Brainstem"]
    mi = relabel(micro, lab)
    co = relabel(coup, lab)
    rr = relabel(rr, lab); rr = rr[rr.network != "Brainstem"]
    ex = relabel(ex, lab); ex = ex[ex.network != "Brainstem"]
    node = relabel(node_full, lab)
    exc_g = exc_subject(node, mapping)                       # brainstem drops out by itself (no LR edges -> NaN)
    exc_g = exc_g[exc_g.network != "Brainstem"]
    d_long = excrange_long(node, mapping)
    d_long = d_long[d_long.network != "Brainstem"]
    for name, df in (("graph", g), ("micro", mi), ("coupling", co), ("range", rr), ("exc_measures", ex)):
        cnt = df.drop_duplicates("subject_id").group.value_counts().to_dict()
        if cnt != SAMPLES[sample]["expect"]:
            raise SystemExit(f"REFUSED: {name} has {cnt}")

    if adjust_mode == "age_sex_education":
        if lab[COVS].isna().any().any():
            raise SystemExit("REFUSED: missing covariates in the sample")
        g = adjust_long(g[["subject_id", "network", "metric", "value"]], ["network", "metric"], lab)
        mi = adjust_long(mi[["subject_id", "network", "metric", "value"]], ["network", "metric"], lab)
        co = adjust_long(co[["subject_id", "network", "metric", "value"]], ["network", "metric"], lab)
        rr = adjust_long(rr[["subject_id", "network", "measure", "value"]], ["network", "measure"], lab)
        ex = adjust_long(ex[["subject_id", "network", "measure", "value"]], ["network", "measure"], lab)
        d_long = adjust_long(d_long[["subject_id", "network", "measure", "value"]], ["network", "measure"], lab)
        el = exc_g.melt(id_vars=["subject_id", "network"], value_vars=["burden", "strength"], var_name="m",
                        value_name="value")
        ea = adjust_long(el, ["network", "m"], lab)
        exc_g = ea.pivot_table(index=["subject_id", "group", "network"], columns="m", values="value").reset_index()
        for c in ("burden", "strength"):
            if c not in exc_g:
                exc_g[c] = np.nan
        # the adjusted section-19 frames lost their metric column name order; restore the column names used below
        for df in (g, mi, co):
            assert {"network", "metric", "value", "group"} <= set(df.columns)

    stats = {
        "graph": ST.stats_section19(g), "microstructure": ST.stats_section19(mi), "coupling": ST.stats_section19(co),
        "range": ST.stats_ranges(rr, scratch), "exception_measures": ST.stats_ranges(ex, scratch),
        "exception_range": ST.stats_ranges(d_long, scratch),
    }
    exc = exc_stats(exc_g)
    for fam in ("graph", "microstructure", "coupling"):
        bad = stats[fam][(stats[fam][["n_CN", "n_MCI", "n_AD"]].sum(1) > 0)
                         & stats[fam][[f"{t}_bm_p" for t in ("cn_mci", "cn_ad", "mci_ad")]].isna().any(axis=1)]
        assert bad.empty, (fam, bad[["network", "metric"]].values.tolist())
    return lab, stats, exc, checks


def write_stats(stats: dict, exc: dict, dest: Path) -> Path:
    """The reader's layout: <dest>/19_network_analysis/{network_mapping_used.csv, functional/*.csv} (no identifiers)."""
    f = dest / "19_network_analysis/functional"
    f.mkdir(parents=True)
    (dest / "19_network_analysis/network_mapping_used.csv").write_bytes(MAPPING.read_bytes())
    stats["graph"].to_csv(f / "network_graph_stats.csv", index=False)
    stats["microstructure"].to_csv(f / "network_microstructure_stats.csv", index=False)
    stats["coupling"].to_csv(f / "network_coupling_stats.csv", index=False)
    stats["range"].to_csv(f / "network_range_restricted_stats.csv", index=False)
    stats["exception_measures"].to_csv(f / "network_exception_measures_stats.csv", index=False)
    stats["exception_range"].to_csv(f / "network_exception_range_stats.csv", index=False)
    pd.DataFrame(list(exc.values())).to_csv(f / "network_exception_lr_burden_strength_stats.csv", index=False)
    return dest


def run_reader(stats_root: Path, exc: dict) -> dict:
    """network_ranked._build, unchanged, for each contrast; its exception aggregation returns the sample's statistics."""
    saved = NR._exception_network_stats
    NR._exception_network_stats = lambda settings: exc
    try:
        return {con: NR._build(SimpleNamespace(analysis_root=stats_root), con) for con in CON_ORDER}
    finally:
        NR._exception_network_stats = saved


# ------------------------------------------------------------------------------------------------ tables
def n_lookup(stats: dict, exc: dict) -> dict:
    """(group key, network, measure label) -> stats row with n per group and p (for the CSVs)."""
    out = {}
    for fam in ("graph", "microstructure", "coupling"):
        for _, r in stats[fam].iterrows():
            if r["metric"] in A_METRIC:
                out[("all", r["network"], A_METRIC[r["metric"]])] = r.to_dict()
    for (net, mk), r in exc.items():
        out[("all", net, A_METRIC[mk])] = r
    for gk, fam in (("range", "range"), ("exception_measures", "exception_measures")):
        for _, r in stats[fam].iterrows():
            out[(gk, r["network"], r["measure"])] = r.to_dict()
    return out


def bh_family(gk: str, measure: str) -> str:
    if gk == "all" and measure in SECTION19_LABELS:
        return "the three contrasts of this network and measure"
    return "the networks of this measure within this contrast"


def finite(v):
    return v is not None and isinstance(v, (int, float)) and math.isfinite(float(v))


def build_tables(payloads: dict, stats: dict, exc: dict, lab: pd.DataFrame, sample: str, adjust_mode: str) -> list:
    look = n_lookup(stats, exc)
    tables, seq = [], 0
    nper = lab.group.value_counts().to_dict()
    sec = {"all": ("A.1 Whole-brain metrics", "A.2 Whole-brain significant signals"),
           "range": ("A.3 Short-/long-range tract metrics", "A.4 Short-/long-range tract significant signals"),
           "exception_measures": ("A.5 EDR-exception metrics", "A.6 EDR-exception significant signals")}
    for gk in GROUP_ORDER:
        for kind in ("matrix", "signals"):
            for con in CON_ORDER:
                seq += 1
                first, second = C.CONTRASTS[con]
                pay = payloads[con]
                grp = {x["key"]: x for x in pay["groups"]}[gk]
                cells = grp["cells"]
                for c in cells:                     # delta exactly 0: no direction (does not occur in the original)
                    if c.get("available") and finite(c.get("cliffs_delta")) and float(c["cliffs_delta"]) == 0.0:
                        c["direction"] = "none"
                shown = C.GROUPS[gk]["shown"]
                rows_csv = []
                for c in cells:
                    if c["network"] == "Brainstem":
                        continue
                    st = look.get((gk, c["network"], c["measure"]), {})
                    q = C.json_num(c.get("bm_q"))
                    rank = c.get("rank")
                    est = C.json_num(c.get("cliffs_delta"))
                    rows_csv.append(dict(
                        network=c["network"], measure=c["measure"], shown=c["measure"] in shown,
                        available=bool(c.get("available")) and rank is not None,
                        rank=rank, direction=c.get("direction") if rank is not None else None,
                        stars=C.significance_stars(q) if rank is not None else None,
                        q=q, estimate_cliffs_delta=est,
                        p_brunner_munzel=C.json_num(st.get(f"{con}_bm_p")),
                        mean_first=C.json_num(st.get(f"mean_{first}")), mean_second=C.json_num(st.get(f"mean_{second}")),
                        n_first=st.get(f"n_{first}"), n_second=st.get(f"n_{second}"),
                        n_CN=st.get("n_CN"), n_MCI=st.get("n_MCI"), n_AD=st.get("n_AD"),
                        top3=bool(rank is not None and rank <= C.TOP_N), bh_family=bh_family(gk, c["measure"])))
                df = pd.DataFrame(rows_csv)
                fam_size = (df[df.available].groupby("measure").size().to_dict())
                df["bh_family_size"] = [3 if (gk == "all" and m in SECTION19_LABELS) else fam_size.get(m, 0)
                                        for m in df.measure]
                tag = f"{first}{DASH}{second}"
                tnum = 12 + seq
                if kind == "matrix":
                    mrows = C.matrix_rows(cells, NETS9, shown, legacy_null=False)
                    df["cell_text"] = [next((r[m] for r in mrows if r["Network"] == n), None) if m in shown else None
                                       for n, m in zip(df.network, df.measure)]
                    top_count = {r["Network"]: r["Top-3 count"] for r in mrows}
                    df["top3_count_network"] = df.network.map(top_count)
                    # n range of the cells whose n is not the whole sample: exception cells (A: Exc-*, C: all)
                    var = df[df.shown & df.available & (df.measure.str.startswith("Exc") | (gk == "exception_measures"))]
                    nr = {k: (int(var[f"n_{k}"].min()), int(var[f"n_{k}"].max()))
                          for k in (first, second) if len(var) and var[f"n_{k}"].notna().any()}
                    tables.append(dict(
                        seq=seq, kind="matrix", group=gk, contrast=con, contrast_label=tag, section=sec[gk][0],
                        subheading=f"{first} VS {second}", thesis_table_number=tnum, appendix_table_number=f"A{seq}",
                        columns=["Network", *shown, "Top-3 count"],
                        rows=[[r["Network"], *[r[m] for m in shown], str(r["Top-3 count"])] for r in mrows],
                        yellow=[[False, *[bool(r["_top"][m]) for m in shown], False] for r in mrows],
                        n=dict(first=nper[first], second=nper[second]), n_range_cells=nr, csv=None, frame=df))
                else:
                    allsig = C.signal_rows(cells, first, second, measures=shown, top=None, sep=DASH)
                    top = allsig[:C.TOP_ROWS]
                    sig_rows = []
                    for r in top:
                        st = look.get((gk, r["Network"], r["Measure"]), {})
                        sig_rows.append(dict(
                            signal_rank=r["Rank"], network=r["Network"], measure=r["Measure"],
                            direction_text=r[f"Direction ({tag})"], estimate_cliffs_delta=r[f"Cliff's δ ({tag})"],
                            delta_text=C.format_number(r[f"Cliff's δ ({tag})"], 4), q=r["q (BH-FDR)"],
                            q_text=C.format_number(r["q (BH-FDR)"], 4),
                            p_brunner_munzel=C.json_num(st.get(f"{con}_bm_p")),
                            n_first=st.get(f"n_{first}"), n_second=st.get(f"n_{second}"),
                            n_CN=st.get("n_CN"), n_MCI=st.get("n_MCI"), n_AD=st.get("n_AD"),
                            yellow_row=r["Rank"] <= C.TOP_N, bh_family=bh_family(gk, r["Measure"]),
                            n_significant_total=len(allsig)))
                    sdf = pd.DataFrame(sig_rows)
                    tables.append(dict(
                        seq=seq, kind="signals", group=gk, contrast=con, contrast_label=tag, section=sec[gk][1],
                        subheading=f"{first} VS {second}", thesis_table_number=tnum, appendix_table_number=f"A{seq}",
                        columns=["Rank", "Network", "Measure", f"Direction ({tag})", f"Cliff's δ ({tag})", "q (BH-FDR)"],
                        rows=[C.signal_text(r) for r in top],
                        yellow=[[r["Rank"] <= C.TOP_N] * 6 for r in top],
                        n=dict(first=nper[first], second=nper[second]), n_significant=len(allsig),
                        n_significant_by_measure=pd.Series([r["Measure"] for r in allsig]).value_counts().to_dict(),
                        csv=None, frame=sdf if not sdf.empty else pd.DataFrame(columns=["signal_rank"])))
    return tables


# ------------------------------------------------------------------------------------------------ captions and texts
GLABEL = {g: C.GROUPS[g]["label"] for g in GROUP_ORDER}


def caption(t: dict, sample: str, adjust_mode: str, numbering: str = "thesis") -> str:
    num = t["thesis_table_number"] if numbering == "thesis" else t["appendix_table_number"]
    first, second = C.CONTRASTS[t["contrast"]]
    samp = "primary sample" if sample == "primary" else "pooled sample"
    adj = "" if adjust_mode == "none" else ", adjusted for age, sex and education"
    nn = f"{first} {t['n']['first']}, {second} {t['n']['second']}"
    if t["kind"] == "matrix":
        s = (f"Table {num}. Ranked matrix — {GLABEL[t['group']]} ({samp}{adj}; {t['contrast_label']}; {nn}"
             + ((f"; Exc-strength, participants with long-range exceptions in the network: " if t["group"] == "all"
                 else "; per cell, participants with exceptions in that network and range: ")
                + f"{first} {t['n_range_cells'][first][0]}–{t['n_range_cells'][first][1]}, "
                  f"{second} {t['n_range_cells'][second][0]}–{t['n_range_cells'][second][1]}"
                if t["n_range_cells"] and (t["n_range_cells"][first][0] < t["n"]["first"]
                                           or t["n_range_cells"][second][0] < t["n"]["second"]) else "")
             + f"). Cell = rank · direction (↓ lower in {second}, ↑ higher in {second}) · significance · BH-FDR q "
             + f"({families(t)}). Yellow = top 3 rank for that measure"
             + ("; — = not estimated (fewer than five regions)." if any("—" in c for r in t["rows"] for c in r)
                else "."))
        return s
    k = t["n_significant"]
    lead = (f"the {min(k, C.TOP_ROWS)} largest |δ| of the {k} cells with q < 0.05" if k > C.TOP_ROWS else
            f"all {k} cells with q < 0.05" if k else "no cell has q < 0.05")
    return (f"Table {num}. Significant signals — {GLABEL[t['group']]}, ranked by {t['contrast_label']} effect size "
            f"({samp}{adj}; {nn}; {lead}; q as in the ranked matrix).")


WORDS = {9: "nine", 8: "eight", 7: "seven", 6: "six", 5: "five"}


def families(t: dict) -> str:
    """The BH family of the table's columns, stated (sizes from the cells)."""
    df = t["frame"]
    sizes = sorted({int(x) for x in df.loc[df.shown & df.available & ~df.measure.isin(SECTION19_LABELS), "bh_family_size"]})
    net = (f"over the {WORDS.get(sizes[0], sizes[0])} networks" if len(sizes) == 1
           else "over the networks with an estimate")
    if t["group"] == "all":
        return f"Nodal-eff to Coupling: over the three contrasts of each network and measure; Exc-burden, Exc-strength: {net}"
    return f"{net} of each measure"


# ------------------------------------------------------------------------------------------------ cross-check vs Phase 1
def phase1_crosscheck(tables: list, sample: str, adjust_mode: str) -> dict:
    """Every FA/MD/RD/AxD cell of groups A, B, C against Phase 1's own engine (same data, independent code)."""
    cond = {("primary", "none"): "C1 ADNI-3", ("primary", "age_sex_education"): "C2 ADNI-3 + age, sex, education",
            ("pooled", "none"): "C0q Pooled after QC"}.get((sample, adjust_mode))
    if cond is None:
        return {"skipped": "no Phase 1 condition for this set"}
    e = read(P1 / "effects_long.csv")
    e = e[e.condition == cond]
    kind_of = {"all": "WB", "range": "TR", "exception_measures": "EX"}
    worst = {"delta": 0.0, "p": 0.0, "q": 0.0}
    n = miss = nmis = 0
    for t in tables:
        if t["kind"] != "matrix":
            continue
        first, second = C.CONTRASTS[t["contrast"]]
        sub = e[e.contrast == f"{first}-{second}"].set_index("feature")
        for _, r in t["frame"].iterrows():
            if not r["shown"]:
                continue
            if t["group"] == "all" and r["measure"] not in ("FA", "MD", "RD", "AxD"):
                continue                     # Phase 1 has no nodal efficiency, strength, coupling or exception columns
            feat = f"{kind_of[t['group']]}|{r['network']}|{r['measure']}"
            if feat not in sub.index:
                miss += 1
                continue
            x = sub.loc[feat]
            n += 1
            if not r["available"]:
                nmis += int(np.isfinite(x["delta"]))
                continue
            worst["delta"] = max(worst["delta"], abs(float(x["delta"]) - float(r["estimate_cliffs_delta"])))
            worst["p"] = max(worst["p"], abs(float(x["p"]) - float(r["p_brunner_munzel"])))
            worst["q"] = max(worst["q"], abs(float(x["q"]) - float(r["q"])))
            nmis += int(int(x["n_first"]) != int(r["n_first"]) or int(x["n_second"]) != int(r["n_second"]))
    return dict(condition=cond, cells_compared=n, not_in_phase1=miss, n_or_availability_mismatches=nmis,
                max_abs_diff=worst)


def clean(o):
    """JSON-safe: numpy scalars to Python, NaN/inf to None, tuples to lists."""
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if hasattr(o, "item") and not isinstance(o, (str, bytes)):
        o = o.item()
    if isinstance(o, float) and not math.isfinite(o):
        return None
    return o


# ------------------------------------------------------------------------------------------------ main
def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample", choices=sorted(SAMPLES), default="primary")
    ap.add_argument("--adjust", choices=("none", "age_sex_education"), default="none")
    ap.add_argument("--out", type=Path, default=OUT_DEFAULT)
    a = ap.parse_args()
    t0 = time.time()
    name = a.sample + ("" if a.adjust == "none" else "_adjusted")
    out = a.out / name
    if out.exists():
        raise SystemExit(f"REFUSED: {out} exists (new folders only)")
    scratch = out / "_brr_import"           # the B/C builder's module code wants an output folder; nothing is written
    lab, stats, exc, checks = compute(a.sample, a.adjust, scratch)
    write_stats(stats, exc, out / "stats")
    payloads = run_reader(out / "stats", exc)
    tables = build_tables(payloads, stats, exc, lab, a.sample, a.adjust)
    (out / "tables").mkdir()
    for t in tables:
        stem = f"{t['appendix_table_number']}_{t['kind']}_{t['group']}_{t['contrast']}"
        t["frame"].insert(0, "table", f"Table {t['thesis_table_number']} / {t['appendix_table_number']}")
        t["frame"].to_csv(out / "tables" / f"{stem}.csv", index=False)
        t["csv"] = f"tables/{stem}.csv"
        t["template"] = C.docx_table_style(THESIS, 13 + t["seq"])     # thesis Table 13 = docx table 14
        t["template"]["note"] = ("clone this table of the reviewed thesis; the new table has "
                                 f"{len(t['rows']) + 1} rows including the header (the template's brainstem row goes)"
                                 if t["kind"] == "matrix" else "clone this table; one row per signal")
        t["caption"] = caption(t, a.sample, a.adjust, "thesis")
        t["caption_A_numbering"] = caption(t, a.sample, a.adjust, "appendix")
    checks["phase1_crosscheck"] = phase1_crosscheck(tables, a.sample, a.adjust)
    try:
        import shutil
        shutil.rmtree(scratch)
    except OSError:
        pass
    th = read(THRESH).iloc[0]
    meta = dict(
        built_utc=time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime()), sample=a.sample, adjust=a.adjust,
        n=lab.group.value_counts().to_dict(), networks=list(NETS9),
        thresholds_mm=dict(short_max=float(th.short_max_mm), long_min=float(th.long_min_mm), source=str(th.source_group)),
        inputs={str(p): sha(p) for p in (TREE_F / "network_graph_subject.csv", TREE_F / "network_microstructure_subject.csv",
                                          TREE_F / "network_coupling_subject.csv", SCR_F / "network_range_restricted_subject.csv",
                                          SCR_F / "network_exception_measures_subject.csv", NODE_FILE, MAPPING, THRESH,
                                          P1 / "covariates.csv", P1 / "qc.csv")},
        code={f: sha(HERE / f) for f in ("build_appendixA.py", "appx_common.py", "appx_stats.py")}
        | {p: sha(Path("/home/ec2-user/exp") / p) for p in ("connectome_dashboard_core/network_ranked.py",
                                                            "connectome_analysis/analysis_stats.py",
                                                            "hcp_analysis/build_range_restricted_networks.py")},
        style=dict(
            source=f"{THESIS.name}, docx tables 14-31 (thesis Tables 13-30)",
            header="fill E8F1F4, bold, the table's font size", font_size_pt=dict(A_matrix=9.5, BC_matrix=7.5, signals=10),
            matrix_cells="rank <= 3: fill FFFF00 and bold (the 'yellow' flags); other cells fill FFFFFF, regular",
            matrix_columns="Network column bold; Top-3 count bold, fill FFFFFF (the largest count is not highlighted)",
            signals="rows with Rank 1-3 fill FFFF00, others FFFFFF; Rank and Network columns bold",
            not_used="no green (008000) text, no strike-through, no grey; captions and text in the template's colour for "
                     "revised text if the integrator marks revised content (the thesis uses red FF0000)",
            text="cell texts exactly as given (hyphen-minus in negative deltas, q as '6.6e-7' / '0.006', as the original)"),
        seconds=round(time.time() - t0, 1))
    js = dict(meta=meta, tables=[{k: v for k, v in t.items() if k != "frame"} for t in tables])
    txt = json.dumps(clean(js), indent=1, ensure_ascii=False, allow_nan=False)
    C.assert_no_identifiers(txt, "tables.json")
    for f in (out / "tables").glob("*.csv"):
        C.assert_no_identifiers(f.read_text(), f.name)
    for f in (out / "stats").rglob("*.csv"):
        C.assert_no_identifiers(f.read_text(), f.name)
    (out / "tables.json").write_text(txt + "\n")
    (out / "checks.json").write_text(json.dumps(clean(checks), indent=1, default=str) + "\n")
    print(json.dumps(checks, indent=1, default=str))
    print(f"wrote {out} in {meta['seconds']} s")
    return 0


if __name__ == "__main__":
    sys.exit(main())
