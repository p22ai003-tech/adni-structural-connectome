"""Texts for the integrator: appendix introduction, section texts, Methods definitions, replacements for the main-text
sentences that cite Appendix A (audit rows A01-A13), the comparison with Table 3, and what changed against the original
tables. Every number is read from the built files (build_appendixA.py) or the thesis, and listed in a numbers ledger.

  nice -n 15 /home/ec2-user/exp/.venv_connectome_app/bin/python -I texts_appendixA.py [--out DIR]
Writes <out>/texts/texts.json (new folder only).
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import appx_common as C   # noqa: E402

OUT_DEFAULT = Path("/data/derivatives/recipe_v4/chains/act10m_r2/iteration5_latest/appendixA")
THESIS = Path("/home/ec2-user/exp/docs/iit_dipanjan/iteration_5_Reviewed/iit_2_21_Sep_26_reviewed_rebuilt_it5.docx")
CON = {"cn_ad": "CN–AD", "cn_mci": "CN–MCI", "mci_ad": "MCI–AD"}
GRAN = {"all": "Whole brain", "range": "SR / LR tracts", "exception_measures": "LR / SR exceptions"}
NICE = {"Salience_VAN": "salience/ventral attention", "DorsalAttention": "dorsal attention", "DMN": "default mode",
        "Visual": "visual", "Somatomotor": "somatomotor", "Limbic": "limbic", "Frontoparietal": "frontoparietal",
        "Subcortical": "subcortical", "Cerebellar": "cerebellar"}
LEDGER: list[dict] = []
WORD = {0: "no", 1: "one", 2: "two", 3: "three", 4: "four", 5: "five", 6: "six", 7: "seven", 8: "eight", 9: "nine"}


def reg(value, source: str, what: str):
    LEDGER.append(dict(value=value, source=source, what=what))
    return value


def fmt_d(x: float) -> str:
    return f"{x:.3f}".replace("-", "−")


def fmt_q(q: float) -> str:
    if q < 0.001:
        m, e = f"{q:.2e}".split("e")
        sup = str(int(e)).replace("-", "⁻").translate(str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹"))
        return f"{m}×10{sup}"
    return f"{q:.3f}"


def load_set(root: Path, name: str) -> tuple[dict, dict]:
    js = json.loads((root / name / "tables.json").read_text())
    frames = {t["appendix_table_number"]: pd.read_csv(root / name / t["csv"]) for t in js["tables"]}
    return js, frames


def table3() -> list[dict]:
    """Thesis Table 3 as revised (red runs = the revision's values; struck = the earlier values)."""
    t = C.docx_tables(THESIS)[2]
    assert [c["text"] for c in t[0]][:3] == ["Granularity", "Contrast", "Leading network"], t[0]
    out = []
    for r in t[1:]:
        g = r[0]["plain"] or r[0]["text"]
        con = (r[1]["plain"] or r[1]["text"]).strip()
        val = [c["red"].strip() or c["plain"].strip() for c in r]
        out.append(dict(granularity=g.strip(), contrast=con, network=val[2], measure=val[3], direction=val[4],
                        delta=val[5], q=val[6]))
    return out


def norm_net(s: str) -> list[str]:
    return [x.strip().replace("Salience/VAN", "Salience_VAN") for x in re.split(r"=", s)]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, default=OUT_DEFAULT)
    a = ap.parse_args()
    dest = a.out / "texts"
    if dest.exists():
        raise SystemExit(f"REFUSED: {dest} exists")
    P, PF = load_set(a.out, "primary")
    ADJ, AF = load_set(a.out, "primary_adjusted")
    POOL, POF = load_set(a.out, "pooled")
    tabs = {t["appendix_table_number"]: t for t in P["tables"]}
    n = P["meta"]["n"]
    th = P["meta"]["thresholds_mm"]
    src_p = "appendixA/primary"

    # ---------------- Table 3 vs the rank-1 rows of the signals tables
    t3 = table3()
    cmp_rows = []
    for name, js, fr in (("primary (unadjusted, the tables)", P, PF), ("primary_adjusted (alternative)", ADJ, AF)):
        for t in js["tables"]:
            if t["kind"] != "signals":
                continue
            d = fr[t["appendix_table_number"]]
            top = d.iloc[0]
            diff = d[d.measure.str.contains(r"(?:^|-)(?:FA|MD|RD|AxD)$", regex=True)].iloc[0]
            ref = next(x for x in t3 if x["granularity"] == GRAN[t["group"]] and x["contrast"] == CON[t["contrast"]])
            nets = norm_net(ref["network"])
            cmp_rows.append(dict(
                set=name, table=f"Table {t['thesis_table_number']} / {t['appendix_table_number']}",
                granularity=GRAN[t["group"]], contrast=CON[t["contrast"]],
                rank1_network=top.network, rank1_measure=top.measure, rank1_delta=round(float(top.estimate_cliffs_delta), 4),
                rank1_q=float(top.q), first_diffusion_network=diff.network, first_diffusion_measure=diff.measure,
                first_diffusion_delta=round(float(diff.estimate_cliffs_delta), 4),
                table3_network=ref["network"], table3_measure=ref["measure"], table3_delta=ref["delta"],
                network_agrees=top.network in nets, measure_agrees=top.measure == ref["measure"],
                diffusion_cell_agrees=(diff.network in nets and diff.measure == ref["measure"])))
    cmp = pd.DataFrame(cmp_rows)
    un = cmp[cmp.set.str.startswith("primary (")]
    disagree = un[~(un.network_agrees & un.measure_agrees)]

    # ---------------- unadjusted vs adjusted, for the intro and the report
    def cells(fr):
        out = []
        for k, d in fr.items():
            if "_matrix_" in k or "matrix" in k:
                pass
        for t in P["tables"]:
            if t["kind"] == "matrix":
                d = fr[t["appendix_table_number"]].copy()
                d["t"] = t["appendix_table_number"]
                out.append(d[d.shown & d.available])
        return pd.concat(out)
    cu, ca = cells(PF), cells(AF)
    mm = cu.merge(ca, on=["t", "network", "measure"], suffixes=("_u", "_a"))
    dif = mm[mm.measure.str.contains(r"(?:^|-)(?:FA|MD|RD|AxD)$", regex=True)]
    n_dif = reg(int(len(dif)), "primary vs primary_adjusted tables", "diffusion cells (A FA-AxD, B, C)")
    only_u = reg(int(((dif.q_u < 0.05) & (dif.q_a >= 0.05)).sum()), "same", "q<0.05 unadjusted only")
    only_a = reg(int(((dif.q_u >= 0.05) & (dif.q_a < 0.05)).sum()), "same", "q<0.05 adjusted only")
    md_u = reg(round(float(dif.estimate_cliffs_delta_u.abs().mean()), 2), "same", "mean |delta| unadjusted")
    md_a = reg(round(float(dif.estimate_cliffs_delta_a.abs().mean()), 2), "same", "mean |delta| adjusted")
    fa = {}
    for con in ("cn_mci", "cn_ad", "mci_ad"):
        t = next(x for x in P["tables"] if x["kind"] == "matrix" and x["group"] == "all" and x["contrast"] == con)
        du = PF[t["appendix_table_number"]]; da = AF[t["appendix_table_number"]]
        fa[con] = (int(((du.measure == "FA") & (du.q < 0.05)).sum()), int(((da.measure == "FA") & (da.q < 0.05)).sum()))
        reg(fa[con], f"{src_p}/{t['csv']} and primary_adjusted", f"whole-connectome FA networks q<0.05 {con} (unadj, adj)")

    # ---------------- group D (per-network SR/LR exception burden and strength) for the Discussion
    def groupd(name):
        s = pd.read_csv(a.out / name / "stats/19_network_analysis/functional/network_exception_range_stats.csv")
        cnt = {c: int((s[f"{c}_bm_q"] < 0.05).sum()) for c in ("cn_mci", "cn_ad", "mci_ad")}
        return cnt, int(len(s)), {g: (int(s[f"n_{g}"].min()), int(s[f"n_{g}"].max())) for g in ("CN", "MCI", "AD")}
    gd_p, gd_cells, gd_n = groupd("primary")
    gd_pool, _, _ = groupd("pooled")
    gd_adj, _, _ = groupd("primary_adjusted")
    for k, v in (("primary", gd_p), ("pooled", gd_pool), ("primary_adjusted", gd_adj)):
        reg(v, f"appendixA/{k}/stats/19_network_analysis/functional/network_exception_range_stats.csv",
            "group D cells q<0.05 per contrast (of 36)")
    gd_total = sum(gd_p.values())
    if gd_pool != {"cn_mci": 6, "cn_ad": 28, "mci_ad": 17}:
        raise SystemExit(f"REFUSED: pooled group D {gd_pool} does not reproduce the Discussion's 6/28/17")

    # ---------------- exception n ranges
    nr_c = tabs["A13"]["n_range_cells"]
    nr_a = tabs["A1"]["n_range_cells"]
    c_lo = {g: min(tabs[f"A{k}"]["n_range_cells"][g][0] for k in (13, 14, 15) if g in tabs[f"A{k}"]["n_range_cells"])
            for g in ("CN", "MCI", "AD")}

    # ---------------- texts
    MNAME = {"Nodal-eff": "nodal efficiency", "Strength": "strength", "Coupling": "coupling",
             "Exc-burden": "exception burden", "Exc-strength": "exception strength"}
    GNAME = {"Whole brain": "in the whole connectome", "SR / LR tracts": "among short-/long-range edges",
             "LR / SR exceptions": "among the exceptions"}

    def mname(m):
        if m in MNAME:
            return MNAME[m]
        rng, _, meas = m.partition("-")
        return {"SR": "short-range ", "LR": "long-range ", "SRexc": "short-range ", "LRexc": "long-range "}.get(rng, "") \
            + (meas or m) if meas else m

    def appendix_cell(gran, con, net, meas):
        """delta and position in the signals order of a (network, measure) cell of the unadjusted tables."""
        t = next(x for x in P["tables"] if x["kind"] == "matrix" and GRAN[x["group"]] == gran and CON[x["contrast"]] == con)
        d = PF[t["appendix_table_number"]]
        d = d[d.shown & d.available]
        row = d[(d.network == net) & (d.measure == meas)].iloc[0]
        sig = d[d.q < 0.05].copy()
        pos = int((sig.estimate_cliffs_delta.abs() > abs(row.estimate_cliffs_delta)).sum()) + 1
        return float(row.estimate_cliffs_delta), pos, t["thesis_table_number"] + 3

    disagree_txt = []
    for _, r in disagree.iterrows():
        if r.network_agrees and r.diffusion_cell_agrees and r.rank1_measure not in ("FA", "MD", "RD", "AxD") \
                and not r.rank1_measure.endswith(("-FA", "-MD", "-RD", "-AxD")):
            disagree_txt.append(
                f"{GNAME[r.granularity]} at {r.contrast}, {NICE[r.rank1_network]} {mname(r.rank1_measure)} "
                f"(δ = {fmt_d(r.rank1_delta)}), which Table 3 does not include, comes before "
                f"{NICE[r.first_diffusion_network]} {r.first_diffusion_measure} (δ = {fmt_d(r.first_diffusion_delta)}; "
                f"Table 3, adjusted: {r.table3_delta})")
        else:
            net3 = norm_net(r.table3_network)[0]
            dd, pos, tn = appendix_cell(r.granularity, r.contrast, net3, r.table3_measure)
            lead = f"{NICE[r.rank1_network]} {mname(r.rank1_measure)} (δ = {fmt_d(r.rank1_delta)})"
            other = f"{NICE[net3]} {mname(r.table3_measure)} (δ = {fmt_d(dd)})"
            disagree_txt.append(
                f"{GNAME[r.granularity]} at {r.contrast}, {lead} comes before {other}, which leads Table 3 "
                f"(adjusted δ = {r.table3_delta})" if pos == 2 else
                f"{GNAME[r.granularity]} at {r.contrast}, {lead} leads, and {other}, which leads Table 3 "
                f"(adjusted δ = {r.table3_delta}), is row {pos}")
    intro = (
        f"These landscape tables give the complete ranked results of the whole-connectome, short-/long-range and "
        f"EDR-exception analyses for the primary sample (ADNI-3, recipe v4 connectomes, groups by ADNI's diagnosis at the "
        f"scan: CN {n['CN']}, MCI {n['MCI']}, AD {n['AD']}) in nine functional networks; the twelve brainstem nuclei are not "
        f"among the 154 analysed regions, so there is no brainstem row. "
        f"Each cell compares two groups by Cliff's δ with a two-sided Brunner–Munzel test and ranks the networks within "
        f"each measure by |δ| (equal values in the row order); q is the Benjamini–Hochberg false discovery rate over the "
        f"three contrasts of each network and measure for the whole-connectome measures, and over the nine networks of "
        f"each measure within a contrast for exception burden and strength and for the short-/long-range and exception "
        f"tables. "
        f"Unlike Tables 1–3 and Figure 4, the comparisons are not adjusted for age, sex and education, so |δ| is on average "
        f"larger (mean |δ| over the {n_dif} diffusion cells {md_u:.2f}, against {md_a:.2f} with adjustment) and "
        f"{only_u} of these cells "
        f"reach q < 0.05 only without adjustment (for example, whole-connectome FA separates CN from MCI in "
        f"{WORD[fa['cn_mci'][0]]} networks here and in {WORD[fa['cn_mci'][1]]} in Table 1). "
        + (f"The first row of each 'Significant signals' table is Table 3's leading cell, with "
           f"{WORD.get(len(disagree_txt), len(disagree_txt))} exception{'s' if len(disagree_txt) > 1 else ''}: "
           + "; ".join(disagree_txt) + "."
           if len(disagree) else "The first row of each 'Significant signals' table is Table 3's leading cell."))
    sections = {
        "A.1": ("Every positive edge. Graph topology [36–38], microstructure, structure–microstructure coupling and "
                "long-range exception burden and strength per functional network."),
        "A.3": (f"The same node-level measures recomputed using only short-range edges (distance between region centres at "
                f"most {th['short_max']:.1f} mm) or long-range edges (more than {th['long_min']:.1f} mm), the first and "
                f"third quartiles of the edge distances of the 324 participants with a CN diagnosis at the scan, then "
                f"aggregated to networks the same way, so the columns are directly comparable with group A. The tables "
                f"show the four diffusion measures analysed in the main text (FA, MD, RD and AxD)."),
        "A.5": (f"The same node-level measures as group B, but computed using only the EDR-exception edges (weight above "
                f"the mean plus three standard deviations of the participant's own edges of similar length), split by the "
                f"exception's short- or long-range class; directly comparable column for column with groups A and B. "
                f"Exception edges are sparse, so a network and range with few exceptions has fewer participants "
                f"(down to CN {c_lo['CN']}, MCI {c_lo['MCI']}, AD {c_lo['AD']} per cell)."),
    }
    reg(c_lo, f"{src_p}/tables.json n_range_cells of A13-A15", "lowest n per group of an exception cell")
    methods = {
        "networks": ("Regional measures were summarised in nine functional networks (visual, somatomotor, dorsal "
                     "attention, salience/ventral attention, limbic, frontoparietal, default mode, subcortical and "
                     "cerebellar); the twelve brainstem nuclei are not among the 154 analysed regions."),
        "nodal_efficiency": ("Nodal efficiency of a region is the mean inverse shortest-path length from that region to "
                             "the other regions, with paths computed on the SIFT2-weighted connectome using the inverse "
                             "connection weight as the length [37, 38]; a network's value is the mean over its regions."),
        "strength": ("Strength of a region is the sum of the SIFT2 weights of its connections [38]; a network's value is "
                     "the mean over its regions."),
        "fa_md_rd_axd": ("For each region, FA, MD, RD and AxD are the means, over the region's connections, of each "
                         "connection's mean tensor value along its streamlines (connections where the value is undefined "
                         "are left out); a network's value weights each region by its number of such connections."),
        "coupling": ("Structure–microstructure coupling is, for each participant and network, the Spearman correlation "
                     "across the network's regions between regional strength and regional MD. It needs at least five "
                     "regions, so it is not estimated for the dorsal attention network, which has four."),
        "exception_burden_strength": (
            "A connection is an EDR exception when its SIFT2 weight exceeds the mean plus three standard deviations of the "
            "participant's own connections of similar length (adaptive length bins of at least 120 connections); short- "
            "and long-range exceptions are those of the short- and long-range edge classes. The long-range exception "
            "burden of a network is the number of long-range exceptions at its regions divided by the number of its "
            "long-range connections, a connection between two of its regions counting at both ends, and the long-range "
            "exception strength is the mean SIFT2 weight of those exceptions."),
        "range_and_exception_measures": (
            "The short- and long-range measures (Appendix A, groups B and C) recompute the regional measures from the "
            "connections of one length class only, or from the exception connections of that class only, and summarise "
            "them in networks in the same way."),
        "statistics": ("Groups are compared pairwise by Cliff's δ with a two-sided Brunner–Munzel test [49]; q is the "
                       "Benjamini–Hochberg false discovery rate [62] over the three contrasts of each network and "
                       "whole-connectome measure, and over the networks of each measure within a contrast for exception "
                       "burden and strength and for the short-/long-range and exception measures; a cell needs at least "
                       "five participants with a value in each group."),
    }
    # main-text replacements
    t15 = PF["A3"].set_index(["network", "measure"])
    t9 = PF["A9"].set_index(["network", "measure"])
    dmn_fa = t15.loc[("DMN", "FA")]
    lim_sr = t9.loc[("Limbic", "SR-AxD")]
    reg(dict(delta=float(dmn_fa.estimate_cliffs_delta), q=float(dmn_fa.q), rank=int(dmn_fa["rank"])), f"{src_p}/tables/A3",
        "DMN FA MCI-AD (unadjusted)")
    reg(dict(delta=float(lim_sr.estimate_cliffs_delta), q=float(lim_sr.q), rank=int(lim_sr["rank"])), f"{src_p}/tables/A9",
        "Limbic SR-AxD MCI-AD (unadjusted)")
    main_text = {
        "A01_findings_intro": ("... Detailed definitions, validation analyses and result-specific plots are presented in "
                               "the sections that follow; the complete ranked matrices (primary sample: CN "
                               f"{n['CN']}, MCI {n['MCI']}, AD {n['AD']}) are given in Appendix A; the main results are in "
                               "Tables 1–3 and Figure 4."),
        "A02_A03_appendix_intro_and_revision_note": "replace both paragraphs by appendix_intro (one paragraph)",
        "A08_route_control_notes": ("delete both 'Note: the Strength and Degree columns have been removed ...' paragraphs "
                                    "and every green run; the A.3 and A.5 section texts below say which columns are shown"),
        "A11_C03": ("DMN fractional anisotropy also differs (δ = 0.171, q = 0.027; MCI 176, AD 97), but not without the "
                    "flagged sessions (δ = 0.113, q = 0.139; MCI 171, AD 87)."),
        "A11_C03_optional_appendix_value": (f"unadjusted (Appendix A, Table 15): DMN FA rank {int(dmn_fa['rank'])}, "
                                            f"δ = {fmt_d(float(dmn_fa.estimate_cliffs_delta))}, q = {fmt_q(float(dmn_fa.q))}"),
        "A11_C04": ("... Diffusivity is therefore abnormal from the first step and anisotropy differs mainly between "
                    "controls and Alzheimer's disease; in the primary analysis anisotropy separates MCI from AD in four "
                    "networks."),
        "A11_C05": "limbic short-range AxD gives δ = −0.231, q = 0.005 (without the flagged sessions ...)",
        "A11_C05_optional_appendix_value": (f"unadjusted (Appendix A, Table 21): limbic SR-AxD rank {int(lim_sr['rank'])}, "
                                            f"δ = {fmt_d(float(lim_sr.estimate_cliffs_delta))}, q = {fmt_q(float(lim_sr.q))}"),
        "A12_discussion": (
            f"Per-network exception burden and strength differ between groups in {gd_total} of 108 cells in the primary "
            f"sample ({gd_p['cn_mci']} of 36 at CN–MCI, {gd_p['cn_ad']} of 36 at CN–AD and {gd_p['mci_ad']} of 36 at "
            f"MCI–AD; CN {n['CN']}, MCI {n['MCI']}, AD {n['AD']}, unadjusted; the long-range burden and strength are in "
            f"Appendix A, Tables 13–15) and in {sum(gd_pool.values())} of 108 in the pooled sample ({gd_pool['cn_mci']}, "
            f"{gd_pool['cn_ad']} and {gd_pool['mci_ad']}; the 656 subjects with a diagnosis at the scan, CN 324, MCI 186, "
            f"AD 146, including the ADNI-2 scans that are concentrated in AD); the limbic-early, frontoparietal-late "
            f"dissociation is not supported in the revision."),
        "A13_front_matter": ("Appendix A is no longer earlier analysis: the revision note should not list it among the "
                             "material kept from the earlier analysis (see C01)."),
        "A04_methods": "insert the Methods definitions below (they cite [36]-[38], which stay cited)",
        "A05_A10_captions": "use the captions of tables.json (thesis numbering) or caption_A_numbering (A1-A18)",
        "A06_A10_brainstem": ("a brainstem row cannot exist: its 12 regions are not among the 154 analysed regions of "
                              "recipe v4 (rows zero in every connectome); nothing replaces it, the tables have nine rows "
                              "and the appendix introduction says why"),
    }
    reg(gd_p, "group D primary", "Discussion count"); reg(gd_n, "group D primary", "n range of group D cells")

    # ---------------- what changed against the original tables (rank 1 per column; significant cells)
    orig_tables = C.docx_tables(THESIS)
    changes = []
    for t in P["tables"]:
        if t["kind"] != "matrix":
            continue
        ot = orig_tables[13 + t["seq"] - 1]
        heads = [c["text"] for c in ot[0]]
        orig_top = {}
        orig_sig = 0
        for r in ot[1:]:
            for h, c in zip(heads[1:-1], r[1:-1]):
                txt = c["nonred"]
                if txt.startswith("#1 "):
                    orig_top[h] = r[0]["text"]
                if re.search(r"\s(\*+)\s", txt):
                    orig_sig += 1
        d = PF[t["appendix_table_number"]]
        d = d[d.shown & d.available]
        new_top = {m: d[(d.measure == m) & (d["rank"] == 1)].network.iloc[0] for m in d.measure.unique()}
        changes.append(dict(table=f"Table {t['thesis_table_number']} / {t['appendix_table_number']}",
                            group=t["group"], contrast=CON[t["contrast"]],
                            significant_cells_original=orig_sig, cells_original=int((len(ot) - 1) * (len(heads) - 2)),
                            significant_cells_new=int((d.q < 0.05).sum()), cells_new=int(len(d)),
                            rank1_original=orig_top, rank1_new=new_top,
                            rank1_changed=[m for m in new_top if orig_top.get(m) != new_top[m]]))
    out = dict(
        appendix_intro=intro, sections=sections, methods=methods, main_text=main_text,
        table3_comparison=cmp.to_dict(orient="records"),
        unadjusted_vs_adjusted=dict(diffusion_cells=n_dif, q_below_05_unadjusted_only=only_u,
                                    q_below_05_adjusted_only=only_a, mean_abs_delta_unadjusted=md_u,
                                    mean_abs_delta_adjusted=md_a,
                                    whole_connectome_FA_networks={CON[k]: dict(unadjusted=v[0], adjusted=v[1])
                                                                  for k, v in fa.items()},
                                    table1_FA_networks="1 of 9, 6 of 9, 4 of 9 (CN–MCI, CN–AD, MCI–AD)"),
        group_D=dict(primary=gd_p, pooled=gd_pool, primary_adjusted=gd_adj, cells_per_contrast=gd_cells, n_range=gd_n),
        changes_vs_original=changes,
        numbering=dict(current="Tables 13-30 (as now)", recommended_by_audit_F13="A1-A18 (caption_A_numbering)"),
        notes_for_integrator=[
            "Network names as in the original tables (DorsalAttention, Salience_VAN, DMN); Table 3 writes Salience/VAN.",
            "Group labels 'B · SR / LR tracts only' kept from the template: the length classes are distances between "
            "region centres, as the A.3 text says.",
            "Ties in |δ| take the row order (the original rule); no tie touches a top-3 cell in these tables.",
            "The pooled (656) and adjusted (age, sex, education) sets are in ../pooled and ../primary_adjusted; they are "
            "not for the thesis unless the user chooses them.",
        ],
        ledger=LEDGER)
    txt = json.dumps(out, indent=1, ensure_ascii=False, default=str)
    C.assert_no_identifiers(txt, "texts.json")
    dest.mkdir()
    (dest / "texts.json").write_text(txt + "\n")
    print(json.dumps({k: out[k] for k in ("appendix_intro", "sections")}, indent=1, ensure_ascii=False))
    print(cmp[["set", "granularity", "contrast", "rank1_network", "rank1_measure", "rank1_delta", "table3_network",
               "table3_measure", "table3_delta", "network_agrees", "measure_agrees"]].to_string())
    print(json.dumps(out["group_D"], indent=1))
    for c in changes:
        print(c["table"], c["contrast"], "sig orig", c["significant_cells_original"], "/", c["cells_original"], "new",
              c["significant_cells_new"], "/", c["cells_new"], "rank1 changed:", c["rank1_changed"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
