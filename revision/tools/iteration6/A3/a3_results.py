"""A3: RESULTS_A3.md from the tables of a3_analysis.py (every number read from its files; reading rules RR1-RR6 of SPEC_A3).
  a3_results.py <tables folder> <out .md> [--rehearsal]
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd

M = "−"
RN = {"MNI": "MNI distance (paper)", "PP": "streamline, per participant", "CTRL": "streamline, fixed from controls"}


def s3(x):
    return "" if pd.isna(x) else f"{x:+.3f}".replace("-", M)


def f3(x):
    return "" if pd.isna(x) else f"{x:.3f}"


def pq(x):
    return "" if pd.isna(x) else (f"{x:.3f}" if x >= 0.001 else f"{x:.1e}")


def ci(lo, hi):
    return "" if pd.isna(lo) else f"[{s3(lo)}, {s3(hi)}]"


def table(rows, cols):
    return "\n".join(["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)] + ["| " + " | ".join(str(v) for v in r) + " |" for r in rows])


def main() -> int:
    t, out = Path(sys.argv[1]), Path(sys.argv[2]); reh = "--rehearsal" in sys.argv
    sl = pd.read_csv(t / "a3_short_long.csv"); sp = pd.read_csv(t / "a3_slopes.csv"); spc = pd.read_csv(t / "a3_slopes_compare.csv")
    co = pd.read_csv(t / "a3_core.csv"); ov = pd.read_csv(t / "a3_core_overlap.csv"); mix = pd.read_csv(t / "a3_core_mni_classes.csv")
    su = pd.read_csv(t / "a3_reclass_participant_summary.csv"); te = pd.read_csv(t / "a3_reclass_group_tests.csv")
    xt = pd.read_csv(t / "a3_reclass_crosstab.csv"); rc = json.loads((t / "a3_ruler_coverage.json").read_text()); meta = json.loads((t / "a3_meta.json").read_text())
    L = ["# Results A3 — the length analyses with edge length measured along the streamlines\n"]
    if reh:
        L.append("**REHEARSAL ON PERMUTED LABELS — plumbing test, not a result.**\n")
    L.append("Post hoc analysis (requested after the results were seen). Specification: `tools/iteration6/A3/SPEC_A3.md` (frozen). Labels: "
             "diagnosis at the scan; primary sample ADNI-3 adjusted for age, sex and education. Three rulers: the MNI centre distance (the "
             "paper), each participant's own mean streamline length (per participant), and the per-edge median streamline length of the "
             f"{rc.get('n_reference_controls', '')} controls of the primary sample (fixed from controls). Each ruler has its own class "
             "boundaries (control Q1 / Q3) and length bins (control deciles).\n")
    L.append("## Rulers\n")
    rows = [[RN[k], f"{v['short_max_mm']:.1f}", f"{v['long_min_mm']:.1f}", "/".join(str(meta["n_primary_phase2"][k].get(g, "")) for g in ("CN", "MCI", "AD")),
             "yes" if meta["qc_flags_equal_labels_at_scan_run"][k] else "NO"] for k, v in meta["rulers"].items()]
    L.append(table(rows, ["Ruler", "Short ≤ (mm)", "Long > (mm)", "n CN/MCI/AD (primary)", "QC flags as the paper's run"]))
    if rc:
        L.append(f"\nFixed-from-controls ruler: {rc['defined']} of {rc['edges_154']} edges have a length (the other {rc['without_length']} are present in "
                 f"fewer than half of the controls and are left out of every length-based quantity under this ruler); they hold "
                 f"{100 * rc['share_of_present_participant_edges_without_length_primary']:.1f}% of the present participant-edges of the primary sample. "
                 f"Source: `{t}/a3_ruler_coverage.json`, `a3_meta.json`.\n")
    # RR1, RR2
    L.append("## Short minus long (mean |δ| over network-by-measure cells; positive = larger effects on short-range edges)\n")
    rows = []
    for e in ("all", "exception"):
        for r in sl[sl.edges == e].itertuples():
            rows.append(["all edges (Table 3)" if e == "all" else "exception edges", RN[r.ruler], r.contrast.replace("-", "–"), int(r.n_cells),
                         f3(r.sr_mean), f3(r.lr_mean), f"{s3(r.estimate)} {ci(r.lo95, r.hi95)}", r.category95,
                         ci(getattr(r, "lo90", float("nan")), getattr(r, "hi90", float("nan"))), f3(getattr(r, "bound", float("nan"))),
                         ("yes" if r.tost_005 else "not shown") if "tost_005" in sl and pd.notna(r.tost_005) else "", int(r.sr_gt_lr)])
    L.append(table(rows, ["Edges", "Ruler", "Contrast", "Cells", "Short mean |δ|", "Long mean |δ|", "Difference [95% CI]", "95% category",
                          "90% CI", "Bound", "Within ±0.05", "Cells short > long"]))
    L.append(f"\nSource: `{t}/a3_short_long.csv` (Phase 2 P2 quartiles for all edges; Phase 1 C2 for exception edges; 2,000 resamples, the engines' seeds).\n")
    for e, rr in (("all", "RR1"), ("exception", "RR2")):
        for k in ("PP", "CTRL"):
            d = sl[(sl.edges == e) & (sl.ruler == k)]
            if e == "all":
                verdict = ("does not depend on the ruler (every contrast 'neither', as under MNI)" if (d.category95 == "neither").all() else
                           "differs: " + "; ".join(f"{r.contrast} {r.category95}" for r in d.itertuples() if r.category95 != "neither"))
            else:
                verdict = "; ".join(f"{r.contrast} {r.category95} ({'same as' if r.same_category_as_MNI else 'different from'} MNI)" for r in d.itertuples())
            L.append(f"- **{rr}, {RN[k]}:** {verdict}.")
    # RR3
    L.append("\n## Slopes per doubling of length (rank-based I_δ; permutation p; BH q over the 12 tests of a region)\n")
    rows = [[RN[r.ruler], r.region, r.measure, r.contrast.replace("-", "–"), f"{s3(r.I_delta)} {ci(r.I_delta_lo95, r.I_delta_hi95)}", pq(r.I_delta_p),
             pq(r.I_delta_q), ci(r.I_delta_lo90, r.I_delta_hi90), f3(r.I_delta_bound), s3(r.lmm_coef), pq(r.lmm_p)] for r in sp.itertuples()]
    L.append(table(rows, ["Ruler", "Region", "Measure", "Contrast", "I_δ [95% CI]", "p", "q", "90% CI", "Bound", "Mixed model coef.", "Mixed model p"]))
    L.append(f"\nSource: `{t}/a3_slopes.csv`. Positive = larger effects on longer edges. Bins (control deciles, mm): "
             + "; ".join(f"{RN[k]} {sp[sp.ruler == k].bin_edges_mm.iloc[0]}" for k in sp.ruler.unique()) + ".\n")
    d = spc[spc.test.str.startswith("slope")]
    for r in d.itertuples():
        if r.ruler == "MNI":
            L.append(f"- MNI, {r.region}: p < 0.05 in {r.cells_p_below_005} ({r.cells if isinstance(r.cells, str) else 'none'}); BH q < 0.05: "
                     f"{r.survive_bh if isinstance(r.survive_bh, str) else 'none'}.")
    for r in d.itertuples():
        if r.ruler != "MNI":
            same = bool(r.same_cells_as_MNI) and bool(r.same_bh_cells_as_MNI)
            L.append(f"- **RR3, {RN[r.ruler]}, {r.region}:** {'unchanged' if same else 'changed'}; p < 0.05: {r.cells if isinstance(r.cells, str) else 'none'}; "
                     f"BH: {r.survive_bh if isinstance(r.survive_bh, str) else 'none'}"
                     + ("" if same else f"; gained: {r.gained if isinstance(r.gained, str) else 'none'}; lost: {r.lost if isinstance(r.lost, str) else 'none'}") + ".")
    L.append(f"\n(Mixed model, reported not read: `{t}/a3_slopes_compare.csv`, test = mixed model.)\n")
    # RR4
    L.append("## Exception core and coverage\n")
    rows = [[r.core_a, r.core_b, r.size_a, r.size_b, r.shared, f3(r.jaccard), f3(r.dice)] for r in ov.itertuples()]
    L.append(table(rows, ["Core A", "Core B", "Size A", "Size B", "Shared", "Jaccard", "Dice"]))
    rows = [[RN[r.core], r.size, r.mni_sr, r.mni_mr, r.mni_lr] for r in mix.itertuples()]
    L.append("\nLength mix of each core by the MNI classes (one yardstick):\n")
    L.append(table(rows, ["Core", "Edges", "MNI short", "MNI mid", "MNI long"]))
    rows = [[RN[r.ruler], r.contrast.replace("-", "–"), r.core_size, f"{r.core_sr}/{r.core_mr}/{r.core_lr}", s3(r.C2_delta), pq(r.C2_p), pq(r.C2_q), r.C2_n,
             f"{s3(r.heldout_cn_delta_median)} [{s3(r.heldout_cn_lo)}, {s3(r.heldout_cn_hi)}]", f3(r.heldout_share_p_below_005),
             f"{s3(r.adj_density_weight_delta)} (p {pq(r.adj_density_weight_p)})"] for r in co.itertuples()]
    L.append("\nCoverage of each ruler's core, primary sample (Phase 1 C2 = Table 6's statistic; positive δ = lower coverage in the later group):\n")
    L.append(table(rows, ["Ruler", "Contrast", "Core", "Own-ruler short/mid/long", "δ", "p", "q", "n", "Held-out CN core δ (median [2.5–97.5%])",
                          "Share of splits p < .05", "+ density + total weight δ"]))
    L.append(f"\nSource: `{t}/a3_core.csv`, `a3_core_overlap.csv`, `a3_core_mni_classes.csv`.\n")
    for k in ("PP", "CTRL"):
        d = co[co.ruler == k]
        L.append(f"- **RR4, {RN[k]}:** coverage {'unchanged' if d.same_as_MNI_rr4.all() else 'changed'} "
                 f"(q < 0.05 in: {', '.join(d[d.C2_q_below_005].contrast) or 'no contrast'}).")
    # RR5
    L.append("\n## Reclassification of edges between rulers (present edges, primary sample)\n")
    q = ["mni_short_pp_over_mni_long_boundary", "mni_short_pp_long", "mni_short_ctrl_over_mni_long_boundary", "mni_short_ctrl_long", "mni_long_pp_short",
         "mni_long_ctrl_short", "same_class_mni_pp", "same_class_mni_ctrl", "same_class_pp_ctrl", "jaccard_sr_mni_pp", "jaccard_lr_mni_pp",
         "jaccard_sr_mni_ctrl", "jaccard_lr_mni_ctrl", "jaccard_sr_pp_ctrl", "jaccard_lr_pp_ctrl", "ctrl_no_length_share",
         "mincount_mni_short_pp_long", "mincount_mni_short_pp_over_mni_long_boundary"]
    lab = {"mni_short_pp_over_mni_long_boundary": "MNI-short edges with own streamline length > 85.1 mm",
           "mni_short_pp_long": "MNI-short edges long by the per-participant ruler",
           "mni_short_ctrl_over_mni_long_boundary": "MNI-short edges with control-median length > 85.1 mm",
           "mni_short_ctrl_long": "MNI-short edges long by the fixed-from-controls ruler",
           "mni_long_pp_short": "MNI-long edges short by the per-participant ruler", "mni_long_ctrl_short": "MNI-long edges short by the fixed ruler",
           "same_class_mni_pp": "edges keeping their class, MNI vs per participant", "same_class_mni_ctrl": "edges keeping their class, MNI vs fixed",
           "same_class_pp_ctrl": "edges keeping their class, per participant vs fixed",
           "jaccard_sr_mni_pp": "short-class Jaccard, MNI–per participant", "jaccard_lr_mni_pp": "long-class Jaccard, MNI–per participant",
           "jaccard_sr_mni_ctrl": "short-class Jaccard, MNI–fixed", "jaccard_lr_mni_ctrl": "long-class Jaccard, MNI–fixed",
           "jaccard_sr_pp_ctrl": "short-class Jaccard, per participant–fixed", "jaccard_lr_pp_ctrl": "long-class Jaccard, per participant–fixed",
           "ctrl_no_length_share": "present edges without a length under the fixed ruler",
           "mincount_mni_short_pp_long": "≥ 5 streamlines: MNI-short edges long by the per-participant ruler",
           "mincount_mni_short_pp_over_mni_long_boundary": "≥ 5 streamlines: MNI-short edges with own length > 85.1 mm"}
    P = su[su["sample"] == "primary"].set_index("group"); Pp = su[su["sample"] == "pooled"].set_index("group")
    rows = [[lab[c]] + [f"{P.loc[g, c + '_mean']:.3f} ({P.loc[g, c + '_sd']:.3f})" for g in ("all", "CN", "MCI", "AD")] + [f"{Pp.loc['all', c + '_mean']:.3f}"] for c in q]
    L.append(table(rows, ["Per-participant share (mean (SD))", "All", "CN", "MCI", "AD", "Pooled, all"]))
    L.append(f"\nn: primary {int(P.loc['all', 'n'])} (CN {int(P.loc['CN', 'n'])}, MCI {int(P.loc['MCI', 'n'])}, AD {int(P.loc['AD', 'n'])}); present edges per "
             f"participant, median {P.loc['all', 'present_edges_median']:.0f}. Source: `{t}/a3_reclass_participant_summary.csv` (columns <quantity>_mean, _sd).\n")
    rows = [[lab.get(r.quantity, r.quantity), r.contrast.replace("-", "–"), s3(r.delta), pq(r.p), pq(r.q)] for r in te.itertuples() if r.quantity in lab]
    L.append("Group comparisons of the per-participant shares (adjusted for age, sex, education; Cliff's δ, Brunner–Munzel, BH over the three contrasts):\n")
    L.append(table(rows, ["Quantity", "Contrast", "δ", "p", "q"]))
    L.append(f"\nSource: `{t}/a3_reclass_group_tests.csv`.\n")
    read = {"PP": ["mni_short_pp_long", "mni_long_pp_short", "jaccard_sr_mni_pp", "jaccard_lr_mni_pp"], "CTRL": ["ctrl_no_length_share"]}
    for k, qs in read.items():
        d = te[te.quantity.isin(qs) & (te.q < 0.05)]
        L.append(f"- **RR5, {RN[k]}:** " + ("class membership differs between groups for: " + "; ".join(f"{lab[r.quantity]}, {r.contrast} (δ {s3(r.delta)}, q {pq(r.q)})" for r in d.itertuples())
                                          if len(d) else "no contrast with q < 0.05 in the read quantities") + ".")
    if rc.get("sensitivity"):
        s = rc["sensitivity"]
        L.append(f"\nWeak-edge sensitivity of the fixed ruler (controls with ≥ {s['min_count']} streamlines on the edge): {s['defined']} edges defined "
                 f"({s['defined_in_both']} in both rulers), boundaries {s['thresholds'][0]:.1f} / {s['thresholds'][1]:.1f} mm; {s['class_changes_among_both']} "
                 f"of the {s['defined_in_both']} edges change class; edge-set Jaccard short {s['jaccard_sr_edges']:.3f}, long {s['jaccard_lr_edges']:.3f}; "
                 f"median length change {s['median_abs_length_change_mm']:.2f} mm. Source: `{t}/a3_ruler_coverage.json`.\n")
    L.append(f"Participant × present-edge cross-tables per group (MNI × per participant, MNI × fixed, per participant × fixed): `{t}/a3_reclass_crosstab.csv`.\n")
    L.append("- **RR6:** no statement on which ruler is right.\n")
    out.write_text("\n".join(L) + "\n")
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
