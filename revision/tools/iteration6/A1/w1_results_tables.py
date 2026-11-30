"""Markdown tables for RESULTS_A1.md / RESULTS_A2.md, read straight from the output CSVs (no hand transcription).
Usage: python -I w1_results_tables.py A1|A2 [results|dev_shuffled101]  -> prints markdown to stdout."""
import sys
from pathlib import Path

import pandas as pd

CH = Path("/data/derivatives/recipe_v4/chains/act10m_r2/iteration6")
AID = sys.argv[1]
SUB = sys.argv[2] if len(sys.argv) > 2 else "results"
R = CH / AID / SUB
NAME = {"EDR": "EDR exception core", "a_topN_weight": "(a) top-N_i by SIFT2 weight", "b_fixedN_weight": "(b) top-230 by SIFT2 weight",
        "c_topN_residual": "(c) top-N_i by residual log weight"}


def f(x, nd=3, sign=True):
    if pd.isna(x):
        return "–"
    return f"{x:+.{nd}f}" if sign else f"{x:.{nd}f}"


def p(x):
    if pd.isna(x):
        return "–"
    return "< 0.001" if x < 0.001 else f"{x:.3f}"


def md(rows, head):
    out = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return "\n".join(out)


def a1():
    print(f"Source folder: {R}\n")
    c = pd.read_csv(R / "A1_cores.csv")
    print("### Cores (A1_cores.csv)\n")
    print(md([[NAME[r.core], r.size, f(r.jaccard_with_EDR, 3, False), f(r.dice_with_EDR, 3, False), r.shared_with_EDR,
               f"{r.n_short} / {r.n_mid} / {r.n_long}", f"{100*r.share_short:.0f}% / {100*r.share_mid:.0f}% / {100*r.share_long:.0f}%",
               r.within_network, f"{r.median_length_mm:.1f}"] for r in c.itertuples()],
             ["Core", "Edges", "Jaccard with EDR core", "Dice with EDR core", "Shared edges", "Short / mid / long", "Shares",
              "Within-network", "Median MNI distance (mm)"]))
    j = pd.read_csv(R / "A1_participant_jaccard.csv")
    print("\n### Per-participant Jaccard of the exception set with each strongest-edges set (A1_participant_jaccard.csv)\n")
    rows = []
    for k in ("a_topN_weight", "b_fixedN_weight", "c_topN_residual"):
        s = j[j.comparator == k]
        cells = [NAME[k]]
        for gname in ("CN", "MCI", "AD", "all 671"):
            r = s[s.group == gname].iloc[0]
            cells.append(f"{r['median']:.3f} [{r.q1:.3f}, {r.q3:.3f}]")
        for ct in ("CN-MCI", "CN-AD", "MCI-AD"):
            r = s[s.group == f"C2 {ct}"].iloc[0]
            cells.append(f"{f(r.delta)} (q {p(r.q)})")
        rows.append(cells)
    print(md(rows, ["Comparator", "CN median [IQR]", "MCI", "AD", "All 671", "C2 δ CN–MCI", "C2 δ CN–AD", "C2 δ MCI–AD"]))
    cv = pd.read_csv(R / "A1_coverage_c2.csv")
    print("\n### Coverage and its group effects, C2 (A1_coverage_c2.csv; δ, BM p, BH q over three contrasts, bootstrap 95% interval)\n")
    rows = []
    for k in NAME:
        for lv, lab in (("cov", "age, sex, education"), ("cov_conn", "+ density + log total SIFT2")):
            s = cv[(cv.core == k) & (cv.level == lv)].set_index("contrast")
            cells = [NAME[k], lab]
            for ct in ("CN-MCI", "CN-AD", "MCI-AD"):
                r = s.loc[ct]
                cells.append(f"{f(r.delta)} [{f(r.boot_lo)}, {f(r.boot_hi)}]; p {p(r.p)}, q {p(r.q)}")
            rows.append(cells)
    print(md(rows, ["Core", "Adjusted for", "CN–MCI", "CN–AD", "MCI–AD"]))
    m = cv[cv.level == "cov"].drop_duplicates(["core"])
    print("\nMean coverage by group (A1_coverage_c2.csv, mean_coverage_first/second):\n")
    rows = []
    for k in NAME:
        s = cv[(cv.core == k) & (cv.level == "cov")].set_index("contrast")
        rows.append([NAME[k], f"{s.loc['CN-MCI'].mean_coverage_first:.4f}", f"{s.loc['CN-MCI'].mean_coverage_second:.4f}",
                     f"{s.loc['CN-AD'].mean_coverage_second:.4f}"])
    print(md(rows, ["Core", "CN", "MCI", "AD"]))
    d = pd.read_csv(R / "A1_delta_difference.csv")
    print("\n### Decision quantity: Δδ = δ(EDR core) − δ(comparator core), paired bootstrap B = 2,000 (A1_delta_difference.csv)\n")
    rows = []
    for r in d.itertuples():
        rows.append([NAME[r.comparator], "age, sex, education" if r.level == "cov" else "+ density + log total SIFT2", r.contrast,
                     f(r.delta_EDR), f(r.delta_comparator), f"{f(r.diff)} [{f(r.boot_lo)}, {f(r.boot_hi)}]", r.role, r.reading])
    print(md(rows, ["Comparator", "Adjusted for", "Contrast", "δ EDR", "δ comparator", "Δδ [95%]", "Role", "Reading (frozen rule)"]))
    co = pd.read_csv(R / "A1_controls_only.csv")
    print("\n### Controls-only cores, 500 splits (A1_controls_only.csv)\n")
    rows = []
    for r in co[~co.core.str.startswith("EDR minus")].itertuples():
        rows.append([NAME[r.core], r.level, r.contrast, f"{f(r.delta_median)} [{f(r.delta_lo)}, {f(r.delta_hi)}]",
                     f"{100*r.share_p_below_05:.1f}%", "yes" if r.supported else "no", f"{r.core_size_median:.0f}",
                     f(r.jaccard_with_full_sample_core_median, 3, False), f(r.jaccard_with_EDR_split_core_median, 3, False)])
    print(md(rows, ["Core", "Level", "Contrast", "Median δ [2.5–97.5%]", "Splits p < 0.05", "Supported", "Core size",
                    "Jaccard with full-sample core", "Jaccard with split's EDR core"]))
    print("\nPer-split Δδ (EDR − comparator):\n")
    rows = []
    for r in co[co.core.str.startswith("EDR minus")].itertuples():
        rows.append([NAME[r.core.replace("EDR minus ", "")], r.level, r.contrast, f"{f(r.delta_median)} [{f(r.delta_lo)}, {f(r.delta_hi)}]",
                     f"{100*r.share_diff_gt0:.1f}%"])
    print(md(rows, ["Comparator", "Level", "Contrast", "Median Δδ [2.5–97.5%]", "Splits with Δδ > 0"]))
    w = pd.read_csv(R / "A1_within_site.csv")
    print("\n### Within site, least squares with HC3 (A1_within_site.csv; later − earlier)\n")
    rows = []
    for (q, lv), s in w.groupby(["quantity", "level"], sort=False):
        s = s.set_index("contrast")
        rows.append([q, lv, s.unit.iloc[0]] + [f"{f(s.loc[ct].est, 2)} [{f(s.loc[ct].lo, 2)}, {f(s.loc[ct].hi, 2)}]" for ct in ("CN-MCI", "CN-AD", "MCI-AD")])
    print(md(rows, ["Quantity", "Level", "Unit", "CN–MCI", "CN–AD", "MCI–AD"]))


def a2():
    print(f"Source folder: {R}\n")
    a = pd.read_csv(R / "A2_beta_ame.csv")
    print("### AMEs of diagnosis on coverage, percentage points, later − earlier (A2_beta_ame.csv; bootstrap B = 2,000)\n")
    rows = [[r.model, r.terms, r.contrast, f"{f(r.ame_pp, 2)} [{f(r.boot_lo_pp, 2)}, {f(r.boot_hi_pp, 2)}]", f"{r.delta_method_se_pp:.2f}",
             r.boot_failed, r.reading] for r in a.itertuples()]
    print(md(rows, ["Model", "Terms", "Contrast", "AME [95% bootstrap]", "Delta-method SE", "Failed fits", "Reading (frozen rule)"]))
    co = pd.read_csv(R / "A2_beta_ame_controls_only.csv")
    print("\n### Controls-only core, 500 splits (A2_beta_ame_controls_only.csv)\n")
    rows = [[r.model, r.terms, r.contrast, f"{f(r.ame_median_pp, 2)} [{f(r.ame_lo_pp, 2)}, {f(r.ame_hi_pp, 2)}]",
             f"{100*r.share_p_below_05:.1f}%", f"{100*r.share_p_below_05_and_negative:.1f}%", "yes" if r.supported else "no",
             f"{r.core_size_median:.0f}", r.failed] for r in co.itertuples()]
    print(md(rows, ["Model", "Terms", "Contrast", "Median AME [2.5–97.5% over splits]", "Splits p < 0.05", "… and AME < 0", "Supported",
                    "Core size", "Failed"]))
    m = pd.read_csv(R / "A2_mediation.csv")
    print("\n### Mediation (A2_mediation.csv; coverage share × 100 = percentage points for effects; bootstrap B = 5,000)\n")
    eff = ["TE", "NDE", "NIE_joint", "IE_density", "IE_sift2", "TE_lin", "NDE_lin", "NIE_lin", "IE_density_lin", "IE_sift2_lin"]
    for var in m.variant.unique():
        print(f"\nVariant: {var}\n")
        rows = []
        for q in eff + ["proportion_mediated_beta", "proportion_mediated_linear"]:
            cells = [q]
            for ct in ("CN-MCI", "CN-AD", "MCI-AD"):
                r = m[(m.variant == var) & (m.contrast == ct) & (m.quantity == q)].iloc[0]
                sc = 1 if q.startswith("proportion") else 100
                txt = f"{f(sc*r.estimate, 2)} [{f(sc*r.boot_lo, 2)}, {f(sc*r.boot_hi, 2)}]"
                if q.startswith("proportion") and not r.reported:
                    txt = "not reported (TE interval includes 0)"
                cells.append(txt)
            rows.append(cells)
        print(md(rows, ["Quantity (pp; proportion as a ratio)", "CN→MCI", "CN→AD", "MCI→AD"]))
        rows = []
        for q in ("a_density", "a_sift2", "b_density_lin", "b_sift2_lin", "b_density_beta_logit", "b_sift2_beta_logit"):
            cells = [q]
            for ct in ("CN-MCI", "CN-AD", "MCI-AD"):
                r = m[(m.variant == var) & (m.contrast == ct) & (m.quantity == q)].iloc[0]
                cells.append(f"{r.estimate:+.4f} [{r.boot_lo:+.4f}, {r.boot_hi:+.4f}]")
            rows.append(cells)
        print("\nPaths (a: mediator units per contrast; b: per mediator unit, linear = coverage share, beta = logit; b does not depend on the contrast):\n")
        print(md(rows, ["Path", "CN→MCI", "CN→AD", "MCI→AD"]))
    rd = pd.read_csv(R / "A2_mediation_reading.csv")
    print("\n### Mediation reading (A2_mediation_reading.csv)\n")
    print(md([list(r)[1:] for r in rd.itertuples()], list(rd.columns)))
    nl = pd.read_csv(R / "A2_expected_coverage_null.csv")
    print("\n### Expected-coverage null (A2_expected_coverage_null.csv; C2 δ positive = lower in the later group)\n")
    rows = []
    for r in nl.itertuples():
        core = "controls-only" if r.core.startswith("controls") else "pooled 193"
        extra = f"{f(r.delta)} [{f(r.delta_lo)}, {f(r.delta_hi)}]; p<0.05 in {100*r.share_p_below_05:.1f}%; supported {'yes' if r.supported else 'no'}" \
            if core == "controls-only" else f"{f(r.delta)}; p {p(r.p)}, q {p(r.q)}"
        rows.append([core, r.quantity, r.contrast, f"{r.mean_first:.4f}", f"{r.mean_second:.4f}", extra])
    print(md(rows, ["Core", "Quantity", "Contrast", "Mean, earlier group", "Mean, later group", "δ"]))
    nr = pd.read_csv(R / "A2_expected_coverage_reading.csv")
    print("\n### Expected-coverage reading (A2_expected_coverage_reading.csv)\n")
    print(md([list(r)[1:] for r in nr.itertuples()], list(nr.columns)))
    w = pd.read_csv(R / "A2_within_site.csv")
    print("\n### Within site (A2_within_site.csv; percentage points, later − earlier, HC3 95%)\n")
    rows = []
    for lv, s in w.groupby("level", sort=False):
        s = s.set_index("contrast")
        rows.append([lv] + [f"{f(s.loc[ct].est, 2)} [{f(s.loc[ct].lo, 2)}, {f(s.loc[ct].hi, 2)}]; p {p(s.loc[ct].p)}" for ct in ("CN-MCI", "CN-AD", "MCI-AD")])
    print(md(rows, ["Level", "CN–MCI", "CN–AD", "MCI–AD"]))


{"A1": a1, "A2": a2}[AID]()
