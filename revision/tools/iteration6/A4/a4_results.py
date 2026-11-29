"""A4: RESULTS_A4.md from the tables (every number read from a4_tost.py's files; reading rules R1-R7 of SPEC_A4).
  a4_results.py <tables folder> <out .md> [--rehearsal]
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd

ORDER = ["C0", "C1", "C2", "C3", "C4", "C5", "C6", "C7", "C8", "C2site"]
NAME = {"C0": "C0 pooled", "C1": "C1 ADNI-3, unadjusted", "C2": "C2 primary", "C3": "C3 + vendor ComBat", "C4": "C4 propensity-matched",
        "C5": "C5 + MTL volume + WMH", "C6": "C6 consistent edges", "C7": "C7 amyloid-defined groups", "C8": "C8 Siemens only",
        "C2site": "C2 + site fixed effects (within site)"}
M = "−"


def s3(x):
    return f"{x:+.3f}".replace("-", M)


def fb(b):
    """A bound to three decimals, or four where three would round to the margin (0.050) and hide the pass or fail."""
    return f"{b:.4f}" if abs(b - 0.05) < 0.0005 else f"{b:.3f}"


def ci(lo, hi):
    return f"[{s3(lo)}, {s3(hi)}]"


def table(df, cols):
    out = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    out += ["| " + " | ".join(str(v) for v in r) + " |" for r in df]
    return "\n".join(out)


def main() -> int:
    tdir, out = Path(sys.argv[1]), Path(sys.argv[2])
    reh = "--rehearsal" in sys.argv
    sl = pd.read_csv(tdir / "a4_short_long.csv"); a3 = pd.read_csv(tdir / "a4_all_three.csv")
    sch = pd.read_csv(tdir / "a4_schemes.csv"); sp = pd.read_csv(tdir / "a4_slopes.csv"); summ = json.loads((tdir / "a4_summary.json").read_text())
    src = f"`{tdir}/a4_short_long.csv`"
    L = []
    L.append("# Results A4 — equivalence of the short-minus-long difference (TOST) and the equivalence bounds of the length slopes\n")
    if reh:
        L.append("**REHEARSAL ON PERMUTED LABELS — plumbing test, not a result.**\n")
    L.append("Post hoc analysis (requested after the results were seen; the ±0.05 margin was chosen after the 95% intervals were known). "
             "Specification: `tools/iteration6/A4/SPEC_A4.md` (frozen). Labels: diagnosis at the scan. Each row's 90% interval comes from "
             "the same 2,000 bootstrap resamples as its published 95% interval (the engines re-run with their seeds).\n")
    L.append(f"Checks: {summ['intervals_95_reproduced_from_draws']} stored 95% intervals reproduced exactly from the saved draws "
             f"(`a4_summary.json`); the result files of the recomputation are byte-identical to the published run's "
             f"(`recompute_run/check95.json`, and `recompute_check95/check95.json` before the freeze).\n")
    L.append("Definitions: 90% interval = 5th–95th percentile of the draws; bound = max(|lower|, |upper|) of the 90% interval, the smallest "
             "margin at which TOST passes; TOST at ±0.05 passes when the 90% interval lies inside (−0.05, +0.05). Positive difference = "
             "larger effects on short-range edges.\n")
    # ---- canonical rows
    can = sl[sl.canonical].copy()
    for edges, title in (("all", "All edges (Table 3 = C2; Supplementary Table S29)"), ("exception", "Exception edges (Supplementary Table S29)")):
        d = can[can.edges == edges]
        rows = []
        for c in ORDER:
            for r in d[d.condition == c].itertuples():
                rows.append([NAME[c], r.contrast.replace("-", "–"), f"{int(r.n_first)}/{int(r.n_second)}" if pd.notna(r.n_first) else "",
                             r.source, f"{s3(r.estimate)} {ci(r.lo95, r.hi95)}", ci(r.lo90, r.hi90), fb(r.bound),
                             "yes" if r.tost_005 else "not shown"])
        L.append(f"## {title}: short minus long, mean |δ|\n")
        L.append(table(rows, ["Condition", "Contrast", "n", "Draw", "Difference [95% CI]", "90% CI", "Bound", "Within ±0.05"]))
        L.append(f"\nSource: {src}, columns estimate, lo95, hi95, lo90, hi90, bound, tost_005 (rows canonical = True, edges = {edges}).\n")
    # ---- all three
    rows = []
    for r in a3[a3.canonical].itertuples():
        rows.append([NAME.get(r.condition, r.condition), r.edges, r.source, "yes" if r.all_three_tost_005 else "no",
                     f"{fb(r.joint_bound)} ({r.contrast_with_largest_bound.replace('-', '–')})",
                     "yes" if r.signed_all_three_tost_005 else "no", fb(r.signed_joint_bound)])
    L.append("## Equivalent in all three contrasts (intersection–union, each TOST at α = 0.05, no multiplicity correction)\n")
    L.append(table(rows, ["Condition", "Edges", "Draw", "All three within ±0.05", "Joint bound (largest)", "Signed: all three", "Signed joint bound"]))
    L.append(f"\nSource: `{tdir}/a4_all_three.csv`.\n")
    # ---- secondary Phase 1 draws of C0 / C2 all edges
    sec = sl[~sl.canonical]
    if len(sec):
        rows = [[NAME.get(r.condition, r.condition), r.contrast.replace("-", "–"), f"{s3(r.estimate)} {ci(r.lo95, r.hi95)}", ci(r.lo90, r.hi90),
                 fb(r.bound), "yes" if r.tost_005 else "not shown"] for r in sec.itertuples()]
        L.append("## Secondary: Phase 1's own draws of the C0 and C2 all-edge rows (not printed in the paper)\n")
        L.append(table(rows, ["Condition", "Contrast", "Difference [95% CI]", "90% CI", "Bound", "Within ±0.05"]))
        L.append(f"\nSource: {src}, rows canonical = False.\n")
    # ---- signed check
    can = can.assign(diff_r1=can.tost_005 != can.signed_tost_005)
    rows = [[NAME.get(r.condition, r.condition), r.edges, r.contrast.replace("-", "–"), f"{s3(r.signed_estimate)} {ci(r.signed_lo95_from_draws, r.signed_hi95_from_draws)}",
             ci(r.signed_lo90, r.signed_hi90), fb(r.signed_bound), "yes" if r.signed_tost_005 else "not shown",
             "yes" if r.tost_005 else "not shown"] for r in can.itertuples()]
    L.append("## Sign-aligned check (cell e = +δ for FA, −δ for MD, RD, AxD; e > 0 = abnormal in the later group)\n")
    L.append(table(rows, ["Condition", "Edges", "Contrast", "Signed difference [95% CI]", "90% CI", "Bound", "Signed within ±0.05", "|δ| within ±0.05"]))
    L.append(f"\nRows where the two versions differ on R1: {int(can.diff_r1.sum())} "
             + ("(" + "; ".join(f"{NAME.get(r.condition, r.condition)} {r.edges} {r.contrast}" for r in can[can.diff_r1].itertuples()) + ")" if can.diff_r1.any() else "")
             + f". Source: {src}, columns signed_*.\n")
    # ---- schemes
    if len(sch):
        rows = [["primary (P2)", r.scheme, r.contrast.replace("-", "–"), f"{s3(r.estimate)} {ci(r.lo95, r.hi95)}", ci(r.lo90, r.hi90),
                 fb(r.bound), "yes" if r.tost_005 else "not shown"] for r in sch[sch.condition == "C2"].itertuples()]
        L.append("## Secondary: other class boundaries, primary sample (Phase 2 P2's draw)\n")
        L.append(table(rows, ["Sample", "Boundaries", "Contrast", "Difference [95% CI]", "90% CI", "Bound", "Within ±0.05"]))
        L.append(f"\nSource: `{tdir}/a4_schemes.csv`.\n")
    # ---- slopes
    for c in ("P2", "P0", "P2site"):
        d = sp[sp.condition == c]
        if d.empty:
            continue
        rows = [[r.region, r.measure, r.contrast.replace("-", "–"), f"{s3(r.I_delta_estimate)} {ci(r.I_delta_lo95, r.I_delta_hi95)}", f"{r.I_delta_p_perm:.3f}",
                 ci(r.I_delta_lo90, r.I_delta_hi90), f"{r.I_delta_bound:.3f}", f"{s3(r.I_estimate)} {ci(r.I_lo95, r.I_hi95)}", f"{r.I_bound:.3f}"] for r in d.itertuples()]
        lab = {"P2": "primary sample", "P0": "pooled sample (secondary)", "P2site": "primary + site fixed effects (within site, secondary)"}[c]
        L.append(f"## Slopes per doubling of length, {lab}: equivalence bounds (no margin)\n")
        L.append(table(rows, ["Region", "Measure", "Contrast", "Rank-based slope I_δ [95% CI]", "Perm. p", "90% CI", "Bound",
                              "Mean-based slope I [95% CI]", "Bound (I)"]))
        L.append(f"\nSource: `{tdir}/a4_slopes.csv` (condition = {c}); I_δ in units of δ per doubling, I in control SD per doubling; "
                 "positive = larger effects on longer edges.\n")
    # ---- what the frozen reading rules say
    R = ["## What the reading rules say (SPEC_A4 R1–R7)\n"]
    can3 = a3[a3.canonical & (a3.condition != "C2site")]            # across-site sets; the within-site set is R6's
    cm = can[can.condition != "C2site"]
    t3 = can3[(can3.condition == "C2") & (can3.edges == "all")]
    if len(t3):
        t3 = t3.iloc[0]
        R.append(f"- **R1–R2, Table 3 (primary, all edges):** {'equivalent within ±0.05 in all three contrasts' if t3.all_three_tost_005 else 'equivalence at ±0.05 in all three contrasts is not shown'}; "
                 f"joint bound {fb(t3.joint_bound)} (largest in {t3.contrast_with_largest_bound.replace('-', '–')}).")
    for e in ("all", "exception"):
        d = can3[can3.edges == e]
        ok = [NAME.get(c, c) for c in d[d.all_three_tost_005].condition]; no = d[~d.all_three_tost_005]
        R.append(f"- **R2, {e} edges:** all three contrasts within ±0.05 in {len(ok)} of {len(d)} conditions"
                 + (f"; not shown for " + "; ".join(f"{NAME.get(r.condition, r.condition)} (joint bound {fb(r.joint_bound)}, {r.contrast_with_largest_bound.replace('-', '–')})" for r in no.itertuples()) if len(no) else "") + ".")
    fail = cm[~cm.tost_005]
    R.append(f"- **R1, single rows (across site):** {int(cm.tost_005.sum())} of {len(cm)} canonical rows within ±0.05; equivalence not shown for "
             + ("; ".join(f"{NAME.get(r.condition, r.condition)} {r.edges} {r.contrast.replace('-', '–')} (bound {fb(r.bound)})" for r in fail.itertuples()) if len(fail) else "none") + ".")
    if len(sec):
        dis = []; secm = sec[sec.condition != "C2site"]
        for r in secm.itertuples():
            c2 = cm[(cm.condition == r.condition) & (cm.edges == "all") & (cm.contrast == r.contrast)]
            if len(c2) and bool(c2.tost_005.iloc[0]) != bool(r.tost_005):
                dis.append(f"{NAME.get(r.condition, r.condition)} {r.contrast.replace('-', '–')}")
        R.append(f"- **R3:** Phase 1's own draws of the C0 and C2 all-edge rows agree with the canonical rows on R1 in {len(secm) - len(dis)} of {len(secm)} rows"
                 + (f" (differ: {'; '.join(dis)})" if dis else "") + ".")
    R.append("- **R4:** slopes are given bounds only (tables above); no margin and no pass or fail.")
    R.append(f"- **R5:** the sign-aligned statistic differs from the |δ| version on R1 in {int(cm.diff_r1.sum())} of {len(cm)} canonical across-site rows; the main statement is unchanged by it.")
    ws = a3[(a3.condition == "C2site") & a3.canonical]
    if len(ws):
        R.append("- **R6, within site (site fixed effects):** " + "; ".join(f"{r.edges} edges: {'all three within ±0.05' if r.all_three_tost_005 else 'not shown in all three'} (joint bound {fb(r.joint_bound)})" for r in ws.itertuples()) + ".")
    R.append("- **R7:** mean |δ| is biased upward and not smooth near zero (hence the signed check); the masking of opposite-signed cells inside one mean is not addressed by either version.\n")
    L[4:4] = R
    out.write_text("\n".join(L) + "\n")
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
