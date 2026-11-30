"""Transcription check: the numbers printed in RESULTS_A3.md / RESULTS_A4.md table rows, against this check's own values.

Every table row of the two results files is parsed (cells as printed: signs, three decimals); the own value for the same row is
formatted the same way and compared. Writes out/text_check.json with every mismatch.
"""
import re
import chk_common as K
import numpy as np, pandas as pd

T6 = K.Path("/home/ec2-user/exp/docs/iit_dipanjan/tools/iteration6")
RL = {"MNI distance (paper)": "MNI", "streamline, per participant": "PP", "streamline, fixed from controls": "CTRL"}
CT = {"CN–MCI": "CN-MCI", "CN–AD": "CN-AD", "MCI–AD": "MCI-AD"}


def f3(x, sign=True):
    s = f"{x:+.3f}" if sign else f"{x:.3f}"
    return s.replace("-", "−")


def ci(lo, hi):
    return f"[{f3(lo)}, {f3(hi)}]"


def rows_of(md, header_start):
    lines = md.splitlines(); out = []
    for k, l in enumerate(lines):
        if l.startswith(header_start):
            for l2 in lines[k + 2:]:
                if not l2.startswith("|"):
                    break
                out.append([c.strip() for c in l2.strip().strip("|").split("|")])
            break
    return out


bad = []
A3 = (T6 / "A3/RESULTS_A3.md").read_text()
own = K.rcsv(K.OUT / "a3_table_own.csv")
n = 0
for c in rows_of(A3, "| Edges | Ruler | Contrast | Cells"):
    edges = "all" if c[0].startswith("all") else "exception"
    r = own[(own.ruler == RL[c[1]]) & (own.edges == edges) & (own.contrast == CT[c[2]])].iloc[0]
    exp = [str(int(r.n_cells)), f3(r.sr_mean, False), f3(r.lr_mean, False), f"{f3(r.estimate)} {ci(r.lo95, r.hi95)}", r.category,
           ci(r.lo90, r.hi90), f3(r.bound, False), "yes" if r.tost else "not shown", str(int(r.sr_gt_lr))]
    n += 1
    if c[3:] != exp:
        bad.append(dict(table="A3 short-long", row=" ".join(c[:3]), printed=c[3:], own=exp))
sl = K.rcsv(K.OUT / "a3_slopes_own.csv")
for c in rows_of(A3, "| Ruler | Region | Measure | Contrast | I_δ"):
    r = sl[(sl.ruler == RL[c[0]]) & (sl.region == c[1]) & (sl.measure == c[2]) & (sl.contrast == CT[c[3]])].iloc[0]
    fp = lambda p: f"{p:.3f}" if p >= 0.001 else f"{p:.1e}"
    exp = [f"{f3(r.I_delta)} {ci(r.lo95, r.hi95)}", fp(r.p), fp(r.q), ci(r.lo90, r.hi90), f3(r.bound, False)]
    n += 1
    if c[4:9] != exp:
        bad.append(dict(table="A3 slopes", row=" ".join(c[:4]), printed=c[4:9], own=exp))
# A3 coverage table
P3 = K.rcsv(K.OUT / "p3_rows.csv")
for c in rows_of(A3, "| Ruler | Contrast | Core | Own-ruler"):
    r_ = RL[c[0]]; ct = CT[c[1]]
    a = P3[(P3.ruler == r_) & (P3.contrast == ct)]
    c2 = a[a.what == "coverage C2 (P0 core)"].iloc[0]; hb = a[a.what == "held-out CN (P2), engine stream"].iloc[0]
    ff = a[a.what == "+ density + total weight, Phase 3 F (P2 core)"].iloc[0]
    fp = lambda p: f"{p:.3f}" if p >= 0.001 else f"{p:.1e}"
    exp = [f3(c2.delta), fp(c2.p), fp(c2.q), f"{f3(hb.delta)} {ci(hb.lo, hb.hi)}", f"{hb.share_p05:.3f}", f"{f3(ff.delta)} (p {fp(ff.p)})"]
    got = [c[4], c[5], c[6], c[8], c[9], c[10]]
    n += 1
    if got != exp:
        bad.append(dict(table="A3 coverage", row=" ".join(c[:2]), printed=got, own=exp))
# A3 reclassification summary
S = K.rcsv(K.OUT / "reclass_summary_cache.csv")
names = {"MNI-short edges with own streamline length > 85.1 mm": "mni_short_pp_over_mni_long_boundary",
         "MNI-short edges long by the per-participant ruler": "mni_short_pp_long",
         "MNI-short edges with control-median length > 85.1 mm": "mni_short_ctrl_over_mni_long_boundary",
         "MNI-short edges long by the fixed-from-controls ruler": "mni_short_ctrl_long",
         "MNI-long edges short by the per-participant ruler": "mni_long_pp_short", "MNI-long edges short by the fixed ruler": "mni_long_ctrl_short",
         "edges keeping their class, MNI vs per participant": "same_class_mni_pp", "edges keeping their class, MNI vs fixed": "same_class_mni_ctrl",
         "edges keeping their class, per participant vs fixed": "same_class_pp_ctrl", "short-class Jaccard, MNI–per participant": "jaccard_sr_mni_pp",
         "long-class Jaccard, MNI–per participant": "jaccard_lr_mni_pp", "short-class Jaccard, MNI–fixed": "jaccard_sr_mni_ctrl",
         "long-class Jaccard, MNI–fixed": "jaccard_lr_mni_ctrl", "short-class Jaccard, per participant–fixed": "jaccard_sr_pp_ctrl",
         "long-class Jaccard, per participant–fixed": "jaccard_lr_pp_ctrl", "present edges without a length under the fixed ruler": "ctrl_no_length_share",
         "≥ 5 streamlines: MNI-short edges long by the per-participant ruler": "mincount_mni_short_pp_long",
         "≥ 5 streamlines: MNI-short edges with own length > 85.1 mm": "mincount_mni_short_pp_over_mni_long_boundary"}
for c in rows_of(A3, "| Per-participant share"):
    k = names[c[0]]
    exp = []
    for gname in ("all", "CN", "MCI", "AD"):
        r = S[(S["sample"] == "primary") & (S.group == gname)].iloc[0]
        exp.append(f"{r[k + '_mean']:.3f} ({r[k + '_sd']:.3f})")
    exp.append(f"{S[(S['sample'] == 'pooled') & (S.group == 'all')].iloc[0][k + '_mean']:.3f}")
    n += 1
    if c[1:] != exp:
        bad.append(dict(table="A3 reclassification", row=c[0], printed=c[1:], own=exp))
G = K.rcsv(K.OUT / "reclass_group_tests_cache.csv")
inv = {v: k for k, v in names.items()}
for c in rows_of(A3, "| Quantity | Contrast | δ | p | q |"):
    k = names[c[0]]
    r = G[(G.quantity == k) & (G.contrast == CT[c[1]])].iloc[0]
    fp = lambda p: "" if not np.isfinite(p) else (f"{p:.3f}" if p >= 0.001 else f"{p:.1e}")
    exp = [f3(r.delta) if np.isfinite(r.delta) else "", fp(r.p), fp(r.q)]
    n += 1
    if c[2:] != exp:
        bad.append(dict(table="A3 group tests", row=" ".join(c[:2]), printed=c[2:], own=exp))

# A4 tables
A4 = (T6 / "A4/RESULTS_A4.md").read_text()
R = K.rcsv(K.OUT / "a4_rows_MNI_A4.csv")
LAB = {"C0 pooled": "C0", "C1 ADNI-3, unadjusted": "C1", "C2 primary": "C2", "C3 + vendor ComBat": "C3", "C4 propensity-matched": "C4",
       "C5 + MTL volume + WMH": "C5", "C6 consistent edges": "C6", "C7 amyloid-defined groups": "C7", "C8 Siemens only": "C8",
       "C2 + site fixed effects (within site)": "C2site"}
for hdr, edges in (("| Condition | Contrast | n | Draw | Difference", None),):
    pass
lines = A4.splitlines()
blocks = [k for k, l in enumerate(lines) if l.startswith("| Condition | Contrast | n | Draw | Difference")]
for b, edges in zip(blocks, ("all", "exception")):
    for l in lines[b + 2:]:
        if not l.startswith("|"):
            break
        c = [x.strip() for x in l.strip().strip("|").split("|")]
        src = "Phase 2 draw" if c[3] == "Phase 2 draw" else "Phase 1 draw"
        sel = R[(R.condition == LAB[c[0]]) & (R.edges == edges) & (R.contrast == CT[c[1]]) & (R.source == src)]
        sel = sel[sel.scheme.fillna("Quartiles").str.startswith("Quartiles")] if "scheme" in sel else sel
        r = sel.iloc[0]
        exp = [f"{f3(r.estimate)} {ci(r.lo95, r.hi95)}", ci(r.lo90, r.hi90), f3(r.bound, False), "yes" if r.tost else "not shown"]
        n += 1
        if c[4:] != exp:
            bad.append(dict(table=f"A4 {edges}", row=" ".join(c[:2]), printed=c[4:], own=exp))
SL4 = K.rcsv(K.OUT / "a4_slopes_MNI_A4.csv")
blocks = [k for k, l in enumerate(lines) if l.startswith("| Region | Measure | Contrast | Rank-based slope")]
for b, cond in zip(blocks, ("P2", "P0", "P2site")):
    for l in lines[b + 2:]:
        if not l.startswith("|"):
            break
        c = [x.strip() for x in l.strip().strip("|").split("|")]
        r = SL4[(SL4.condition == cond) & (SL4.region == c[0]) & (SL4.measure == c[1]) & (SL4.contrast == CT[c[2]])].iloc[0]
        exp = [f"{f3(r.I_delta)} {ci(r.I_delta_lo95_stored, r.I_delta_hi95_stored)}", f"{r.I_delta_p:.3f}", ci(r.I_delta_lo90, r.I_delta_hi90),
               f3(r.I_delta_bound, False), f"{f3(r.I)} {ci(r.I_lo95_stored, r.I_hi95_stored)}", f3(r.I_bound, False)]
        n += 1
        if c[3:] != exp:
            bad.append(dict(table=f"A4 slopes {cond}", row=" ".join(c[:3]), printed=c[3:], own=exp))
K.dump(dict(rows_checked=n, mismatches=len(bad), detail=bad), "text_check.json")
print(n, "rows checked;", len(bad), "mismatches")
for b_ in bad[:40]:
    print(b_)

# ---- A4: sets, signed check, other cut-offs, secondary Phase 1 rows
bad2, n2 = [], 0
SETS = K.rcsv(K.OUT / "a4_sets_MNI_A4.csv")
for c in rows_of(A4, "| Condition | Edges | Draw | All three"):
    r = SETS[(SETS.condition == LAB[c[0]]) & (SETS.edges == c[1]) & (SETS.source == c[2])]
    if not len(r):
        bad2.append(dict(table="A4 sets", row=" ".join(c[:3]), printed=c[3:], own="no such canonical set")); continue
    r = r.iloc[0]
    exp = ["yes" if r.all_three else "no", f"{r.joint_bound:.3f} ({r.largest.replace('-', '–')})", "yes" if r.signed_all_three else "no",
           f"{r.signed_joint_bound:.3f}"]
    n2 += 1
    if c[3:] != exp:
        bad2.append(dict(table="A4 sets", row=" ".join(c[:3]), printed=c[3:], own=exp))
for c in rows_of(A4, "| Condition | Edges | Contrast | Signed difference"):
    sel = R[(R.condition == LAB[c[0]]) & (R.edges == c[1]) & (R.contrast == CT[c[2]]) & R.canonical]
    sel = sel[sel.scheme.fillna("Quartiles").str.startswith("Quartiles")]
    sel = sel[~((sel.source == "Phase 1 draw") & sel.condition.isin(["C0", "C2", "C2site"]) & (sel.edges == "all"))]
    r = sel.iloc[0]
    b = f"{r.signed_bound:.3f}" if round(r.signed_bound, 3) != 0.05 else f"{r.signed_bound:.4f}"
    exp = [f"{f3(r.signed_estimate)} {ci(r.signed_lo95, r.signed_hi95)}", ci(r.signed_lo90, r.signed_hi90), b,
           "yes" if r.signed_tost else "not shown", "yes" if r.tost else "not shown"]
    n2 += 1
    if c[3:] != exp:
        bad2.append(dict(table="A4 signed", row=" ".join(c[:3]), printed=c[3:], own=exp))
for c in rows_of(A4, "| Sample | Boundaries | Contrast | Difference"):
    sch = {"Terciles": "Terciles", "Quintiles": "Quintiles", "Fixed 70 / 140 mm": "Fixed 70 / 140 mm"}[c[1]]
    r = R[(R.condition == "C2") & (R.scheme == sch) & (R.contrast == CT[c[2]])].iloc[0]
    exp = [f"{f3(r.estimate)} {ci(r.lo95, r.hi95)}", ci(r.lo90, r.hi90), f3(r.bound, False), "yes" if r.tost else "not shown"]
    n2 += 1
    if c[3:] != exp:
        bad2.append(dict(table="A4 schemes", row=" ".join(c[:3]), printed=c[3:], own=exp))
for c in rows_of(A4, "| Condition | Contrast | Difference [95% CI] | 90% CI"):
    r = R[(R.condition == LAB[c[0]]) & (R.edges == "all") & (R.contrast == CT[c[1]]) & (R.source == "Phase 1 draw")].iloc[0]
    exp = [f"{f3(r.estimate)} {ci(r.lo95, r.hi95)}", ci(r.lo90, r.hi90), f3(r.bound, False), "yes" if r.tost else "not shown"]
    n2 += 1
    if c[2:] != exp:
        bad2.append(dict(table="A4 secondary Phase 1", row=" ".join(c[:2]), printed=c[2:], own=exp))
K.dump(dict(rows_checked=n + n2, mismatches=len(bad) + len(bad2), detail=bad + bad2), "text_check.json")
print(n2, "more rows checked;", len(bad2), "mismatches")
for b_ in bad2[:40]:
    print(b_)
