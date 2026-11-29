"""Writes RESULTS_B2.md from the B2 analysis outputs (tables only; every number with its source file and column). No identifiers.
Usage: b2_results.py <analysis folder> <output .md>"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd

D, OUTMD = Path(sys.argv[1]), Path(sys.argv[2])
S = json.load(open(D / "summary_b2.json")); eff = pd.read_csv(D / "effects_b2.csv"); rho = pd.read_csv(D / "r2_retained_share.csv")
cnt = pd.read_csv(D / "r1_reproduction_counts.csv"); cells = pd.read_csv(D / "r1_reproduction_cells.csv")
sq = pd.read_csv(D / "session_qc_b2.csv") if (D / "session_qc_b2.csv").exists() else None
MEAS = ["FA", "MD", "RD", "AxD"]; CT = ["CN-MCI", "CN-AD", "MCI-AD"]
NETS = ["Visual", "Somatomotor", "DorsalAttention", "Salience_VAN", "Limbic", "Frontoparietal", "DMN", "Subcortical", "Cerebellar"]
f2 = lambda x: "" if pd.isna(x) else f"{x:.2f}"; f3 = lambda x: "" if pd.isna(x) else f"{x:.3f}"
L = []; w = L.append


def table(df, cols, heads=None):
    w("| " + " | ".join(heads or cols) + " |"); w("|" + "---|" * len(cols))
    for _, r in df.iterrows(): w("| " + " | ".join(str(r[c]) for c in cols) + " |")
    w("")


n = S.get("sessions", {}); an = n.get("analysed_by_group", S.get("n", {}))
w("# B2 — tract-segment CSF / partial-volume control: results\n")
w("Post hoc analysis, requested in the internal review after the results were seen; rules fixed in SPEC_B2.md before the run. "
  "Labels: diagnosis at the scan. Each session was re-tracked with the recipe v4 settings at 1,000,000 streamlines, and every streamline "
  "was summarised twice from the same tractogram: (a) over all its points, as the recipe does, and (b) over its points in voxels whose "
  "FAST white-matter fraction exceeds 0.90. Group effects follow Phase 1's condition C2 (primary sample, adjusted for age, sex and education; "
  "Cliff's δ, negative = higher in the later-stage group; Brunner–Munzel; BH over the three contrasts of each network and measure).\n")
w(f"Sessions analysed: {sum(an.values()) if an else ''} (CN {an.get('CN', '')}, MCI {an.get('MCI', '')}, AD {an.get('AD', '')}) of {n.get('n_list', '')} listed; "
  f"failed after retry {n.get('n_failed', 0)}; unfinished at the cutoff {n.get('n_unfinished_at_cutoff', 0)}. "
  "Source: summary_b2.json, sessions.\n")

if sq is not None:
    w("## Processing checks\n")
    q = sq.describe(percentiles=[0.05, 0.5]).T
    rows = []
    for c, lab in [("fa_r", "FA: r with the recipe run's kept map"), ("md_r", "MD: r with the kept map"), ("rd_r", "RD: r with the kept map"), ("ad_r", "AD: r with the kept map"),
                   ("fa_median_abs_diff", "FA: median absolute voxel difference"), ("mask_dice", "DWI mask Dice with the kept mask"),
                   ("fast_dice", "Dice of FAST WM > 0.5 with FA > 0.25"), ("wm09_ml", "WM fraction > 0.90, mL"), ("keep_share_mean", "share of streamline points kept (mean)"),
                   ("no_kept_point", "share of streamlines without a kept point"), ("csf_mean", "mean CSF fraction along streamlines"),
                   ("b_edge_share_of_a", "share of (a) edges with a (b) value"), ("density_154", "edge density, 154 nodes, 1M streamlines")]:
        if c in q.index: rows.append(dict(check=lab, median=f3(q.loc[c, "50%"]), p5=f3(q.loc[c, "5%"]), min=f3(q.loc[c, "min"]), max=f3(q.loc[c, "max"])))
    table(pd.DataFrame(rows), ["check", "median", "p5", "min", "max"], ["Check (per session)", "Median", "5th pct", "Min", "Max"])
    w("Source: session_qc_b2.csv (columns fa_r ... density_154). The pre-eddy inputs (noise map, acquisition record, eddy inputs) equal the recipe run's in "
      "every analysed session (the session stops otherwise). Eddy has no fixed seed in the recipe, so the re-derived tensor maps agree closely but not exactly.\n")

w("## R1 — does (a) reproduce the paper's network effects?\n")
r1 = S["R1"]
cnt["pair"] = cnt.n_sig_a.astype(str) + " / " + cnt.n_sig_paper.astype(str)
pv = cnt.pivot(index="measure", columns="contrast", values="pair").reindex(index=MEAS, columns=CT).reset_index()
table(pv, ["measure"] + CT, ["Measure", "CN–MCI: (a) / paper", "CN–AD: (a) / paper", "MCI–AD: (a) / paper"])
w(f"Networks with q < 0.05 out of 9. Source: r1_reproduction_counts.csv (n_sig_a, n_sig_paper). Over the 108 cells: sign of δ agrees in every cell the paper "
  f"finds at q < 0.05: {'yes' if r1['sign_agrees_in_all_paper_sig'] else 'no'}; largest count difference {r1['max_count_diff']}; median |δ(a) − δ(paper)| "
  f"{r1['median_abs_delta_diff']:.3f}; Pearson r of δ {r1['r_delta']:.3f} (r1_reproduction_cells.csv, delta, delta_paper). "
  f"Reading rule R1: (a) {'reproduces' if r1['reproduces'] else 'does not reproduce'} the paper's network effects.\n")

w("## R2 — effects under white-matter-restricted sampling (b) against (a)\n")
ra = rho[rho.reference == "a"].copy()
e = eff[eff.kind == "WB"]
med = lambda t, m, c: e[(e.variant == t) & (e.measure == m) & (e.contrast == c)].delta.median()
ra["d_a"] = [f2(med("a", m, c)) for m, c in zip(ra.measure, ra.contrast)]; ra["d_b"] = [f2(med("b", m, c)) for m, c in zip(ra.measure, ra.contrast)]
ra["rho_ci"] = [("" if pd.isna(r) else f"{r:.2f} ({lo:.2f} to {hi:.2f})") for r, lo, hi in zip(ra.rho, ra.lo, ra.hi)]
table(ra, ["measure", "contrast", "n_sig_ref", "n_sig_b", "d_a", "d_b", "rho_ci", "reading"],
      ["Measure", "Contrast", "Networks q < .05, (a)", "Networks q < .05, (b)", "Median δ (a)", "Median δ (b)", "ρ (95% CI)", "Reading (rule R2)"])
w("ρ = Σ sign(δa)·δb / Σ sign(δa)·δa over the networks significant under (a); 2,000 paired within-group bootstrap resamples of the adjusted values, seed 20261118. "
  "Source: r2_retained_share.csv (reference = a: n_sig_ref, n_sig_b, rho, lo, hi, reading); median δ over the 9 networks from effects_b2.csv (variant a / b, delta).\n")
extra = ra[ra.sig_b_outside_ref.notna() & (ra.sig_b_outside_ref.astype(str) != "nan") & (ra.sig_b_outside_ref.astype(str) != "")]
if len(extra): w("Networks reaching q < 0.05 under (b) but not under (a): " + "; ".join(f"{r.measure} {r.contrast}: {r.sig_b_outside_ref}" for r in extra.itertuples()) + ".\n")

w("### Per network: δ under (a) and (b)\n")
for m in MEAS:
    rows = []
    for net in NETS:
        r = dict(network=net)
        for c in CT:
            x = e[(e.measure == m) & (e.contrast == c) & (e.network == net)].set_index("variant")
            sa = "*" if x.loc["a", "q"] < 0.05 else ""; sb = "*" if x.loc["b", "q"] < 0.05 else ""
            r[c] = f"{x.loc['a', 'delta']:.2f}{sa} / {x.loc['b', 'delta']:.2f}{sb}"
        rows.append(r)
    w(f"**{m}** (δ (a) / δ (b); * q < 0.05)\n"); table(pd.DataFrame(rows), ["network"] + CT, ["Network", "CN–MCI", "CN–AD", "MCI–AD"])
w("Source: effects_b2.csv (variant, feature WB|network|measure, contrast, delta, q).\n")

w("## R3 — paired difference d = (b) − (a)\n")
d = e[e.variant == "d"]; sig = d[d.q < 0.05]
if len(sig):
    rows = [dict(measure=r.measure, network=r.network, contrast=r.contrast, delta=f2(r.delta), q=f3(r.q)) for r in sig.itertuples()]
    w(f"{len(sig)} of {len(d)} cells reach q < 0.05:\n"); table(pd.DataFrame(rows), ["measure", "network", "contrast", "delta", "q"], ["Measure", "Network", "Contrast", "δ of d", "q"])
    w("A negative δ of d means the restriction changes the value more upwards (or less downwards) in the later-stage group. Source: effects_b2.csv (variant d).\n")
else: w(f"No cell of d reaches q < 0.05 (0 of {len(d)}). Source: effects_b2.csv (variant d).\n")
cd = d.groupby(["measure", "contrast"]).apply(lambda x: int((x.q < 0.05).sum())).unstack().reindex(index=MEAS, columns=CT).reset_index()
table(cd, ["measure"] + CT, ["Measure (networks with q < .05 for d)", "CN–MCI", "CN–AD", "MCI–AD"])

w("## Sensitivity — reference sampled without interpolation (a_nn)\n")
rn = rho[rho.reference == "a_nn"].copy(); rn["rho_ci"] = [("" if pd.isna(r) else f"{r:.2f} ({lo:.2f} to {hi:.2f})") for r, lo, hi in zip(rn.rho, rn.lo, rn.hi)]
table(rn, ["measure", "contrast", "n_sig_ref", "n_sig_b", "rho_ci", "reading"], ["Measure", "Contrast", "Networks q < .05, (a_nn)", "Networks q < .05, (b)", "ρ (95% CI)", "Reading"])
w("Source: r2_retained_share.csv (reference = a_nn). Secondary: (b) and its reference both without interpolation.\n")

w("## Share of points kept, by group (descriptive)\n")
k = e[e.variant == "keep"]
gm = S.get("group_means_raw", {}).get("keep", {}).get("keep", {})
if gm: w(f"Mean network keep share: CN {gm.get('CN', float('nan')):.3f}, MCI {gm.get('MCI', float('nan')):.3f}, AD {gm.get('AD', float('nan')):.3f} (summary_b2.json, group_means_raw.keep).\n")
ck = k.groupby("contrast").apply(lambda x: f"{int((x.q < 0.05).sum())} of {len(x)}; median δ {x.delta.median():.2f}").reindex(CT)
w("C2 effects on the network keep share: " + "; ".join(f"{c}: {v}" for c, v in ck.items()) + " (effects_b2.csv, variant keep).\n")

w("## What the reading rule says\n")
w("- R1: " + ("(a) reproduces the paper's network effects." if r1["reproduces"] else "(a) does not reproduce the paper's network effects by the rule; B2 is read as the within-tractogram comparison only."))
for r in ra.itertuples(): w(f"- R2, {r.measure} {r.contrast}: {r.reading}.")
w(f"- R3: {len(sig)} of {len(d)} network cells show a group difference in d at q < 0.05.")
OUTMD.write_text("\n".join(L) + "\n"); print("wrote", OUTMD)
