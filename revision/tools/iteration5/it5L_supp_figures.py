"""Iteration 5 'latest' (11 Nov 2026): Supplementary Figs. S3, S4, S7 and S8 and the DKT shares table, plus Figure P5-1 of the Phase 5
report. A COPY of it5_supp_figures.py, which is left unchanged (it drew the rc3 figures of Supplementary_Information_v8 and of the
Phase 5 report in iteration5_docs/phase7). Run ONLY through the latest run script, which points chain.P(7) at the new folder
act10m_r2/iteration5_latest/figures/phase7 (nothing of the rc3 folders is touched):
    tools/iteration5/run_it5L_docs.sh it5L_supp_figures.py it5L_fig_<n>
Changes (the user's decisions of 10 Nov, tools/iteration5/BRIEF_latest.md; audit_supp_p6 rows S-14, S-15, S-16; audit_phase1to5 P5-041):
  - The earlier-analysis (n = 530) series are dropped from the Supplementary figures, by extension of the decision to drop the n = 530
    comparisons from the Supplementary: Fig. S3 without the dashed line and its key entry, Fig. S4 with the two recipe-v4 series only
    (primary P2, pooled P0), Fig. S7 without the black diamonds. Fig. S8 is drawn exactly as before.
  - Figure P5-1 of the Phase 5 report (the key effects under each variant) is drawn separately, WITH the published n = 530 values as
    black diamonds, labelled 'published claim tested' (the reference of Phase 5's 'holds k/n'; CANONICAL.md (e)5); the rc3 report used
    Fig. S7, whose key called them 'earlier analysis' (P5-041).
  - New file names: fig_s3_key_effects_it5L.png, fig_s4_length_slopes_it5L.png, fig_s7_key_effects_it5L.png, fig_s8_slopes_dkt_it5L.png,
    fig_p5_key_effects_it5L.png, dkt_network_shares_it5L_<map mtime>.csv (the shares Supplementary Table S38 and Phase 5 Appendix C
    print), all in chain.P(7).
  - The published reference (U/phase1, IIT_P1_COMPARE) is read only for Figure P5-1; U/phase2 (IIT_P2_COMPARE) is no longer read.
  - Round 2 (final verification HA-06, 11 Nov): Fig. S5 (the chain's Figure P3-2, scan/phase3/fig_p3_controls_only.png) redrawn from the
    same data and code as fig_s5_controls_only_it5L.png, with an x-axis that leaves the red zero line visible; the drawn split counts and
    medians are asserted against B_controls_only_split. Figures are never overwritten: an existing file must be byte-identical to its
    redraw (then kept), else the run stops.
Notes of it5_supp_figures.py follow (history).

Iteration 5 copy of tools/iteration4/it4_supp_figures.py: the same figures drawn from the Phases 1-5 re-run on labels at scan
(ADNI diagnosis at the diffusion scan, decision 'A', 9 Nov 2026). Run through tools/iteration5/run_it5_chain.sh, so chain.P(1),
chain.P(2), chain.P(5) are act10m_r2/phase1to5_dxscan/scan/phase1, phase2, phase5 and chain.P(7) is the new folder
act10m_r2/iteration5_docs/phase7. Changes from the iteration-4 file (nothing else):
  - every figure is written as fig_s<k>_<name>_it5.png (iteration 4 wrote _it4.png into its own phase7, which stays untouched);
  - the DKT shares table is written as dkt_network_shares_it5_<map mtime>.csv into the new phase7.
Direct paths (audited): U/phase1, U/phase2 (IIT_P1_COMPARE / IIT_P2_COMPARE) = the earlier, published analysis (mixed-route
connectomes, n = 530): kept, it is the reference line of S3, S4, S7. In dkt_shares(): /data/derivatives/connectomes_uniform_v3,
/data/derivatives/qc/analysis_cohort_uniform and U/phase1_uniform/covariates.csv are the inputs of the 25 Oct run of
tools/phase5/p5_dkt_map.py that made the DKT region -> network map (60 enrolment-CN participants of the earlier rebuild): kept,
because the map is a fixed anatomical input of iteration 4 that was not re-run on labels at scan (COMPARISON.md section 1;
documented exception of the independent check); the recomputation only reproduces the map's stored shares (checked).

Iteration 4 docstring follows.
Iteration 4 — Supplementary Figs. S3, S4, S7 and S8 redrawn with current wording, from a chain root; plus the per-network
voxel shares of the DKT regions that Supplementary Table S38 prints.

The chain draws these figures itself, with legends worded for the earlier analysis:
  S3  phase1/fig_p1_key_effects.png   notebooks/phase1_confound_control.ipynb, Section 7 (tools/phase1/build_phase1_notebook.py)
  S4  phase2/fig_p2_length_slopes.png tools/phase2/p2_tables_figs.py, Figure P2-3; its legend calls recipe v4 'rebuilt connectomes'
      and the earlier analysis 'published', and its legend markers take their fill from the significance of the first row.
  S7  phase5/fig_p5_key_effects.png   tools/phase5/p5_tables_figs.py, Figure P5-1; its legend also leaves out the two weight
      variants of the exception rule that it draws (green: streamline-count weights; purple: FA weights), because it labels a
      series only in the first row, where those two are not drawn.
  S8  phase5/fig_p5_slopes_dkt.png    tools/phase5/p5_tables_figs.py, Figure P5-2; its legend markers take their fill from the
      first row (AAL3 open, DKT filled) and the legend box covers part of a DKT interval.
This file copies their plotting logic (layout, markers, colours, filled = significant / open = not significant, axis labels) and
reads the same CSVs. Only the wording changes, and the legends of S4 and S8 use colour-only handles placed below the panels.
S3 and S7 use the effect labels of Supplementary Table S27 (SR/LR = short/long range, exc = EDR-exception edges).
No chain file is imported or changed.

S38: the DKT region -> network map (chain.dkt_map()) stores, for each region, only the share of its LARGEST-overlap network,
also for the 12 regions that take the network of the same AAL3 structure instead. To print the share of the listed network,
the voxel counts are recomputed once with the rule of tools/phase5/p5_dkt_map.py on the same 60 control participants, checked
against the map (every stored share and every overlap-labelled network must be reproduced), and cached in phase7 under a name
that carries the map's modification time. About 25 s the first time, nothing afterwards.

Reads   phase1/effects_long.csv and condition_notes.json (conditions C0-C8 for S3; C2 for S7),
        phase2/tables/interaction_uniform_v3.csv (P2, P0) and notes_uniform_v3.json (S4, S8),
        phase5/{dkt,aal3_count,aal3_fa}/phase1/effects_long.csv (C2), phase5/dkt/phase2/results/interaction_uniform_v3_dkt_P2.csv,
        the earlier analysis (IIT_P1_COMPARE / IIT_P2_COMPARE, mixed-route connectomes): phase1/effects_long.csv (C0),
        condition_notes.json (its n), phase2/tables/interaction_published.csv (P2, P0) and notes_published.json.
Writes  phase7/fig_s3_key_effects_it4.png, fig_s4_length_slopes_it4.png, fig_s7_key_effects_it4.png, fig_s8_slopes_dkt_it4.png
        (300 dpi) and phase7/dkt_network_shares_it4_<map mtime>.csv. Nothing outside phase7.
Run: tools/iteration4/run_it4.sh it4_supp_figures.py <version> [main root] [flagged-out root]"""
import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import iit_chain as chain; chain.boot()
import json, os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

U = Path("/home/ec2-user/exp/docs/iit_dipanjan")
P1, P2, P5, O = chain.P(1), chain.P(2), chain.P(5), chain.P(7)
P3 = chain.P(3)                                               # latest (round 2): Fig. S5 is redrawn here from Phase 3's results
CMP = Path(os.environ.get("IIT_P1_COMPARE", U / "phase1"))   # earlier analysis; the chain sets this to U/phase1, which p5 reads directly
MAIN = ["C0", "C1", "C2", "C3", "C4", "C5", "C6", "C7", "C8"]
STALE = {"C0 Pooled, rebuilt connectomes": "C0 Pooled (all phases, unadjusted)"}   # the one condition label worded for the old rebuild
AGREED = {"C0": "Pooled (all phases, unadjusted)", "C1": "ADNI-3", "C2": "ADNI-3 + age, sex, education", "C3": "+ vendor ComBat",
          "C4": "Propensity-matched", "C5": "+ MTL volume + WMH", "C6": "Consistent edges", "C7": "Amyloid-defined groups",
          "C8": "Siemens only"}
PL = chain.sample_label()

# the published claim tested (the original manuscript's pooled analysis, n = 530): read only for Figure P5-1 of the Phase 5 report
n0 = next(v for k, v in json.load(open(CMP / "condition_notes.json")).items() if k.startswith("C0 ") and k.endswith(" n"))
PUBLISHED = f"published claim tested (original manuscript, pooled n = {sum(n0.values())})"
earlier = pd.read_csv(CMP / "effects_long.csv"); earlier = earlier[earlier.condition.str.split().str[0] == "C0"]

# ---------------- S3 data: conditions as the chain names them (a condition without estimates keeps its row, as in the notebook)
eff = pd.read_csv(P1 / "effects_long.csv")
TAG = {c.split()[0]: c for c in dict.fromkeys(eff.condition)}
for k in json.load(open(P1 / "condition_notes.json")):
    if k.endswith(" n"): TAG.setdefault(k.split()[0], k[:-2])
conds = [TAG[c] for c in MAIN]
labels = [STALE.get(lab, lab) for lab in (f"{c.split()[0]} {c.split(' ', 1)[1]}" for c in conds)]
left = [lab for lab in labels if any(w in lab.lower() for w in ("rebuilt", "published", "530"))]
if left:
    raise SystemExit(f"S3: condition labels still carry the earlier wording: {left}")
for lab in labels:
    c, d = lab.split(" ", 1)
    if AGREED[c] != d: print(f"NOTE S3: condition label from the data {lab!r} differs from the agreed wording {AGREED[c]!r}")

# one label set for the leading effects, as in Supplementary Table S27 (SR/LR = short/long range; exc = EDR-exception edges)
KEY = [("Limbic AxD, CN–MCI", "WB|Limbic|AxD", "CN-MCI"), ("Salience AxD, CN–MCI", "WB|Salience_VAN|AxD", "CN-MCI"),
       ("Limbic AxD, CN–AD", "WB|Limbic|AxD", "CN-AD"), ("DMN FA, MCI–AD", "WB|DMN|FA", "MCI-AD"),
       ("Limbic LR-MD, CN–MCI", "TR|Limbic|LR-MD", "CN-MCI"), ("Limbic SR-AxD, CN–AD", "TR|Limbic|SR-AxD", "CN-AD"),
       ("Limbic SR-AxD, MCI–AD", "TR|Limbic|SR-AxD", "MCI-AD"), ("Limbic LRexc-MD, CN–MCI", "EX|Limbic|LRexc-MD", "CN-MCI"),
       ("DMN SRexc-RD, CN–AD", "EX|DMN|SRexc-RD", "CN-AD"), ("Frontoparietal SRexc-AxD, MCI–AD", "EX|Frontoparietal|SRexc-AxD", "MCI-AD"),
       ("Core coverage, CN–MCI", "COV|core|coverage", "CN-MCI"), ("Core coverage, CN–AD", "COV|core|coverage", "CN-AD"),
       ("Core coverage, MCI–AD", "COV|core|coverage", "MCI-AD")]
KEY1 = KEY5 = KEY

# ---------------- S7 data: primary analysis (C2) under each variant, as p5_tables_figs.py
VAR = {"aal3": ("Recipe v4, AAL3 (main analysis)", P1), "dkt": ("DKT parcellation", P5 / "dkt/phase1"),
       "count": ("Streamline-count weights", P5 / "aal3_count/phase1"), "fa": ("FA weights", P5 / "aal3_fa/phase1")}
EFF = {k: pd.read_csv(v[1] / "effects_long.csv").assign(c=lambda d: d.condition.str.split().str[0]) for k, v in VAR.items()}
COL = {"aal3": "#2563eb", "dkt": "#ea580c", "count": "#16a34a", "fa": "#9333ea"}

# ---------------- S4 data: Phase 2 length slopes, recipe v4 P2 and P0 beside the earlier analysis's P2 and P0 (p2_tables_figs.py)
CT = ["CN-MCI", "CN-AD", "MCI-AD"]; MEAS = ["MD", "AxD", "RD", "FA"]
ITX = pd.read_csv(P2 / "tables/interaction_uniform_v3.csv").query("condition in ['P0', 'P2']")
TAB4 = ["P2", "P0"]                                   # latest: the earlier analysis's two series are not drawn
COL4 = {"P2": "#2563eb", "P0": "#6b7280"}
LAB4 = {"P2": f"Primary sample ({PL} after QC, adjusted for age, sex and education)", "P0": "Pooled sample (all phases, unadjusted)"}
# S8: AAL3 against DKT, primary analysis (p5_tables_figs.py, Figure P5-2)
IA = pd.read_csv(P2 / "tables/interaction_uniform_v3.csv").query("condition == 'P2'")
IDK = pd.read_csv(P5 / "dkt/phase2/results/interaction_uniform_v3_dkt_P2.csv")


def get(df, c, f, ct):
    r = df[(df.c == c) & (df.feature == f) & (df.contrast == ct)]
    return (float(r.delta.iloc[0]), float(r.q.iloc[0])) if len(r) else (np.nan, np.nan)


def fig_s3(labels):
    """Figure P1-1 of the Phase 1 notebook: one panel per effect, one row per condition (latest: no earlier-analysis line)."""
    fig, axes = plt.subplots(4, 4, figsize=(15, 13), sharex=True); axes = axes.ravel()
    for ax, (lab, feat, ct) in zip(axes, KEY1):
        vals = [eff[(eff.condition == c) & (eff.feature == feat) & (eff.contrast == ct)] for c in conds]
        y = np.arange(len(conds))[::-1]
        for yi, c, v in zip(y, conds, vals):
            if not len(v): continue
            dlt, q = v.delta.iloc[0], v.q.iloc[0]; col = "#2563eb" if c.startswith("C2") else ("#111827" if c.startswith("C0") else "#6b7280")
            ax.plot([0, dlt], [yi, yi], color=col, lw=2 if c[:2] in ("C0", "C2") else 1.2, alpha=0.8)
            ax.scatter([dlt], [yi], s=46, color=col if q < 0.05 else "white", edgecolors=col, linewidths=1.4, zorder=3)
        ax.axvline(0, color="#9ca3af", lw=0.8)
        for yi in y[::2]: ax.axhspan(yi - 0.5, yi + 0.5, color="#f3f4f6", zorder=0)
        ax.set_yticks(y); ax.set_yticklabels([c.split()[0] for c in conds], fontsize=8); ax.set_ylim(-0.6, len(conds) - 0.4)
        ax.set_title(lab, fontsize=9.5); ax.set_xlim(-0.65, 0.65)
    for ax in axes[len(KEY1):]: ax.axis("off")
    note = axes[len(KEY1)].text(0, 0.98, "Conditions\n" + "\n".join(labels) + "\n\nBlue = C2 (primary); black = C0 (pooled)\n"
                                "Filled = q < 0.05; open = not significant\n"
                                "Negative δ = higher in the later-stage group\n"
                                "(coverage: positive = lower in the later group)\nSR/LR = short/long range; exc = exception edges",
                                va="top", fontsize=9, transform=axes[len(KEY1)].transAxes)
    for ax in axes[:len(KEY1)]: ax.tick_params(labelbottom=True, labelsize=8)   # sharex hides them above empty panels
    for ax in axes[len(KEY1) - 4:len(KEY1)]: ax.set_xlabel("Cliff's δ")
    plt.tight_layout()
    return fig, note


def fig_s4():
    """Figure P2-3 of p2_tables_figs.py: slopes per doubling of edge length, four series; colour-only legend handles."""
    fig, axes = plt.subplots(1, 2, figsize=(13, 6.9), sharey=True)
    ylab = [f"{m}, {ct.replace('-', '–')}" for ct in CT for m in MEAS]
    for ax, reg in zip(axes, ["Whole brain", "Limbic"]):
        for yi, (ct, m) in enumerate([(ct, m) for ct in CT for m in MEAS]):
            y0 = len(ylab) - 1 - yi
            if (yi // 4) % 2 == 0: ax.axhspan(y0 - 0.5, y0 + 0.5, color="#f3f4f6", zorder=0)
            for k, c in enumerate(TAB4):
                x = ITX[(ITX.condition == c) & (ITX.region == reg) & (ITX.contrast == ct) & (ITX.measure == m)]
                if not len(x): continue
                x = x.iloc[0]; yy = y0 + 0.12 - k * 0.24          # latest: two series, spaced as in Fig. S8
                ax.plot([x.I_delta_lo, x.I_delta_hi], [yy, yy], color=COL4[c], lw=1.3)
                ax.scatter([x.I_delta], [yy], color=COL4[c] if x.I_delta_p < 0.05 else "white", edgecolors=COL4[c], s=26, zorder=3)
        ax.axvline(0, color="#6b7280", ls="--", lw=1); ax.set_title(reg, fontsize=11)
        ax.set_xlabel("change in effect per doubling of edge length\n(> 0: long edges more affected; < 0: short edges more affected)")
    axes[0].set_yticks(range(len(ylab))[::-1]); axes[0].set_yticklabels(ylab, fontsize=8.5)
    hand = [Line2D([0], [0], color=COL4[c], lw=1.3, marker="o", markersize=6, markerfacecolor=COL4[c], markeredgecolor=COL4[c]) for c in TAB4]
    leg = fig.legend(hand, [LAB4[c] for c in TAB4], loc="lower center", ncol=2, fontsize=8, frameon=False, bbox_to_anchor=(0.5, -0.005),
                     title="filled circle: permutation p < 0.05; open: not significant; bars: 95% bootstrap interval; dashed line: zero",
                     title_fontsize=8)
    plt.tight_layout(rect=(0, 0.085, 1, 1))     # latest: one legend row (two series)
    return fig, leg


def fig_s7(names, ref_label=None):
    """Figure P5-1 of p5_tables_figs.py: key effects of the primary analysis under each variant; legend lists every series drawn.
    ref_label None (Supplementary Fig. S7): no reference markers; else (Phase 5 Figure P5-1) black diamonds = the published claim tested."""
    fig, ax = plt.subplots(figsize=(10, 7.5)); y = np.arange(len(KEY5))[::-1]; drawn = set()
    for yi, (lab, f, ct) in zip(y, KEY5):
        if yi % 2 == 0: ax.axhspan(yi - 0.5, yi + 0.5, color="#f3f4f6", zorder=0)
        if ref_label is not None:
            p = earlier[(earlier.feature == f) & (earlier.contrast == ct)]
            ax.scatter([p.delta.iloc[0]], [yi + 0.3], marker="D", s=30, color="#111827", zorder=3)
        for kk, k in enumerate(VAR):
            if k in ("count", "fa") and not f.startswith(("EX", "COV")): continue
            d, q = get(EFF[k], "C2", f, ct)
            if not np.isfinite(d): continue
            yy = yi + 0.15 - kk * 0.15
            ax.scatter([d], [yy], s=34, color=COL[k] if q < 0.05 else "white", edgecolors=COL[k], linewidths=1.4, zorder=3)
            drawn.add(k)
    if ref_label is not None:
        ax.scatter([], [], marker="D", s=30, color="#111827", label=ref_label)   # legend keys in the chain's marker style
    for k in VAR:
        if k in drawn: ax.scatter([], [], s=34, color=COL[k], edgecolors=COL[k], linewidths=1.4, label=names[k])
    ax.axvline(0, color="#9ca3af", lw=0.8); ax.set_yticks(y); ax.set_yticklabels([k[0] for k in KEY5], fontsize=9)
    ax.set_xlabel("Cliff's δ (negative = higher in the later-stage group; coverage: positive = lower in the later group)")
    ax.legend(fontsize=8, loc="lower left", title="circles: primary analysis (C2); filled = q < 0.05, open = not significant", title_fontsize=8)
    plt.tight_layout()
    return fig, ax


def fig_s8():
    """Figure P5-2 of p5_tables_figs.py: length slopes AAL3 against DKT, primary analysis; colour-only legend below the panels."""
    fig, axes = plt.subplots(1, 2, figsize=(12, 6.1), sharey=True)
    lab = [f"{m}, {ct.replace('-', '–')}" for ct in CT for m in MEAS]
    series = (("AAL3 (main; edge length = MNI distance between region centres)", IA, "#2563eb"),
              ("DKT (edge length = each participant's mean streamline length)", IDK, "#ea580c"))
    for ax, reg in zip(axes, ["Whole brain", "Limbic"]):
        for yi, (ct, m) in enumerate([(ct, m) for ct in CT for m in MEAS]):
            y0 = len(lab) - 1 - yi
            if (yi // 4) % 2 == 0: ax.axhspan(y0 - 0.5, y0 + 0.5, color="#f3f4f6", zorder=0)
            for kk, (nm, df, col) in enumerate(series):
                x = df[(df.region == reg) & (df.contrast == ct) & (df.measure == m)]
                if not len(x): continue
                x = x.iloc[0]; yy = y0 + 0.12 - kk * 0.24
                ax.plot([x.I_delta_lo, x.I_delta_hi], [yy, yy], color=col, lw=1.3)
                ax.scatter([x.I_delta], [yy], s=26, color=col if x.I_delta_p < 0.05 else "white", edgecolors=col, zorder=3)
        ax.axvline(0, color="#6b7280", ls="--", lw=1); ax.set_title(reg, fontsize=10)
        ax.set_xlabel("change in effect per doubling of edge length\n(> 0: long edges more affected; < 0: short edges more affected)")
    axes[0].set_yticks(range(len(lab))[::-1]); axes[0].set_yticklabels(lab, fontsize=8.5)
    hand = [Line2D([0], [0], color=col, lw=1.3, marker="o", markersize=6, markerfacecolor=col, markeredgecolor=col) for _, _, col in series]
    leg = fig.legend(hand, [s[0] for s in series], loc="lower center", ncol=2, fontsize=8, frameon=False, bbox_to_anchor=(0.5, -0.005),
                     title="primary analysis; filled circle: permutation p < 0.05; open: not significant; bars: 95% bootstrap interval",
                     title_fontsize=8)
    plt.tight_layout(rect=(0, 0.085, 1, 1))
    return fig, leg


def fig_s5():
    """Supplementary Fig. S5 = the chain's Figure P3-2 (tools/phase3/p3_tables_figs.py: fig_p3_controls_only.png), same data, panels,
    labels, size and resolution; only change (final verification HA-06): an x-axis that starts or ends at zero is widened by 3% of its
    range so that the red zero line is visible. Returns (figure, {contrast: (splits drawn, median, dashed value)})."""
    R_ = P3 / "results"
    DIST = np.load(R_ / "distributions_uniform_v3.npz"); A_ = pd.read_csv(R_ / "A_core_coverage_uniform_v3.csv")
    B_ = pd.read_csv(R_ / "B_controls_only_split_uniform_v3.csv")
    fig, axes = plt.subplots(1, 3, figsize=(13, 3.6), sharey=True); drawn = {}
    for ax, ct in zip(axes, CT):
        d = DIST[f"B__P2__{ct}"]; d = d[np.isfinite(d)]
        if d.size: ax.hist(d, bins=30, color="#93c5fd")
        pub = A_[(A_.condition == "P2") & (A_.core.str.startswith("published")) & (A_.contrast == ct)].delta.iloc[0]
        ax.axvline(pub, color="#111827", ls="--", lw=1.2, label=f"pooled-sample core: {pub:+.3f}"); ax.axvline(0, color="#dc2626", lw=1)
        ax.set_title(f"{ct.replace('-', '–')}: coverage δ with a controls-only core", fontsize=9.5); ax.set_xlabel("Cliff's δ (> 0 = lower coverage in the later group)")
        ax.legend(fontsize=7.5)
        b_ = B_[(B_.condition == "P2") & (B_.contrast == ct)].iloc[0]
        if d.size != int(b_.splits) or abs(float(np.median(d)) - float(b_.delta_median)) > 1e-12:
            raise SystemExit(f"S5: the drawn {ct} splits differ from B_controls_only_split ({d.size}, median {np.median(d)} vs {b_.delta_median})")
        drawn[ct] = (int(d.size), float(np.median(d)), float(pub))
    plt.tight_layout()
    for ax in axes:                     # the zero line must not sit on (or within 1% of) an axis edge: widen that side to 3% of the range
        lo, hi = ax.get_xlim(); pad = 0.03 * (hi - lo)
        if -0.01 * (hi - lo) < lo <= 0 < hi: ax.set_xlim(-pad, hi)
        elif lo < 0 <= hi < 0.01 * (hi - lo): ax.set_xlim(lo, pad)
        lo, hi = ax.get_xlim()
        if not (lo + 0.02 * (hi - lo) <= 0 <= hi - 0.02 * (hi - lo)):
            raise SystemExit(f"S5: the zero line is not inside the axis ({lo}, {hi})")
    return fig, drawn


def save_new_png(fig, out, dpi):
    """write a figure under its name, never overwriting: an existing file must be byte-identical to the redraw (then it is kept)"""
    tmp = out.with_name(out.stem + ".tmp" + out.suffix)
    fig.savefig(tmp, dpi=dpi); plt.close(fig)
    if out.exists():
        same = out.read_bytes() == tmp.read_bytes(); tmp.unlink()
        if not same:
            raise SystemExit(f"{out.name} exists and differs from the redraw (never overwritten): choose a new name")
        print(f"kept {out.name} (byte-identical redraw)")
    else:
        tmp.rename(out)


def check(fig, name, boxes, ax=None, below=False):
    """Warn when a text box leaves the figure, a legend inside the axes (ax) covers a plotted marker, or a legend placed below
    the panels (below=True) overlaps a panel with its tick and axis labels."""
    fig.canvas.draw(); r = fig.canvas.get_renderer(); F = fig.bbox
    for b in boxes:
        e = b.get_window_extent(r)
        if e.x0 < F.x0 or e.y0 < F.y0 or e.x1 > F.x1 or e.y1 > F.y1: print(f"WARNING {name}: text box clipped by the figure edge")
    if ax is not None:
        e = ax.get_legend().get_window_extent(r).padded(6 * fig.dpi / 72)   # marker radius plus edge, in pixels
        xy = ax.transData.transform(np.vstack([c.get_offsets() for c in ax.collections if len(c.get_offsets())]))
        hit = int(sum(e.contains(px, py) for px, py in xy))
        if hit: print(f"WARNING {name}: the legend covers {hit} plotted marker(s); look at the figure")
    if below:
        for b in boxes:
            e = b.get_window_extent(r)
            if any(e.overlaps(a.get_tightbbox(r)) for a in fig.axes): print(f"WARNING {name}: the legend overlaps a panel; look at the figure")


def dkt_shares():
    """Per-network voxel shares of every DKT region (rule and participants of tools/phase5/p5_dkt_map.py), checked against the map in use."""
    MAP = Path(chain.dkt_map()); mp = pd.read_csv(MAP)
    out = O / f"dkt_network_shares_it5L_{int(MAP.stat().st_mtime)}.csv"
    if out.is_file():
        return out
    U3 = Path("/data/derivatives/connectomes_uniform_v3")
    if MAP.resolve() != (U3 / "dkt76_network_mapping.csv").resolve():
        print(f"NOTE S38: the DKT map in use ({MAP}) was not made by the 25 Oct run of p5_dkt_map.py; shares of the listed network not recomputed")
        return None
    import nibabel as nib
    A0, P10 = Path("/data/derivatives/qc/analysis_cohort_uniform"), U / "phase1_uniform"     # the inputs of that run (no chain root)
    mpa = pd.read_csv(A0 / "19_network_analysis/network_mapping_used.csv"); NETS = sorted(mpa.functional_network.unique())
    net_of = np.zeros(200, int); net_of[mpa.matrix_idx.values] = [NETS.index(n) + 1 for n in mpa.functional_network]
    cov = pd.read_csv(P10 / "covariates.csv"); qc = pd.read_csv(P10 / "qc.csv", index_col=0)
    cn = cov[(cov.group == "CN") & (cov.adni34 == 1) & cov.subject_id.map(qc.qc_fail).eq(0)].subject_id
    W = U3 / "work"
    units = [p for s in cn for p in sorted(W.glob(f"{s}_I*")) if (p / "dkt76_nodes_dwi1mm.nii.gz").is_file() and (p / "aal3_nodes166_dwi1mm.nii.gz").is_file()][:60]
    C = np.zeros((77, len(NETS) + 1))
    for u in units:
        a = np.asarray(nib.load(u / "aal3_nodes166_dwi1mm.nii.gz").dataobj).astype(int)
        d = np.asarray(nib.load(u / "dkt76_nodes_dwi1mm.nii.gz").dataobj).astype(int)
        if a.shape != d.shape: continue
        m = d > 0; np.add.at(C, (d[m], net_of[np.clip(a[m], 0, 199)]), 1)
    S = C[:, 1:] / np.maximum(C[:, 1:].sum(1, keepdims=True), 1)
    rows = []
    for r in mp.itertuples():
        k = int(r.node); big = int(S[k].argmax())
        rows.append(dict(node=k, name=r.name, network=r.network, share_listed=round(float(S[k, NETS.index(r.network)]), 3) if r.network in NETS else np.nan,
                         largest_network=NETS[big], largest_share=round(float(S[k, big]), 3), rule=r.rule, map_share=float(r.share)))
    t = pd.DataFrame(rows)
    ok_share = np.allclose(t.largest_share, t.map_share, atol=0.0015)
    ok_net = (t[t.rule != "same structure in AAL3"].largest_network == t[t.rule != "same structure in AAL3"].network).all()
    if not (ok_share and ok_net and len(units) == 60):
        print(f"WARNING S38: recomputed overlaps do not reproduce the DKT map (shares {ok_share}, networks {ok_net}, {len(units)} participants); not written")
        return None
    t.assign(participants=len(units)).to_csv(out, index=False)
    return out


if __name__ == "__main__":
    O.mkdir(parents=True, exist_ok=True)
    out3, out4, out7, out8 = (O / f"fig_s{k}_{n}_it5L.png" for k, n in ((3, "key_effects"), (4, "length_slopes"), (7, "key_effects"), (8, "slopes_dkt")))
    outp5 = O / "fig_p5_key_effects_it5L.png"
    out5 = O / "fig_s5_controls_only_it5L.png"                # latest, round 2 (HA-06)
    fig, note = fig_s3(labels); check(fig, "S3", [note]); save_new_png(fig, out3, 300)
    fig, leg = fig_s4(); check(fig, "S4", [leg], below=True); save_new_png(fig, out4, 300)
    fig, drawn5 = fig_s5(); save_new_png(fig, out5, 250)         # the chain's resolution (250 dpi), as the rc3 image
    fig, ax = fig_s7({k: v[0] for k, v in VAR.items()}); check(fig, "S7", [ax.get_legend()], ax); save_new_png(fig, out7, 300)
    fig, ax = fig_s7({k: v[0] for k, v in VAR.items()}, PUBLISHED); check(fig, "P5-1", [ax.get_legend()], ax); save_new_png(fig, outp5, 300)
    fig, leg = fig_s8(); check(fig, "S8", [leg], below=True); save_new_png(fig, out8, 300)
    print("S5 drawn (splits, median δ, dashed pooled-sample-core δ):", drawn5)
    sh = dkt_shares()
    print("S3 conditions:", " | ".join(labels))
    print("Figure P5-1 diamonds:", PUBLISHED)
    for f in (out3, out4, out5, out7, out8, outp5, sh):
        print(f)
