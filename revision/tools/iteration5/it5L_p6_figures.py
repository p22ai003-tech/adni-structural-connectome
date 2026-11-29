"""Iteration 5 'latest' (11 Nov 2026): the six manuscript figures for manuscript _8, the Phase 6 report and the thesis. A COPY of
it5_p6_figures.py, which is left unchanged (it drew the rc3 figures in act10m_r2/iteration5_docs/phase6). Run ONLY through
    tools/iteration5/run_it5L_docs.sh it5L_p6_figures.py it5L_fig_<n>
which points chain.P(6) at the new folder act10m_r2/iteration5_latest/figures/phase6 (nothing of the rc3 folders is touched).
Changes (the user's decisions of 10 Nov, tools/iteration5/BRIEF_latest.md; audit_supp_p6 P-15, P-16; audit_manuscript8 M08, O05;
CANONICAL.md (a); the act3m re-run on labels at scan, chains/act3m/phase1to5_dxscan, 11 Nov):
  - Figure 1: the 3-million-streamline subset is back in the Robustness box ('3M of the 10M streamlines'), now that the act3m
    check has been re-run on labels at scan (the build stops unless IT5L_3M/COMPARISON.md exists and the recipe record names the
    3M subset); written as fig_ms1_design_it5L.png.
  - Figure 5: the earlier-analysis (n = 530, mixed-route connectomes, enrolment groups) row is dropped (by extension of the user's
    decision to drop the n = 530 comparisons; manuscript M08, Phase 6 P-15), so the published reference U/phase1 is no longer
    read; the C0 (pooled) and C2 (primary) rows show Phase 2's stored quartile statistic (CANONICAL.md (a): scan/phase2/tables/
    cutoffs_uniform_v3.csv, scheme 'Quartiles (published)', P0 / P2), checked to have the same cells and the same SR and LR means
    (to 1e-3) as Phase 1's rows; every other row is Phase 1's (C1, C3, C4, C5, C8) or the DKT re-run's; written as
    fig_ms5_srlr_it5L.png.
  - Figures 2, 3, 4 and 6 are drawn by the unchanged code as fig_ms<k>_<name>_it5L.png and compared byte for byte with the rc3 PNGs
    (the documents keep embedding the rc3 files when they are identical; the comparison is printed and stored in the notes).
  - Notes: figure_notes_it5L.json (same keys as figure_notes_it5.json; fig5 has no 'Earlier' row and records the canonical source;
    fig1 records the 3M subset).
Notes of it5_p6_figures.py follow (history).

Iteration 5 copy of tools/iteration4/it4_p6_figures.py: the six manuscript figures redrawn from the Phases 1-5 re-run on labels
at scan (groups = ADNI's diagnosis at the diffusion scan, decision 'A', 9 Nov 2026; iteration 4 used the ADNI enrolment group).
Run: tools/iteration5/run_it5_chain.sh it5_p6_figures.py <version>   (.venv_connectome_app, nibabel). chain.P(1)..P(5) are then
act10m_r2/phase1to5_dxscan/scan/phase1..phase5, chain.aroot() its scratch_tree, IIT_IT4_FLAG_ROOT the flagged-out root's scan
folder, and chain.P(6) the NEW folder act10m_r2/iteration5_docs/phase6 (iteration 4's phase6 stays untouched).
Changes from the iteration-4 file (nothing else):
  - outputs: fig_ms<k>_<name>_it5.png and figure_notes_it5.json (same keys as figure_notes_it4.json, plus the labels-at-scan keys
    fig1.n_cohort, n_cohort_qc, n_no_label, n_no_label_qc, labels; fig3.n_core_no_label, core_labelled_same, n_core_labelled), all in
    chain.P(6); the IT4_P6_FIG_OUT override is dropped (outputs only via chain.P(6)); the build stops unless chain.P(1) is the
    labels-at-scan scan folder and chain.P(6) is not iteration 4's phase6;
  - Figure 1: the sample flow on labels at scan. Iteration 4 checked 'participants in the cohort = grouped participants'; at the scan
    some cohort participants have no usable diagnosis, so the check is now cohort = grouped + without a usable diagnosis (pooled and
    after quality control), and the green box says what the groups are and who is left out; 'subjective memory concern' is named
    as an enrolment category; the quality-control exclusion names its group only when it has one at the scan; the exception-core
    box says the core uses no diagnosis;
  - Figure 2: the title names the groups (diagnosis at the scan) and is set on two lines (one line was cut off at 16.5 cm);
  - Figure 3: the core is recomputed in all cohort participants (no diagnosis used, as in iteration 4) AND in those with a diagnosis
    at the scan (Phase 3's re-run defines its core file there); both must equal Phase 3's core file edge by edge; the title says
    the core uses no diagnosis; CN - AD frequencies use the primary sample's CN and AD at the scan;
    the colour-bar ticks are the multiples of 0.1 within the scale (the scale limit is now 0.35, which left 0 without a tick);
  - Figure 4: the pooled series is named 'all participants with a diagnosis at the scan';
  - Figure 5: the earlier-analysis row is labelled 'enrolment groups' (it is the published 530-participant analysis); the pooled
    row says 'before QC' only when the pooled and quality-controlled pooled samples differ (at the scan they coincide: the session
    quality control left out has no usable diagnosis at the scan);
  - Figure 6: unchanged code; the in-panel text is only the gain and its interval, built from the numbers.
Fix round of 10 Nov (checkers' findings on Phase6_Figures_it5rc1): Figure 1's Robustness box no longer lists the 3-million-streamline
subset (that check was not re-run on labels at scan; figure_notes keeps the key subset_million for the schema only); the green box
names the primary sample as the ADNI-3 participants with a diagnosis at the scan, after quality control (one more line, box taller).
Direct paths (audited): U/phase1/sr_lr_summary.csv = the published reference (the manuscript's original 530-participant analysis,
mixed-route connectomes, enrolment groups): kept, Figure 5's reference row. A/19_network_analysis/network_mapping_used.csv: the
scratch tree's copy (label-free; byte-identical to iteration 4's analysis_tree copy). The AAL3 atlas and the FSL MNI brain mask:
label-free anatomy, kept. chain.dkt_map() (the DKT region count) and the recipe record (narrative_guard.Evidence().recipe(), the
connectome build records): label-free, kept. FLAG = IIT_IT4_FLAG_ROOT (the flagged-out root's labels-at-scan scan folder): now
required. P2/edges_uniform_v3.npz (the edge table for Figure 3's exception frequencies) is byte-identical to iteration 4's.

Iteration 4 docstring follows.
Iteration 4 copy of tools/phase6/p6_figures.py for recipe v4 (ACT): the design figure describes recipe v4, networks absent from the
chain (the brainstem) are left out, and every figure is written as <name>_it4.png beside the chain's own (the manuscript embeds
these files too, so a change here changes the manuscript's figures).

Fix round of 6 Nov (checkers' findings on Phase6_Figures_it4rc2), each change computed from the same tables as before:
  - every figure is drawn at its printed width (16.5 cm); save() refuses a figure whose smallest text prints below 7 pt there;
  - Figure 1: the pooled sample is all grouped participants (671; 670 after quality control); the number of control conditions
    is counted from Phase 1's conditions (C9-C11 were run but Phase 1 drops them); the flagged-out repeat gives its n;
  - Figure 2: one row per contrast, so that the 20 columns stay legible at print size;
  - Figure 3: the change in exception frequency (CN - AD) on a colour scale centred at 0 and line width by its absolute value,
    so edges that are exceptions more often in AD are shown as such; the core is checked against Phase 3's core file;
  - Figure 4: x axis named for the ruler (distance between region centres), ticks inside the data range;
  - Figure 5: rows named as in the documents (the earlier analysis, mixed-route connectomes, pooled n = 530; pooled n = 671);
  - Figure 6: 2 x 2 panels with n per score; the dashed line is 'covariates + diagnosis' and the green series
    'covariates + diagnosis + connectome', which is what phase4/results/models.csv holds (C+Dx, C+Dx+F...).
Fix round 4 of 6 Nov (final read of Phase6_Figures_it4rc3):
  - Figure 6: the bars are the spread of R² over the cross-validation repeats, not the uncertainty of a gain, so every panel
    now prints the key gain (all four families added to covariates + diagnosis, C+Dx+F1-4 over C+Dx) with its 95% bootstrap
    interval from phase4/results/comparisons.csv (n checked against the panel's n);
  - Figure 5: the propensity-matched row (C4) is labelled as matched in the unadjusted ADNI-3 sample (C1), which it is.
The numbers the legends need go to <root>/phase6/figure_notes_it4.json (the chain's own figure_notes.json is left alone).

  fig_ms1_design_it4.png     study design and sample flow
  fig_ms2_heatmap_it4.png    effect size by network, measure and edge class, three contrasts (primary analysis)
  fig_ms3_brain_it4.png      the exception core on a glass brain, coloured by the change in exception frequency CN - AD; network effects
  fig_ms4_length_it4.png     group effect against distance between region centres with 95% bands (primary analysis)
  fig_ms5_srlr_it4.png       short- minus long-range difference across analyses (forest plot)
  fig_ms6_prediction_it4.png out-of-sample R^2 by feature family with the covariates + diagnosis reference
Run: tools/iteration4/run_it4.sh it4_p6_figures.py <version> [main root] [flagged-out root]   (pipeline environment with nibabel)
"""
import sys as _sys; from pathlib import Path as _Path; _sys.path.insert(0, str(_Path(__file__).resolve().parents[1]))
_sys.path.insert(0, str(_Path(__file__).resolve().parent))
import iit_chain as chain; chain.boot()      # IIT_ROOT and the chain settings; no effect when IIT_ROOT is unset
import it5_set as I5
import json, os, re
from pathlib import Path
import numpy as np, pandas as pd, nibabel as nib
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from matplotlib.lines import Line2D
from matplotlib import colors
from PIL import Image

U = Path("/home/ec2-user/exp/docs/iit_dipanjan")      # the published reference (Figure 5's earlier-analysis row), read only
P1, P2, P3, P4, P5 = (chain.P(k) for k in range(1, 6))
O = chain.P(6)
if not str(P1).endswith("phase1to5_dxscan/scan/phase1"):
    raise SystemExit(f"run through tools/iteration5/run_it5_chain.sh: chain.P(1) = {P1} is not the labels-at-scan scan folder")
if not str(O).endswith("iteration5_latest/figures/phase6"):
    raise SystemExit(f"chain.P(6) = {O}: run through run_it5L_docs.sh (figures go to iteration5_latest/figures/phase6)")
O.mkdir(exist_ok=True)
A = chain.aroot()
PL = chain.sample_label()
if not os.environ.get("IIT_IT4_FLAG_ROOT"):
    raise SystemExit("IIT_IT4_FLAG_ROOT (the flagged-out root's labels-at-scan scan folder) is not set: run through run_it5_chain.sh")
FLAG = Path(os.environ["IIT_IT4_FLAG_ROOT"])
G3 = ("CN", "MCI", "AD")
W_IN, MIN_PT, DPI = 16.5 / 2.54, 7.0, 300          # printed width of every figure (report and manuscript) and the smallest text there
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7.5, "axes.titlesize": 8, "axes.labelsize": 7.5,
                     "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7, "legend.title_fontsize": 7,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.6,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
                     "xtick.minor.size": 1.5, "ytick.minor.size": 1.5})
NETS = ["Visual", "Somatomotor", "DorsalAttention", "Salience_VAN", "Limbic", "Frontoparietal", "DMN", "Subcortical", "Cerebellar", "Brainstem"]
_present = set(pd.read_csv(P1 / "effects_long.csv").query("feature.str.startswith('WB|')", engine="python").feature.str.split("|").str[1])
NETS = [n for n in NETS if n in _present]
NICE = {"DorsalAttention": "Dorsal attention", "Salience_VAN": "Salience/VAN", "Frontoparietal": "Frontoparietal"}
CT = ["CN-MCI", "CN-AD", "MCI-AD"]; ctn = lambda c: c.replace("-", "–")
e = pd.read_csv(P1 / "effects_long.csv"); e["c"] = e.condition.str.split().str[0]
notes = json.load(open(P1 / "condition_notes.json"))
cond_n = lambda nt, code: next(v for k, v in nt.items() if k.split()[0] == code and k.endswith(" n"))
n2, n0, n0q = cond_n(notes, "C2"), cond_n(notes, "C0"), cond_n(notes, "C0q")
grp = lambda d: f"CN {d['CN']}, MCI {d['MCI']}, AD {d['AD']}"
NOTES, SIZES = {}, {}


def save(fig, name):
    """300 dpi at the figure's own size (every figure is W_IN wide, so it is placed at 100%). Refuses a figure whose smallest
    visible text would print below MIN_PT when the image is inserted 16.5 cm wide."""
    fig.canvas.draw()
    texts = [t for t in fig.findobj(matplotlib.text.Text) if t.get_visible() and t.get_text().strip()]
    fmin = min(t.get_fontsize() for t in texts)
    fig.savefig(O / name, dpi=DPI); plt.close(fig)
    w_in = Image.open(O / name).size[0] / DPI; scale = W_IN / w_in
    SIZES[name] = dict(width_cm=round(w_in * 2.54, 2), scale=round(scale, 3), smallest_pt=round(fmin * scale, 2))
    print(f"{name}: {w_in * 2.54:.1f} cm wide, inserted at 16.5 cm (x{scale:.2f}); smallest text {fmin:.1f} pt -> {fmin * scale:.1f} pt")
    if fmin * scale < MIN_PT - 1e-9:
        raise SystemExit(f"{name}: the smallest text prints at {fmin * scale:.1f} pt (< {MIN_PT:g} pt) at 16.5 cm")


# ---------------- Figure 1: design
cv_ = pd.read_csv(P1 / "covariates.csv"); qc_ = pd.read_csv(P1 / "qc.csv", index_col=0)
r0 = qc_.qc_reason.fillna("").str.startswith("R0"); rule = (qc_.qc_fail == 1) & ~r0
n_smc, n_rule = int(r0.sum()), int(rule.sum())
gq_ = cv_.set_index("subject_id").group.reindex(qc_.index); lab_ = gq_.isin(G3)       # a CN / MCI / AD diagnosis at the scan
rule_grp = gq_[rule & lab_].value_counts().to_dict()                                  # the quality-control exclusions WITH a group
n_rule_nolab = int((rule & ~lab_).sum())
coh_ = qc_.in_cohort == 1; qok_ = qc_.qc_fail == 0
n_coh = int(coh_.sum()); n_coh_qc = int((coh_ & qok_).sum())
n_nolab = int((coh_ & ~lab_).sum()); n_nolab_qc = int((coh_ & qok_ & ~lab_).sum())
if n_coh - n_nolab != sum(n0.values()) or n_coh_qc - n_nolab_qc != sum(n0q.values()):
    raise SystemExit(f"pooled sample: qc.csv gives {n_coh} / {n_coh_qc} in the cohort, {n_nolab} / {n_nolab_qc} of them without a "
                     f"diagnosis at the scan; condition_notes C0 / C0q give {sum(n0.values())} / {sum(n0q.values())}")
_lc = I5.label_counts(scan_p1=P1)                                                     # the shared helper, as a cross-check
if _lc["primary"]["scan"] != n2 or _lc["pooled"]["scan"] != n0q:
    raise SystemExit(f"label_counts() {_lc['primary']['scan']} / {_lc['pooled']['scan']} against condition_notes C2 {n2} / C0q {n0q}")
import narrative_guard
rec_ = narrative_guard.Evidence().recipe() or {}
_name = str(rec_.get("recipe", "")).lower()
is_act = rec_.get("noact") is False or bool(rec_.get("act")) or ("act" in _name and "noact" not in _name and "no_act" not in _name)
sel_m = float(rec_.get("select") or 0) / 1e6
sub_m = float(rec_.get("subset") or 0) / 1e6           # the streamline subset Phase 5 compares (first 3M of the same tractograms)
n_nodes = int(chain.S.n_nodes())
dkt_e = pd.read_csv(P5 / "dkt/phase1/effects_long.csv")
n_dkt_nets = dkt_e[dkt_e.feature.str.startswith("WB|")].feature.str.split("|").str[1].nunique()
n_dkt_nodes = len(pd.read_csv(chain.dkt_map()))
DROPPED = {"C9", "C10", "C11"}      # run by the chain, dropped by Phase 1 (processing route and the two coverage checks of iteration 3)
# the conditions besides the primary analysis (C2): the pooled sample C0 and the controls C1, C3-C8 (as the manuscript's Methods define them)
ctrl = sorted({c for c in e.c.unique() if re.fullmatch(r"C\d+", c) and c != "C2"} - DROPPED, key=lambda c: int(c[1:]))


def _runs(cs):
    """C0, C1, C3, C4, ... C8 -> 'C0, C1, C3–C8' (runs of three or more collapse to a range)"""
    k = [int(c[1:]) for c in cs]; out, i = [], 0
    while i < len(k):
        j = i
        while j + 1 < len(k) and k[j + 1] == k[j] + 1:
            j += 1
        out += [f"C{k[i]}–C{k[j]}"] if j - i >= 2 else [f"C{x}" for x in k[i:j + 1]]
        i = j + 1
    return ", ".join(out)


ctrl_txt = _runs(ctrl)
nf = None
if FLAG is not None and (FLAG / "phase1/condition_notes.json").is_file():
    nf = cond_n(json.load(open(FLAG / "phase1/condition_notes.json")), "C2")
phases = ", ".join(sorted(cv_.phase.astype(str).unique()))
NOTES["fig1"] = dict(n_sessions=len(cv_), n_smc=n_smc, n_rule=n_rule, rule_groups=rule_grp, n_pooled=n0, n_pooled_qc=n0q,
                     n_primary=n2, n_controls=len(ctrl), controls=ctrl_txt, n_nodes=n_nodes, n_networks=len(NETS),
                     n_dkt_nodes=n_dkt_nodes, n_dkt_networks=int(n_dkt_nets), act=is_act, streamlines_million=sel_m, subset_million=sub_m,
                     n_primary_flagged_out=nf, phases=phases,
                     labels="diagnosis at the scan: " + I5.LABEL_DEF, n_cohort=n_coh, n_cohort_qc=n_coh_qc, n_no_label=n_nolab,
                     n_no_label_qc=n_nolab_qc, n_rule_no_label=n_rule_nolab,
                     n_primary_no_label=int(_lc["primary"]["no_label"]), n_primary_changed=int(_lc["primary"]["changed"]))

H1 = 4.70
fig = plt.figure(figsize=(W_IN, H1)); ax = fig.add_axes([0, 0, 1, 1]); ax.axis("off"); ax.set_xlim(0, W_IN); ax.set_ylim(0, H1)


def box(x, y, w, h, title, body, fc="#eff6ff", ec="#2563eb", fs=7.5, tfs=8.0, bold_body=False):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=0.05", fc=fc, ec=ec, lw=1.0))
    nb = body.count("\n") + 1; th, bh = tfs * 1.35 / 72, nb * fs * 1.22 / 72
    top = y + h / 2 + (th + bh) / 2
    ax.text(x + w / 2, top, title, ha="center", va="top", fontsize=tfs, fontweight="bold")
    ax.text(x + w / 2, top - th, body, ha="center", va="top", fontsize=fs, linespacing=1.22, fontweight="bold" if bold_body else None)


def arrow(x0, y0, x1, y1): ax.annotate("", (x1, y1), (x0, y0), arrowprops=dict(arrowstyle="-|>", color="#374151", lw=0.9, mutation_scale=8))


y1, h1 = 3.60, 1.08
bw, gap = 1.98, (W_IN - 0.04 - 3 * 1.98) / 2
xs = [0.02, 0.02 + bw + gap, 0.02 + 2 * (bw + gap)]
box(xs[0], y1, bw, h1, "ADNI diffusion MRI", f"{len(cv_)} participants,\none session each,\nfrom the raw images\n{phases}")
box(xs[1], y1, bw, h1, "One prespecified recipe",
    f"distortion correction,\nsame-visit T1,\n{'ACT, ' if is_act else ''}{sel_m:g}M iFOD2 streamlines,\nSIFT2; FA, MD, AxD and RD\nalong every streamline")
box(xs[2], y1, bw, h1, "Two parcellations", f"same streamlines\nAAL3: {n_nodes} regions,\n{len(NETS)} networks\nDKT: {n_dkt_nodes} regions,\n{n_dkt_nets} networks")
arrow(xs[0] + bw, y1 + h1 / 2, xs[1], y1 + h1 / 2); arrow(xs[1] + bw, y1 + h1 / 2, xs[2], y1 + h1 / 2)
xm = W_IN / 2
# the quality-control exclusion: its group is named only when it has one at the scan (iteration 4 named the enrolment group)
rg = ", ".join(k if n_rule == 1 else f"{k} {v}" for k, v in rule_grp.items())
y2, h2, w2 = 2.83, 0.62, 5.0
box(xm - w2 / 2, y2, w2, h2, "Held out, quality control, flags",
    f"subjective memory concern at enrolment: {n_smc} not grouped\n"
    f"quality control: {n_rule} {'session' if n_rule == 1 else 'sessions'}{f' ({rg})' if rg else ''} left out, median MD above the far-out fence\n"
    f"flagged sessions: every analysis repeated without them" + (f" (primary n = {sum(nf.values())})" if nf else ""),
    fc="#fef2f2", ec="#dc2626")
arrow(xm, y1, xm, y2 + h2)
y3, h3, w3 = 1.43, 1.23, 5.0
_nl = (f"{n_nolab} of the {n_coh} not enrolled with subjective memory concern have no usable\ndiagnosis at the scan"
       + (f" ({n_nolab_qc} after quality control)" if n_nolab_qc != n_nolab else "")
       + ": left out of every group comparison,\nkept only where diagnosis is not used")
box(xm - w3 / 2, y3, w3, h3, f"{sum(n0.values())} participants with a diagnosis at the scan",
    f"groups: ADNI's diagnosis at the diffusion scan\n{_nl}\npooled sample: {grp(n0)}\n"
    + (f"({sum(n0q.values())} after quality control)\n" if n0q != n0 else "")
    + f"primary sample: {PL} participants with a diagnosis at the scan,\nafter quality control, n = {sum(n2.values())} ({grp(n2)})",
    fc="#f0fdf4", ec="#16a34a")
arrow(xm, y2, xm, y3 + h3)
ANA = [("Network contrasts", f"{len(NETS)} networks ×\n4 measures;\nall, short, long and\nexception edges;\nprimary analysis (C2)\n+ {len(ctrl)} further conditions\n({ctrl_txt})"),
       ("Length dependence", "effect per doubling\nof distance;\nmixed model;\nalternative cut-offs"),
       ("Exception core", f"defined in all {n_coh}\nparticipants, without\nusing diagnosis;\ncontrols-only check,\nsplit-half stability,\nmatched-edge null"),
       ("Cognition", "nested prediction of\nCDR-SB, ADAS-Cog and\ncomposite scores\n(≤ 180 days from\nthe scan)"),
       ("Robustness", f"DKT parcellation;\nstreamline-count and\nFA weights; {sub_m:g}M of the\n{sel_m:g}M streamlines;\nflagged sessions out")]
# latest (11 Nov): the 3M-subset check was re-run on labels at scan (act3m/phase1to5_dxscan), so it is back in the box
_A3M = Path(os.environ.get("IT5L_3M", ""))
if not (_A3M / "COMPARISON.md").is_file() or not (_A3M / "scan/phase1/effects_long.csv").is_file():
    raise SystemExit(f"IT5L_3M = {_A3M}: the act3m re-run on labels at scan is missing (Figure 1 lists its 3M subset)")
if not (sub_m == 3 and sel_m == 10):
    raise SystemExit(f"recipe record: subset {sub_m}M of {sel_m}M streamlines; Figure 1 expects 3M of 10M")
w4 = (W_IN - 0.04 - 4 * 0.06) / 5; y4, h4 = 0.02, 1.1
for k, (t, b) in enumerate(ANA):
    x = 0.02 + k * (w4 + 0.06); box(x, y4, w4, h4, t, b, fc="#f9fafb", ec="#6b7280", fs=7.0, tfs=7.5); arrow(xm, y3, x + w4 / 2, y4 + h4)
save(fig, "fig_ms1_design_it5L.png")

# ---------------- Figure 2: effect-size heatmap (primary analysis C2), one row per contrast
CLS = [("WB", "{m}", "all"), ("TR", "SR-{m}", "short"), ("TR", "LR-{m}", "long"), ("EX", "SRexc-{m}", "short exc."), ("EX", "LRexc-{m}", "long exc.")]
MEAS = ["MD", "AxD", "RD", "FA"]
fig, axes = plt.subplots(3, 1, figsize=(W_IN, 6.9), sharex=True, layout="constrained")
fig.get_layout_engine().set(h_pad=0.03, hspace=0.04)
norm = colors.TwoSlopeNorm(vmin=-0.6, vcenter=0, vmax=0.6)
n_missing = 0
for ax, ct in zip(axes, CT):
    x2 = e[(e.c == "C2") & (e.contrast == ct)].set_index("feature")
    M = np.full((len(NETS), len(MEAS) * len(CLS)), np.nan); Q = np.full_like(M, np.nan)
    for mi, m in enumerate(MEAS):
        for ci, (kind, pat, lab) in enumerate(CLS):
            col = mi * len(CLS) + ci
            for ni, net in enumerate(NETS):
                f = f"{kind}|{net}|{pat.format(m=m)}"
                if f in x2.index:
                    d = x2.loc[f, "delta"]; M[ni, col] = -d if m != "FA" else d; Q[ni, col] = x2.loc[f, "q"]
    n_missing += int(np.isnan(M).sum())
    im = ax.imshow(M, cmap="RdBu_r", norm=norm, aspect="auto", interpolation="nearest")
    for (i, j), q in np.ndenumerate(Q):
        if np.isfinite(q) and q < 0.05: ax.text(j, i, "•", ha="center", va="center", fontsize=7, color="black")
    for b in range(1, len(MEAS)): ax.axvline(b * len(CLS) - 0.5, color="white", lw=2.5)
    ax.set_yticks(range(len(NETS))); ax.set_yticklabels([NICE.get(n, n) for n in NETS])
    ax.set_ylabel(ctn(ct), fontsize=8.5, fontweight="bold", labelpad=4)
    for mi, m in enumerate(MEAS):
        ax.text(mi * len(CLS) + (len(CLS) - 1) / 2, -0.65, m, ha="center", va="bottom", fontsize=7.5, fontweight="bold")
    ax.tick_params(length=0)
    for s in ax.spines.values(): s.set_visible(False)
axes[-1].set_xticks(range(len(MEAS) * len(CLS))); axes[-1].set_xticklabels([lab for _ in MEAS for (_, _, lab) in CLS], rotation=90)
cb = fig.colorbar(im, ax=axes, shrink=0.55, aspect=35, pad=0.015)
cb.set_label("Cliff's δ, signed so that > 0 = abnormal in the later group", fontsize=7.5); cb.ax.tick_params(labelsize=7)
fig.suptitle(f"Primary analysis ({PL}, groups by diagnosis at the scan, adjusted for age, sex and education;\n{grp(n2)}); • q < 0.05",
             fontsize=8)
NOTES["fig2"] = dict(cells_not_estimable=n_missing, n=n2)
save(fig, "fig_ms2_heatmap_it5L.png")

# ---------------- Figure 3: core on a glass brain and network effects by stage
atlas = nib.load("/home/ec2-user/exp/atlas/AAL/AAL3v1_1mm_166.nii.gz"); lab = np.asarray(atlas.dataobj).astype(int)
idx = np.argwhere(lab > 0); vals = lab[lab > 0]; xyz = nib.affines.apply_affine(atlas.affine, idx)
cen = np.array([xyz[vals == k].mean(0) for k in range(1, 167)])
mask = np.asarray(nib.load("/home/ec2-user/fsl/data/standard/MNI152_T1_1mm_brain_mask.nii.gz").dataobj) > 0
maff = nib.load("/home/ec2-user/fsl/data/standard/MNI152_T1_1mm_brain_mask.nii.gz").affine
E = dict(np.load(P2 / "edges_uniform_v3.npz", allow_pickle=True)); L, W = E["len"].astype(float), E["fd"].astype(float)
cov = pd.read_csv(P1 / "covariates.csv").set_index("subject_id").loc[E["sid"]]; qc = pd.read_csv(P1 / "qc.csv", index_col=0).reindex(cov.index)


def exceptions(k_sd=3.0, min_bin_edges=120, max_bins=30):
    X = np.zeros(L.shape, bool)
    for p in range(L.shape[0]):
        l, w = L[p], W[p]; v = np.isfinite(l) & (l > 0) & np.isfinite(w) & (w > 0); nv = int(v.sum())
        if nv < 120: continue
        nb = int(np.clip(nv // min_bin_edges, 3, max_bins)); ed = np.unique(np.nanquantile(l[v], np.linspace(0, 1, nb + 1)))
        ids = np.full(L.shape[1], -1); ids[v] = np.searchsorted(ed[1:-1], l[v], side="right")
        for b in np.unique(ids[v]):
            m = v & (ids == b); vv = w[m]
            if vv.size >= 20: X[p, m] = w[m] > vv.mean() + k_sd * vv.std(ddof=1)
    return X


X = exceptions(); coh = (qc.in_cohort == 1).values; core = X[coh].mean(0) > 0.5
# labels at scan: the core drawn is the one defined in every cohort participant (no diagnosis used, as in iteration 4); Phase 3's
# re-run writes its core file from the participants WITH a diagnosis at the scan, so the core is recomputed both ways and both
# must give the edges of Phase 3's file
labd = coh & cov.group.isin(G3).values; core_l = X[labd].mean(0) > 0.5
p3core = pd.read_csv(P3 / "results/core_edges_uniform_v3.csv")             # node numbers 1-166 there, 0-165 in the edge cache
theirs = {(int(a), int(b)) for a, b in zip(p3core.i, p3core.j)}
for nm_, cr_ in (("all cohort participants", core), ("participants with a diagnosis at the scan", core_l)):
    mine = {(int(a) + 1, int(b) + 1) for a, b in zip(E["i"][cr_], E["j"][cr_])}
    if mine != theirs:
        raise SystemExit(f"Figure 3: the core recomputed in {nm_} ({len(mine)} edges) differs from Phase 3's core file ({len(theirs)} "
                         f"edges; {len(mine & theirs)} shared)")
fq_ = X[labd].mean(0)[core]; fq3 = p3core.set_index(["i", "j"]).frequency
if not np.allclose(np.sort(fq_), np.sort(fq3.values), atol=1e-12):
    raise SystemExit("Figure 3: Phase 3's core frequencies are not those of the participants with a diagnosis at the scan")
prim = coh & (chain.primary(cov) == 1).values & (qc.qc_fail == 0).values
is_cn, is_ad = prim & (cov.group == "CN").values, prim & (cov.group == "AD").values
f_cn = X[is_cn].mean(0); f_ad = X[is_ad].mean(0)
loss = (f_cn - f_ad)[core]; ci_, cj_ = E["i"][core], E["j"][core]
zero = np.isclose(loss, 0, atol=1e-12)
lim = max(0.30, float(np.ceil(np.abs(loss).max() * 20) / 20))
NOTES["fig3"] = dict(core_edges=int(core.sum()), core_matches_phase3=True, n_core_sample=int(coh.sum()),
                     n_core_groups={g: int((coh & (cov.group == g).values).sum()) for g in ("CN", "MCI", "AD")},
                     n_core_no_label=int((coh & ~labd).sum()), n_core_labelled=int(labd.sum()), core_labelled_same=True,
                     n_cn=int(is_cn.sum()), n_ad=int(is_ad.sum()), change_median=float(np.median(loss)), change_max=float(loss.max()),
                     change_min=float(loss.min()), n_lower_in_ad=int(((loss > 0) & ~zero).sum()),
                     n_higher_in_ad=int(((loss < 0) & ~zero).sum()), n_no_change=int(zero.sum()), scale_limit=lim)
DIV = colors.LinearSegmentedColormap.from_list("cn_ad", ["#1d4ed8", "#93c5fd", "#a3a3a3", "#fca5a5", "#b91c1c"])
nl = colors.TwoSlopeNorm(vmin=-lim, vcenter=0, vmax=lim)
fig = plt.figure(figsize=(W_IN, 5.7), layout="constrained")
sf_top, sf_bot = fig.subfigures(2, 1, height_ratios=[1, 1.12])
gt = sf_top.add_gridspec(1, 4, width_ratios=[1, 1.12, 1, 0.055]); gb = sf_bot.add_gridspec(1, 4, width_ratios=[1, 1, 1, 0.055])


def outline(ax, view):
    proj = {"axial": mask.any(2), "sagittal": mask.any(0), "coronal": mask.any(1)}[view]
    pts = np.argwhere(proj)
    if view == "axial": xs_, ys_ = maff[0, 0] * pts[:, 0] + maff[0, 3], maff[1, 1] * pts[:, 1] + maff[1, 3]
    elif view == "sagittal": xs_, ys_ = maff[1, 1] * pts[:, 0] + maff[1, 3], maff[2, 2] * pts[:, 1] + maff[2, 3]
    else: xs_, ys_ = maff[0, 0] * pts[:, 0] + maff[0, 3], maff[2, 2] * pts[:, 1] + maff[2, 3]
    ax.scatter(xs_, ys_, s=0.5, color="#e5e7eb", zorder=0, rasterized=True, linewidths=0)
    ax.set_aspect("equal"); ax.set_anchor("N"); ax.axis("off")


for k, view in enumerate(["axial", "sagittal", "coronal"]):
    ax = sf_top.add_subplot(gt[0, k]); outline(ax, view)
    a_, b_ = {"axial": (0, 1), "sagittal": (1, 2), "coronal": (0, 2)}[view]
    for t in np.argsort(np.abs(loss)):
        p, q = cen[ci_[t]], cen[cj_[t]]
        ax.plot([p[a_], q[a_]], [p[b_], q[b_]], color=DIV(nl(loss[t])), lw=0.35 + 1.9 * abs(loss[t]) / lim, alpha=0.9, solid_capstyle="round")
    nodes = np.unique(np.r_[ci_, cj_]); ax.scatter(cen[nodes, a_], cen[nodes, b_], s=2.5, color="#111827", zorder=3, linewidths=0)
    ax.set_title(view, fontsize=7.5)
cb = sf_top.colorbar(plt.cm.ScalarMappable(norm=nl, cmap=DIV), cax=sf_top.add_subplot(gt[0, 3]))
cb.set_label(f"exception frequency CN − AD, primary\nsample (CN {int(is_cn.sum())}, AD {int(is_ad.sum())}); > 0: less\noften an exception in AD",
             fontsize=7); cb.ax.tick_params(labelsize=7)
_t = np.floor(lim * 10 + 1e-9) / 10; cb.set_ticks(np.round(np.arange(-_t, _t + 1e-9, 0.1), 2))    # multiples of 0.1, 0 included
sf_top.suptitle(f"Exception core ({int(core.sum())} edges, defined in all {int(coh.sum())} participants without using diagnosis)",
                fontsize=8, fontweight="bold")
mp = pd.read_csv(A / "19_network_analysis/network_mapping_used.csv").set_index("matrix_idx").functional_network
axd = {}
for k, ct in enumerate(CT):
    x2 = e[(e.c == "C2") & (e.contrast == ct) & (e.kind == "WB") & (e.measure == "AxD")].set_index("feature")
    axd[ct] = np.array([-x2.loc[f"WB|{mp[k_ + 1]}|AxD", "delta"] if f"WB|{mp[k_ + 1]}|AxD" in x2.index else np.nan for k_ in range(166)])
lo_, hi_ = np.nanmin(np.r_[tuple(axd.values())]), np.nanmax(np.r_[tuple(axd.values())])
if lo_ >= 0:
    anorm, acmap = colors.Normalize(vmin=0, vmax=max(0.6, float(np.ceil(hi_ * 10) / 10))), matplotlib.colormaps["Reds"]
else:
    v_ = max(0.6, float(np.ceil(max(abs(lo_), hi_) * 10) / 10)); anorm, acmap = colors.TwoSlopeNorm(vmin=-v_, vcenter=0, vmax=v_), matplotlib.colormaps["RdBu_r"]
for k, ct in enumerate(CT):
    ax = sf_bot.add_subplot(gb[0, k]); outline(ax, "axial")
    sc = ax.scatter(cen[:, 0], cen[:, 1], c=axd[ct], cmap=acmap, norm=anorm, s=9, edgecolors="#374151", linewidths=0.25, zorder=3)
    ax.set_title(ctn(ct), fontsize=7.5)
cb2 = sf_bot.colorbar(sc, cax=sf_bot.add_subplot(gb[0, 3]))
cb2.set_label("Cliff's δ, signed so that > 0 =\nhigher AxD in the later group", fontsize=7); cb2.ax.tick_params(labelsize=7)
sf_bot.suptitle(f"Axial-diffusivity effect of each region's network, primary analysis ({grp(n2)})", fontsize=8, fontweight="bold")
NOTES["fig3"].update(axd_range={ct: [float(np.nanmin(v)), float(np.nanmax(v))] for ct, v in axd.items()}, axd_positive=bool(lo_ >= 0))
save(fig, "fig_ms3_brain_it5L.png")

# ---------------- Figure 4: effect against distance (primary analysis, whole brain)
cur = pd.read_csv(P2 / "tables/curves_uniform_v3.csv")
wb = cur[cur.region == "Whole brain"]
fig, axes = plt.subplots(len(MEAS), 3, figsize=(W_IN, 6.9), sharex=True, sharey="row", layout="constrained")
fig.get_layout_engine().set(h_pad=0.02, w_pad=0.02, hspace=0.02, wspace=0.02)
ncur = {}
for c in ("P0", "P2"):
    d = wb[wb.condition == c]
    a_, b_ = d[d.contrast == "CN-MCI"].iloc[0], d[d.contrast == "CN-AD"].iloc[0]
    ncur[c] = {"CN": int(a_.n_first), "MCI": int(a_.n_second), "AD": int(b_.n_second)}
xr = (float(wb.centre_mm.min()), float(wb.centre_mm.max()))
for i, m in enumerate(MEAS):
    for j, ct in enumerate(CT):
        ax = axes[i, j]
        for c, col, ls in (("P0", "#6b7280", "--"), ("P2", "#2563eb", "-")):
            d = wb[(wb.condition == c) & (wb.measure == m) & (wb.contrast == ct)].sort_values("bin")
            sg = 1 if m == "FA" else -1; y, lo, hi = sg * d.delta, sg * d.lo, sg * d.hi
            if sg < 0: lo, hi = hi, lo
            ax.plot(d.centre_mm, y, color=col, ls=ls, marker="o", ms=2.2, lw=1.4 if c == "P2" else 0.9)
            if c == "P2": ax.fill_between(d.centre_mm, lo, hi, color=col, alpha=0.15, lw=0)
        ax.axhline(0, color="#9ca3af", lw=0.6); ax.set_xscale("log")
        ax.set_xticks([20, 30, 50, 100]); ax.set_xticklabels(["20", "30", "50", "100"])
        ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax.set_xlim(min(19.0, xr[0] / 1.15), xr[1] * 1.15)
        if i == 0: ax.set_title(ctn(ct), fontsize=8.5, fontweight="bold")
        if j == 0: ax.set_ylabel(m, fontsize=8, fontweight="bold")
fig.supylabel("Cliff's δ, signed so that > 0 = abnormal in the later group", fontsize=7.5)
fig.supxlabel("distance between region centres (mm, log scale); ten bins = deciles among control edges", fontsize=7.5)
fig.legend([Line2D([], [], color="#2563eb", lw=1.4, marker="o", ms=2.2), Line2D([], [], color="#6b7280", lw=0.9, ls="--", marker="o", ms=2.2)],
           [f"primary: {PL}, adjusted ({grp(ncur['P2'])}), with 95% bootstrap band",
            f"pooled: all participants with a diagnosis at the scan, unadjusted ({grp(ncur['P0'])})"],
           loc="outside upper center", ncol=1, frameon=False)
NOTES["fig4"] = dict(n_primary=ncur["P2"], n_pooled=ncur["P0"], centre_mm=list(xr))
save(fig, "fig_ms4_length_it5L.png")

# ---------------- Figure 5: short - long forest across analyses
s1 = pd.read_csv(P1 / "sr_lr_summary.csv").assign(c=lambda d: d.condition.str.split().str[0])
sd = pd.read_csv(P5 / "dkt/phase1/sr_lr_summary.csv").assign(c=lambda d: "DKT " + d.condition.str.split().str[0])
S = pd.concat([s1, sd], ignore_index=True); S = S[S.kind == "TR"].copy()
# CANONICAL.md (a): the C0 and C2 all-edge rows are Phase 2's stored quartile statistic (one source for every document)
CANON_Q = P2 / "tables/cutoffs_uniform_v3.csv"
_q = pd.read_csv(CANON_Q, float_precision="round_trip"); _q = _q[_q.scheme == "Quartiles (published)"]
CANON_LOG = []
for _c, _p in (("C0", "P0"), ("C2", "P2")):
    for ct in CT:
        _r = _q[(_q.condition == _p) & (_q.contrast == ct)]
        _i = S.index[(S.c == _c) & (S.contrast == ct)]
        if len(_r) != 1 or len(_i) != 1:
            raise SystemExit(f"Figure 5: no unique canonical row for {_c}/{_p} {ct}")
        _r = _r.iloc[0]
        if int(_r.n_cells) != int(S.loc[_i[0], "n_cells"]) or abs(_r.sr_mean - S.loc[_i[0], "sr_mean"]) > 1e-3 \
                or abs(_r.lr_mean - S.loc[_i[0], "lr_mean"]) > 1e-3:
            raise SystemExit(f"Figure 5: Phase 2's {_p} {ct} row is not the same statistic as Phase 1's {_c} row")
        CANON_LOG.append((_c, ct, float(S.loc[_i[0], "diff"]), float(S.loc[_i[0], "ci_lo"]), float(S.loc[_i[0], "ci_hi"]),
                          float(_r["diff"]), float(_r.lo), float(_r.hi)))
        S.loc[_i[0], ["diff", "ci_lo", "ci_hi"]] = [float(_r["diff"]), float(_r.lo), float(_r.hi)]
for _x in CANON_LOG:
    print("Figure 5 canonical (Phase 1 -> Phase 2): %s %s %+.4f [%+.4f, %+.4f] -> %+.4f [%+.4f, %+.4f]" % _x)


def row_n(c):
    r = S[S.c == c].set_index("contrast")
    if c == "C4":                                   # matched separately for each contrast
        return {ct: (int(r.loc[ct, "n_first"]), int(r.loc[ct, "n_second"])) for ct in CT}
    return {"CN": int(r.loc["CN-MCI", "n_first"]), "MCI": int(r.loc["CN-MCI", "n_second"]), "AD": int(r.loc["CN-AD", "n_second"])}


n_c0 = sum(row_n("C0").values()); n_c1 = sum(row_n("C1").values())
if row_n("C0") != n0:
    raise SystemExit(f"Figure 5: the pooled row's n {row_n('C0')} is not condition_notes C0 {n0}")
# 'before QC' only when the pooled sample keeps a session that quality control left out (at the scan it has no diagnosis)
ROWS = [("C0", f"This study, pooled\n(n = {n_c0}{', before QC' if n0 != n0q else ''})"),
        ("C1", f"This study, {PL}\n(n = {n_c1}, unadjusted)"), ("C2", f"This study, primary\n({PL}, adjusted)"), ("C3", "+ vendor ComBat"),
        ("C4", f"Propensity-matched\n({PL}, unadjusted)"), ("C5", "+ atrophy and lesions"), ("C8", "Siemens only"),
        ("DKT C2", "DKT parcellation, primary\n(streamline-length ruler)")]
COL3 = {"CN-MCI": "#2563eb", "CN-AD": "#ea580c", "MCI-AD": "#16a34a"}
fig, ax = plt.subplots(figsize=(W_IN, 4.6), layout="constrained")
for k, (c, labx) in enumerate(ROWS):
    y0 = len(ROWS) - 1 - k
    if k % 2 == 0: ax.axhspan(y0 - 0.5, y0 + 0.5, color="#f3f4f6", zorder=0, lw=0)
    for j, ct in enumerate(CT):
        r = S[(S.c == c) & (S.contrast == ct)]
        if not len(r): continue
        r = r.iloc[0]; yy = y0 + (1 - j) * 0.25
        ax.plot([r.ci_lo, r.ci_hi], [yy, yy], color=COL3[ct], lw=1.2)
        ax.scatter([r["diff"]], [yy], color=COL3[ct], s=14, zorder=3, label=ctn(ct) if k == 0 else None, linewidths=0)
ax.axvline(0, color="#6b7280", ls="--", lw=0.8); ax.set_yticks(range(len(ROWS))[::-1]); ax.set_yticklabels([r[1] for r in ROWS])
ax.set_ylim(-0.6, len(ROWS) - 0.4); ax.tick_params(axis="y", length=0)
ax.set_xlabel("mean |δ|, short-range cells − long-range cells (95% subject-level bootstrap interval)\n> 0: larger effects on short edges")
fig.legend(loc="outside upper center", ncol=3, title="contrast", frameon=False)
NOTES["fig5"] = dict(rows=[c for c, _ in ROWS], n={c: row_n(c) for c, _ in ROWS},
                     n_cells={src: int(S[S.c == c].n_cells.iloc[0]) for src, c in (("recipe_v4", "C2"), ("dkt", "DKT C2"))},
                     canonical_source=str(CANON_Q), canonical_rows={"C0": "P0", "C2": "P2"},
                     ci_all={c: {ct: [float(v) for v in S[(S.c == c) & (S.contrast == ct)][["diff", "ci_lo", "ci_hi"]].iloc[0]]
                                 for ct in CT if len(S[(S.c == c) & (S.contrast == ct)])} for c, _ in ROWS},
                     ci={c: {ct: [float(v) for v in S[(S.c == c) & (S.contrast == ct)][["diff", "ci_lo", "ci_hi"]].iloc[0]] for ct in CT}
                         for c in ("C0", "C2")})
save(fig, "fig_ms5_srlr_it5L.png")

# ---------------- Figure 6: prediction by feature family (primary scores)
Mo = pd.read_csv(P4 / "results/models.csv"); Mo = Mo[(Mo["sample"] == "primary") & (Mo.group == "all")]
p4n = json.load(open(P4 / "notes.json"))["n"]["primary"]
TGT = [("cdrsb", "CDR-SB"), ("adas13", "ADAS-Cog 13"), ("phc_mem", "Memory composite"), ("phc_exf", "Executive composite")]
LAD = ["C", "C+F1", "C+F1-2", "C+F1-3", "C+F1-4"]; XL = ["covariates", "+ whole\nbrain", "+ short/long\nrange", "+ excep-\ntions", "+ archi-\ntecture"]
LDX = ["C+Dx+F1", "C+Dx+F1-2", "C+Dx+F1-3", "C+Dx+F1-4"]
# the key comparison (all four families added to covariates + diagnosis) with its 95% bootstrap interval, printed in each panel:
# the bars show the spread of R² over repeats, not the uncertainty of this gain
Cm = pd.read_csv(P4 / "results/comparisons.csv")
Cm = Cm[(Cm["sample"] == "primary") & (Cm.group == "all") & (Cm.model == LDX[-1]) & (Cm.versus == "C+Dx")].set_index("target")
_b6 = lambda x: next((f"{x:+.{k}f}" for k in range(3, 8) if float(f"{x:+.{k}f}") != 0), f"{x:+.7f}").replace("-", "−")   # a bound that rounds to 0 gets the decimals that show its side
fig, axes = plt.subplots(2, 2, figsize=(W_IN, 5.0), layout="constrained")
fig.get_layout_engine().set(h_pad=0.05, w_pad=0.05)
n6, gain6 = {}, {}
for ax, (t, nm) in zip(axes.flat, TGT):
    m = Mo[Mo.target == t].set_index("model"); x = np.arange(len(LAD))
    nt = m.loc[LAD + ["C+Dx"] + LDX, "n"].astype(int)
    if nt.nunique() != 1 or int(nt.iloc[0]) != sum(p4n[t].values()):
        raise SystemExit(f"Figure 6, {t}: models.csv n {sorted(nt.unique())} against notes.json {p4n[t]}")
    n6[t] = dict(p4n[t], total=int(nt.iloc[0]))
    v = m.loc[LAD]; ax.errorbar(x, v["mean"], yerr=[v["mean"] - v.lo, v.hi - v["mean"]], color="#2563eb", marker="o", ms=3, capsize=2, lw=1.1, elinewidth=0.8)
    vd = m.loc[LDX]
    ax.errorbar(x[1:] + 0.08, vd["mean"], yerr=[vd["mean"] - vd.lo, vd.hi - vd["mean"]], color="#16a34a", marker="s", ms=2.8, capsize=2, lw=1.1, elinewidth=0.8)
    ax.axhline(m.loc["C+Dx", "mean"], color="#111827", ls="--", lw=0.9)
    if t not in Cm.index or int(Cm.loc[t, "n"]) != int(nt.iloc[0]):
        raise SystemExit(f"Figure 6, {t}: no key comparison in comparisons.csv, or its n differs from models.csv")
    g_ = Cm.loc[t]; gain6[t] = [float(g_["diff"]), float(g_.diff_lo), float(g_.diff_hi)]
    ax.text(0.98, 0.04, f"connectome gain over\ncovariates + diagnosis:\n{_b6(g_['diff'])} [{_b6(g_.diff_lo)}, {_b6(g_.diff_hi)}]",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=7, linespacing=1.15, color="#111827")
    ax.set_xticks(x); ax.set_xticklabels(XL); ax.set_title(f"{nm} (n = {int(nt.iloc[0])})", fontsize=8)
    ax.set_ylabel("out-of-sample R²")
fig.legend([Line2D([], [], color="#111827", ls="--", lw=0.9), Line2D([], [], color="#2563eb", marker="o", ms=3, lw=1.1),
            Line2D([], [], color="#16a34a", marker="s", ms=2.8, lw=1.1)],
           ["covariates + diagnosis", "covariates + connectome", "covariates + diagnosis + connectome"],
           loc="outside lower center", ncol=3, frameon=False)
NOTES["fig6"] = dict(n=n6, dashed="C+Dx", green="C+Dx+F1..F1-4", blue="C, C+F1..F1-4", gain=gain6, gain_model=f"{LDX[-1]} over C+Dx",
                     boot=int(json.load(open(P4 / "notes.json"))["boot"]))
save(fig, "fig_ms6_prediction_it5L.png")

NOTES["sizes"] = SIZES
import hashlib
RC3 = Path(os.environ.get("IT5L_RC3", "/data/derivatives/recipe_v4/chains/act10m_r2/iteration5_docs")) / "phase6"
_sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
NOTES["same_as_rc3"] = {}
for k, n in ((2, "heatmap"), (3, "brain"), (4, "length"), (6, "prediction")):
    a, b = O / f"fig_ms{k}_{n}_it5L.png", RC3 / f"fig_ms{k}_{n}_it5.png"
    NOTES["same_as_rc3"][a.name] = dict(rc3=b.name, identical=_sha(a) == _sha(b), sha256_new=_sha(a), sha256_rc3=_sha(b))
    print(f"{a.name} byte-identical to rc3 {b.name}: {_sha(a) == _sha(b)}")
_rc3n = json.load(open(RC3 / "figure_notes_it5.json"))
for _k in ("fig2", "fig3", "fig4", "fig6"):
    NOTES["same_as_rc3"][_k + "_notes_equal"] = json.loads(json.dumps(NOTES[_k], default=int)) == _rc3n[_k]
    print(f"notes {_k} equal to rc3: {NOTES['same_as_rc3'][_k + '_notes_equal']}")
json.dump(NOTES, open(O / "figure_notes_it5L.json", "w"), indent=1, default=int)
print("manuscript figures written to", O)
