"""Iteration 6 (workstream W6): the Supplementary Information v9 = the iteration-5 Supplementary Information v8 (built by
tools/iteration5/it5L_supp.py, which is left unchanged; final draft iteration5_latest_drafts/Supplementary_Information_it5L_supp_5)
plus the new Supplementary Tables S44-S50 for the post hoc analyses added in the revision:
    S44 strongest-edges comparator (A1)              S45 core-coverage beta regression and mediation (A2)
    S46 AAL3 streamline-length rulers (A3)           S47 equivalence tests of the short-minus-long difference (A4)
    S48 prediction with within-fold vendor harmonisation and Extra Trees (A5)
    S49 family-wise control across networks (B1)    S50 tract-segment CSF control (B2; only when tools/iteration6/B2/RESULTS_B2.md
                                                     exists; without it the build has no S50 and says nothing about B2)
The new tables are built by tools/iteration6/it6_tabs.py from the analyses' run outputs (CH/iteration6/<ID>/, read only; every
cell read from its file, nothing retyped); the same functions build the appendix tables of the Phase 11 report (it6_p11.py), so
the two documents print the same numbers. The opening note lists S44-S50 as new in this version.
Changes from it5L_supp.py, nothing else: this docstring; the import path (iteration5 helpers); Supplementary Figs. S1 and S2 are
drawn into IT6_FIGOUT (a new folder) instead of the iteration-5 figure folder, which is read only here (the build checks that
the two drawings are byte-identical to the iteration-5 files); the S44-S50 block after S43; the opening note.
Run ONLY through tools/iteration6/run_it6_supp.sh <it6_supp_<n>> (IT6_TEST=<dir> for a test build that copies nothing).

Docstring of it5L_supp.py follows.
Iteration 5 'latest' (11 Nov 2026): the Supplementary Information v8. A COPY of it5_supp.py, which is left unchanged (it built the
rc3 Supplementary_Information_v8 that is in iteration_5_Reviewed/, and it now refuses to run because the 3-million-streamline re-run
on labels at scan exists). Run ONLY through the latest run script (chain.P(1..5) = the labels-at-scan re-run; chain.P(7) = the new
figure folder act10m_r2/iteration5_latest/figures/phase7; the Word file goes to iteration5_latest/docs5 and is copied, cp -n, to
exp/docs/iit_dipanjan/iteration5_latest_drafts/):
    tools/iteration5/run_it5L_docs.sh it5L_supp.py it5L_supp_<n>          (after it5L_supp_figures.py)
Rules: the user's decisions of 10 Nov (tools/iteration5/BRIEF_latest.md, section 'Supplementary v8 and Phase 6'); the audit rows
S-01 … S-49 of iteration5_latest/audit/audit_supp_p6.csv; iteration5_latest/CANONICAL.md; the coordinator's integration notes of
11 Nov (the 3-million-streamline numbers and the checker's four binding points). Changes:
  - n = 530 (earlier analysis) comparisons removed, by extension of the user's decisions 1 and 4 (S-13 … S-22): the introduction
    clauses; Figs. S3, S4, S7 redrawn without the n = 530 series (it5L_supp_figures.py, *_it5L.png); the n = 530 rows/columns of S26,
    S27, S28, S29, S31 and S37(a); S37's 'holds k/m' = q < 0.05 in the expected direction (S-22; every count asserted unchanged
    against the sign of the earlier analysis, which is read for that assertion only).
  - S-03 (Fig. S5 zero line), S-05 (core sizes in the S37 legend), S-06 / CANONICAL (a) (S29's C0 and C2 all-edge rows print Phase 2's
    stored quartile values, scan/phase2/tables/cutoffs_uniform_v3.csv P0/P2; S31's sentence reworded), S-07, S-08, S-09, S-10, S-11,
    S-12 (optional, applied).
  - act3m (S-23 … S-41): the 3-million-streamline re-run on labels at scan (IT5L_3M = chains/act3m/phase1to5_dxscan, scan/phase1 C2):
    S39(a) 3M column (13 effects x 3 contrasts), S39(b) three 3M rows (MCI–AD: 'includes zero with most bootstrap seeds', from the
    independent check's seed summary; never 'below zero'), S39 legend (largest δ change, sign kept, network values, the label-free
    3M core of the 671 from the 3M analysis tree = act3m/phase3 core: 177 edges, 171 shared, Dice 0.92; n; Limbic LRexc-MD n), S40 3M
    column, titles, introduction, S23/S25 notes (S-41). Every 3M cell is checked against act3m/phase1to5_dxscan/comparison/*.csv.
  - New: Supplementary Table S43 (the 193 core edges; Phase 3's Table A1, same sources: scan/phase3 core_edges, the label-free
    frequencies over the 671 from the analysis tree, AAL3 node names and network map) and Supplementary Table S39(c) (the controls-only
    and matched-edge rows without the 32 flagged sessions; Phase 3's Table P3-8; scan/phase3 and the flagged-out root's phase3).
  - P5-035 (audit_phase1to5, a Phase 5 item on this table): S37(a) legend marks its near-cut-off cells and says the 'holds k/m' tallies
    count the same participants (not independent evidence).
  - Docx title 'Supplementary Information'; it5L_set.latest_guard (no removed document, file name, comparison phrase, iteration-4 n).
  - Round 2 (final verification, 11 Nov; only these places change): HA-01 the near-cut-off q of S39(a) in its legend; HA-02 the pooled-
    sample core defined at its first use (Fig. S5 legend); HA-03 S34 'the pooled-sample core (193 edges)'; HA-04 a q below 0.001 always
    with two significant digits (1.0e−03, never '< 0.001'); HA-06 Fig. S5 redrawn by it5L_supp_figures.py with the zero line visible
    (fig_s5_controls_only_it5L.png), the legend's left-axis clause gone; FV-04 title property 'Supplementary Information (revision)'.
Notes of it5_supp.py follow (history).

Iteration 5 copy of tools/iteration4/it4_supp.py: the Supplementary Information (v8) on labels at scan (ADNI's diagnosis at the
diffusion scan, decision 'A', 9 Nov 2026; iteration 4 = v7 used the ADNI enrolment group). Same participants, sessions, design, code,
seeds and settings; only the groups change. Run: tools/iteration5/run_it5_chain.sh it5_supp.py <new version> (it sets chain.P(1..5)
= act10m_r2/phase1to5_dxscan/scan/phase1..5, chain.aroot() = its scratch_tree, FR = the flagged-out root's scan folder, chain.P(7)
and chain.docs_dir() = the new folders under act10m_r2/iteration5_docs/). Output stem unchanged: Supplementary_Information.
Changes from the iteration-4 file (nothing else changes):
  - Figures S1 and S2 are drawn here as fig_s1_lengths_it5.png and fig_s2_exception_strength_it5.png in chain.P(7); S3, S4, S7, S8 are
    read as fig_s{3,4,7,8}_*_it5.png (it5_supp_figures.py); the DKT shares table as dkt_network_shares_it5_<map mtime>.csv.
  - Groups: the 15 participants of the analysis cohort without a usable diagnosis at the scan (group '(no diagnosis at the scan)';
    14 pass quality control, 1 is the session left out by the far-out MD fence) are shown where v7 counted sessions: a column of
    Supplementary Table S23, rows of S25 (reasons from cohort/dx_at_scan/dx_at_scan_counts.json, aggregate), a column of S41. C0q
    equals C0 now (the one QC-failed session has no diagnosis at the scan) and its row of S26 is dropped with a note. S25/S23/S26
    describe where that session is still used from the data (the Phase 1 exception core over the analysis cohort, the C6 edge set),
    not the iteration-4 list (C0, P0, S42, CN quartiles, three-million repeat).
  - One plain statement of the label (intro, Manuscript_Changes_for_Sir S1; S26 legend with n per group and the unlabelled).
  - The earlier analysis (manuscript's 530-participant analysis, the published reference) is named with its enrolment groups.
  - act3m (the three-million-streamline chain, enrolment groups) was NOT re-run on labels at scan: no act3m file is read; its column
    of S39(a) and S40, its rows of S39(b), its core size / Dice and its n say 'not re-run on labels at scan'. The 3-million core is
    not kept: it was defined on all enrolment-grouped participants and would change with the participant set of a labels-at-scan run.
    The build stops if act3m/phase1to5_dxscan appears (then this must be revisited).
  - Seed-fragile and near-cut-off intervals (it5_set rule: a bound within 0.005 of zero; SEED_FRAGILE) are marked where a legend says
    which intervals exclude zero (S37(d), S39(b)); seed range from independent_check/outputs/p1_scan_full.json.
  - S36: the Phase 4 main version (iteration 4's PHC rule); the PHC fix (precision-flagged, non-screening row) reported beside it in
    one sentence; a sentence on intervals that include zero with a small permutation p ('includes zero' is not 'no information').
  - S38: the DKT map is a fixed input of iteration 4 (60 participants enrolled as controls), not re-run on labels at scan.
  - S3 legend: which effects rest on fewer participants is read from the data (v7 fixed 'Limbic LRexc-MD').
  - it5_set.guard() before chain.save_new; leak and wording checks as in tools/iteration5/BRIEF_it4set.md.
  - Fix round 1 (checker of it5rc1): shares printed by pct() (99.8%, not 100%; S32 and S37(b), the latter rebuilt from each
    variant's B file and checked against nulls_variants.csv); no internal version names; S31 'repeats S29' built from the printed
    values; near-cut-off cells (it5_set rule) in the S27, S29, S30 legends, S29 pointing to S37(d)'s seed-fragile interval; S39/S40
    titles say the three-million column was not re-run; 'exception core of core coverage (S27)'; S26 splits the 15 unlabelled;
    S35/S36b name the PHC rule (precision-flag failures from phase4/phc_rule.json); docx title 'Supplementary Information'.
Direct paths (audited; see the report): U/phase1, U/phase2 (IIT_P1/P2_COMPARE) keep: the published reference; ROOT/connectomes/
matrices keep (label-free; groups from labels at scan); /home/ec2-user/exp/cohort/dti.csv keep (screening research group = enrolment
group: SMC identification and the two unreconstructed sessions, labelled 'enrolment group'); R4/cohort/work/_shared/*/acq.json,
R4/lists/cohort_units.csv, R4/lists/t1_choice.csv, R4/cohort/flags.csv, R4/chains/inputs/under30_dw_volumes.txt keep (label-free;
tables grouped by labels at scan); chain.aroot() stages 17 and 19 redirected by the environment (scratch tree on labels at scan);
/data/derivatives/connectomes_uniform_v3/dkt76_network_mapping.csv keep (fixed DKT map, documented exception); R4/cohort/dx_at_scan/
dx_at_scan_counts.json new (aggregate counts of the label rule); it5_set.it4(1)/covariates.csv new (enrolment group of the one
QC-failed session without a diagnosis at the scan, labelled 'enrolled as'); R4/chains/act3m dropped (not re-run).

Iteration 4 docstring follows.
Iteration 4 — the Supplementary Information on recipe v4 (ACT), from a chain root (copy of tools/phase7/p7_supplement.py, adapted):
ACT only; conditions that no longer apply (route, microstructure coverage) left out; S1 and S23 rebuilt for the sessions analysed;
new tables for the flagged-out repeat, the streamline count and the per-network exception burden (S42). Participant identifiers
never appear.
Tables are printed from the chain's unrounded results: true minus signs and en dashes, a value that rounds to zero with four
decimals, q below 0.001 with two significant digits, four decimals where q or p would print 0.050. Where the chain also wrote a
text table, the builder checks its own cells against it (CHECK lines). Figures S3, S4, S7 and S8 come from it4_supp_figures.py
(run it first: the build stops when one is missing, and never embeds the chain's own versions); S1 and S2 are drawn here.
Run: tools/iteration4/run_it4.sh it4_supp.py <new version> [main root] [flagged-out root]"""
import sys as _sys; from pathlib import Path as _Path; _sys.path.insert(0, str(_Path(__file__).resolve().parents[1]))
_sys.path.insert(0, str(_Path(__file__).resolve().parent))      # it5_set (run with python -I: the script folder is not on the path)
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "iteration5"))   # iteration 6: it5_set, it5L_set
import iit_chain as chain; chain.boot()      # IIT_ROOT and the chain settings; no effect when IIT_ROOT is unset
import it5_set
import it5L_set as LS                     # (L is the edge-length array below)
import json, os, re
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import rankdata
from docx import Document
from docx.shared import Pt, RGBColor, Cm
from docx.enum.text import WD_ALIGN_PARAGRAPH

DOCX = chain.doc_path("Supplementary_Information_v9")  # iteration 6: Supplementary_Information_v9_it6_supp_<n>.docx; never overwrites
U = Path("/home/ec2-user/exp/docs/iit_dipanjan"); O = chain.P(7)
P1, P2, P3, P4, P5 = (chain.P(k) for k in range(1, 6))
CMP1 = Path(os.environ.get("IIT_P1_COMPARE", U / "phase1")); CMP2 = Path(os.environ.get("IIT_P2_COMPARE", U / "phase2"))
FIGOUT = Path(os.environ["IT6_FIGOUT"]); assert FIGOUT.is_dir() and not any(FIGOUT.iterdir()), FIGOUT   # iteration 6: new folder
N = json.load(open(O / "numbers.json")); GC = {"CN": "#38bdf8", "MCI": "#84cc16", "AD": "#fb7185"}
ROOT = Path(os.environ["IIT_ROOT"]); FR = Path(os.environ["IIT_IT4_FLAG_ROOT"]); R4 = Path("/data/derivatives/recipe_v4")
# latest: the 3-million-streamline re-run on labels at scan (Phases 1-3; read only). Its label-free exception core of the 671 is
# recomputed from its analysis tree and checked against act3m/phase3 (frozen; P0 = all 671, label-free)
A3M = Path(os.environ.get("IT5L_3M", R4 / "chains/act3m/phase1to5_dxscan")); A3S = A3M / "scan"; A3CMP = A3M / "comparison"
A3M_CORE = R4 / "chains/act3m/phase3/results/core_edges_uniform_v3.csv"
A3M_SEEDS = A3M / "independent_check/outputs2/c3_seed_summary.txt"
for f_ in (A3S / "phase1/effects_long.csv", A3S / "phase1/sr_lr_summary.csv", A3S / "phase1/qc.csv", A3M_CORE, A3M_SEEDS,
           A3S / "scratch_tree/17_edr_exceptions/edr_exception_edge_level_fd_sum_len_mean.csv", A3CMP / "supp_S39a.csv"):
    if not f_.is_file():
        raise SystemExit(f"latest: the 3-million-streamline re-run file {f_} is missing")
if not str(P1).startswith(str(it5_set.SCAN)) or str(FR) != str(it5_set.SCANF) or not str(chain.aroot()).startswith(str(it5_set.SCAN)):
    raise SystemExit(f"run through run_it5_chain.sh: P1 {P1}, FR {FR}, aroot {chain.aroot()} must be the labels-at-scan folders")
UNL = "(no diagnosis at the scan)"                       # the group of the participants without a usable diagnosis at the scan
DXC = json.load(open(R4 / "cohort/dx_at_scan/dx_at_scan_counts.json"))   # aggregate counts of the label rule (no identifiers)
DROP = {"C9", "C10", "C11"}
GR = ["CN", "MCI", "AD"]; PAIRS = ("CN-MCI", "CN-AD", "MCI-AD"); MAINC = ["C0", "C1", "C2", "C3", "C4", "C5", "C6", "C7", "C8"]
LABEL = chain.sample_label()
MINUS = "−"
CTN = {c: c.replace("-", "–") for c in PAIRS}
NETN = {"Salience_VAN": "Salience", "DorsalAttention": "Dorsal attention"}
CHECKS = []                                              # (what, mismatches) printed at the end


# ---------------- number formats
def num(x, nd=3, sign=True, grow=False):
    """x with nd decimals and a true minus; with grow (an interval and the estimate printed with it), a non-zero value that rounds
    to zero gets more decimals (four, up to six) until a digit shows, so that its side of zero can be read (decided from the
    unrounded value) and no '−0.000' or '+0.000' is printed."""
    if x is None or not np.isfinite(x): return ""
    if x == 0: return f"{0:.{nd}f}"                       # an exact zero has no side
    d = nd
    while grow and d < 6 and round(abs(x), d) == 0: d += 1
    return (f"{x:+.{d}f}" if sign else f"{x:.{d}f}").replace("-", MINUS)


def ci(d, lo, hi):
    return f"{num(d, grow=True)} [{num(lo, grow=True)}, {num(hi, grow=True)}]"


def fq(q):
    """q (or p) of a δ: two significant digits below 0.001, four decimals where it would print 0.050, three otherwise."""
    if q is None or not np.isfinite(q): return ""
    if q < 0.001:                     # latest, HA-04: always two significant digits (1.0e−03 too, never '< 0.001')
        m, e = f"{q:.1e}".split("e")
        return f"{m}e{e.replace('-', MINUS)}"
    return f"{q:.4f}" if 0.0495 <= q < 0.0505 else f"{q:.3f}"


def fp(p, floor=0.001):
    """a test or permutation p: '< floor' below it, four decimals where it would print 0.050, three otherwise."""
    if p is None or not np.isfinite(p): return ""
    if p < floor: return f"< {floor:g}"
    return f"{p:.4f}" if 0.0495 <= p < 0.0505 else f"{p:.3f}"


def chain3(x):
    """the chain's own three-decimal format, for the checks against its text tables"""
    return "" if x is None or not np.isfinite(x) else f"{x:+.3f}".replace("-", MINUS)


def clean(s):
    """true minus signs and en dashes in a chain text cell: '-0.278' -> '−0.278', '2e-05' -> '2e−05', 'CN-MCI' -> 'CN–MCI'."""
    s = re.sub(r"(?<![\w.])-(?=\.?\d)", MINUS, s)
    s = re.sub(r"(?<=\de)-(?=\d)", MINUS, s)
    return re.sub(r"\b(CN|MCI)-(MCI|AD)\b", r"\1–\2", s)


def norm(s):
    return clean(str(s)).replace("−0.000", "+0.000").strip()


def check(what, mine, theirs):
    """cells of a rebuilt table against the chain's text table, at the chain's precision"""
    bad = [(a, b) for a, b in zip(mine, theirs) if norm(a) != norm(b)]
    CHECKS.append((what, len(mine), bad[:3], len(bad)))


def word(k):
    return ["no", "one", "two", "three", "four", "five", "six", "seven", "eight", "nine", "ten"][k] if 0 <= k <= 10 else f"{k:,}"


def pct(x):
    """a share as a percentage: one decimal where whole numbers would print 100% (or 0%) for a share that is not exactly that"""
    v = 100 * float(x)
    return f"{v:.1f}%" if (99.5 <= v < 100 or 0 < v < 0.5) else f"{v:.0f}%"


def near(lo, hi, p=None, q=None):
    """it5_set's near-cut-off rule (p or q in 0.04-0.06; an interval bound within 0.005 of zero) as words, e.g.
    'p 0.048; upper bound −0.002'; '' when nothing is near the cut-off"""
    out = []
    if p is not None and np.isfinite(p) and it5_set.fragile(("p", float(p)), 1): out.append(f"p {fp(p)}")
    if q is not None and np.isfinite(q) and it5_set.fragile(("q", float(q)), 1): out.append(f"q {fq(q)}")
    if lo is not None and np.isfinite(lo) and it5_set.fragile(("ci", float(lo), float(hi))):
        b_ = lo if abs(lo) < abs(hi) else hi
        out.append(f"{'lower' if b_ == lo else 'upper'} bound {num(b_, grow=True)}")
    return "; ".join(out)


def span(v):
    v = sorted(int(x) for x in v)
    return "" if not v else (f"{v[0]}" if v[0] == v[-1] else f"{v[0]}–{v[-1]}")


def lst(xs):
    xs = [x for x in xs if x]
    return "" if not xs else xs[0] if len(xs) == 1 else ", ".join(xs[:-1]) + " and " + xs[-1]


def lst_or(xs):
    xs = [x for x in xs if x]
    return "" if not xs else xs[0] if len(xs) == 1 else ", ".join(xs[:-1]) + " or " + xs[-1]


def nets(name):
    return NETN.get(name, name)


def csv(path):
    """A chain table as the chain wrote it: every cell read as text, so a count stays '78' (not '78.0') and '1.000' keeps its digits."""
    return pd.read_csv(path, dtype=str, keep_default_na=False)


def cond(df):
    df = df.copy(); df["c"] = df.condition.astype(str).str.split().str[0]; return df


def v4(s):
    """'Rebuilt' (the working name of these connectomes in the chain) reads 'Recipe v4', in headers and cells alike."""
    return re.sub(r"\brebuilt\b", "recipe v4", re.sub(r"\bRebuilt\b", "Recipe v4", s))


def relabel(df):
    """the earlier pooled analysis on mixed-route connectomes is 'Published' in the phase reports; it was never published.
    Conditions that do not apply to one recipe (route, microstructure coverage) are left out."""
    df = df.copy()
    first = df.columns[0]
    keep = ~df[first].astype(str).str.split().str[0].isin(DROP) & ~df.astype(str).apply(lambda c: c.str.contains("processing route")).any(axis=1)
    df = df[keep]
    ren = {c: v4(str(c)).replace("Published", "Earlier analysis (mixed-route)").replace("published connectomes", "earlier mixed-route connectomes") for c in df.columns}
    df = df.rename(columns=ren); first = df.columns[0]
    df[first] = df[first].replace({"Published": "Earlier analysis (mixed-route)"})
    df = df.replace({"All participants passing rebuild quality control, rebuilt connectomes, unadjusted": "All participants after quality control, unadjusted",
                     "ADNI-3 and ADNI-4 participants passing quality control, unadjusted": f"{LABEL} participants after quality control, unadjusted",
                     "Rebuilt, AAL3 (main)": "Recipe v4, AAL3 (main analysis)"})
    return df.map(lambda v: v4(v) if isinstance(v, str) else v)


# ---------------- Fig S1: edge-length distributions; Fig S2: long-range exception strength
E = dict(np.load(P2 / "edges_uniform_v3.npz", allow_pickle=True)); L, W = E["len"].astype(float), E["fd"].astype(float); sid = E["sid"]
cov = pd.read_csv(P1 / "covariates.csv").set_index("subject_id").loc[sid]; qc = pd.read_csv(P1 / "qc.csv", index_col=0).reindex(cov.index)
pr = ((qc.qc_fail == 0) & (chain.primary(cov) == 1)).values
nP = {g: int((pr & (cov.group == g).values).sum()) for g in GR}
prl = pr & cov.group.isin(GR).values        # labels at scan: P2 = the primary participants with a diagnosis at the scan
conn = ROOT / "connectomes/matrices"; iu = np.triu_indices(154, 1); slen = {}
for s_ in cov.index[pr]:
    f = next(iter(conn.glob(f"SC_AAL166_{s_}_I*_len_mean.csv")), None)
    if f is None: continue
    m_ = np.loadtxt(f, delimiter=",")[:154, :154][iu]; m_ = m_[m_ > 0]
    if m_.size: slen[s_] = float(np.median(m_))
slen = pd.Series(slen)
nS = {g: int(slen.reindex(cov.index[pr & (cov.group == g).values]).notna().sum()) for g in GR}
fig, axes = plt.subplots(1, 2, figsize=(12, 4.2))
for g in GC:
    v = L[pr & (cov.group == g).values]; v = v[np.isfinite(v)]
    axes[0].hist(v, bins=80, range=(0, 160), density=True, histtype="step", lw=1.5, color=GC[g], label=g)
    axes[1].hist(slen.reindex(cov.index[pr & (cov.group == g).values]).dropna(), bins=25, alpha=0.6, color=GC[g], label=g)
for x in (N["SR"], N["LR"]): axes[0].axvline(x, color="#111827", ls="--", lw=1)
axes[0].axvline(N["len_q"][1], color="#111827", lw=1)
axes[0].set_xlabel("distance between region centres, MNI space (mm)"); axes[0].set_ylabel("density"); axes[0].legend(fontsize=8)
axes[0].set_title(f"Connected edges, primary sample\n(dashed: control quartiles {N['SR']:.1f} and {N['LR']:.1f} mm; solid: control median "
                  f"{N['len_q'][1]:.1f} mm)", fontsize=9.5)
axes[1].set_xlabel("participant's median streamline length of connected edges (mm)"); axes[1].set_ylabel("participants"); axes[1].legend(fontsize=8)
plt.tight_layout(); plt.savefig(FIGOUT / "fig_s1_lengths_it5.png", dpi=300); plt.close()
assert (FIGOUT / "fig_s1_lengths_it5.png").read_bytes() == (O / "fig_s1_lengths_it5.png").read_bytes(), "S1 differs from iteration 5's"


def exceptions(k_sd=3.0):
    """exception flags (same rule as everywhere)"""
    X = np.zeros(L.shape, bool)
    for p in range(L.shape[0]):
        l, w = L[p], W[p]; v = np.isfinite(l) & (l > 0) & np.isfinite(w) & (w > 0); nv = int(v.sum())
        if nv < 120: continue
        nb = int(np.clip(nv // 120, 3, 30)); ed = np.unique(np.nanquantile(l[v], np.linspace(0, 1, nb + 1)))
        ids = np.full(L.shape[1], -1); ids[v] = np.searchsorted(ed[1:-1], l[v], side="right")
        for b in np.unique(ids[v]):
            m = v & (ids == b); vv = w[m]
            if vv.size >= 20: X[p, m] = w[m] > vv.mean() + k_sd * vv.std(ddof=1)
    return X


X = exceptions()
fig, ax = plt.subplots(figsize=(7, 4)); pos = 0; ticks = []; nOrd, nExc = {}, {}
for g in GC:
    ex, od = [], []
    for p in np.flatnonzero(pr & (cov.group == g).values):
        lr = np.isfinite(L[p]) & (L[p] > N["LR"]) & np.isfinite(W[p])
        if (lr & X[p]).sum(): ex.append(np.median(W[p][lr & X[p]]))
        od.append(np.median(W[p][lr & ~X[p]]))
    nOrd[g], nExc[g] = len(od), len(ex)
    bp = ax.boxplot([od, ex], positions=[pos, pos + 1], widths=0.6, patch_artist=True, showfliers=False)
    for b in bp["boxes"]: b.set_facecolor(GC[g]); b.set_alpha(0.7)
    ticks += [(pos, f"{g}\nordinary"), (pos + 1, f"{g}\nexception")]; pos += 3
ax.set_yscale("log"); ax.set_xticks([t[0] for t in ticks]); ax.set_xticklabels([t[1] for t in ticks], fontsize=8)
ax.set_ylabel("participant's median SIFT2 weight (log)"); ax.set_title("Long-range edges: ordinary against EDR-exception", fontsize=9.5)
plt.tight_layout(); plt.savefig(FIGOUT / "fig_s2_exception_strength_it5.png", dpi=300); plt.close()
assert (FIGOUT / "fig_s2_exception_strength_it5.png").read_bytes() == (O / "fig_s2_exception_strength_it5.png").read_bytes(), "S2 differs"

# ---------------- sample sizes used in many legends
NOTES2 = json.load(open(P2 / "tables/notes_uniform_v3.json"))
nn3 = lambda d: f"CN {d['CN']}, MCI {d['MCI']}, AD {d['AD']}"
n_P2, n_P0 = NOTES2["P2"]["n"], NOTES2["P0"]["n"]
DEF_P = (f"P2 = primary sample ({LABEL} after quality control, adjusted for age, sex and education; {nn3(n_P2)}); "
         f"P0 = pooled sample (all phases, unadjusted; {nn3(n_P0)})")
CUT_V = f"≤ {N['SR']:.1f} / > {N['LR']:.1f} mm"

# ---------------- document
doc = Document(); st = doc.styles["Normal"]; st.font.name = "Times New Roman"; st.font.size = Pt(10)
for sec in doc.sections: sec.left_margin = sec.right_margin = sec.top_margin = sec.bottom_margin = Cm(1.8)
doc.add_heading("Supplementary Information (revision)", level=0)
INTRO = doc.add_paragraph(); r = INTRO.add_run(
    "Connection length, white-matter diffusivity and a shared exception core across the Alzheimer's disease spectrum. All new "
    "results are from connectomes reconstructed with one prespecified recipe (distortion correction, same-visit T1, anatomically "
    "constrained tractography with ten million streamlines) for every session. Diagnostic groups are ADNI's diagnosis at the "
    "diffusion scan (main text, Methods; Supplementary Table S26)."); r.italic = True   # latest: the n = 530 clauses go (S-13)
# the rest (which items are new or updated) is added at the end, from the headings


def table(df, size=7, rel=True):
    df = relabel(df) if rel else df
    t = doc.add_table(rows=1, cols=len(df.columns)); t.style = "Light Grid Accent 1"
    # a numeric column holding only whole numbers is a count: print 78, not 78.0 (columns read as text print as written)
    whole = [pd.api.types.is_float_dtype(df.iloc[:, j]) and df.iloc[:, j].notna().any()
             and bool(df.iloc[:, j].dropna().map(lambda v: float(v).is_integer()).all()) for j in range(df.shape[1])]
    for i, c in enumerate(df.columns):
        rr = t.rows[0].cells[i].paragraphs[0].add_run(clean(str(c))); rr.bold = True; rr.font.size = Pt(size)
    for row in df.itertuples(index=False, name=None):          # keeps each column's own type (iterrows would turn ints into floats)
        cells = t.add_row().cells
        for i, v in enumerate(row):
            txt = "" if (isinstance(v, (float, np.floating)) and np.isnan(v)) else (str(int(v)) if whole[i] else str(v))
            rr = cells[i].paragraphs[0].add_run(clean(txt)); rr.font.size = Pt(size)


def part(text):
    pp = doc.add_paragraph(); rr = pp.add_run(text); rr.bold = True; rr.font.size = Pt(9)


def item(title, legend, df=None, png=None, size=7, width=16, parts=None, rel=True):
    """heading, figure or table(s), legend; parts = [(label, df, size), ...] prints several tables, each under its label"""
    doc.add_heading(title, level=2)
    if png is not None:
        doc.add_picture(str(png), width=Cm(width)); doc.paragraphs[-1].alignment = WD_ALIGN_PARAGRAPH.CENTER
    if df is not None: table(df, size, rel)
    for lab, d_, sz in (parts or []):
        part(lab); table(d_, sz, rel)
    pp = doc.add_paragraph(); rr = pp.add_run(legend); rr.font.size = Pt(9); rr.italic = True


def redrawn(name, chain_png):
    """The figure redrawn by it5_supp_figures.py (labels at scan). There is no fallback: the chain's own figure (chain_png) carries
    the old wording or wrong legend markers (for S8, phase5/fig_p5_slopes_dkt.png draws AAL3 open and DKT filled in its legend),
    so a missing redraw stops the build."""
    f = O / name
    if not f.is_file():
        raise SystemExit(f"{name} missing in {O}: run it5_supp_figures.py first (the chain's {chain_png.name} must not be embedded)")
    return f


# ---------------- facts used by the figure legends
EF1 = cond(pd.read_csv(P1 / "effects_long.csv"))
EF0 = cond(pd.read_csv(CMP1 / "effects_long.csv"))      # latest: the earlier analysis, read ONLY to assert S37's 'expected direction' (S-22)
SAB = "SR/LR, short-/long-range edges; exc, EDR-exception edges"
KEY = [("Limbic AxD, CN–MCI", "WB|Limbic|AxD", "CN-MCI"), ("Salience AxD, CN–MCI", "WB|Salience_VAN|AxD", "CN-MCI"),
       ("Limbic AxD, CN–AD", "WB|Limbic|AxD", "CN-AD"), ("DMN FA, MCI–AD", "WB|DMN|FA", "MCI-AD"),
       ("Limbic LR-MD, CN–MCI", "TR|Limbic|LR-MD", "CN-MCI"), ("Limbic SR-AxD, CN–AD", "TR|Limbic|SR-AxD", "CN-AD"),
       ("Limbic SR-AxD, MCI–AD", "TR|Limbic|SR-AxD", "MCI-AD"), ("Limbic LRexc-MD, CN–MCI", "EX|Limbic|LRexc-MD", "CN-MCI"),
       ("DMN SRexc-RD, CN–AD", "EX|DMN|SRexc-RD", "CN-AD"), ("Frontoparietal SRexc-AxD, MCI–AD", "EX|Frontoparietal|SRexc-AxD", "MCI-AD"),
       ("Core coverage, CN–MCI", "COV|core|coverage", "CN-MCI"), ("Core coverage, CN–AD", "COV|core|coverage", "CN-AD"),
       ("Core coverage, MCI–AD", "COV|core|coverage", "MCI-AD")]


def c6_same(effs, kinds=("EX", "COV")):
    """True when condition C6 gives exactly the C2 estimate for every feature of these kinds (and differs for whole-brain ones)"""
    a = effs[effs.c == "C2"].set_index(["feature", "contrast"]).delta; b = effs[effs.c == "C6"].set_index(["feature", "contrast"]).delta
    j = a.to_frame("a").join(b.to_frame("b"), how="inner"); j["kind"] = [i[0].split("|")[0] for i in j.index]
    eq = (j.a - j.b).abs() < 1e-12
    return bool(len(j) and all(eq[j.kind == k].all() and (j.kind == k).any() for k in kinds) and not eq[j.kind == "WB"].all())


C6SAME = c6_same(EF1)
C6NOTE = ("C6 changes only whole-brain and short-/long-range values; its exception and coverage values equal C2, so C6 is not a "
          "separate test for those rows" if C6SAME else "")
VAR5 = {"aal3": ("AAL3", P1), "dkt": ("DKT", P5 / "dkt/phase1"), "count": ("streamline count", P5 / "aal3_count/phase1"),
        "fa": ("FA weights", P5 / "aal3_fa/phase1")}
EV = {k: cond(pd.read_csv(v[1] / "effects_long.csv")) for k, v in VAR5.items()}
TH = {k: json.load(open(v[1] / "thresholds.json")) for k, v in VAR5.items() if (v[1] / "thresholds.json").is_file()}


def nfull(effs, c="C2"):
    x = effs[(effs.c == c) & (effs.feature == "WB|Limbic|AxD")]
    return {r.contrast: (int(r.n_first), int(r.n_second)) for r in x.itertuples()}


def nof(effs, f, ct, c="C2"):
    r = effs[(effs.c == c) & (effs.feature == f) & (effs.contrast == ct)]
    return (int(r.n_first.iloc[0]), int(r.n_second.iloc[0])) if len(r) else None


def reduced(keys, variants):
    """[(label, [(variant name, n)])] for the key effects whose C2 n is below the full sample in some variant"""
    out = []
    for lab, f, ct in keys:
        red = []
        for k in variants:
            n, full = nof(EV[k], f, ct), nfull(EV[k]).get(ct)
            if n is not None and full is not None and n != full: red.append((VAR5[k][0], n))
        if red: out.append((lab, red))
    return out


absent = {k: [lab for lab, f, ct in KEY if (k in ("aal3", "dkt") or f.startswith(("EX", "COV"))) and nof(EV[k], f, ct) is None] for k in VAR5}
dkt_cut = (f"≤ {TH['dkt']['short_max_mm']:.1f} / > {TH['dkt']['long_min_mm']:.1f} mm" if "dkt" in TH else "")

# ---------------- Supplementary figures
doc.add_heading("Supplementary figures", level=1)
item("Supplementary Fig. S1. Edge-length distributions.",
     f"Left: distance between the centres of the two regions in MNI space for every connected edge, pooled within each group, "
     f"primary sample ({LABEL}; {nn3(nP)}; dashed lines, control quartiles at {N['SR']:.1f} and {N['LR']:.1f} mm; solid line, control "
     f"median {N['len_q'][1]:.1f} mm); this distance defines short and long. Right: each participant's median streamline length of "
     f"connected edges (anatomically constrained tracking; {nn3(nS)}).", png=FIGOUT / "fig_s1_lengths_it5.png")
lw = N["lr_weights"]
item("Supplementary Fig. S2. Long-range edge strength by exception status.",
     "Participant medians of SIFT2 weight for ordinary and EDR-exception long-range edges, by group (primary sample, log scale; "
     + (f"{nn3(nOrd)}, every participant with at least one long-range exception edge" if nOrd == nExc else
        f"ordinary: {nn3(nOrd)}; exception: participants with at least one long-range exception edge, {nn3(nExc)}")
     + "); the median exception "
     f"edge is {min(lw[g][2] for g in GR):.0f}–{max(lw[g][2] for g in GR):.0f} times stronger than the median ordinary edge, by group.",
     png=FIGOUT / "fig_s2_exception_strength_it5.png", width=11)
item("Supplementary Fig. S3. Leading effects under each confound control.",
     "One panel per effect; rows are the conditions of Supplementary Table S26 (C0 pooled to C8 Siemens only). Blue, the primary "
     "analysis (C2); black, the pooled sample (C0); grey, the other conditions. Filled circles, q < 0.05; open, not significant. "
     "Negative δ = higher in the later-stage group; for core coverage, positive δ = lower "
     f"coverage in the later group. {SAB}. " + (C6NOTE + ". " if C6NOTE else "")
     + "n per condition as in Supplementary Table S26"
     + (f" ({lst([lab_ for lab_, _ in reduced(KEY, ['aal3'])])}: fewer, Supplementary Table S27)." if reduced(KEY, ["aal3"]) else "."),
     png=redrawn("fig_s3_key_effects_it5L.png", P1 / "fig_p1_key_effects.png"))
# S4: the earlier analysis is not like for like
CVV = pd.read_csv(P2 / "tables/curves_uniform_v3.csv")
v4_full = all(int(g_.n_first.nunique()) == 1 and int(g_.n_second.nunique()) == 1
              for _, g_ in CVV[CVV.condition.isin(["P0", "P2"])].groupby(["condition", "region", "contrast"]))
# the bins: control deciles of the length in each sample (P0, P2); the last bin starts at the last finite edge and is open above it
lastlo = lambda notes: span(round(max(b for b in notes[c]["bins_mm"] if np.isfinite(b))) for c in ("P0", "P2"))
nbin4 = lambda notes: (lambda k: word(k.pop()) if len(k) == 1 else "/".join(str(v) for v in sorted(k)))({len(notes[c]["bins_mm"]) - 1 for c in ("P0", "P2")})
is_open = lambda notes: all(not np.isfinite(notes[c]["bins_mm"][-1]) for c in ("P0", "P2"))
an4 = (E["i"] < int(chain.S.n_nodes())) & (E["j"] < int(chain.S.n_nodes()))
p0m = cov.group.isin(GR).values & ((qc.in_cohort == 1).values if "in_cohort" in qc else True)      # P0 (it contains P2)
lmax4 = {k_: float(np.nanmax(L[m_][:, an4])) for k_, m_ in (("P2", prl), ("P0", p0m))}       # longest connected analysed edge, MNI ruler
lmax4_txt = (f"the {lmax4['P0']:.1f}-mm maximum" if round(lmax4["P0"], 1) == round(lmax4["P2"], 1) else
             f"the maximum ({lmax4['P2']:.1f} mm in P2, {lmax4['P0']:.1f} mm in P0)")
bins4 = f"{nbin4(NOTES2)} control-decile bins of the MNI distance (the last from {lastlo(NOTES2)} mm to {lmax4_txt})"
item("Supplementary Fig. S4. Length dependence of the group effect: slopes per doubling of edge length.",
     "Rank-based slopes (change in the group effect per doubling of edge length) with 95% bootstrap intervals for whole-brain (left) "
     "and limbic (right) edges; the group effect is signed so that positive = abnormal in the later group (higher MD, AxD or RD, lower "
     f"FA), so a negative slope means shorter edges are more affected. Recipe v4: primary sample (blue; {LABEL}, {nn3(n_P2)}, adjusted "
     f"for age, sex and education) and pooled sample (grey; {nn3(n_P0)}, unadjusted). Filled, permutation "
     f"p < 0.05; open, not significant; dashed line, zero. Bins: {bins4}"
     + ("; every participant contributes to every bin." if v4_full else "."),
     png=redrawn("fig_s4_length_slopes_it5L.png", P2 / "fig_p2_length_slopes.png"))
# S5: the controls-only split
B3 = pd.read_csv(P3 / "results/B_controls_only_split_uniform_v3.csv")
half = n_P2["CN"] // 2
# latest, HA-02: the pooled-sample core is defined at its first use (CANONICAL (d)); its size from Phase 3's core file and the P2 coverage
# rows the dashed lines show, its denominator from the analysis tree's master cohort (label-free)
_A5 = pd.read_csv(P3 / "results/A_core_coverage_uniform_v3.csv")
CORE5 = {int(v) for v in _A5[(_A5.condition == "P2") & _A5.core.astype(str).str.startswith("published")].core_size}
N_MST5 = len(pd.read_csv(chain.aroot() / "00_master/master_cohort.csv", usecols=["subject_id"]))
if len(CORE5) != 1 or CORE5 != {len(pd.read_csv(P3 / "results/core_edges_uniform_v3.csv"))}:
    raise SystemExit("Fig. S5: the dashed core is not Phase 3's pooled-sample core")
CORE5 = CORE5.pop()
item("Supplementary Fig. S5. Coverage differences with a controls-only core.",
     f"Distribution over {int(B3.splits.iloc[0]):,} random splits of the coverage δ when the core is defined in a random half of the "
     f"controls ({half} of the {n_P2['CN']} CN) and coverage is compared between the other {n_P2['CN'] - half} CN, MCI ({n_P2['MCI']}) "
     f"and AD ({n_P2['AD']}), primary sample. Positive δ = lower coverage in the later group. Red line, zero; dashed line, δ with the "
     f"pooled-sample core ({CORE5} edges; exceptions in more than half of the {N_MST5} participants not enrolled with subjective memory "
     "concern; Supplementary Tables S32 and S43).",
     png=redrawn("fig_s5_controls_only_it5L.png", P3 / "fig_p3_controls_only.png"))     # latest, HA-06: redrawn, zero line visible
# S6: which sample, which n
AS = pd.read_csv(P4 / "results/association.csv"); ASp = AS[AS["sample"] == "primary"]
ntest = {g: int((ASp.group == g).sum()) for g in GR}
item("Supplementary Fig. S6. Within-diagnosis associations between connectome measures and cognitive scores.",
     f"Partial Spearman correlations in the primary sample ({LABEL}; n per group depends on the score: "
     + ", ".join(f"{g} {span(ASp[ASp.group == g].n)}" for g in GR) + "; panel titles give the median n), with age, sex and education "
     "removed; * q < 0.05 (Benjamini–Hochberg over the "
     + (f"{ntest['CN']} tests within each group)." if len(set(ntest.values())) == 1 else
        "tests within each group: " + ", ".join(f"{g} {ntest[g]}" for g in GR) + ")."),
     png=P4 / "fig_p4_association.png")
# S7: what each series is, and where n is smaller
red7 = reduced([k for k in KEY if k[1].startswith("EX")], ["aal3", "dkt", "count", "fa"])
g12 = lambda lab: lab.rsplit(", ", 1)[1].split("–")
red7_txt = ("Fewer participants have the exception edges of " + lst([f"{lab} (" + "; ".join(f"{nm} {g12(lab)[0]} {n[0]}, {g12(lab)[1]} {n[1]}" for nm, n in red) + ")"
                                                                     for lab, red in red7])) if red7 else ""
na7 = [f"{lab} is not estimable with {VAR5[k][0]}" for k in VAR5 for lab in absent[k]]
item("Supplementary Fig. S7. Robustness of the leading effects to parcellation and edge weight.",
     "Primary analysis (C2) with AAL3 (main analysis; blue), DKT (orange), and the exception rule with streamline-count (green) or FA "
     f"(purple) weights; filled circles, q < 0.05; open, not significant. Streamline-count and FA weights "
     "change only the exception rule, so they are shown for exception and coverage effects only. "
     + (f"DKT has no MNI atlas here, so with DKT the short and long edges ({dkt_cut}) and the exception rule's length bins use each "
        "participant's mean streamline length. " if dkt_cut else "")
     + (f"{red7_txt}, against {nn3(n_P2)} for the other effects" + (f"; {lst(na7)}" if na7 else "") + ". " if red7_txt else
        (f"{lst(na7)}. " if na7 else ""))
     + f"{SAB}.", png=redrawn("fig_s7_key_effects_it5L.png", P5 / "fig_p5_key_effects.png"), width=13)
ndk = json.load(open(P5 / "dkt/phase2/results/notes_uniform_v3_dkt_P2.json")).get("n", {})
item("Supplementary Fig. S8. Length slopes with the DKT parcellation.",
     "Change in the group effect per doubling of edge length (rank-based slope with 95% bootstrap interval), AAL3 (blue; edge length = "
     "MNI distance between region centres) and DKT (orange; edge length = each participant's mean streamline length, because no MNI "
     f"atlas of DKT was available), primary analysis ({nn3(n_P2)}" + ("" if ndk == n_P2 else f"; DKT {nn3(ndk)}") + "). The group "
     "effect is signed so that positive = abnormal in the later group, so a negative slope means shorter edges are more affected; "
     "filled, permutation p < 0.05; open, not significant.",
     png=redrawn("fig_s8_slopes_dkt_it5L.png", P5 / "fig_p5_slopes_dkt.png"))

doc.add_heading("Supplementary tables", level=1)
# ---------------- S1 (updated): predictor families of Phase 4
FAMS = pd.read_csv(P4 / "feature_families.csv")
FN = {k: list(FAMS.feature[FAMS.family == k]) for k in ("F1", "F2", "F3", "F4")}
NETS4 = list(dict.fromkeys(f.split("_", 1)[1].rsplit("_", 1)[0] for f in FN["F1"] if f.startswith("WB_") and f.endswith("_FA")))
per_net = lambda pre: [f"{p}_{n}_{m}" for p in pre for n in NETS4 for m in ("FA", "DIFF")]
f1x = [f for f in FN["F1"] if f not in per_net(["WB"])]
ARCHW = {"n_exc": "number of exceptions", "within_net_frac": "within-network fraction", "homotopic_frac": "homotopic fraction",
         "core_frac": "core fraction", "participation_frac": "participation fraction", "edr_lambda": "EDR decay λ", "edr_r": "EDR fit r",
         "sr_w_mean": "mean short-range weight", "lr_w_mean": "mean long-range weight", "sr_exception_pct": "short-range exception percentage",
         "mr_exception_pct": "mid-range exception percentage", "lr_exception_pct": "long-range exception percentage",
         "sr_exception_strength": "short-range exception strength", "lr_exception_strength": "long-range exception strength",
         "sr_exc_log_ratio": "short-range exception log ratio", "lr_exc_log_ratio": "long-range exception log ratio", "core_coverage": "core coverage"}
s1 = pd.DataFrame([
    ["Covariates", "3", "age, sex and education"],
    ["F1 whole brain", str(len(FN["F1"])), f"FA and the diffusivity composite in each network"
     + (" and whole-brain RD" if f1x == ["WB_global_RD"] else (f"; {', '.join(f1x)}" if f1x else ""))],
    ["F2 short/long range", str(len(FN["F2"])), "the same within short-range and within long-range edges"
     + ("" if sorted(FN["F2"]) == sorted(per_net(["SR", "LR"])) else " (with others)")],
    ["F3 exceptions", str(len(FN["F3"])), "the same within short-range and within long-range EDR-exception edges"
     + ("" if sorted(FN["F3"]) == sorted(per_net(["SREXC", "LREXC"])) else " (with others)")],
    ["F4 architecture", str(len(FN["F4"])), "; ".join(ARCHW.get(f[5:], f[5:].replace("_", " ")) for f in FN["F4"])],
    ["Connectome features, F1–F4", str(sum(len(v) for v in FN.values())), ""]], columns=["Family", "Features", "Content"])
MODELS = set(pd.read_csv(P4 / "results/models.csv").model)
STEPS = ("F1", "F1-2", "F1-3", "F1-4")
cum_ok = {lab_: all(f"{base}+{s_}" in MODELS for s_ in STEPS) for lab_, base in (("without", "C"), ("with", "C+Dx"))}
alone = [f for f in ("F2", "F3", "F4") if f"C+Dx+{f}" in MODELS]
s1_models = ("The models add the families cumulatively (F1, F1–F2, F1–F3, F1–F4) to the covariates, "
             + ("with or without diagnosis" if all(cum_ok.values()) else "with diagnosis" if cum_ok["with"] else "without diagnosis")
             if any(cum_ok.values()) else "")
if alone:
    s1_models += (("; further models" if s1_models else "Further models") + f" add one family alone ({lst_or(alone)}) to covariates + "
                  "diagnosis (Supplementary Tables S35 and S36)")
item("Supplementary Table S1 (updated). Predictor families of the prediction models.",
     f"Predictors of the prediction models (Supplementary Tables S35, S36 and S36b), on the {len(NETS4)} networks of the analysis "
     f"({lst(nets(n) for n in NETS4)}). Diffusivity composite: mean robust z-score (median and interquartile range over the analysed "
     "participants) of MD, RD and AxD." + (f" {s1_models}." if s1_models else ""), df=s1, size=7, rel=False)

# ---------------- S5–S22 (updated, 12 Nov 2026, the user's request): the complete ranked connectome-metric matrices, recomputed
# for the primary sample. They are the thesis's Appendix A (the adjusted set A1–A18, chosen by the user on 11 Nov), in the order of
# the originally submitted Supplementary Tables S5–S22 (A_k -> S_{k+4}). Cell texts are read from the final thesis draft and asserted
# equal, cell for cell, to the appendix tables (tables.json; the thesis prints the five q = 0.050 cells of A9 with four decimals, so
# those are compared at that precision). Network names follow this supplement (NETN); minus signs and en dashes by clean().
# Landscape pages, as in the original; each heading opens its page section (never before the section break).
from docx.enum.section import WD_SECTION, WD_ORIENT
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.table import Table as _DTable
from docx.text.paragraph import Paragraph as _DPara
APXA = Path("/data/derivatives/recipe_v4/chains/act10m_r2/iteration5_latest/appendixA")
TJA = json.loads((APXA / "primary_adjusted/tables.json").read_text()); TTA = TJA["tables"]
TXA = json.loads((APXA / "texts/texts.json").read_text())
CKA = json.loads((APXA / "primary_adjusted/checks.json").read_text())
THESIS_DRAFT = Path("/home/ec2-user/exp/docs/iit_dipanjan/iteration5_latest_drafts/iit_2_21_Sep_26_reviewed_rebuilt_it5_it5L_thesis_3.docx")
assert len(TTA) == 18 and [t_["appendix_table_number"] for t_ in TTA] == [f"A{k_}" for k_ in range(1, 19)]
assert TJA["meta"]["adjust"] == "age_sex_education" and TJA["meta"]["n"] == {"CN": 316, "MCI": 176, "AD": 97}
assert CKA["phase1_crosscheck"]["condition"].startswith("C2") and CKA["phase1_crosscheck"]["max_abs_diff"]["delta"] < 1e-12, \
    "the diffusion cells are the primary analysis (C2)"
_thd = Document(str(THESIS_DRAFT)); _els = list(_thd.element.body.iterchildren()); THX = {}
for i_, e_ in enumerate(_els):
    if e_.tag != qn("w:p"): continue
    m_ = re.match(r"Table A(\d+)\. (.*)", _DPara(e_, _thd).text)
    if not m_: continue
    j_ = i_ + 1
    while _els[j_].tag != qn("w:tbl"): j_ += 1
    THX[int(m_.group(1))] = (m_.group(2), [[c_.text for c_ in r_.cells] for r_ in _DTable(_els[j_], _thd).rows])
assert sorted(THX) == list(range(1, 19)), sorted(THX)
_REFS = re.compile(r" \[\d+(?:[–,-]\s?\d+)*\]")
GROUP_TXT = {"all": "Group A, the whole connectome: " + _REFS.sub("", TXA["sections"]["A.1"])[0].lower() + _REFS.sub("", TXA["sections"]["A.1"])[1:],
             "range": "Group B, short- and long-range connections: " + TXA["sections"]["A.3"][0].lower() + TXA["sections"]["A.3"][1:],
             "exception_measures": "Group C, EDR-exception connections: " + TXA["sections"]["A.5"][0].lower() + TXA["sections"]["A.5"][1:]}
for g_, s_ in GROUP_TXT.items():
    assert "[" not in s_ and "subject" not in s_, (g_, s_)
METHOD_A = ("These tables give the complete ranked results of the whole-connectome, short-/long-range and EDR-exception analyses for "
            f"the primary sample (ADNI-3, groups by ADNI's diagnosis at the scan: CN {TJA['meta']['n']['CN']}, MCI {TJA['meta']['n']['MCI']}, "
            f"AD {TJA['meta']['n']['AD']}) in nine functional networks; the twelve brainstem nuclei are not among the 154 analysed regions, "
            "so there is no brainstem row. Each cell compares two groups by Cliff's δ with a two-sided Brunner–Munzel test after "
            "adjustment for age, sex and education (each measure regressed on diagnosis, age, sex and years of education by least "
            "squares, with only the covariate terms subtracted), and ranks the networks within each measure by |δ| (equal values in the "
            "row order); q is the Benjamini–Hochberg false discovery rate over the three contrasts of each network and measure for the "
            "whole-connectome measures, and over the nine networks of each measure within a contrast for exception burden and strength "
            "and for the short-/long-range and exception tables. The FA, MD, RD and AxD cells are those of the primary analysis (C2, "
            "Supplementary Table S26). They replace the originally submitted Supplementary Tables S5–S22, which were computed on the "
            "earlier connectomes.")
_th_intro = " ".join(_DPara(e_, _thd).text for e_ in _els if e_.tag == qn("w:p"))
for frag_ in ["after adjustment for age, sex and education", "with only the covariate terms subtracted",
              "ranks the networks within each measure by |δ| (equal values in the row order)",
              "over the three contrasts of each network and measure for the whole-connectome measures",
              "the twelve brainstem nuclei are not among the 154 analysed regions, so there is no brainstem row"]:
    assert frag_ in _th_intro, frag_


def _shade(cell, fill):
    tcpr = cell._tc.get_or_add_tcPr(); sh = OxmlElement("w:shd")
    sh.set(qn("w:val"), "clear"); sh.set(qn("w:color"), "auto"); sh.set(qn("w:fill"), fill); tcpr.append(sh)


def _page(landscape):
    sec = doc.add_section(WD_SECTION.NEW_PAGE)
    w_, h_ = sec.page_width, sec.page_height
    if landscape != (w_ > h_): sec.page_width, sec.page_height = h_, w_
    sec.orientation = WD_ORIENT.LANDSCAPE if landscape else WD_ORIENT.PORTRAIT
    return sec


_sec = _page(True)
_usable_cm = (_sec.page_width - _sec.left_margin - _sec.right_margin) / 360000
for t_ in TTA:
    k_ = int(t_["appendix_table_number"][1:]); snum = k_ + 4
    cap_, cells_ = THX[k_]
    rows_ = [list(r_) for r_ in t_["rows"]]
    # the thesis prints q = 0.050 with four decimals (its rule HA-08): take those cells from the thesis, after asserting the value
    hdr_th, body_th = cells_[0], cells_[1:]
    assert len(body_th) == len(rows_) and [h_.replace("-AD", "–AD").replace("-MCI", "–MCI") for h_ in hdr_th] == t_["columns"], t_["appendix_table_number"]
    for r_, rt_ in zip(rows_, body_th):
        assert len(r_) == len(rt_)
        for j_, (a_, b_) in enumerate(zip(r_, rt_)):
            if a_ != b_:
                m4_ = re.search(r"q=(0\.0\d{3})(?!\d)", b_)
                assert "q=0.050" in a_ and m4_ and 0.0495 <= float(m4_.group(1)) < 0.0505 and b_.replace(m4_.group(0), "q=0.050") == a_, \
                    (t_["appendix_table_number"], a_, b_)
                r_[j_] = b_
    title_, rest_ = cap_.split(" (primary sample, ", 1)
    if t_["kind"] == "matrix":
        title_ = f"{title_}, {t_['contrast_label']}"
    rest_ = "Primary sample, " + rest_
    rest_ = rest_.replace("; " + t_["contrast_label"] + ";", ";", 1) if t_["kind"] == "matrix" else rest_
    rest_ = re.sub(r"\)\. Cell = ", ". Cell = ", rest_, count=1) if t_["kind"] == "matrix" else re.sub(r"\)\.$", ".", rest_)
    legend_ = rest_ + (" " + GROUP_TXT[t_["group"]] if k_ in (1, 7, 13) else "") + (" " + METHOD_A if k_ == 1 else "") \
        + ("" if k_ == 1 else " Method as in Supplementary Table S5.")
    doc.add_heading(clean(f"Supplementary Table S{snum} (updated). {title_}."), level=2)
    df_ = pd.DataFrame(rows_, columns=t_["columns"])
    ncol = len(t_["columns"])
    tb = doc.add_table(rows=1, cols=ncol); tb.style = "Light Grid Accent 1"
    size_ = 6.5 if t_["kind"] == "matrix" else 7
    widths_ = ([2.3] + [(_usable_cm - 2.3 - 1.4) / (ncol - 2)] * (ncol - 2) + [1.4]) if t_["kind"] == "matrix" else \
              [1.2, 3.2, 2.6, 4.2, 3.2, 3.0]
    for i_, c_ in enumerate(t_["columns"]):
        rr = tb.rows[0].cells[i_].paragraphs[0].add_run(clean(c_)); rr.bold = True; rr.font.size = Pt(size_)
    for r_, y_ in zip(rows_, t_["yellow"]):
        cs_ = tb.add_row().cells
        for j_, (v_, yy_) in enumerate(zip(r_, y_)):
            txt_ = nets(v_) if (t_["kind"] == "matrix" and j_ == 0) or (t_["kind"] == "signals" and j_ == 1) else v_
            rr = cs_[j_].paragraphs[0].add_run(clean(txt_)); rr.font.size = Pt(size_)
            label_col = t_["kind"] == "matrix" and j_ in (0, ncol - 1)
            if label_col:
                assert not yy_; rr.bold = True
            elif yy_:
                _shade(cs_[j_], "FFFF00"); rr.bold = t_["kind"] == "matrix"
    for row_ in tb.rows:
        for j_, w_ in enumerate(widths_):
            row_.cells[j_].width = Cm(w_)
    pp = doc.add_paragraph(); rr = pp.add_run(clean(legend_)); rr.font.size = Pt(9); rr.italic = True
    # the printed cells, read back, equal the thesis cells (network names and dashes as printed here)
    back_ = [[c_.text for c_ in r_.cells] for r_ in tb.rows]
    want_ = [[clean(h_) for h_ in t_["columns"]]] + [[clean(nets(v_) if ((t_["kind"] == "matrix" and j_ == 0) or (t_["kind"] == "signals" and j_ == 1)) else v_)
                                                       for j_, v_ in enumerate(r_)] for r_ in rows_]
    assert back_ == want_, t_["appendix_table_number"]
    CHECKS.append((f"S{snum} = thesis {t_['appendix_table_number']}", sum(len(r_) for r_ in back_), [], 0))
_page(False)

# ---------------- S23 (updated): acquisition of the sessions analysed
q = pd.read_csv(P1 / "qc.csv", index_col=0).join(pd.read_csv(P1 / "covariates.csv").set_index("subject_id")[["group", "adni34", "phase"]])
x = q[q.qc_fail == 1].assign(reason=lambda d: d.qc_reason.astype(str).str.replace("R0 below the pipeline density floor", f"density < {chain.S.density_floor():g}")
                                 .str.replace("R0 excluded before the analysis", "excluded before the analysis").str.replace("R3 reconstruction", "")
                                 .str.replace("R4 atlas registration", "failed atlas registration").str.replace("R1 diffusivity level", "median MD above far-out fence")
                                 .str.replace("R2 tensor values", "impossible tensor values")
                                 .str.replace(r",\s*,", ",", regex=True).str.strip(" ,"))
# research group at screening, read for counts only: says why a participant has no CN/MCI/AD group (SMC is held out of every group)
DTI = Path("/home/ec2-user/exp/cohort/dti.csv")
RG = (pd.read_csv(DTI, usecols=["Subject ID", "Research Group"], low_memory=False).drop_duplicates("Subject ID").set_index("Subject ID")["Research Group"]
      if DTI.is_file() else pd.Series(dtype=object))
is_smc = lambda ids: RG.reindex(list(ids)).eq("SMC").values
ng = ~x.group.isin(GR).values; smc_ = ng & is_smc(x.index)
x.loc[smc_, "reason"] = "subjective memory concern (not grouped)"        # held out by design, not a quality-control failure
x["col"] = np.where(ng, "not grouped", x.group.astype(str))
inco = (q.in_cohort == 1) if "in_cohort" in q else pd.Series(True, index=q.index)
kept = x[inco.reindex(x.index).values & ~ng]; kept_g = kept.group.value_counts().reindex(GR, fill_value=0)
# labels at scan: a session left out by quality control but kept in some definitions (in the analysis cohort) may have no diagnosis
# at the scan; it is then in no group comparison at all (iteration 4: the one CN session of the far-out MD fence)
fin = x[inco.reindex(x.index).values & ~smc_]                                    # every in-cohort QC failure, whatever its label
kept_unl = fin[fin.group.astype(str) == UNL]
if len(fin) != len(kept) + len(kept_unl):
    raise SystemExit(f"S23/S25: {len(fin)} in-cohort QC failures, {len(kept)} grouped and {len(kept_unl)} without a diagnosis at the scan")
ENR = pd.read_csv(it5_set.it4(1) / "covariates.csv").set_index("subject_id").group     # enrolment group (iteration 4, frozen), for 'enrolled as'
enr_unl = ENR.reindex(kept_unl.index).value_counts()
enr_txt = ("enrolled as " + lst([(f"{word(int(k))} " if len(kept_unl) > 1 else "") + g for g, k in enr_unl.items()])) if len(enr_unl) else ""
PROSE = {"median MD above far-out fence": "median whole-brain MD above the far-out fence", "impossible tensor values": "impossible tensor values in two or more networks"}
why = sorted(set(fin.reason)); prose_why = "; ".join(PROSE.get(r, r) for r in why)
rule = (f"the {'diffusion-value' if all(r in PROSE for r in why) else 'quality-control'} rule{'s' if len(why) > 1 else ''} ({prose_why})")
# participants who pass quality control but have no usable diagnosis at the scan: out of every group comparison, kept in the
# label-free definitions; their reasons are the label rule's aggregate counts (cohort/dx_at_scan/dx_at_scan_counts.json)
unl = q[(q.qc_fail == 0) & (q.group.astype(str) == UNL)]; n_unl = len(unl); n_unl_prim = int((chain.primary(unl) == 1).sum())
LO = DXC["samples"].get(f"{ROOT.name}/pooled", {}).get("left_out", {}); LOP = DXC["samples"].get(f"{ROOT.name}/primary", {}).get("left_out", {})
if sum(LO.values()) != n_unl or sum(LOP.values()) != n_unl_prim:
    raise SystemExit(f"S25: dx_at_scan_counts.json left_out {LO} / {LOP} does not match the {n_unl} ({n_unl_prim} primary) participants without a diagnosis")
RULE_UNRES = next((k for k in DXC.get("by_rule", {}) if k.startswith("unresolved")), "")
UNRES_WHY = (RULE_UNRES[RULE_UNRES.find("(") + 1:RULE_UNRES.rfind(")")].replace(" d,", " days;").replace(" d ", " days ")
             .replace("before and after disagree or missing", "the visits before and after disagree or one is missing") if "(" in RULE_UNRES else "")
LO_ROWS = {"unresolved": "no usable diagnosis at the scan" + (f" ({UNRES_WHY})" if UNRES_WHY else ""), "non-AD dementia": "non-AD dementia at the scan"}
if set(LO) - set(LO_ROWS):
    raise SystemExit(f"S25: unknown reasons in dx_at_scan_counts.json: {set(LO) - set(LO_ROWS)}")
n_coh = int(inco.sum())
master_n = len(pd.read_csv(chain.aroot() / "00_master/master_cohort.csv", usecols=[0]))   # the Phase 1 exception core's denominator
core_all = master_n == n_coh                       # the exception core (core coverage) is defined over the whole analysis cohort


def sessions(gc):
    """'one CN session'; 'three sessions (2 CN, 1 MCI)'"""
    k = int(gc.sum()); parts = [(g, int(v)) for g, v in gc.items() if v]
    return f"{word(k)} {parts[0][0]} session{'s' if k != 1 else ''}" if len(parts) == 1 else f"{word(k)} sessions ({', '.join(f'{v} {g}' for g, v in parts)})"


# where the grouped sessions left out by quality control (kept) are still used: read once, for S23, S25, S26 and S42
ct = csv(P1 / "tables/conditions.csv")
num_ = lambda c, g: int(ct.loc[ct.Condition == c, g].iloc[0]) if (ct.Condition == c).any() and ct.loc[ct.Condition == c, g].iloc[0].isdigit() else None
c0_ok = all(num_("C0", g) is not None and num_("C0q", g) is not None and num_("C0", g) - num_("C0q", g) == int(kept_g[g]) for g in GR)
_c0 = ct[ct.Condition == "C0"]
in_p0 = len(_c0) == 1 and all(str(_c0[g].iloc[0]).isdigit() and int(_c0[g].iloc[0]) == n_P0.get(g) for g in GR)
CE = json.load(open(P1 / "consistent_edges.json"))        # the C6 edge set: edges reconstructed in >= 90% of grouped primary participants
n_c2 = sum(num_("C2", g) or 0 for g in GR); kept_prim = int((chain.primary(kept) == 1).sum()) if len(kept) else 0
c6_keeps = bool(kept_prim and "n_primary" in CE and CE["n_primary"] == n_c2 + kept_prim)
# labels at scan: the C6 edge set is defined in every primary-phase participant of the analysis cohort, whatever the diagnosis
unl_prim_qc = int((chain.primary(kept_unl) == 1).sum()) if len(kept_unl) else 0
n_coh_prim = int((inco & (chain.primary(q) == 1)).sum())
c6_all = bool("n_primary" in CE and CE["n_primary"] == n_coh_prim == n_c2 + kept_prim + n_unl_prim + unl_prim_qc)
c6_unl = bool(c6_all and unl_prim_qc)
c0_same = bool(c0_ok and not len(kept))           # C0q (C0 after the QC rules) is then the same sample as C0
if c0_same:
    _e0 = cond(pd.read_csv(P1 / "effects_long.csv")); _a = _e0[_e0.c == "C0"].set_index(["feature", "contrast"]).delta
    _b = _e0[_e0.c == "C0q"].set_index(["feature", "contrast"]).delta
    c0_same = bool(len(_a) and _a.index.equals(_b.index) and np.allclose(_a, _b.reindex(_a.index), rtol=0, atol=1e-12, equal_nan=True))
    if not c0_same: print("NOTE S26: C0 and C0q have the same n but different estimates; C0q kept")
UNL_USES = ((["the exception core of core coverage (Supplementary Table S27; defined in all " + f"{n_coh} participants of the analysis cohort, "
               "whatever their diagnosis)"] if core_all else []) + (["the C6 edge set (Supplementary Table S26)"] if c6_unl else []))
UNL_USES_SHORT = ((["the exception core of core coverage (Supplementary Table S27)"] if core_all else [])
                  + (["the C6 edge set (Supplementary Table S26)"] if c6_unl else []))
_q3m = pd.read_csv(A3S / "phase1/qc.csv", index_col=0)
_m3m = set(pd.read_csv(A3S / "scratch_tree/00_master/master_cohort.csv", usecols=["subject_id"]).subject_id)
IN_3M_CORE = bool(len(kept_unl) and (_q3m.reindex(kept_unl.index).qc_fail == 0).all() and set(kept_unl.index) <= _m3m)
if IN_3M_CORE:
    UNL_USES.append("the exception core of the three-million-streamline repeat (Supplementary Table S39; it passes quality control "
                    "there)")
    UNL_USES_SHORT.append("the exception core of the three-million-streamline repeat (Supplementary Table S39)")
del _q3m
ST = pd.read_csv(chain.aroot() / "19_network_analysis/functional/network_exception_range_stats.csv")      # Supplementary Table S42
NB42 = ST[ST.measure.str.endswith("Burden")]
n42 = {g: int(NB42["n_" + g].iloc[0]) for g in GR} if len(NB42) and NB42[[f"n_{g}" for g in GR]].nunique().eq(1).all() else None
in_42 = bool(c0_ok and len(kept) and n42 is not None and all(n42[g] == num_("C0", g) for g in GR))      # S42 = all grouped participants
# the short/long cut-offs: control quartiles of the MNI distance over connected edges, pooled over the CN of all grouped participants
TH0 = pd.read_csv(chain.aroot() / "17_edr_exceptions/edr_exception_thresholds.csv").iloc[0]
in_th = bool(c0_ok and len(kept) and kept_g["CN"] and str(TH0.get("source_group", "")).startswith("CN")
             and int(TH0.get("n_subjects", -1)) == sum(num_("C0", g) for g in GR))
th_txt = ""
if in_th:
    an0 = (E["i"] < int(chain.S.n_nodes())) & (E["j"] < int(chain.S.n_nodes()))
    m0 = ((cov.group == "CN") & (qc.qc_fail == 0)).values                       # the control pool without the kept sessions
    v0, w0 = L[m0][:, an0], W[m0][:, an0]; q0 = np.percentile(v0[np.isfinite(v0) & np.isfinite(w0) & (w0 > 0)], [25, 75])
    same_d = next((d_ for d_ in (3, 2, 1) if round(q0[0], d_) == round(TH0.short_max_mm, d_) and round(q0[1], d_) == round(TH0.long_min_mm, d_)), None)
    th_txt = (f"the definition of short and long edges, the control quartiles of the MNI distance ({TH0.short_max_mm:.1f} / {TH0.long_min_mm:.1f} mm; "
              + (f"the same to {word(same_d)} decimal{'s' if same_d > 1 else ''} without it)" if same_d else f"{q0[0]:.1f} / {q0[1]:.1f} mm without it)"))


rows, ge = [], []
# labels at scan: the sessions after quality control without a usable diagnosis at the scan get a column of their own (they were in a
# group with enrolment labels), so the Total column still counts every session after quality control
for s_ in cov.index[(qc.qc_fail == 0).values & (cov.group.isin(GR) | (cov.group.astype(str) == UNL)).values]:
    u_ = next(iter(conn.glob(f"SC_AAL166_{s_}_I*_len_mean.csv")), None)
    if u_ is None: continue
    unit = u_.name[len("SC_AAL166_"):-len("_len_mean.csv")]
    a_ = R4 / f"cohort/work/_shared/{unit}/acq.json"
    if not a_.is_file(): continue
    a = json.load(open(a_)); shl = [float(b) for b in a.get("shells", [])]; nd = a.get("shell_sizes", [])
    dw = [(b, n) for b, n in zip(shl, nd) if b > 50]; ndw = sum(n for _, n in dw); n1000 = sum(n for b, n in dw if abs(b - 1000) < 50)
    rows.append(dict(Phase=cov.at[s_, "phase"], Manufacturer=cov.at[s_, "vendor"], Voxel="×".join(f"{v:.2f}".rstrip("0").rstrip(".") for v in a.get("vox", [])),
                     b=", ".join(str(int(b)) for b, _ in dw), Directions=str(ndw) if len(dw) <= 1 else f"{ndw} ({n1000} at b = 1000)",
                     b0=sum(n for b, n in zip(shl, nd) if b <= 50), group=cov.at[s_, "group"]))
    if str(cov.at[s_, "vendor"]).upper() == "GE":
        c_ = a.get("cropped") or {}
        hv = (np.mean([c_["vox_to"][k] * c_["matrix_to"][k] / c_["matrix_from"][k] for k in (0, 1)]) if c_.get("matrix_from") else np.nan)
        ge.append(dict(phase=cov.at[s_, "phase"], mf=tuple(c_.get("matrix_from", [])), hv=hv))
acq = pd.DataFrame(rows); GE = pd.DataFrame(ge)
if len(acq):
    UNLC = "No diagnosis at the scan"
    t23 = (acq.groupby(["Phase", "Manufacturer", "Voxel", "b", "Directions", "b0", "group"]).size().unstack(fill_value=0)
           .reindex(columns=GR + ([UNL] if (acq.group.astype(str) == UNL).any() else []), fill_value=0).rename(columns={UNL: UNLC}))
    t23["Total"] = t23.sum(1); t23 = t23.reset_index().rename(columns={"b": "b-values (s/mm²)", "b0": "b=0 volumes", "Voxel": "Voxel (mm)"})
    t23 = t23.sort_values(["Phase", "Manufacturer", "Total"], ascending=[True, True, False])
    tot = {g: int(t23[g].sum()) for g in GR}; tot_unl = int(t23[UNLC].sum()) if UNLC in t23 else 0
    if tot_unl != n_unl or tot != n_P0:
        print(f"NOTE S23: acquisition table counts {tot} + {tot_unl} unlabelled differ from P0 {n_P0} + {n_unl}")
    if len(GE) and GE.hv.notna().all() and GE.mf.nunique() == 1:
        mf = GE.mf.iloc[0]; fam = np.where(GE.phase == "ADNI-2", "ADNI-2", "later")
        rng = lambda v: f"{v.min():.2f}" if round(v.min(), 2) == round(v.max(), 2) else f"{v.min():.2f}–{v.max():.2f}"
        hv_txt = lst([f"about {rng(GE.hv[fam == 'later'])} mm for ADNI-3 or ADNI-4 scans" if (fam == "later").any() else "",
                      f"{rng(GE.hv[fam == 'ADNI-2'])} mm for ADNI-2 scans" if (fam == "ADNI-2").any() else ""])
        ge_txt = (f"Values are from the DICOM headers of each session, except the GE voxel sizes: the scanner reconstructs GE scans on a "
                  f"{mf[0]} × {mf[1]} in-plane grid ({hv_txt}), and the table gives the acquired grid to which the recipe returned them.")
    else:
        ge_txt = ("Values are from the DICOM headers of each session; GE scans that the scanner interpolated in-plane are given on the "
                  "acquired grid to which the recipe returned them.")
    item("Supplementary Table S23 (updated). Diffusion acquisition of the sessions after quality control.",
         (f"Sessions after quality control ({sum(tot.values()) + tot_unl} in all: {nn3(tot)} by diagnosis at the scan, and {tot_unl} "
          f"without a usable diagnosis at the scan, left out of every group comparison; Supplementary Table S25)" if tot_unl else
          f"Sessions after quality control ({nn3(tot)} by diagnosis at the scan; {sum(tot.values())} in all)")
         + " by ADNI phase, manufacturer, voxel size, diffusion weighting, number of diffusion-weighted directions and b = 0 volumes"
         + (f"; the pooled analyses ({lst(['C0', 'P0' if in_p0 else '', 'Supplementary Table S42' if in_42 else ''])})"
            + (" and the C6 edge set" if c6_keeps else "") + f" also keep the {sessions(kept_g)} with {prose_why} (Supplementary Table S25)"
            if len(kept) and c0_ok else
            f"; the {sessions(kept_g)} with {prose_why} {'is' if len(kept) == 1 else 'are'} described in Supplementary Table S25" if len(kept) else "")
         + (f"; the definition{'s' if len(UNL_USES) > 1 else ''} of {lst(UNL_USES_SHORT)} also "
            f"keep{'s' if len(UNL_USES) == 1 else ''} the {word(len(kept_unl))} session{'s' if len(kept_unl) > 1 else ''} with {prose_why}, "
            f"which {'has' if len(kept_unl) == 1 else 'have'} no diagnosis at the scan (Supplementary Table S25)" if len(kept_unl) and UNL_USES else "")
         + f". {ge_txt} For multi-shell scans only the b = 1000 s/mm² shell was used (its directions in parentheses).", df=t23, size=6.2)

# ---------------- S25: exclusions, and (labels at scan) the participants without a usable diagnosis at the scan
if len(kept_unl):                       # e.g. the far-out MD session: enrolled as CN, no diagnosis at the scan (Manuscript_Changes S12)
    x.loc[kept_unl.index, "reason"] = x.loc[kept_unl.index, "reason"] + (f" ({enr_txt}; no diagnosis at the scan)" if enr_txt else " (no diagnosis at the scan)")
tab = x.groupby(["reason", "col"]).size().unstack(fill_value=0).reindex(columns=GR + ["not grouped"], fill_value=0)
tab[f"of which {LABEL}"] = x.groupby("reason").adni34.sum() if chain.sample() == "adni34" else x.assign(_p=chain.primary(x)).groupby("reason")._p.sum()
qc_rows = sorted(r_ for r_ in tab.index if not r_.endswith("(not grouped)"))
for k_, v_ in LO.items():               # pass quality control, no usable diagnosis at the scan (aggregate counts of the label rule)
    tab.loc[LO_ROWS[k_]] = [0, 0, 0, int(v_), int(LOP.get(k_, 0))]
tab = tab.loc[[r_ for r_ in tab.index if r_.endswith("(not grouped)")] + qc_rows + [LO_ROWS[k_] for k_ in LO]].astype(int)
rz_unl = int((pd.read_csv(P4 / "p4_data.csv", usecols=["group"]).group.astype(str) == UNL).sum()) == n_unl   # robust-z reference set
s25 = "Participants left out of the analyses or of the group comparisons, by reason and group (diagnosis at the scan; no identifiers)."
nots = []
if smc_.any():
    nots.append("participants enrolled with subjective memory concern, who are held out of every analysis")
if n_unl:
    keep14 = ["the quality-control rules"] + (["the exception core of core coverage in Supplementary Table S27"] if core_all else []) \
             + (["the C6 edge set"] if c6_all else []) \
             + (["the reference values of the robust z-scores of Supplementary Table S1"] if rz_unl else [])
    nots.append(f"the {n_unl} participants who pass quality control but have no CN, MCI or AD diagnosis at the scan ("
                + lst([f"{LO[k_]} with {LO_ROWS[k_].split(' (')[0].replace('no usable diagnosis at the scan', 'no usable diagnosis').replace(' at the scan', '')}"
                       for k_ in LO]) + "), who are left out of every group comparison and kept in the definitions that do not use diagnosis ("
                + lst(keep14) + ")")
if len(kept_unl) and UNL_USES:
    nots.append(f"the {word(len(kept_unl))} session{'s' if len(kept_unl) > 1 else ''} with {prose_why}"
                + (f" ({enr_txt}; no diagnosis at the scan)" if enr_txt else " (no diagnosis at the scan)")
                + f", kept only in the definition{'s' if len(UNL_USES) > 1 else ''} of " + lst(UNL_USES))
if nots:
    s25 += " Not grouped: " + ("; ".join(nots[:-1]) + "; and " + nots[-1] if len(nots) > 1 else nots[0]) + "."
if c0_ok and len(kept):
    uses = (["condition C0 (Supplementary Table S26)"]
            + (["the pooled sample P0 of the length and exception-core analyses (Supplementary Fig. S4 and Supplementary Tables S31–S34)",
                "the definition of the pooled-sample exception core"] if in_p0 else [])
            + (["the per-network exception burden and strength (Supplementary Table S42)"] if in_42 else [])
            + ([f"the definition of the C6 edge set, which uses all {CE['n_primary']} grouped {LABEL} participants (Supplementary Table S26)"]
               if c6_keeps else [])
            + ([th_txt] if th_txt else []))          # the three-million-streamline repeat (act3m) was not re-run on labels at scan
    s25 += (f" The {sessions(kept_g)} with {prose_why} {'is' if len(kept) == 1 else 'are'} kept only in "
            + (uses[0] if len(uses) == 1 else f"these analyses: {'; '.join(uses[:-1])}; and {uses[-1]}") + ".")
# sessions that never reached this table: processed without diffusion-weighted volumes; not processed at all
UNITS = pd.read_csv(R4 / "lists/cohort_units.csv")
have = {f_.name[len("SC_AAL166_"):-len("_len_mean.csv")] for f_ in conn.glob("SC_AAL166_*_len_mean.csv")}
gone = UNITS[~UNITS.unit.isin(have)].copy()
gone["nodw"] = [all(float(b) <= 50 for b in json.load(open(R4 / f"cohort/work/_shared/{u}/acq.json")).get("shells", [0]))
                if (R4 / f"cohort/work/_shared/{u}/acq.json").is_file() else False for u in gone.unit]
T1C = R4 / "lists/t1_choice.csv"
if len(gone):
    pv = gone.groupby(["phase", "vendor"]).size()
    pv_txt = "; ".join(f"{p_.replace('ADNI ', 'ADNI-')}, {v_}" + (f" {k}" if len(pv) > 1 else "") for (p_, v_), k in pv.items())
    rg = RG.reindex(gone.subj).fillna("unknown").value_counts()
    s25 += (f" Not counted in this table: {len(gone)} of the {len(UNITS)} processed sessions ({pv_txt})"
            + (" had no diffusion-weighted volumes beyond b = 0 and could not be reconstructed" if gone.nodw.all() else " could not be reconstructed")
            + f", which leaves the {len(UNITS) - len(gone)} sessions this table starts from")
    if T1C.is_file():
        t1 = pd.read_csv(T1C); left7 = t1[~t1.unit.isin(UNITS.unit)]; nm_ = int((left7.vendor == "MPTRONIC").sum())
        s25 += (f"; {len(left7)} of the {len(t1)} sessions with a stored eddy output were not processed ({len(left7) - nm_} without an obtainable "
                f"same-visit T1" + (f", {nm_} without readout time in its headers" if nm_ else "") + ")") if len(left7) else ""
    s25 += "."
item("Supplementary Table S25. Quality-control exclusions" + (" and participants not grouped." if smc_.any() else "."), s25,
     df=tab.reset_index().rename(columns={"reason": "Reason"}), size=8)

# ---------------- S26: conditions
if c0_ok and len(kept):
    d0 = f"Pooled: all grouped participants, all phases ({', '.join(sorted(q.loc[inco & q.group.isin(GR), 'phase'].dropna().astype(str).unique()))}), unadjusted, including the {sessions(kept_g)} left out by {rule}"
    d0q = f"C0 without the {sessions(kept_g)} left out by {rule}"
elif c0_same:                             # labels at scan: the QC-failed session has no diagnosis, so C0q = C0 (row dropped below)
    d0 = (f"Pooled: all participants with a diagnosis at the scan, all phases "
          f"({', '.join(sorted(q.loc[inco & q.group.isin(GR), 'phase'].dropna().astype(str).unique()))}), unadjusted")
    d0q = "C0 after the quality-control rules (the same sample as C0)"
elif c0_ok:
    d0, d0q = "Pooled: all grouped participants, all phases, unadjusted", "C0 after the quality-control rules, which leave out no session"
else:
    d0, d0q = "Pooled: all grouped participants, all phases, unadjusted, before the quality-control rules", "C0 after the quality-control rules"
ct.loc[ct.Condition == "C0", "Description"] = d0; ct.loc[ct.Condition == "C0q", "Description"] = d0q
ct = ct[ct.Condition != "Published"]          # latest (S-17): the earlier analysis (n = 530) row goes
if (ct.Condition == "C1").any() and c0_same:
    ct.loc[ct.Condition == "C1", "Description"] = f"{LABEL} participants after quality control with a diagnosis at the scan, unadjusted"
if C6SAME and {"n_primary", "consistent", "ever"} <= set(CE) and c6_all:
    inc_ = lst([f"the {n_unl_prim} without a diagnosis at the scan" if n_unl_prim else "",
                f"the {word(unl_prim_qc)} session{'s' if unl_prim_qc > 1 else ''} left out by the far-out MD fence" if unl_prim_qc else ""])
    ct.loc[ct.Condition == "C6", "Description"] = (
        f"C2 with the whole-brain and short-/long-range network values recomputed on the {CE['consistent']:,} of {CE['ever']:,} edges "
        f"reconstructed in at least 90% of the {CE['n_primary']} {LABEL} participants of the analysis cohort, whatever their diagnosis "
        f"(label-free" + (f"; including {inc_}" if inc_ else "") + "); exception and core-coverage values are those of C2")
elif C6SAME and {"n_primary", "consistent", "ever"} <= set(CE):
    who = (f"{CE['n_primary']}, including the {sessions(kept_g)} left out by the far-out MD fence" if c6_keeps else f"{CE['n_primary']}")
    ct.loc[ct.Condition == "C6", "Description"] = (
        f"C2 with the whole-brain and short-/long-range network values recomputed on the {CE['consistent']:,} of {CE['ever']:,} edges "
        f"reconstructed in at least 90% of grouped {LABEL} participants ({who}); exception and core-coverage values are those of C2")
cnotes = json.load(open(P1 / "condition_notes.json"))
c4 = next((v for k, v in cnotes.items() if k.startswith("C4 ") and isinstance(v, dict)
           and all(isinstance(v.get(c), dict) and isinstance(v[c].get("n"), dict) for c in PAIRS)), None)
if c4:                                    # matched sample sizes per contrast, in place of the phase report's appendix reference
    ct.loc[ct.Condition == "C4", "Description"] += " (matched: " + "; ".join(
        f"{CTN[c]} " + " and ".join(f"{int(n)} {g}" for g, n in c4[c]["n"].items()) for c in PAIRS) + ")"
ct = ct.map(lambda s: re.sub(r"\s*\((?:see )?(?:Section|Appendix)\b[^)]*\)", "", s))     # the supplement has no such section or appendix
if c0_same:
    ct = ct[ct.Condition != "C0q"]
nC2 = {g: num_("C2", g) for g in GR}; nC0 = {g: num_("C0", g) for g in GR}
LABEL_TXT = (f"Groups: {it5_set.LABEL_DEF}. Primary sample (C2): {nn3(nC2)}; pooled sample (C0): {nn3(nC0)}"
             + (f"; the {n_unl + len(kept_unl)} participants of the analysis cohort without a CN, MCI or AD diagnosis at the scan ("
                + lst([f"{n_unl} who pass quality control" if n_unl else "",
                       f"the {word(len(kept_unl))} session{'s' if len(kept_unl) > 1 else ''} with {prose_why}" if len(kept_unl) else ""])
                + ") are left out of every group comparison" if n_unl + len(kept_unl) else "")
             + (f", and the {int(smc_.sum())} participants enrolled with subjective memory concern are held out" if smc_.any() else "")
             + " (Supplementary Table S25).")
item("Supplementary Table S26. Analysis conditions and sample sizes.", "Conditions of the confound-control analysis with their sample sizes "
     "(CN, MCI, AD). " + LABEL_TXT
     + (f" C0q (C0 after the quality-control rules) is the same sample as C0, because the {word(len(kept_unl))} session"
        f"{'s' if len(kept_unl) > 1 else ''} left out by {rule} {'has' if len(kept_unl) == 1 else 'have'} no diagnosis at the scan; it is not shown."
        if c0_same and len(kept_unl) else " C0q (C0 after the quality-control rules) is the same sample as C0; it is not shown." if c0_same else "")
     + (" C4 is matched separately for each contrast; its matched sample sizes are given in the description." if c4 else ""), df=ct)

# labels at scan: intervals that exclude zero with a bound within 0.005 of zero (it5_set.fragile, the independent checker's near-cut-off
# rule) and the interval the independent check found seed-fragile (it5_set.SEED_FRAGILE: C2 exception edges, MCI–AD, main analysis = AAL3)
_IC = it5_set.CMP / "independent_check/outputs/p1_scan_full.json"
SEED_UB = sorted(float(v[1]) for v in json.load(open(_IC)).get("F3 EX MCI-AD", {}).get("seeds", {}).values()) if _IC.is_file() else []
_c1 = it5_set.comparison(1); _r = _c1[(_c1["sample"] == "primary (C2)") & (_c1.finding == "F3 SR−LR, exceptions, MCI–AD")]
SEED_CI = it5_set.deciding(1, _r.finding.iloc[0], _r.scan_numbers.iloc[0]) if len(_r) else None     # ('ci', lo, hi) of the re-run
if (1, "primary (C2)", "F3 SR−LR, exceptions, MCI–AD") not in it5_set.SEED_FRAGILE:
    SEED_UB = []


# ---------------- S27: leading effects by condition (rebuilt from key_effects.csv, the chain's unrounded values)
KE = pd.read_csv(P1 / "tables/key_effects.csv"); KW = csv(P1 / "tables/key_effects_wide.csv")
EFFECTS = list(dict.fromkeys(KE.effect)); CC27 = [c for c in MAINC if c in set(KE.condition)]   # latest (S-18): no earlier-analysis column
cell27 = lambda e_, c: (lambda r_: "" if r_.empty or not np.isfinite(r_.delta.iloc[0]) else f"{num(r_.delta.iloc[0])} ({fq(r_.q.iloc[0])})")(KE[(KE.effect == e_) & (KE.condition == c)])
t27 = pd.DataFrame([[e_] + [cell27(e_, c) for c in CC27] for e_ in EFFECTS], columns=["Effect: δ (q)"] + CC27)
fqc = lambda q_: "" if not np.isfinite(q_) else (f"{q_:.3f}" if q_ >= 0.001 else f"{q_:.0e}")
mine = [("" if not np.isfinite(r_.delta) else f"{r_.delta:+.3f} ({fqc(r_.q)})") for e_ in EFFECTS for c in CC27 for r_ in KE[(KE.effect == e_) & (KE.condition == c)].itertuples()]
theirs = [KW.loc[KW["Effect: δ (q)"] == e_, c].iloc[0] for e_ in EFFECTS for c in CC27 if len(KE[(KE.effect == e_) & (KE.condition == c)])]
check("S27 cells against key_effects_wide.csv", mine, theirs)
# n: the full sample of each condition, except effects that need exception edges
cn_full = {c: {g: num_(c, g) for g in GR} for c in MAINC if c != "C4"}


def full_n(c, ct_):
    g1, g2 = ct_.split("-")
    if c == "C4":
        return tuple(int(c4[ct_]["n"][g]) for g in (g1, g2)) if c4 else None
    d_ = cn_full.get(c, {})
    return (d_.get(g1), d_.get(g2))


red27, red27e = [], []
for e_ in EFFECTS:
    ct_ = e_.rsplit(", ", 1)[1].replace("–", "-"); byn = {}
    for c in CC27:
        r_ = KE[(KE.effect == e_) & (KE.condition == c)]
        if r_.empty or not str(r_.n.iloc[0]).count("/"): continue
        n_ = tuple(int(v) for v in str(r_.n.iloc[0]).split("/"))
        if n_ != full_n(c, ct_):
            if c == "Published": red27e.append((e_, n_))
            else: byn.setdefault(n_, []).append(c)
    if byn:
        red27.append(f"{e_} (" + "/".join(ct_.split("-")) + ": " + "; ".join(f"{', '.join(cs)} {a}/{b}" for (a, b), cs in byn.items()) + ")")
lrex = next(((e_, n_) for e_, n_ in red27e if e_.startswith("Limbic LRexc")), red27e[0] if red27e else None)
n27 = {}                                   # it5_set's near-cut-off rule on the q of each recipe-v4 cell
for e_ in EFFECTS:
    for c in MAINC:
        r_ = KE[(KE.effect == e_) & (KE.condition == c)]
        if len(r_) and near(None, None, q=float(r_.q.iloc[0])):
            n27.setdefault(e_, []).append(f"{c} ({fq(r_.q.iloc[0])})")
near27 = (" q near the cut-off (between 0.04 and 0.06): " + "; ".join(f"{e_} in {lst(cs)}" for e_, cs in n27.items()) + ".") if n27 else ""
item("Supplementary Table S27. Leading effects under each condition.",
     f"Cliff's δ (q) of the {len(EFFECTS)} leading effects under each condition of Supplementary Table S26. Negative δ = higher in the "
     f"later-stage group; for core coverage, positive δ = lower coverage in the later group. {SAB}. " + (C6NOTE + ". " if C6NOTE else "")
     + "n: as in Supplementary Table S26" + (", except " + lst(red27) + (", which rests" if len(red27) == 1 else ", which rest")
                                             + " on the participants with the exception edges concerned" if red27 else "") + ". "
     + f"Short and long: MNI distance between region centres ({CUT_V}); {word(len({f.split('|')[1] for f in EF1[EF1.kind == 'WB'].feature}))} networks."
     + near27, df=t27, size=6.2)

# ---------------- S28: networks separating the groups
nn = len({f.split("|")[1] for f in EF1[EF1.kind == "WB"].feature})
n_all = int(max(E["j"].max(), E["i"].max())) + 1; n_an = int(chain.S.n_nodes())
_t28 = csv(P1 / "tables/f1_network_counts.csv")
if int((_t28.condition == "Published").sum()) != 1:
    raise SystemExit("S28: expected one earlier-analysis row in f1_network_counts.csv")
_t28 = _t28[_t28.condition != "Published"]                       # latest (S-19): the earlier analysis (n = 530) row goes
item("Supplementary Table S28. Number of networks separating the groups, by condition.",
     f"Networks with q < 0.05 for each measure and contrast, of {nn}"
     + (f" (the {n_all - n_an} brainstem nuclei are not estimable)" if n_all > n_an else "")
     + ". n per condition as in Supplementary Table S26.",
     df=_t28.drop(columns=["verdict"]).rename(columns={"condition": "Condition"}), size=6.5)

# ---------------- S29: short- versus long-range effects (rebuilt from sr_lr_summary.csv)
S29R = cond(pd.read_csv(P1 / "sr_lr_summary.csv"))
S29P1 = S29R.copy()                                   # Phase 1's own values: checked against the chain's text table below
# CANONICAL (a): the all-edge quartile statistic of C0 (pooled, P0) and C2 (primary, P2) is printed from Phase 2's stored output; Phase 1's
# own draws (the same statistic) are not printed for these rows. Every other row stays Phase 1's.
CANON29 = pd.read_csv(LS.CANON["quartile_sr_lr"]); CANON29 = CANON29[CANON29.scheme == "Quartiles (published)"]
for c_, P_ in (("C0", "P0"), ("C2", "P2")):
    for ct_ in PAIRS:
        r2 = CANON29[(CANON29.condition == P_) & (CANON29.contrast == ct_)]
        m_ = (S29R.c == c_) & (S29R.kind == "TR") & (S29R.contrast == ct_)
        if len(r2) != 1 or int(m_.sum()) != 1 or int(S29R.loc[m_, "n_cells"].iloc[0]) != int(r2.n_cells.iloc[0]):
            raise SystemExit(f"CANONICAL (a): no unique {P_} {ct_} quartile row for S29 {c_}")
        r2 = r2.iloc[0]
        S29R.loc[m_, ["sr_mean", "lr_mean", "diff", "ci_lo", "ci_hi", "sr_gt_lr"]] = [r2.sr_mean, r2.lr_mean, r2["diff"], r2.lo, r2.hi, r2.sr_gt_lr]
SRT = csv(P1 / "tables/sr_lr_table.csv")
rows, mine, theirs = [], [], []
for c in MAINC:                                       # latest (S-20): the earlier analysis's six rows go
    src, src1 = S29R[S29R.c == c], S29P1[S29P1.c == c]
    for kind, ed in (("TR", "All"), ("EX", "Exceptions")):
        for ct_ in PAIRS:
            r_ = src[(src.kind == kind) & (src.contrast == ct_)]
            if r_.empty: continue
            r_, r1_ = r_.iloc[0], src1[(src1.kind == kind) & (src1.contrast == ct_)].iloc[0]
            rows.append([c, ed, CTN[ct_], f"{r_.sr_mean:.3f}", f"{r_.lr_mean:.3f}", ci(r_["diff"], r_.ci_lo, r_.ci_hi), f"{int(r_.sr_gt_lr)}/{int(r_.n_cells)}"])
            th_ = SRT[(SRT.Condition == c) & (SRT.Edges == ed) & (SRT.Contrast == ct_)]
            if len(th_):
                mine.append(f"{r1_['diff']:+.3f} [{r1_.ci_lo:+.3f}, {r1_.ci_hi:+.3f}]"); theirs.append(th_["SR − LR [95% CI]"].iloc[0])
check("S29 intervals against sr_lr_table.csv", mine, theirs)
t29 = pd.DataFrame(rows, columns=["Condition", "Edges", "Contrast", "SR mean |δ|", "LR mean |δ|", "SR − LR [95% CI]", "SR > LR cells"])
c6tr = S29R[S29R.c.isin(["C2", "C6"])].pivot_table(index=["kind", "contrast"], columns="c", values="diff")
c6ex_same = bool(np.allclose(c6tr.xs("EX")["C2"], c6tr.xs("EX")["C6"], atol=1e-12, rtol=0)) and not np.allclose(c6tr.xs("TR")["C2"], c6tr.xs("TR")["C6"], atol=1e-12, rtol=0)
n29 = {}
for c in MAINC:
    for kind, ed in (("TR", "all edges"), ("EX", "exception edges")):
        for ct_ in PAIRS:
            r_ = S29R[(S29R.c == c) & (S29R.kind == kind) & (S29R.contrast == ct_)]
            w_ = near(float(r_.ci_lo.iloc[0]), float(r_.ci_hi.iloc[0])) if len(r_) else ""
            if w_: n29.setdefault((ed, CTN[ct_]), []).append(f"{c} ({w_})")
_s29 = S29R[(S29R.c == "C2") & (S29R.kind == "EX") & (S29R.contrast == "MCI-AD")]
seed29 = bool(len(_s29) and SEED_CI is not None and len(SEED_UB) > 1 and abs(_s29.ci_lo.iloc[0] - SEED_CI[1]) < 0.0006
              and abs(_s29.ci_hi.iloc[0] - SEED_CI[2]) < 0.0006)
near29 = ((" Near the cut-off (an interval bound within 0.005 of zero): " + "; ".join(f"{ed} at {ct_} in {lst(cs)}" for (ed, ct_), cs in n29.items())
           + ".") if n29 else "") + (
    " The exception-edge interval at MCI–AD in C2" + (" (and in C6, which equals it)" if c6ex_same else "")
    + " is also seed-fragile (Supplementary Table S37(d))." if seed29 else "")
cells_v = sorted(set(S29R[S29R.c == "C2"].n_cells.astype(int)))
item("Supplementary Table S29. Short- versus long-range effects by condition.",
     "Mean |δ| over network-by-measure cells, the short-minus-long difference with its 95% subject-level bootstrap interval, and the "
     "number of cells in which short-range effects are larger. Recipe v4: short and long are the control quartiles of the MNI distance "
     f"between region centres ({CUT_V}), {word(nn)} networks × four measures ({'/'.join(str(v) for v in cells_v)} cells). "
     + ("C6 changes only the all-edge rows; its exception rows equal C2. " if c6ex_same else "")
     + "The all-edge rows of C0 and C2 are the quartile rows of the length analysis (Supplementary Table S31: P0 and P2). "
       "n per condition as in Supplementary Table S26." + near29, df=t29, size=6.2, rel=True)

# ---------------- S30: continuous length analysis, primary sample (rebuilt from interaction_uniform_v3.csv)
IT = pd.read_csv(P2 / "tables/interaction_uniform_v3.csv"); IT2 = IT[IT.condition == "P2"]
PD30 = csv(P2 / "tables/primary_detail_uniform_v3.csv")
rows, mine, theirs, split30 = [], [], [], []
for reg in ["Whole brain", "Limbic"]:
    for ct_ in PAIRS:
        for m in ["MD", "AxD", "RD", "FA"]:
            r_ = IT2[(IT2.region == reg) & (IT2.contrast == ct_) & (IT2.measure == m)]
            if r_.empty: continue
            r_ = r_.iloc[0]
            rows.append([reg, CTN[ct_], m, num(r_.delta_short), num(r_.delta_long), ci(r_.I_delta, r_.I_delta_lo, r_.I_delta_hi), fp(r_.I_delta_p),
                         f"{num(r_.lmm_coef)} ({fp(r_.lmm_p)})" if np.isfinite(r_.lmm_coef) else "", f"{ci(r_.I, r_.lo, r_.hi)}, {fp(r_.p_perm)}"])
            th_ = PD30[(PD30.Region == reg) & (PD30.Contrast == CTN[ct_]) & (PD30.Measure == m)]
            if len(th_):
                mine += [f"{r_.delta_short:+.3f}", f"{chain3(r_.I_delta)} [{chain3(r_.I_delta_lo)}, {chain3(r_.I_delta_hi)}]",
                         f"{chain3(r_.I)} [{chain3(r_.lo)}, {chain3(r_.hi)}]"]
                theirs += [th_["Effect, shortest bin"].iloc[0], th_["Rank-based slope [95% CI]"].iloc[0], th_["Two-stage interaction [95% CI], p"].iloc[0].rsplit(",", 1)[0]]
            for lab_, lo_, hi_, p_ in (("slope", r_.I_delta_lo, r_.I_delta_hi, r_.I_delta_p), ("two-stage interaction", r_.lo, r_.hi, r_.p_perm)):
                if bool(lo_ > 0 or hi_ < 0) != bool(p_ < 0.05):
                    split30.append((lab_, f"{reg.lower().replace('whole brain', 'whole-brain')} {CTN[ct_]} {m}"))
check("S30 cells against primary_detail_uniform_v3.csv", mine, theirs)
t30 = pd.DataFrame(rows, columns=["Region", "Contrast", "Measure", "Cliff's δ, shortest bin", "Cliff's δ, longest bin", "Rank-based slope [95% CI]",
                                  "p (permutation)", "Mixed model: interaction (p)", "Two-stage interaction [95% CI], p"])
lmm_same = bool(np.allclose(IT2.lmm_coef, IT2.I, atol=1e-9, rtol=0))
nbins = len(NOTES2["P2"]["bins_mm"]) - 1
sl30 = [w_ for k_, w_ in split30 if k_ == "slope"]; ts30 = [w_ for k_, w_ in split30 if k_ != "slope"]
n30 = {}
for r_ in IT2.itertuples():
    for lab_, lo_, hi_, p_ in (("rank-based slope", r_.I_delta_lo, r_.I_delta_hi, r_.I_delta_p), ("two-stage interaction", r_.lo, r_.hi, r_.p_perm)):
        w_ = near(float(lo_), float(hi_), p=float(p_))
        if w_: n30.setdefault(lab_, []).append(f"{r_.region.lower().replace('whole brain', 'whole-brain')} {CTN[r_.contrast]} {r_.measure} ({w_})")
near30 = (" Near the cut-off (permutation p between 0.04 and 0.06, or an interval bound within 0.005 of zero): "
          + "; ".join(f"{k_}: {lst(v_)}" for k_, v_ in n30.items()) + ".") if n30 else ""
item("Supplementary Table S30. Continuous length analysis, primary sample.",
     f"Primary sample ({LABEL}; {nn3(n_P2)}; adjusted for age, sex and education), {word(nbins)} length bins (control deciles of the MNI "
     "distance). Bin columns: Cliff's δ (negative = higher in the later-stage group). Slope and interaction columns are signed so that "
     "negative = shorter edges more affected and positive = longer edges more affected; the rank-based slope is in δ per doubling of "
     "length, the interactions in control-SD units per doubling. The p values of the rank-based slope and the two-stage interaction are "
     "from 2,000 permutations of the group labels; the mixed model's p is its model-based (Wald) p. Intervals are from 2,000 "
     "subject-level bootstrap resamples. "
     + (f"Every participant contributes all {word(nbins)} bins, so the mixed model returns the two-stage estimate and only its p differs. "
        if lmm_same and v4_full else "")
     + "Significance is judged by the permutation p"
     + (f"; in {word(len(split30))} cell{'s' if len(split30) != 1 else ''} the 95% interval and p lead to different conclusions ("
        + "; ".join(x_ for x_ in [("rank-based slope: " + lst(sl30)) if sl30 else "", ("two-stage interaction: " + lst(ts30)) if ts30 else ""] if x_) + ")."
        if split30 else ".") + near30,
     df=t30, size=6, rel=False)

# ---------------- S31: alternative short/long boundaries (rebuilt from cutoffs_uniform_v3.csv and cutoffs_published.csv)
S31R = pd.read_csv(P2 / "tables/cutoffs_uniform_v3.csv"); CT31 = csv(P2 / "tables/cutoffs_table_uniform_v3.csv")
SCH = {"Quartiles (published)": "Quartiles (manuscript definition)"}
HEAD31 = {"P2": "Recipe v4: primary (P2)", "P0": "Recipe v4: pooled (P0)"}      # latest (S-21): the earlier analysis's columns go
CUTALL = S31R
rows, mine, theirs = [], [], []
for sch in S31R.scheme.unique():
    for ct_ in PAIRS:
        x0 = S31R[(S31R.scheme == sch) & (S31R.condition == "P0")].iloc[0]
        r = {"Short / long definition": SCH.get(sch, sch), "Contrast": CTN[ct_],
             "Cut-offs, recipe v4 (MNI distance, mm)": f"≤ {x0.short_max_mm:.1f} / > {x0.long_min_mm:.1f}"}
        for c, hd in HEAD31.items():
            x_ = CUTALL[(CUTALL.scheme == sch) & (CUTALL.condition == c) & (CUTALL.contrast == ct_)]
            if len(x_):
                x_ = x_.iloc[0]; r[hd] = f"{ci(x_['diff'], x_.lo, x_.hi)} {int(x_.sr_gt_lr)}/{int(x_.n_cells)}"
                mine.append(f"{chain3(x_['diff'])} [{chain3(x_.lo)}, {chain3(x_.hi)}] {int(x_.sr_gt_lr)}/{int(x_.n_cells)}")
                th_ = CT31[(CT31["Short / long definition"] == sch) & (CT31.Contrast == CTN[ct_])]
                theirs.append(th_.iloc[0, 4 + list(HEAD31).index(c)] if len(th_) else "")
        rows.append(r)
check("S31 cells against cutoffs_table_uniform_v3.csv", mine, theirs)
t31 = pd.DataFrame(rows)
# latest (CANONICAL (a)): S29 prints Phase 2's quartile values for its C0 and C2 all-edge rows, so the quartile rows here are those
# rows; asserted cell by cell (same participants, printed interval and cell count)
same_q = []
for c1, c2 in (("C0", "P0"), ("C2", "P2")):
    for ct_ in PAIRS:
        a = t29[(t29.Condition == c1) & (t29.Edges == "All") & (t29.Contrast == CTN[ct_])]
        b = S31R[(S31R.condition == c2) & (S31R.scheme == "Quartiles (published)") & (S31R.contrast == ct_)]
        n2 = NOTES2.get(c2, {}).get("n", {}); g1, g2 = ct_.split("-"); a1 = S29R[(S29R.c == c1) & (S29R.kind == "TR") & (S29R.contrast == ct_)]
        if (len(a) != 1 or len(b) != 1 or (int(a1.n_first.iloc[0]), int(a1.n_second.iloc[0])) != (n2.get(g1), n2.get(g2))
                or a["SR − LR [95% CI]"].iloc[0] != ci(b["diff"].iloc[0], b.lo.iloc[0], b.hi.iloc[0])
                or a["SR > LR cells"].iloc[0] != f"{int(b.sr_gt_lr.iloc[0])}/{int(b.n_cells.iloc[0])}"):
            raise SystemExit(f"S31: the quartile row {c2} {ct_} is not what Supplementary Table S29 prints for {c1}")
    same_q.append((c2, c1))
# the fixed 70 / 140 mm scheme on the MNI ruler
an = (E["i"] < n_an) & (E["j"] < n_an); ruler = np.nanmax(np.where(np.isfinite(L[:, an]), L[:, an], np.nan), 0)
fx = S31R[S31R.scheme.astype(str).str.startswith("Fixed")]
fixed_txt = ""
if len(fx):
    lmin = float(fx.long_min_mm.iloc[0]); far = ruler > lmin
    touched = set(E["net_i"][an][far]) | set(E["net_j"][an][far]); nets_an = set(E["net_i"][an]) | set(E["net_j"][an])
    untouched = sorted(nets_an - touched); cells_fx = sorted(set(fx.n_cells.astype(int)))
    connP2 = np.isfinite(W[prl][:, an]) & (W[prl][:, an] > 0); share_far = float(((L[prl][:, an] > lmin) & connP2).sum() / connP2.sum())
    pos_fx = int((fx[fx.condition.isin(["P0", "P2"])]["diff"] > 0).sum()); n_fx = int(fx.condition.isin(["P0", "P2"]).sum())
    smin = float(fx.short_max_mm.iloc[0])
    # no test compares these rows with the quartile rows: say what the long class is, not what its differences mean
    fixed_txt = (f" On the MNI ruler only {int(far.sum())} of {int(an.sum()):,} region pairs exceed {lmin:.0f} mm (maximum {np.nanmax(ruler):.1f} mm"
                 + (f"; none involves a {lst_or([nets(u) for u in untouched])} region, hence {'/'.join(str(v) for v in cells_fx)} cells" if untouched else "")
                 + f"). The fixed {smin:.0f} / {lmin:.0f} mm long class is therefore an extreme tail ({int(far.sum())} region pairs in "
                 f"{word(len(touched))} network{'s' if len(touched) != 1 else ''}; {100 * share_far:.2f}% of connected person-edges in P2): its "
                 + ("positive " if pos_fx == n_fx else "") + "differences compare short edges with this tail and cannot be compared with the "
                 "quartile rows.")
leg31 = (f"Short-minus-long difference [95% CI] and cells with larger short-range effects under {word(S31R.scheme.nunique())} definitions of "
         f"short and long. Cut-offs are on the MNI distance between region centres (control quartiles {N['SR']:.1f} / {N['LR']:.1f} mm)."
         + fixed_txt + f" {DEF_P}.")
leg31 += (" The quartile rows are the all-edge differences that Supplementary Table S29 prints for "
          + lst([f"{c_} ({p_})" for p_, c_ in same_q]) + ".")
item("Supplementary Table S31. Alternative short/long boundaries.", leg31, df=t31, size=5.8, rel=False)

# ---------------- S32: coverage under alternative core definitions (rebuilt from the Phase 3 results)
A3 = pd.read_csv(P3 / "results/A_core_coverage_uniform_v3.csv"); D3 = pd.read_csv(P3 / "results/D_thresholds_uniform_v3.csv")
F3 = pd.read_csv(P3 / "results/F_connectivity_adjusted_uniform_v3.csv"); T32 = csv(P3 / "tables/coverage_variants_uniform_v3.csv")


def same_cov(a, b):
    m = a[["contrast", "delta", "p"]].merge(b[["contrast", "delta", "p"]], on="contrast")
    return len(m) == len(a) == len(b) > 0 and np.allclose(m.delta_x, m.delta_y, rtol=0, atol=1e-12) and np.allclose(m.p_x, m.p_y, rtol=0, atol=1e-12)


ADJ = "+ edge density + total weight"; rows, mine, theirs, adj_base = [], [], [], {}
dp = lambda d_: {ct_: f"{num(r_.delta)} ({fp(r_.p)})" for ct_ in PAIRS for r_ in d_[d_.contrast == ct_].itertuples()}
for c in ("P2", "P0"):
    own = A3[(A3.condition == c) & (A3.core == "all participants")]; pooled = A3[(A3.condition == c) & A3.core.astype(str).str.startswith("published")]
    base = F3[(F3.condition == c) & (F3.adjustment == "+ processing route")]       # one recipe, one route: the unadjusted coverage of the adjusted core
    adj_base[c] = "pooled" if (c != "P0" and len(base) and len(pooled) and same_cov(base, pooled) and not same_cov(base, own)) else "own"
    rows.append({"Condition": c, "Core / adjustment": f"Core recomputed in this sample (all participants, 3 SD), {int(own.core_size.iloc[0])} edges", **dp(own)})
    if len(pooled):
        rows.append({"Condition": c, "Core / adjustment": f"Pooled-sample core (manuscript definition, all participants), {int(pooled.core_size.iloc[0])} edges", **dp(pooled)})
    b_ = B3[B3.condition == c]
    rows.append({"Condition": c, "Core / adjustment": f"Controls-only core, held-out CN (median of {int(b_.splits.iloc[0])} splits; core ≈ {b_.core_size_median.iloc[0]:.0f} edges)",
                 **{ct_: f"{ci(r_.delta_median, r_.delta_lo, r_.delta_hi)}; p < 0.05 in {pct(r_.share_p_below_05)}" for ct_ in PAIRS for r_ in b_[b_.contrast == ct_].itertuples()}})
    for sd in (2.5, 3.5):
        d_ = D3[(D3.condition == c) & (D3.sd == sd) & (D3.core_defined_in == "all participants")]
        if len(d_):
            rows.append({"Condition": c, "Core / adjustment": f"Exceptions at {sd} SD, core of all participants ({int(d_.core_size.iloc[0])} edges)", **dp(d_)})
    f_ = F3[(F3.condition == c) & (F3.adjustment == ADJ)]
    core_n = int((own if adj_base[c] == "own" else pooled).core_size.iloc[0])
    rows.append({"Condition": c, "Core / adjustment": (f"Core recomputed in this sample ({core_n} edges" + ("; the pooled-sample core" if c == "P0" else "") + f") {ADJ}"
                                                       if adj_base[c] == "own" else f"Pooled-sample core ({core_n} edges) {ADJ}"), **dp(f_)})
    for lab_, d_ in (("Core recomputed in this sample", own), ("Pooled-sample core", pooled), ("+ edge density", f_)):
        th_ = T32[(T32.Condition == c) & T32["Core / adjustment"].str.contains(lab_, regex=False)]
        if len(th_) and len(d_):
            for ct_ in PAIRS:
                r_ = d_[d_.contrast == ct_].iloc[0]
                mine.append(f"{chain3(r_.delta)} ({'< 0.001' if r_.p < 0.001 else f'{r_.p:.3f}'})"); theirs.append(th_[CTN[ct_]].iloc[0])
check("S32 cells against coverage_variants_uniform_v3.csv", mine, theirs)
t32 = pd.DataFrame(rows).rename(columns=CTN)
cnd = {(c, sd, w_): D3[(D3.condition == c) & (D3.sd == sd) & (D3.core_defined_in == w_)].set_index("contrast").delta for c in ("P2", "P0") for sd in (2.5, 3.0, 3.5) for w_ in ("all participants", "CN only")}
up = all((cnd[(c, sd, "CN only")][ct_] > cnd[(c, sd, "all participants")][ct_]) for c in ("P2", "P0") for sd in (2.5, 3.0, 3.5) for ct_ in ("CN-MCI", "CN-AD"))
ex3 = (cnd[("P2", 3.0, "CN only")], cnd[("P2", 3.0, "all participants")])
cn_half = {c: (n_P2 if c == "P2" else n_P0)["CN"] // 2 for c in ("P2", "P0")}
leg32 = ("Cliff's δ (p) for coverage; positive = lower coverage in the later group. " + DEF_P + ". Controls-only rows: the core is defined in "
         f"a random half of the CN ({cn_half['P2']} of {n_P2['CN']} in P2, {cn_half['P0']} of {n_P0['CN']} in P0) and coverage compared between the "
         f"other CN, MCI and AD; median and 2.5–97.5% range over {int(B3.splits.iloc[0])} splits, and the share of splits with p < 0.05. Threshold rows "
         "use cores defined in all participants, as the first row of each sample does"
         + ("; a core defined in the CN alone and then tested on the same CN gives larger CN–MCI and CN–AD δ at every threshold (P2 at 3 SD: "
            f"CN–MCI {num(ex3[0]['CN-MCI'])} against {num(ex3[1]['CN-MCI'])}, CN–AD {num(ex3[0]['CN-AD'])} against {num(ex3[1]['CN-AD'])}), because "
            "it is circular for those contrasts; the held-out controls-only rows avoid this" if up else "")
         + ". Rows ending '+ edge density + total weight': "
         + ("the coverage of the core recomputed in that sample (for P0, the pooled-sample core)" if adj_base.get("P2") == "own" else "the coverage of the pooled-sample core")
         + ", adjusted for edge density and log total SIFT2 weight (in P2 in addition to age, sex and education).")
item("Supplementary Table S32. Exception-core null models: coverage under alternative definitions.", leg32, df=t32, size=6, rel=False)

# ---------------- S33: stability and threshold dependence (two parts)
T33a = csv(P3 / "tables/stability_uniform_v3.csv"); T33b = csv(P3 / "tables/thresholds_uniform_v3.csv")
T33b = T33b.rename(columns={"Exceptions per participant (median)": "Exceptions per participant, all participants (median)"})
C3 = pd.read_csv(P3 / "results/C_split_half_uniform_v3.csv")
exc_same = D3.groupby(["condition", "sd"]).exceptions_per_participant.nunique().eq(1).all()
# the Jaccard reference is the 3-SD core of the same definition (tools/phase3/p3_engine.py, block D): the 3-SD rows of both
# definitions then overlap their reference exactly, and the CN-only rows are not compared with the all-participant core
d3_3 = D3[np.isclose(D3.sd, 3.0)]
same_ref = bool(len(d3_3) and set(d3_3.core_defined_in) == {"all participants", "CN only"} and np.allclose(d3_3.jaccard_with_3sd, 1.0))
JCOL = [c for c in T33b.columns if c.startswith("Overlap with the 3 SD core")]
if same_ref and JCOL:
    T33b = T33b.rename(columns={JCOL[0]: "Overlap with the 3-SD core of the same definition (Jaccard)"})
if not (same_ref and JCOL):
    print(f"WARNING S33: the reference core of the Jaccard column could not be confirmed (same definition {same_ref}, column {JCOL})")
sds = lst([f"{s_:.1f}" for s_ in sorted(D3.sd.unique())])
item("Supplementary Table S33. Core stability and threshold dependence.",
     f"(a) Split-half Dice of the two half-cores and correlation of the edge exception frequencies, median and 2.5–97.5% range over "
     f"{int(C3.splits.iloc[0])} random splits of the whole sample (stratified by group) and of the CN alone. (b) Core size at {sds} SD, "
     "for cores defined in all participants or in the CN alone, and "
     + ("its overlap (Jaccard) with the 3-SD core defined in the same participants (all participants, or the CN alone)" if same_ref else
        "its overlap (Jaccard) with the 3-SD core")
     + ("; the median number of exceptions per participant is taken over all participants of the sample and does not depend on where the "
        "core is defined" if exc_same else "") + f". {DEF_P}.",
     parts=[("(a) Split-half stability of the core", T33a, 7), ("(b) Threshold dependence", T33b, 7)], rel=False)

# ---------------- S34: matched non-core edges
E3 = pd.read_csv(P3 / "results/E_matched_null_uniform_v3.csv")
core_sz = {c: int(A3[(A3.condition == c) & (A3.core == "all participants")].core_size.iloc[0]) for c in ("P2", "P0")}
below = E3.core_mean_delta < E3.null_lo; nul_pos = bool((E3.null_mean > 0).all())
wr = float(np.exp(E3.matched_median_logw_diff.mean())); ld = float(E3.matched_median_len_diff.mean())
leg34 = (f"Mean |δ| of edge strength (SIFT2 weight) over the core (P2: the {core_sz['P2']}-edge core recomputed in the primary sample; P0: the "
         f"pooled-sample core ({core_sz['P0']} edges)) against 1,000 sets in which each core edge is replaced by one of its 20 nearest non-core edges in "
         "median log strength and median length (edges present in at least half of the participants); the matched edges remain "
         + ("weaker" if wr > 1 else "stronger") + f" (core edges about {wr:.1f} times " + ("stronger" if wr > 1 else "weaker") + ") and about "
         f"{abs(ld):.0f} mm " + ("shorter" if ld > 0 else "longer") + ". p (core more affected): share of matched sets whose mean |δ| is at least "
         "the core's. Signed δ: positive = lower strength in the later group. "
         + ((("In every row" if below.all() else f"In {int(below.sum())} of {len(E3)} rows") + f" the core's mean signed δ "
             f"({num(E3.core_mean_delta.min())} to {num(E3.core_mean_delta.max())}) lies below the 95% range of the matched sets (null means "
             f"{num(E3.null_mean.min())} to {num(E3.null_mean.max())}; two-sided p ≤ {E3.p_two_sided[below].max():.3f})"
             + (": core edges barely differ in strength between groups, while matched ordinary edges are on average weaker in the later group."
                if below.all() and nul_pos and E3.core_mean_delta.abs().max() < 0.05 else ".")) if below.any() else "")
         + f" {DEF_P}; in P2 strength is adjusted for age, sex and education.")
item("Supplementary Table S34. Specificity of the core: matched non-core edges.", leg34, df=csv(P3 / "tables/matched_null_uniform_v3.csv"), size=7, rel=False)

# ---------------- S35: all models
CM = pd.read_csv(P4 / "results/comparisons.csv"); N4 = json.load(open(P4 / "notes.json")); MOD = pd.read_csv(P4 / "results/models.csv")
n_prim = N4.get("n", {}).get("primary", {})
n36 = ", ".join(f"{g} {span(n_prim[t][g] for t in n_prim if g in n_prim[t])}" for g in GR if any(g in n_prim[t] for t in n_prim))
ntot35 = span(MOD[(MOD["sample"] == "primary") & (MOD.group == "all")].n)
PHCR = json.load(open(P4 / "phc_rule.json")) if (P4 / "phc_rule.json").is_file() else {}
nfail = PHCR.get("phc_exf", {}).get("it4_rule_failing_precision_flag_primary_labelled")
nexf = sum(n_prim.get("phc_exf", {}).values()) if n_prim.get("phc_exf") else None
PHC35 = (" PHC scores are taken from the PHC row nearest the scan"
         + (f" ({nfail} of the {nexf} executive values of the primary sample fail the composite's precision flag)" if nfail and nexf else "")
         + "; Supplementary Table S36 also gives the key comparison with the precision-flagged, non-screening PHC row.")
item("Supplementary Table S35. Prediction of cognitive scores: all models.",
     f"Mean out-of-sample R² (AUC for CDR ≥ 0.5) over {N4.get('repeats', 20)} repeats of five-fold cross-validation with the 2.5–97.5% "
     f"range over repeats, primary sample ({LABEL}; n {ntot35} by score: {n36}, as in Supplementary Table S36). Within each block the rows "
     "are cumulative (F1, F1–F2, F1–F3, F1–F4; Supplementary Table S1); the last three rows add one family to covariates + diagnosis."
     + PHC35,
     df=csv(P4 / "tables/models_primary.csv").replace({r"tract length": "short/long range"}, regex=True), size=6, rel=False)

# ---------------- S36 / S36b: comparisons (rebuilt from comparisons.csv; gains of the repeat-averaged predictions for the legends)
TN = {"cdrsb": "CDR-SB", "adas13": "ADAS-Cog 13", "phc_mem": "Memory (PHC)", "phc_exf": "Executive (PHC)", "mmse": "MMSE", "faq": "FAQ",
      "cdr_impaired": "CDR ≥ 0.5 (AUC)"}
T36 = csv(P4 / "tables/comparisons_primary.csv"); W36 = csv(P4 / "tables/within_diagnosis.csv")
if list(T36.columns[1:]) != list(TN.values()):
    print(f"WARNING S36: score columns {list(T36.columns[1:])} differ from {list(TN.values())}")
OOF = np.load(P4 / "results/oof_predictions.npz", allow_pickle=True)


def score(kind, y, p_):
    if kind == "clf":
        r_ = rankdata(p_); pos_ = y == 1; n1, n0_ = pos_.sum(), (~pos_).sum()
        return (r_[pos_].sum() - n1 * (n1 + 1) / 2) / (n1 * n0_)
    return 1 - np.sum((y - p_) ** 2) / np.sum((y - y.mean()) ** 2)


def avg_gain(r_):
    k_ = f"{r_['sample']}|{r_.target}|{r_.group}"
    if f"{k_}|{r_.model}" not in OOF or f"{k_}|{r_.versus}" not in OOF: return np.nan
    y = OOF[f"{k_}|y"].astype(float); kind = "clf" if r_.target == "cdr_impaired" else "reg"
    return score(kind, y, OOF[f"{k_}|{r_.model}"]) - score(kind, y, OOF[f"{k_}|{r_.versus}"])


CM["avg_gain"] = [avg_gain(r_) for _, r_ in CM.iterrows()]
fp4 = lambda p_: fp(p_, 0.002)
# the permutation test of tools/phase4/p4_engine.py permutes the added features residualised on the smaller model's predictors and adds
# them back to their fitted values (the score is never permuted): not the Freedman–Lane test, which permutes residuals of the score
WINKLER_SHORT = "Winkler et al. 2014"
WINKLER_REF = ("Winkler AM, Ridgway GR, Webster MA, Smith SM, Nichols TE. Permutation inference for the general linear model. NeuroImage. "
               "2014;92:381–397. https://doi.org/10.1016/j.neuroimage.2014.01.060")
cell36 = lambda x_: f"{ci(x_['diff'], x_.diff_lo, x_.diff_hi)}" + (f"; p {fp4(x_.perm_p)}" if np.isfinite(x_.perm_p) else "")
KEYC = [("C+F1-4", "C", "Connectome over covariates"), ("C+Dx", "C", "Diagnosis over covariates"),
        ("C+Dx+F1-4", "C+Dx", "Connectome over diagnosis (key)"), ("C+Dx+F1", "C+Dx", "Whole brain over diagnosis"),
        ("C+Dx+F2", "C+Dx", "Short/long range over diagnosis"), ("C+Dx+F3", "C+Dx", "Exceptions over diagnosis"),
        ("C+Dx+F4", "C+Dx", "Architecture over diagnosis"),
        ("C+F1-2", "C+F1", "Ladder without diagnosis: + short/long range after whole brain"),
        ("C+F1-3", "C+F1-2", "Ladder without diagnosis: + exceptions after F1–F2"),
        ("C+F1-4", "C+F1-3", "Ladder without diagnosis: + architecture after F1–F3"),
        ("C+Dx+F1-2", "C+Dx+F1", "Ladder with diagnosis: + short/long range after diagnosis + whole brain"),
        ("C+Dx+F1-3", "C+Dx+F1-2", "Ladder with diagnosis: + exceptions after diagnosis + F1–F2"),
        ("C+Dx+F1-4", "C+Dx+F1-3", "Ladder with diagnosis: + architecture after diagnosis + F1–F3")]
OLD = {("C+Dx+F1-2", "C+Dx+F1"): "Ladder: + tract length after whole brain", ("C+Dx+F1-3", "C+Dx+F1-2"): "Ladder: + exceptions after F1–F2",
       ("C+Dx+F1-4", "C+Dx+F1-3"): "Ladder: + architecture after F1–F3"}
rows, mine, theirs = [], [], []
for a_, b_, lab_ in KEYC:
    r = {"Comparison": lab_}
    for t, tn in TN.items():
        x_ = CM[(CM["sample"] == "primary") & (CM.group == "all") & (CM.target == t) & (CM.model == a_) & (CM.versus == b_)]
        r[tn] = cell36(x_.iloc[0]) if len(x_) else ""
        old = OLD.get((a_, b_), lab_); th_ = T36[T36.Comparison == old]
        if len(x_) and len(th_):
            x0_ = x_.iloc[0]
            mine.append(f"{chain3(x0_['diff'])} [{chain3(x0_.diff_lo)}, {chain3(x0_.diff_hi)}]" + (f"; p {fp4(x0_.perm_p)}" if np.isfinite(x0_.perm_p) else ""))
            theirs.append(th_[tn].iloc[0])
    rows.append(r)
check("S36 cells against comparisons_primary.csv", mine, theirs)
t36 = pd.DataFrame(rows)
key36 = CM[(CM["sample"] == "primary") & (CM.group == "all") & CM.perm_null_mean.notna()].perm_null_mean
win36 = CM[(CM.group != "all") & CM.perm_null_mean.notna()].perm_null_mean
if len(key36) and (key36 < 0).all():
    len36 = ("This test is lenient: uninformative features lower out-of-sample R², so its null gain is negative (mean "
             f"{num(key36.min())} to {num(key36.max())} over the {len(key36)} permuted comparisons in this table), and a small p shows only that "
             "the connectome carries information about the score. ")
elif len(key36) and (key36 < 0).any():
    len36 = ("This test can be lenient: uninformative features lower out-of-sample R², so its null gain tends to be negative (mean below zero "
             f"in {int((key36 < 0).sum())} of the {len(key36)} permuted comparisons in this table; {num(key36.min())} to {num(key36.max())}), and a "
             "small p shows only that the connectome carries information about the score. ")
else:
    len36 = (f"Its null gain has mean {num(key36.min())} to {num(key36.max())} over the {len(key36)} permuted comparisons in this table. " if len(key36) else "")
P_ROWS = [r_["Comparison"] for r_ in rows if any(re.search(r";\s*p\b", str(v_)) for v_ in list(r_.values())[1:])]
used = pd.DataFrame([(a_, b_) for a_, b_, _ in KEYC], columns=["model", "versus"]).merge(CM[(CM["sample"] == "primary") & (CM.group == "all")], on=["model", "versus"])
gap36 = float((used["diff"] - used.avg_gain).abs().max())
perms, prep, boot = N4.get("perms", 500), N4.get("perm_repeats", 5), N4.get("boot", 2000)
# labels at scan: what the key rows say, built from the numbers ('includes zero' is not 'no information'; the same-visit diagnosis)
_k = lambda cm, a_, b_: cm[(cm["sample"] == "primary") & (cm.group == "all") & (cm.model == a_) & (cm.versus == b_)].set_index("target")
KDX, KC = _k(CM, "C+Dx+F1-4", "C+Dx"), _k(CM, "C+F1-4", "C")
inc0 = [t for t in TN if t in KDX.index and KDX.at[t, "diff_lo"] <= 0 <= KDX.at[t, "diff_hi"]]
above = [t for t in TN if t in KDX.index and KDX.at[t, "diff_lo"] > 0]
smallp = [t for t in inc0 if np.isfinite(KDX.at[t, "perm_p"]) and KDX.at[t, "perm_p"] < 0.05]
c_above = [t for t in TN if t in KC.index and KC.at[t, "diff_lo"] > 0]
ex_t = "adas13" if "adas13" in smallp else (smallp[0] if smallp else None)
keytxt36 = ""
if len(inc0) == len(KDX) and not above:
    keytxt36 = ("In the row Connectome over diagnosis (key) every interval includes zero"
             + (f", although p < 0.05 for {word(len(smallp))} of the {word(len(inc0))} scores (e.g. {TN[ex_t]}: {num(KDX.at[ex_t, 'diff'])}, p "
                f"{fp4(KDX.at[ex_t, 'perm_p'])}): the connectome carries information about the scores, but adds little beyond the diagnosis "
                "made at the same visit, which draws on that visit's cognitive testing (a partly circular comparison)" if smallp else "")
             + (f"; over covariates alone the connectome's gain lies above zero for every score" if len(c_above) == len(KC) else "") + ". ")
elif above:
    keytxt36 = (f"In the row Connectome over diagnosis (key) the interval lies above zero for {lst([TN[t] for t in above])} and includes zero for the other scores. ")
# the PHC fix, reported beside the main version (Phase 4's named fix: the precision-flagged, non-screening PHC row nearest the scan)
phc36 = ""
_pf = it5_set.PHCFIX / "results/comparisons.csv"
if _pf.is_file():
    KF = _k(pd.read_csv(_pf), "C+Dx+F1-4", "C+Dx"); NF = json.load(open(it5_set.PHCFIX / "notes.json")).get("n", {}).get("primary", {})
    pts = [t for t in ("phc_mem", "phc_exf") if t in KF.index and t in KDX.index]
    if pts:
        same_ = all((KF.at[t, "diff_lo"] <= 0 <= KF.at[t, "diff_hi"]) == (KDX.at[t, "diff_lo"] <= 0 <= KDX.at[t, "diff_hi"]) for t in pts)
        phc36 = ("PHC scores are taken from the PHC row nearest the scan. With the precision-flagged, non-screening PHC row nearest the scan "
                 "within 180 days instead, the gains of Connectome over diagnosis (key) are " + lst([f"{ci(KF.at[t, 'diff'], KF.at[t, 'diff_lo'], KF.at[t, 'diff_hi'])} for "
                                                                         f"{TN[t]} ({nn3(NF[t])})" for t in pts])
                 + ("; each interval relates to zero as in this table. " if same_ else "; the relation of an interval to zero changes. "))
item("Supplementary Table S36. Prediction of cognitive scores: comparisons.",
     f"Gain in out-of-sample R² (AUC for CDR ≥ 0.5) [95% bootstrap CI], primary sample ({LABEL}"
     + (f"; n per group, depending on the score: {n36}" if n36 else "") + "); positive = the larger model predicts better. Value: mean "
     f"paired gain over the {N4.get('repeats', 20)} repeats; interval: participant bootstrap ({boot:,} resamples) of the gain of the "
     f"repeat-averaged out-of-fold predictions, so it need not be centred on the value (in this table the two gains differ by at most "
     f"{gap36:.3f}). "
     + (f"For the rows with a p value ({'; '.join(P_ROWS)}: all four connectome families added), p is " if P_ROWS else "p is ")
     + f"a permutation p of the residualised connectome features ({perms} permutations, on the gain re-estimated with the first {prep} "
       f"repeats; p < {np.ceil(1000 / (perms + 1)) / 1000:g} is the smallest value {perms} permutations can give). The added features are "
       "regressed on the smaller model's predictors; their residuals are permuted (within diagnostic groups when diagnosis is in the "
       f"model) and added back to the fitted values, and the score is not permuted (the Smith procedure in {WINKLER_SHORT}). " + len36
     + "The bootstrap interval of the gain is the criterion for better prediction: the larger model predicts better when the interval lies "
       "above zero. " + keytxt36 + phc36 + "Ladder rows add one family at a time, without diagnosis in either model or with diagnosis in both.",
     df=t36, size=5.6, rel=False)
# S36b
nW = {(s, g): span(CM[(CM["sample"] == s) & (CM.group == g) & CM.perm_p.notna()].n) for s in ("primary", "pooled") for g in GR}
D4 = pd.read_csv(P4 / "p4_data.csv", index_col=0); SAMP = {"primary": LABEL, "pooled": "Pooled"}; empty = []
rows, mine, theirs = [], [], []
for s in ("primary", "pooled"):
    for g in GR:
        r = {"Sample": SAMP[s], "Group": g}
        for t, tn in TN.items():
            x_ = CM[(CM["sample"] == s) & (CM.group == g) & (CM.target == t)]
            if len(x_):
                r[tn] = f"{ci(x_['diff'].iloc[0], x_.diff_lo.iloc[0], x_.diff_hi.iloc[0])}; p {fp4(x_.perm_p.iloc[0])}"
                th_ = W36[(W36.Sample == (LABEL if s == "primary" else "pooled")) & (W36.Group == g)]
                if len(th_):
                    x0_ = x_.iloc[0]
                    mine.append(f"{chain3(x0_['diff'])} [{chain3(x0_.diff_lo)}, {chain3(x0_.diff_hi)}]; p {fp4(x0_.perm_p)}"); theirs.append(th_[tn].iloc[0])
            else:
                r[tn] = ""
                d_ = D4[(chain.primary(D4) == 1) if s == "primary" else D4.index.notnull()]; d_ = d_[d_.group == g]
                cls = d_.cdr_impaired.dropna().value_counts() if t == "cdr_impaired" else pd.Series(dtype=int)
                empty.append(f"every {g} participant with a CDR score has CDR {'≥' if cls.index[0] == 1 else '<'} 0.5" if len(cls) == 1 else
                             (f"only {word(int(cls.min()))} {g} participant{'s' if cls.min() > 1 else ''} with a CDR score "
                              f"{'have' if cls.min() > 1 else 'has'} CDR {'≥' if cls.idxmin() == 1 else '<'} 0.5") if len(cls) == 2 else
                             f"too few {g} participants in one outcome class")
        rows.append(r)
check("S36b cells against within_diagnosis.csv", mine, theirs)
t36b = pd.DataFrame(rows)
both_neg = len(key36) and (key36 < 0).all() and len(win36) and (win36 < 0).all()
PW = "p: permutation p of the residualised connectome features, computed as in Supplementary Table S36"
lenW = (f"{PW} and lenient as there (its null gain is below zero in all {len(win36)} permuted comparisons here)" if both_neg else
        f"{PW} (its null gain is below zero in {int((win36 < 0).sum())} of the {len(win36)} permuted comparisons here)"
        if len(win36) else PW)
WG = CM[CM.group != "all"].copy(); WG["gap"] = (WG["diff"] - WG.avg_gain).abs()
opp = {s: (int((np.sign(WG[WG["sample"] == s].perm_obs) != np.sign(WG[WG["sample"] == s]["diff"])).sum()), int((WG["sample"] == s).sum())) for s in ("primary", "pooled")}
exw = WG[(WG["sample"] == "primary") & (WG.target != "cdr_impaired")].sort_values("gap").iloc[-1]
item("Supplementary Table S36b. Prediction of cognitive scores within each diagnosis.",
     "Gain in out-of-sample R² (AUC for CDR ≥ 0.5) [95% bootstrap CI] from adding the connectome (feature families F1–F4) to age, sex and "
     f"education within one diagnostic group, in the primary sample ({LABEL}) and in the pooled sample; positive = the connectome model predicts "
     f"better. n per group, depending on the score: {LABEL} " + ", ".join(f"{g} {nW[('primary', g)]}" for g in GR if nW[("primary", g)])
     + "; Pooled " + ", ".join(f"{g} {nW[('pooled', g)]}" for g in GR if nW[("pooled", g)]) + ". Value, interval and p are estimated as in "
     "Supplementary Table S36 and can differ in small groups: "
     + (f"the {prep}-repeat gain behind p has the opposite sign to the value in {opp['primary'][0]} of the {opp['primary'][1]} {LABEL} cells "
        f"({opp['pooled'][0]} of {opp['pooled'][1]} pooled), and " if opp["primary"][0] or opp["pooled"][0] else "")
     + f"for {LABEL} {exw.group}, {TN[exw.target]} the mean gain is {num(exw['diff'])}, the gain of the averaged predictions {num(exw.avg_gain)} "
       f"and the {prep}-repeat gain {num(exw.perm_obs)} (p {fp4(exw.perm_p)}). {lenW}; the bootstrap interval of the gain is the criterion "
       "for better prediction. PHC scores as in Supplementary Table S35 (the PHC row nearest the scan)."
     + (f" Empty cells: not estimable, because {' and '.join(dict.fromkeys(empty))}." if empty else ""),
     df=t36b, size=5.6, rel=False)

# ---------------- S37: parcellation and edge weight (three parts)
VNAME = {"aal3": "Recipe v4, AAL3 (main analysis)", "dkt": "DKT parcellation", "count": "Streamline-count weights", "fa": "FA weights"}
CTRL_ALL = ["C1", "C2", "C3", "C4", "C5", "C6", "C8"]          # the planned conditions of the chain and of the Phase 5 report
ctrl = {k: (CTRL_ALL, [c for c in CTRL_ALL if c != "C6"] if c6_same(EV[k]) else CTRL_ALL) for k in VAR5}


def getd(effs, c, f, ct_):
    r_ = effs[(effs.c == c) & (effs.feature == f) & (effs.contrast == ct_)]
    return (float(r_.delta.iloc[0]), float(r_.q.iloc[0])) if len(r_) else (np.nan, np.nan)


def expected_sign(f):
    """the expected direction of a key effect (later group: higher diffusivity, lower FA, lower core coverage) as the sign of δ"""
    m_ = f.split("|")[2].split("-")[-1]
    return 1.0 if m_ in ("FA", "coverage") else -1.0


rows, near37 = [], []
for lab_, f, ct_ in KEY:
    d0, q0 = getd(EF0, "C0", f, ct_)                 # the earlier analysis: read only to assert that its sign is the expected one
    if np.sign(d0) != expected_sign(f):
        raise SystemExit(f"S37(a): the expected direction of {lab_} differs from the earlier analysis's sign; 'holds' would change")
    r = {"Effect": lab_}                             # latest (S-22): no earlier-analysis column
    for k in VAR5:
        if k in ("count", "fa") and not f.startswith(("EX", "COV")):
            r[VNAME[k]] = "as main"; continue
        d, q_ = getd(EV[k], "C2", f, ct_)
        cs = ctrl[k][1] if f.startswith(("EX", "COV")) else ctrl[k][0]
        held = sum(1 for c in cs if (lambda x_: np.isfinite(x_[0]) and x_[1] < 0.05 and np.sign(x_[0]) == expected_sign(f))(getd(EV[k], c, f, ct_)))
        held0 = sum(1 for c in cs if (lambda x_: np.isfinite(x_[0]) and x_[1] < 0.05 and np.sign(x_[0]) == np.sign(d0))(getd(EV[k], c, f, ct_)))
        if held != held0:
            raise SystemExit(f"S37(a): {lab_} {k}: 'holds' {held} in the expected direction against {held0} by the earlier sign")
        r[VNAME[k]] = f"{num(d)} ({fq(q_)}); holds {held}/{len(cs)}" if np.isfinite(d) else "not estimable"
        if np.isfinite(d) and near(None, None, q=q_):          # P5-035: the near-cut-off cells of (a)
            near37.append(f"{lab_} with {VAR5[k][0]} ({fq(q_)})")
    rows.append(r)
t37a = pd.DataFrame(rows)
t37b = relabel(csv(P5 / "tables/nulls_variants.csv")); t37b.columns = [c.replace("p<0.05", "p < 0.05") for c in t37b.columns]
# the controls-only cells again from each variant's results, with the share printed by pct() (the chain prints 0.998 as 100%)
B37 = {VNAME["aal3"]: P3 / "results/B_controls_only_split_uniform_v3.csv",
       VNAME["dkt"]: P5 / "dkt/phase3/results/B_controls_only_split_uniform_v3_dkt.csv",
       VNAME["count"]: P5 / "aal3_count/phase3/results/B_controls_only_split_uniform_v3.csv",
       VNAME["fa"]: P5 / "aal3_fa/phase3/results/B_controls_only_split_uniform_v3.csv"}
mine, theirs = [], []
for i_, r_ in t37b.iterrows():
    f_ = B37.get(str(r_.iloc[0]))
    if f_ is None or not f_.is_file(): continue
    b_ = pd.read_csv(f_)
    for ct_ in PAIRS:
        col_ = f"Controls-only {CTN[ct_]}: δ (% splits p < 0.05)"; x_ = b_[(b_.condition == "P2") & (b_.contrast == ct_)]
        if col_ not in t37b.columns or not len(x_): continue
        d_, sh_ = float(x_.delta_median.iloc[0]), float(x_.share_p_below_05.iloc[0])
        mine.append(f"{chain3(d_)} ({100 * sh_:.0f}%)"); theirs.append(str(r_[col_]))
        t37b.at[i_, col_] = f"{num(d_)} ({pct(sh_)})"
check("S37(b) controls-only cells against nulls_variants.csv", mine, theirs)
# the cap245 repeat of Phase 5 cut on the MNI ruler, which never reaches 245 mm: it removed no edge, so it is not shown as a variant
cap_rows = t37b.iloc[:, 0].astype(str).str.contains(r"245|\bcap", case=False, regex=True)
if cap_rows.any():
    print(f"NOTE S37(b): {int(cap_rows.sum())} cap245 row(s) left out (that repeat removed no edge)"); t37b = t37b[~cap_rows]


def null_source():
    """the sample ('P2' or 'P0') whose matched-null p the AAL3 row of S37(b) shows, found by comparing it with Table S34's results"""
    row = t37b[t37b.iloc[:, 0].astype(str).str.contains("AAL3")]
    hits = []
    for c in ("P2", "P0"):
        ok = len(row) == 1
        for ct_ in ("CN-MCI", "CN-AD"):
            col = f"Core more affected than matched, {CTN[ct_]}: p"; e = E3[(E3.condition == c) & (E3.contrast == ct_)]
            try:
                ok = ok and len(e) == 1 and abs(float(str(row[col].iloc[0]).strip()) - round(float(e.p_abs_greater.iloc[0]), 3)) < 0.0005
            except (KeyError, ValueError):
                ok = False
        if ok: hits.append(c)
    return hits[0] if len(hits) == 1 else None


NSRC = null_source()
if NSRC is None:
    print("NOTE S37(b): the sample of the matched-null p could not be identified; the legend does not name it")
rows = []
for k in ("aal3", "dkt"):
    e_ = EV[k][(EV[k].c == "C2") & (EV[k].kind == "WB")]; nnet = e_.feature.str.split("|").str[1].nunique()
    rows.append({"Variant": VNAME[k], "Networks": str(nnet), **{m: " / ".join(str(int(((e_.measure == m) & (e_.contrast == ct_) & (e_.q < 0.05)).sum())) for ct_ in PAIRS)
                                                                for m in ("AxD", "MD", "RD", "FA")}})
t37c = pd.DataFrame(rows)
NC = csv(P5 / "tables/network_counts_variants.csv")
check("S37(c) counts against network_counts_variants.csv", [" | ".join(r_[m] for m in ("AxD", "MD", "RD", "FA")) for r_ in rows],
      [" | ".join(NC.iloc[i][m] for m in ("AxD", "MD", "RD", "FA")) for i in range(min(len(NC), len(rows)))])
nets_aal = {f.split("|")[1] for f in EV["aal3"][EV["aal3"].kind == "WB"].feature}; nets_dkt = {f.split("|")[1] for f in EV["dkt"][EV["dkt"].kind == "WB"].feature}
red37 = reduced([k for k in KEY if k[1].startswith(("EX", "COV"))], list(VAR5))
red37_txt = "; ".join(f"{lab_}: " + ", ".join(f"{nm} {n[0]}/{n[1]}" for nm, n in red) for lab_, red in red37)
fa_core = TH.get("fa", {}).get("core_edges"); dkt_core = TH.get("dkt", {}).get("core_edges")
RNG = {"SR": "short-range", "LR": "long-range"}
edges_of = lambda lab_: (lambda f: f"{nets(f.split('|')[1]).lower()} {RNG.get(f.split('|')[2][:2], '')} exception edges")(next(f for l_, f, _ in KEY if l_ == lab_))
na37 = [(VNAME[k], lab_) for k in VAR5 for lab_ in absent[k]]
fa_none = []
for k, lab_ in [(k, lab_) for k in VAR5 for lab_ in absent[k]]:
    fq_ = VAR5[k][1] / "features_qc.csv"; feat = next(f for l_, f, _ in KEY if l_ == lab_)
    if fq_.is_file():
        col_ = pd.read_csv(fq_, usecols=lambda c: c == feat)
        if feat in col_ and int(col_[feat].notna().sum()) == 0: fa_none.append((k, lab_))
# (d) exception edges, short minus long (sr_lr_summary.csv of each variant, C2 EX rows; computed as in Supplementary Table S29)
def srlr_ex(path):
    d_ = cond(pd.read_csv(path)); return d_[(d_.c == "C2") & (d_.kind == "EX")].set_index("contrast")


def srlr_table(first, srcs):
    """rows of the short-minus-long difference over exception-edge cells, and the intervals that exclude zero (name, contrast, side)"""
    out, ex_ = [], []
    for nm, d_ in srcs:
        for ct_ in PAIRS:
            if ct_ not in d_.index: continue
            r_ = d_.loc[ct_]; g1, g2 = ct_.split("-")
            out.append({first: nm, "Contrast": CTN[ct_], "SR mean |δ|": f"{r_.sr_mean:.3f}", "LR mean |δ|": f"{r_.lr_mean:.3f}",
                        "SR − LR [95% CI]": ci(r_["diff"], r_.ci_lo, r_.ci_hi), "SR > LR cells": f"{int(r_.sr_gt_lr)}/{int(r_.n_cells)}",
                        "n": f"{g1} {int(r_.n_first)}, {g2} {int(r_.n_second)}"})
            if r_.ci_hi < 0 or r_.ci_lo > 0: ex_.append((nm, CTN[ct_], "below" if r_.ci_hi < 0 else "above"))
    return pd.DataFrame(out), ex_


def excl0(ex_, n_all, phrase, every):
    """'The 95% interval lies below zero (...) at CN–MCI with DKT and at CN–AD with AAL3 and with DKT; every other interval includes
    zero.' phrase: name -> 'with DKT'; every: the words for all names at once ('in all three analyses')."""
    if not ex_: return "Every 95% interval includes zero."
    sides = []
    for side in ("below", "above"):
        by = {}
        for nm, ct_, s_ in ex_:
            if s_ == side: by.setdefault(ct_, []).append(nm)
        if by:          # the legend has already said that negative = long-range exception edges more affected
            sides.append(f"{side} zero " + lst([f"at {ct_} " + (every if set(nms) == set(phrase) else lst([phrase[nm] for nm in nms]))
                                                for ct_, nms in sorted(by.items(), key=lambda kv: list(CTN.values()).index(kv[0]))]))
    return ("The 95% interval lies " + " and ".join(sides) + ("; every other interval includes zero." if len(ex_) < n_all else "."))


def frag_txt(srcs, phrase, seed_name):
    """' Near the cut-off ...: the interval at MCI–AD with AAL3 (upper bound −0.003). The interval ... is also seed-fragile ...' for the
    intervals that exclude zero; seed-fragile only for the main analysis' C2 exception interval at MCI–AD, checked against the
    comparison row of the re-run (same bounds to three decimals)."""
    near, seed = [], ""
    for nm, d_ in srcs:
        for ct_ in PAIRS:
            if ct_ not in d_.index: continue
            lo, hi = float(d_.loc[ct_].ci_lo), float(d_.loc[ct_].ci_hi)
            where = f"at {CTN[ct_]} {phrase[nm]}"
            if not (hi < 0 or lo > 0):              # includes zero: near the cut-off when its bound nearest zero is within 0.005
                if it5_set.fragile(("ci", lo, hi)):
                    b_ = lo if abs(lo) < abs(hi) else hi
                    near.append(f"{where} ({'lower' if b_ == lo else 'upper'} bound {num(b_, grow=True)}; includes zero)")
                continue
            if it5_set.fragile(("ci", lo, hi)):
                near.append(f"{where} ({'upper' if hi < 0 else 'lower'} bound {num(hi if hi < 0 else lo, grow=True)})")
            if (nm == seed_name and ct_ == "MCI-AD" and SEED_CI is not None and len(SEED_UB) > 1
                    and abs(lo - SEED_CI[1]) < 0.0006 and abs(hi - SEED_CI[2]) < 0.0006):
                seed = (f" The interval {where} is also seed-fragile: with {word(len(SEED_UB))} other bootstrap seeds its upper bound runs "
                        f"from {num(SEED_UB[0], 4)} to {num(SEED_UB[-1], 4)}.")
    return ((f" Near the cut-off (a bound within 0.005 of zero): the interval{'s' if len(near) > 1 else ''} " + lst(near) + ".") if near else "") + seed


SRC37 =[(VNAME[k], srlr_ex(VAR5[k][1] / "sr_lr_summary.csv")) for k in VAR5]
t37d, ex37 = srlr_table("Variant", SRC37)
PH37 = {VNAME["aal3"]: "with AAL3", VNAME["dkt"]: "with DKT", VNAME["count"]: "with streamline-count weights", VNAME["fa"]: "with FA weights"}
SRV = csv(P5 / "tables/sr_lr_variants.csv")       # the chain's text table (AAL3 and DKT only)
mine, theirs = [], []
for k, vn in (("aal3", "Rebuilt, AAL3 (main)"), ("dkt", "DKT parcellation")):
    d_ = dict(SRC37)[VNAME[k]]
    for ct_ in PAIRS:
        th_ = SRV[(SRV.Variant == vn) & (SRV.Edges == "exception edges")]
        if len(th_) and ct_ in d_.index:
            r_ = d_.loc[ct_]; mine.append(f"{chain3(r_['diff'])} [{chain3(r_.ci_lo)}, {chain3(r_.ci_hi)}]"); theirs.append(th_[CTN[ct_]].iloc[0])
check("S37(d) exception short − long against sr_lr_variants.csv", mine, theirs)
SRLEG = ("mean |δ| over the network-by-measure cells with a value for both short- and long-range exception edges, the short-minus-long "
         "difference with its 95% subject-level bootstrap interval, the cells in which short-range effects are larger (of the cells with "
         "a value), and the participants of the two groups (n); negative = long-range exception edges more affected.")
leg37d = (" (d) Exception edges, short minus long, primary analysis (C2), computed as in Supplementary Table S29: " + SRLEG + " "
          + excl0(ex37, len(t37d), PH37, "with every variant") + frag_txt(SRC37, PH37, VNAME["aal3"]))
COREW = {k: int(json.load(open(pth))["core_edges"]) for k, pth in
         (("aal3", P5 / "aal3_fd/phase1/thresholds.json"), ("dkt", P5 / "dkt/phase1/thresholds.json"),
          ("count", P5 / "aal3_count/phase1/thresholds.json"), ("fa", P5 / "aal3_fa/phase1/thresholds.json"))}
_ncoh37 = {int(json.load(open(P5 / f"{v}/phase1/thresholds.json"))["n_cohort"]) for v in ("aal3_fd", "dkt", "aal3_count", "aal3_fa")}
if _ncoh37 != {master_n} or COREW["aal3"] != int(A3[(A3.condition == "P0") & (A3.core == "all participants")].core_size.iloc[0]):
    raise SystemExit(f"S37 legend: the coverage cores are not defined in the {master_n} participants of the analysis cohort ({_ncoh37})")
leg37 = ("(a) Primary analysis (C2) under each variant: Cliff's δ (q) and 'holds k/m': in k of the m planned conditions of "
         "Supplementary Table S26 the effect has q < 0.05 in the expected direction (higher diffusivity, lower FA or lower core "
         "coverage in the later group). The conditions are "
         f"{lst(CTRL_ALL)} for whole-brain and short-/long-range effects (m = {len(CTRL_ALL)})"
         + (f" and {lst(ctrl['aal3'][1])} for exception and coverage effects (m = {len(ctrl['aal3'][1])}), whose C6 values equal C2, so C6 "
            "is not a separate test for them" if ctrl["aal3"][1] != CTRL_ALL else "")
         + "; the count includes the primary analysis C2 itself, whose δ (q) the cell shows, and leaves out C7 (amyloid-defined groups). "
         "As main: with streamline-count or FA weights only the exception rule changes, so effects without exception edges equal the main analysis."
         + "".join(f" Not estimable: with {VAR5[k][0]} no participant has {edges_of(lab_)} ({lab_.split(',')[0]})." for k, lab_ in fa_none)
         + (f" DKT has no MNI atlas here, so its short/long split and the exception rule's length bins use each participant's mean streamline "
            f"length (cut-offs {dkt_cut}), not the MNI distance between region centres used for AAL3; its length-dependent rows and its "
            f"{dkt_core}-edge core differ from AAL3 in ruler as well as atlas." if dkt_cut else "")
         + (f" n: {nn3(n_P2)}, except where an effect needs exception edges ({red37_txt})." if red37_txt else f" n: {nn3(n_P2)}.")
         + f" Core coverage in (a) uses the exception core defined in all {master_n} participants not enrolled with subjective memory "
           f"concern, whatever their diagnosis (AAL3 {COREW['aal3']} edges, DKT {COREW['dkt']}, streamline-count weights {COREW['count']}, "
           f"FA weights {COREW['fa']}); (b) gives the core of the pooled sample."
         + (" q near the cut-off (between 0.04 and 0.06): " + "; ".join(near37) + "." if near37 else "")
         + " The 'holds k/m' tallies count the same participants under other settings, so they are not independent evidence.")
MNT = "p of the test that the core is more affected than matched ordinary edges (Supplementary Table S34)"
leg37 += (f" {SAB}. (b) Exception-core null models per variant: "
          + (f"core size in the pooled sample ({nn3(n_P0)}); split-half Dice, controls-only δ (% of splits with p < 0.05) and {MNT}, all in "
             f"P2 ({nn3(n_P2)})." if NSRC == "P2" else
             f"core size and {MNT} in the pooled sample ({nn3(n_P0)}); split-half Dice and controls-only δ in P2 ({nn3(n_P2)}; % of splits "
             "with p < 0.05)." if NSRC == "P0" else
             f"core of the pooled sample ({nn3(n_P0)}), split-half Dice and controls-only δ in P2 ({nn3(n_P2)}; % of splits with p < 0.05), "
             f"and {MNT}.")
          + (f" With FA weights the rule finds a median of {TH['fa']['exceptions_median']:.0f} exceptions per participant and only "
             f"{word(int(fa_core))} edge{'s are' if fa_core != 1 else ' is'} an exception in more than half of participants, so the FA "
             f"core-coverage cells in (a), its split-half Dice and its null-model values do not describe a core." if fa_core is not None and fa_core < 5 else "")
          + f" (c) Networks with q < 0.05 in the primary analysis, CN–MCI / CN–AD / MCI–AD: of {len(nets_aal)} networks with AAL3, of "
            f"{len(nets_dkt)} with DKT" + (f", which has no {lst(sorted(n_.lower() for n_ in nets_aal - nets_dkt))} regions" if nets_aal - nets_dkt else "") + "."
          + leg37d)
item("Supplementary Table S37. Robustness to parcellation and edge weight.", leg37,
     parts=[("(a) Leading effects under each variant", t37a, 6), ("(b) Exception-core null models per variant", t37b, 6),
            ("(c) Networks separating the groups", t37c, 6.5), ("(d) Exception edges, short minus long, under each variant", t37d, 6)], rel=False)

# ---------------- S38: DKT regions and their networks
MAPF = Path(chain.dkt_map()); mp = pd.read_csv(MAPF)
shf = O / f"dkt_network_shares_it5L_{int(MAPF.stat().st_mtime)}.csv"      # latest: written by it5L_supp_figures.py
SH = pd.read_csv(shf).set_index("node") if shf.is_file() else None
if SH is None:
    print(f"WARNING S38: {shf.name} missing (run it5_supp_figures.py); the share of the 'same structure' rows is left blank")
SAMEW = {"Thalamus": "thalamic", "Caudate": "caudate", "Putamen": "putamen", "Pallidum": "pallidal", "Hippocampus": "hippocampal", "Amygdala": "amygdala"}
same = mp.rule == "same structure in AAL3"
share = [(f"{SH.loc[int(r_.node), 'share_listed']:.3f}" if SH is not None else "") if s_ else f"{float(r_.share):.3f}" for s_, r_ in zip(same, mp.itertuples())]
t38 = pd.DataFrame({"Node": mp.node.astype(str), "DKT region": mp.name, "Network": mp.network.map(nets), "Overlap share": share, "Rule": mp.rule})
structs = list(dict.fromkeys(n_.split("-")[-1] for n_ in mp.name[same]))
acc = mp[mp.name.str.endswith("Accumbens")]
MPA = pd.read_csv(chain.aroot() / "19_network_analysis/network_mapping_used.csv")
nacc = set(MPA.functional_network[MPA.atlas_label.astype(str).str.startswith("N_Acc")])
odd = [r_ for r_ in SH.reset_index().itertuples() if r_.rule == "same structure in AAL3" and r_.largest_network != r_.network] if SH is not None else []
earlier_map = MAPF.resolve() == Path("/data/derivatives/connectomes_uniform_v3/dkt76_network_mapping.csv").resolve()
npart = int(SH.participants.iloc[0]) if SH is not None else 60
leg38 = ("Network with the largest voxel overlap in the AAL3 network map, summed over "
         + (f"{npart} participants enrolled as controls (ADNI-3 or ADNI-4) of an earlier processing of the ADNI scans, whose atlas "
            "registrations to diffusion space were used (no connectome values); this region-to-network table is a fixed anatomical input, "
            "reused unchanged for recipe v4."
            if earlier_map else f"{npart} control participants.")
         + f" The {int(same.sum())} {lst([SAMEW.get(s_, s_.lower()) for s_ in structs])} regions take the network of the same AAL3 structure"
         + (f"; the {word(len(acc))} accumbens regions were labelled by voxel overlap ({lst(sorted(set(acc.network.map(nets))))}"
            + (", the network of AAL3 N_Acc" if set(acc.network) == nacc else "") + ")" if len(acc) and (acc.rule != "same structure in AAL3").all() else "")
         + ". Overlap share: of the region's voxels that fall inside AAL3 regions, the fraction in the listed network"
         + "".join(f"; {r_.name} overlaps {nets(r_.largest_network)} most ({r_.largest_share:.3f}) but takes {nets(r_.network)} from the AAL3 "
                   f"{r_.name.split('-')[-1].lower()}" for r_ in odd) + ".")
item("Supplementary Table S38. DKT regions and their functional networks.", leg38, df=t38, size=6.5, rel=False)

# ---------------- S39-S41: without the flagged sessions; three million streamlines; flagged sessions by group
# latest: the three-million-streamline chain was re-run on labels at scan (act3m/phase1to5_dxscan/scan; C2 rows, same code and seeds)
E1, EFL = EF1, cond(pd.read_csv(FR / "phase1/effects_long.csv"))
E3M = cond(pd.read_csv(A3S / "phase1/effects_long.csv"))
KEYS = [("Limbic AxD", "WB|Limbic|AxD"), ("Subcortical AxD", "WB|Subcortical|AxD"), ("Salience AxD", "WB|Salience_VAN|AxD"), ("Limbic MD", "WB|Limbic|MD"),
        ("Limbic FA", "WB|Limbic|FA"), ("DMN FA", "WB|DMN|FA"), ("Limbic LR-MD", "TR|Limbic|LR-MD"), ("Limbic SR-AxD", "TR|Limbic|SR-AxD"),
        ("Limbic LRexc-MD", "EX|Limbic|LRexc-MD"), ("DMN SRexc-RD", "EX|DMN|SRexc-RD"), ("Salience LRexc-AxD", "EX|Salience_VAN|LRexc-AxD"),
        ("Frontoparietal SRexc-AxD", "EX|Frontoparietal|SRexc-AxD"), ("Core coverage", "COV|core|coverage")]
K13 = {(f, ct_) for _, f, ct_ in KEY}
K13NET = {(f, ct_) for f, ct_ in K13 if f.startswith(("WB|", "TR|"))}
dq = lambda df, f, ct_: (lambda d_: "n/a" if not np.isfinite(d_[0]) else f"{num(d_[0])} ({fq(d_[1])})")(getd(df, "C2", f, ct_))
rows = [[lab_, CTN[ct_] + (" *" if (f, ct_) in K13 else ""), dq(E1, f, ct_), dq(EFL, f, ct_), dq(E3M, f, ct_)] for lab_, f in KEYS for ct_ in PAIRS]
# every three-million cell (and the main column) against the re-run's own comparison table (supp_S39a.csv), cell by cell
_s39a = pd.read_csv(A3CMP / "supp_S39a.csv", dtype=str, keep_default_na=False)
# (HA-04: this supplement prints a q just below 0.001 as 1.0e−03, where the comparison table prints '< 0.001'; the same value)
_nq = lambda z: norm(z).replace("(1.0e−03)", "(< 0.001)")
_bad = [(r_[0], r_[1]) for r_, (_, x_) in zip(rows, _s39a.iterrows())
        if (r_[0], norm(r_[1])) != (x_["Effect"], norm(x_["Contrast"])) or _nq(r_[4]) != norm(x_["Three million, labels at scan"])
        or _nq(r_[2]) != norm(x_["Main analysis (10 million), labels at scan"])]
if len(_s39a) != len(rows) or _bad:
    raise SystemExit(f"S39(a): cells differ from act3m comparison/supp_S39a.csv: {_bad[:5]}")
CHECKS.append(("S39(a) main and three-million cells against act3m comparison/supp_S39a.csv", len(rows), [], 0))
dmax = lambda df, keys=K13: max(abs(getd(E1, "C2", f, ct_)[0] - getd(df, "C2", f, ct_)[0]) for f, ct_ in keys)
nsign = lambda df: sum(np.sign(getd(E1, "C2", f, ct_)[0]) == np.sign(getd(df, "C2", f, ct_)[0]) for f, ct_ in K13)
arms = {"main": E1, "without flagged sessions": EFL, "three million": E3M}
narm = {a_: (lambda nf: (nf["CN-MCI"][0], nf["CN-MCI"][1], nf["CN-AD"][1]))(nfull(df)) for a_, df in arms.items()}
if narm["three million"] != narm["main"]:
    raise SystemExit(f"S39: the three-million primary sample {narm['three million']} is not the main one {narm['main']}; rewrite the legend")
# the quality-control story at three million: no session of the analysis cohort fails there; the one that fails at ten million has no
# diagnosis at its scan, so the two primary samples are the same participants (S-41 above: IN_3M_CORE)
_q3 = pd.read_csv(A3S / "phase1/qc.csv", index_col=0)
if int(((_q3.qc_fail == 1) & (_q3.in_cohort == 1)).sum()) != 0 or not IN_3M_CORE or len(kept) or len(kept_unl) != 1:
    raise SystemExit("S39: the quality-control difference between ten and three million streamlines is not the one this legend states")
redarm = []
for lab_, f in KEYS:
    if not f.startswith(("EX", "COV")): continue
    ns = {a_: (nof(df, f, "CN-MCI"), nof(df, f, "CN-AD")) for a_, df in arms.items()}
    if any(v[0] is None or v[1] is None for v in ns.values()): continue
    tri = {a_: (v[0][0], v[0][1], v[1][1]) for a_, v in ns.items()}
    if any(tri[a_] != narm[a_] for a_ in arms):
        redarm.append(f"{lab_}: " + lst(["/".join(str(v) for v in tri[a_]) for a_ in arms]))
covall = pd.read_csv(P1 / "covariates.csv").set_index("subject_id")
nleg = ("n (CN/MCI/AD): " + "; ".join(f"{a_} " + "/".join(str(v) for v in narm[a_]) for a_ in arms) + ". "
        + ("Effects that need exception edges use the participants who have them (" + "; ".join(redarm) + ")." if redarm else ""))


def lf_core(tree):
    """the label-free exception core of an analysis tree: edges that are exceptions in more than half of its master cohort (the
    participants not enrolled with SMC, whatever their diagnosis); returns (shares, edge set, cohort size). Ids are read only to count."""
    m_ = set(pd.read_csv(tree / "00_master/master_cohort.csv", usecols=["subject_id"]).subject_id)
    x_ = pd.read_csv(tree / "17_edr_exceptions/edr_exception_edge_level_fd_sum_len_mean.csv", usecols=["subject_id", "i", "j", "exception_flag"])
    x_ = x_[(x_.exception_flag == 1) & x_.subject_id.isin(m_)]
    f_ = x_.groupby(["i", "j"]).subject_id.nunique() / len(m_)
    return f_, {(int(i), int(j)) for i, j in f_[f_ > 0.5].index}, len(m_)


LF10, CORE10, N_LF10 = lf_core(chain.aroot())
_, CORE3, N_LF3 = lf_core(A3S / "scratch_tree")
_c3f = pd.read_csv(A3M_CORE)
if CORE3 != set(zip(_c3f.i.astype(int), _c3f.j.astype(int))) or N_LF3 != N_LF10 or N_LF10 != master_n:
    raise SystemExit("S39: the label-free three-million core of the analysis tree differs from act3m/phase3's core of all participants")
_c10 = pd.read_csv(P3 / "results/core_edges_uniform_v3.csv")
if CORE10 != set(zip(_c10.i.astype(int), _c10.j.astype(int))):
    raise SystemExit("S39/S43: Phase 3's pooled-sample core is not the label-free core of the analysis tree")
SH3 = len(CORE3 & CORE10); DICE3 = 2 * SH3 / (len(CORE3) + len(CORE10))
del _c3f
# (b) exception edges, short minus long, in the three analyses (sr_lr_summary.csv, C2 EX rows of each root)
ARM39 = {"main": "Main analysis (10 million)", "without flagged sessions": "Without flagged sessions", "three million": "Three million streamlines"}
SRC39 = [(ARM39[a_], srlr_ex(p_ / "sr_lr_summary.csv")) for a_, p_ in (("main", P1), ("without flagged sessions", FR / "phase1"),
                                                                        ("three million", A3S / "phase1"))]
t39b, ex39 = srlr_table("Analysis", SRC39)
n39b = len(t39b)
_s39b = pd.read_csv(A3CMP / "supp_S39b_labels_at_scan.csv", dtype=str, keep_default_na=False)
_c39 = ["Contrast", "SR mean |δ|", "LR mean |δ|", "SR − LR [95% CI]", "SR > LR cells", "n"]
_m39 = t39b[t39b.Analysis == ARM39["three million"]][_c39].astype(str).map(norm).values.tolist()
if _m39 != _s39b[_c39].astype(str).map(norm).values.tolist():
    raise SystemExit(f"S39(b): three-million rows differ from act3m comparison/supp_S39b_labels_at_scan.csv: {_m39}")
CHECKS.append(("S39(b) three-million rows against act3m comparison/supp_S39b_labels_at_scan.csv", 3 * len(_c39), [], 0))
PH39 = {ARM39["main"]: "in the main analysis", ARM39["without flagged sessions"]: "without the flagged sessions",
        ARM39["three million"]: "with three million streamlines"}
# the checker's binding point 1: at three million an interval that excludes zero only with the chain's bootstrap seed and includes zero
# with most other seeds of the independent check (c3_seed_summary.txt) is never called 'below zero'
SEED3 = {}
for ln_ in open(A3M_SEEDS):
    m_ = re.match(r"3M_scan\s+EX\s+(\S+)\s+diff\s+\S+\s+own seeds n=(\d+): upper ([-+]\d\.\d+)\.\.([-+]\d\.\d+),.*?upper>=0 in (\d+)/(\d+);"
                  r".*chain seed \d+: \[([-+]\d\.\d+), ([-+]\d\.\d+)\]", ln_)
    if m_:
        SEED3[m_.group(1)] = dict(k=int(m_.group(5)), n=int(m_.group(6)), ub=(float(m_.group(3)), float(m_.group(4))),
                                  chain=(float(m_.group(7)), float(m_.group(8))))
_d3 = dict(SRC39)[ARM39["three million"]]
if set(SEED3) != set(PAIRS) or any(abs(_d3.loc[c_].ci_lo - SEED3[c_]["chain"][0]) > 6e-6 or abs(_d3.loc[c_].ci_hi - SEED3[c_]["chain"][1]) > 6e-6
                                   for c_ in PAIRS):
    raise SystemExit("S39(b): the independent check's seed summary does not match the three-million intervals")
MOST0 = [c_ for c_ in PAIRS if (_d3.loc[c_].ci_hi < 0 or _d3.loc[c_].ci_lo > 0) and SEED3[c_]["k"] > SEED3[c_]["n"] / 2]
ex39r = [x_ for x_ in ex39 if not (x_[0] == ARM39["three million"] and x_[1] in [CTN[c_] for c_ in MOST0])]
leg39b_ex = excl0(ex39r, n39b, PH39, "in all three analyses")
if MOST0:
    leg39b_ex = (leg39b_ex[:-len("; every other interval includes zero.")] if leg39b_ex.endswith("; every other interval includes zero.")
                 else leg39b_ex.rstrip(".")) + "; " + lst(
        [f"with three million streamlines the {CTN[c_]} interval ({ci(_d3.loc[c_]['diff'], _d3.loc[c_].ci_lo, _d3.loc[c_].ci_hi)}) "
         f"includes zero with most bootstrap seeds (with {SEED3[c_]['k']} of {SEED3[c_]['n']} other seeds; its upper bound runs from "
         f"{num(SEED3[c_]['ub'][0], 4)} to {num(SEED3[c_]['ub'][1], 4)})" for c_ in MOST0]) + "; every other interval includes zero."
# the main rows are those of Supplementary Table S29 (C2, exceptions)
s29ex = t29[(t29.Condition == "C2") & (t29.Edges == "Exceptions")][["Contrast", "SR − LR [95% CI]", "SR > LR cells"]].reset_index(drop=True)
check("S39(b) main rows against Table S29 (C2, exceptions)", list(t39b[t39b.Analysis == ARM39["main"]][["Contrast", "SR − LR [95% CI]", "SR > LR cells"]].astype(str).agg(" ".join, axis=1)),
      list(s29ex.astype(str).agg(" ".join, axis=1)))
leg39b = (" (b) Exception edges, short minus long, primary sample (C2) of each analysis, computed as in Supplementary Table S29: " + SRLEG
          + " " + leg39b_ex + frag_txt(SRC39, PH39, ARM39["main"]))
# (c) latest: the controls-only and matched-edge rows without the flagged sessions (Phase 3; its Table P3-8)
B3F = pd.read_csv(FR / "phase3/results/B_controls_only_split_uniform_v3.csv"); E3F = pd.read_csv(FR / "phase3/results/E_matched_null_uniform_v3.csv")
A3F = pd.read_csv(FR / "phase3/results/A_core_coverage_uniform_v3.csv")
n_P2F = {g: int(v) for g, v in json.load(open(FR / "phase3/results/summary_uniform_v3.json"))["n_P2"].items()}
if n_P2F != {g: int(v) for g, v in zip(GR, narm["without flagged sessions"])}:
    raise SystemExit(f"S39(c): Phase 3's primary sample without the flagged sessions {n_P2F} differs from Phase 1's")
_b2, _b2f = B3[B3.condition == "P2"].set_index("contrast"), B3F[B3F.condition == "P2"].set_index("contrast")
_e2, _e2f = E3[E3.condition == "P2"].set_index("contrast"), E3F[E3F.condition == "P2"].set_index("contrast")
COL39C = ("Main analysis (10 million)", "Without flagged sessions")
rows39c = ([{"Quantity": "Controls-only core: median δ (splits with p < 0.05)", "Contrast": CTN[c_],
             COL39C[0]: f"{num(_b2.loc[c_].delta_median)} ({pct(_b2.loc[c_].share_p_below_05)})",
             COL39C[1]: f"{num(_b2f.loc[c_].delta_median)} ({pct(_b2f.loc[c_].share_p_below_05)})"} for c_ in PAIRS]
           + [{"Quantity": "Core recomputed in the primary sample against matched edges: mean |δ|; p (core more affected)", "Contrast": CTN[c_],
               COL39C[0]: f"{_e2.loc[c_].core_mean_abs_delta:.3f} vs {_e2.loc[c_].null_abs_mean:.3f}; {fp(_e2.loc[c_].p_abs_greater)}",
               COL39C[1]: f"{_e2f.loc[c_].core_mean_abs_delta:.3f} vs {_e2f.loc[c_].null_abs_mean:.3f}; {fp(_e2f.loc[c_].p_abs_greater)}"}
              for c_ in PAIRS])
t39c = pd.DataFrame(rows39c)
_core2 = lambda a_: int(a_[(a_.condition == "P2") & (a_.core == "all participants")].core_size.iloc[0])
_spl = {int(B3F.splits.iloc[0]), int(B3.splits.iloc[0])}
_fl39 = pd.read_csv(R4 / "cohort/flags.csv"); _fl39 = _fl39[_fl39.armtag == "C"]          # the flagged sessions (as Supplementary Table S41)
N_FLAG39 = len(set(_fl39.unit[_fl39.flag_wm_dice_under_065 == True]) | {u for u in open(R4 / "chains/inputs/under30_dw_volumes.txt").read().split() if u})
leg39c = (f" (c) Exception-core null models of the primary sample with and without the {N_FLAG39} "
          f"flagged sessions, as in Supplementary Tables S32 and S34: the controls-only core (defined in a random half of the CN; median δ "
          f"over {_spl.pop() if len(_spl) == 1 else 'the'} splits and the share of splits with p < 0.05; positive = lower coverage in the "
          "later group) and the core recomputed in the primary sample against strength- and length-matched ordinary edges (mean |δ| of "
          "edge strength over the core against the mean over 1,000 matched sets; p (core more affected) = the share of matched sets at "
          "least as affected as the core, so a value near 1 means less affected). Without the flagged sessions the cores and the matched "
          f"sets are recomputed (core recomputed in the primary sample: {_core2(A3F)} edges, against {_core2(A3)} with all sessions); "
          f"n {nn3(n_P2F)} against {nn3(n_P2)}.")
# latest, HA-01: q near the cut-off (0.04-0.06) in any column of (a), read from each column's effects file (main and three million
# already asserted against act3m comparison/supp_S39a.csv; without the flagged sessions = the flagged-out root's effects_long.csv); a
# main-analysis q near the cut-off whose three-million q lies on the other side of 0.05 is named as the start of a change in significance
PH39A = {"main": "in the main analysis", "without flagged sessions": "without the flagged sessions", "three million": "with three million streamlines"}
_n39 = []
for a_, df in arms.items():                    # by column (main, without flagged sessions, three million), then by row of (a)
    for lab_, f in KEYS:
        for ct_ in PAIRS:
            d_, q_ = getd(df, "C2", f, ct_)
            if not (np.isfinite(q_) and 0.04 <= q_ <= 0.06):
                continue
            t_ = f"{lab_}, {CTN[ct_]} {PH39A[a_]} ({fq(q_)}"
            if a_ == "main":
                q3_ = getd(E3M, "C2", f, ct_)[1]
                if (q3_ < 0.05) != (q_ < 0.05):
                    t_ += f"; with three million streamlines {fq(q3_)}, so its change of significance starts from a q near the cut-off"
            _n39.append(t_ + ")")
near39a = (" q near the cut-off (between 0.04 and 0.06): " + lst(_n39) + "." if _n39 else "")
same3 = ("the same participants (the one session that quality control removes with ten million streamlines passes it with three "
         "million, but it has no diagnosis at its scan)")
item("Supplementary Table S39. Leading effects without the flagged sessions and with three million streamlines.",
     f"(a) Cliff's δ (q), primary sample adjusted for age, sex and education; * one of the {len(K13)} leading effects of Supplementary Table S27. "
     "Flagged sessions: whole-brain white-matter Dice below 0.65 or fewer than 30 diffusion directions (Supplementary Table S41). Across the "
     f"{len(K13)} leading effects, δ changed by at most {dmax(EFL):.3f} without the flagged sessions ("
     + (f"all {len(K13)} kept their sign" if nsign(EFL) == len(K13) else f"{nsign(EFL)} of the {len(K13)} kept their sign")
     + "). Three million: the first three million streamlines of each tractogram, refitted with SIFT2, in " + same3 + "; across the "
     f"{len(K13)} leading effects, δ changed by at most {dmax(E3M):.3f} ("
     + (f"all {len(K13)} kept their sign" if nsign(E3M) == len(K13) else f"{nsign(E3M)} of the {len(K13)} kept their sign")
     + f"; whole-brain and short-/long-range network values by at most {dmax(E3M, K13NET):.3f}). Exception core with three million "
       f"streamlines, defined like the main core in all {N_LF3} participants not enrolled with subjective memory concern, whatever their "
       f"diagnosis: {len(CORE3)} edges, {SH3} of them among the {len(CORE10)} edges of the main core (Dice {DICE3:.2f}). "
     + nleg + near39a + f" {SAB}." + leg39b + leg39c,
     parts=[("(a) Leading effects", pd.DataFrame(rows, columns=["Effect", "Contrast", "Main analysis (10 million)", "Without flagged sessions",
                                                                "Three million streamlines"]), 6.5),
            ("(b) Exception edges, short minus long", t39b, 6.5),
            ("(c) Exception-core null models with and without the flagged sessions", t39c, 6.5)], rel=False)
cnt = lambda df, m, ct_: int(((df.c == "C2") & (df.kind == "WB") & (df.measure == m) & (df.contrast == ct_) & (df.q < 0.05)).sum())
rows = [[m] + [" / ".join(str(cnt(df, m, ct_)) for ct_ in PAIRS) for df in (E1, EFL, E3M)] for m in ("AxD", "MD", "RD", "FA")]
_s40 = pd.read_csv(A3CMP / "supp_S40.csv", dtype=str, keep_default_na=False)
if ([r_[3] for r_ in rows] != list(_s40["Three million, labels at scan"]) or [r_[1] for r_ in rows] != list(_s40["Main analysis, labels at scan"])
        or [r_[0] for r_ in rows] != list(_s40.Measure)):
    raise SystemExit("S40: counts differ from act3m comparison/supp_S40.csv")
CHECKS.append(("S40 main and three-million counts against act3m comparison/supp_S40.csv", 8, [], 0))
item("Supplementary Table S40. Networks separating the groups without the flagged sessions and with three million streamlines.",
     f"Networks (of {nn}) with q < 0.05, CN–MCI / CN–AD / MCI–AD, primary sample. "
     + "n (CN/MCI/AD): " + "; ".join(f"{a_} " + "/".join(str(v) for v in narm[a_]) for a_ in arms) + " (Supplementary Table S39).",
     df=pd.DataFrame(rows, columns=["Measure", "Main analysis", "Without flagged sessions", "Three million streamlines"]), size=7, rel=False)
flags = pd.read_csv(R4 / "cohort/flags.csv"); flags = flags[flags.armtag == "C"]
u30 = {u for u in open(R4 / "chains/inputs/under30_dw_volumes.txt").read().split() if u}
dice_u = set(flags.unit[flags.flag_wm_dice_under_065 == True])
fl = pd.DataFrame({"unit": sorted(dice_u | u30)})
fl["reason"] = ["Both" if (u in dice_u and u in u30) else ("WM Dice < 0.65 only" if u in dice_u else "< 30 directions only") for u in fl.unit]
fl["group"] = [covall.group.get(u[:10], "not grouped") for u in fl.unit]
UNL41 = "no diagnosis at the scan"
fl["group"] = np.where(fl.group.isin(GR), fl.group, np.where(fl.group.astype(str) == UNL, UNL41,
                                                             np.where(is_smc(u[:10] for u in fl.unit), "not grouped (SMC)", "not grouped")))
t41 = fl.groupby(["reason", "group"]).size().unstack(fill_value=0)
t41 = t41.reindex(columns=GR + [c for c in (UNL41, "not grouped (SMC)", "not grouped") if c in t41.columns], fill_value=0)
t41 = t41.reindex([r_ for r_ in ("< 30 directions only", "WM Dice < 0.65 only", "Both") if r_ in t41.index])
t41.loc["Total"] = t41.sum(0); t41 = t41.astype(int).reset_index().rename(columns={"reason": "Reason", "index": "Reason"})
ngr = int(fl.group.isin(GR).sum())
if len(fl) != N_FLAG39:
    raise SystemExit("S41: the flagged sessions differ from the count in the Supplementary Table S39 legend")
item("Supplementary Table S41. Sessions flagged at quality control.",
     f"Counts by reason and group (diagnosis at the scan; no identifiers); the rows do not overlap. {len(fl)} sessions: {len(dice_u)} with "
     f"WM Dice < 0.65 and {len(u30)} with < 30 directions ({len(dice_u & u30)} with both); {ngr} of them in a diagnostic group"
     + (f" and {int((fl.group == UNL41).sum())} without a diagnosis at the scan" if (fl.group == UNL41).any() else "")
     + ". Every analysis was repeated without these sessions.",
     df=t41, size=8, rel=False)

# ---------------- S42 (new): exception burden and strength per network, pooled sample
MEAS42 = {"LRexc-Burden": "Long-range exception burden", "LRexc-Strength": "Long-range exception strength",
          "SRexc-Burden": "Short-range exception burden", "SRexc-Strength": "Short-range exception strength"}
rows = []
for m in MEAS42:
    for r_ in ST[ST.measure == m].sort_values("network").itertuples():
        rows.append({"Measure": MEAS42[m], "Network": nets(r_.network),
                     **{CTN[ct_]: f"{num(getattr(r_, ct_.lower().replace('-', '_') + '_cliffs_delta'))} ({fq(getattr(r_, ct_.lower().replace('-', '_') + '_bm_q'))})" for ct_ in PAIRS},
                     "n (CN/MCI/AD)": f"{r_.n_CN}/{r_.n_MCI}/{r_.n_AD}"})
t42 = pd.DataFrame(rows)
qs = [c for c in ST.columns if c.endswith("_bm_q")]
cells42 = int(ST[qs].notna().sum().sum()); sig42 = int((ST[qs] < 0.05).sum().sum()); sig42m = int((ST["cn_mci_bm_q"] < 0.05).sum())
nb = ST[ST.measure.str.endswith("Burden")]
nstr = ST[ST.measure.str.endswith("Strength")]
item("Supplementary Table S42. Exception burden and strength by network, pooled sample.",
     "Per-network EDR-exception burden (of the network's short- or long-range connected edges, counted at each of its nodes, the share that "
     "are exceptions) and strength (each node's summed SIFT2 weight of its short- or long-range exception edges, averaged over the network's "
     "nodes weighted by their number of such exceptions), pooled sample (all phases, unadjusted; "
     + (f"{nn3({g: int(nb['n_' + g].iloc[0]) for g in GR})}" if nb[[f'n_{g}' for g in GR]].nunique().eq(1).all() else "n per row")
     + "; strength only in participants with such exceptions, n per row). Cliff's δ (q; Brunner–Munzel test, Benjamini–Hochberg across "
       "networks within each measure and contrast); negative δ = higher in the later-stage group. "
     + f"q < 0.05 in {sig42} of {cells42} cells ({sig42m} at CN–MCI).", df=t42, size=6.2, rel=False)

# ---------------- S43 (new, latest): the full list of the core edges; Phase 3's Table A1 from the same sources (the core file of Phase 3,
# whose edges equal the label-free core of the analysis tree, asserted above; the label-free shares over the 671; AAL3 node names and
# the network map, checked against the core file's network labels; the CN quartiles of the MNI distance)
CORE43 = pd.read_csv(P3 / "results/core_edges_uniform_v3.csv")
NODE43 = pd.read_csv(chain.EXP / "atlas/AAL/aal3_node_map_166.csv").set_index("new_id")
MAP43 = pd.read_csv(chain.EXP / "atlas/AAL/AAL3_network_mapping.csv").set_index("matrix_idx").sort_index()
_net43 = MAP43.functional_network.to_dict()
if not ((NODE43.loc[MAP43.index, "orig_value"].values == MAP43.atlas_value.values).all()
        and (NODE43.loc[MAP43.index, "name"].values == MAP43.atlas_label.values).all()
        and all(_net43[i] == a and _net43[j] == b for i, j, a, b in zip(CORE43.i, CORE43.j, CORE43.net_i, CORE43.net_j))):
    raise SystemExit("S43: the core's network labels do not follow the AAL3 node table and network mapping")
if str(TH0.source_group) != "CN" or (round(float(TH0.short_max_mm), 1), round(float(TH0.long_min_mm), 1)) != (round(N["SR"], 1), round(N["LR"], 1)):
    raise SystemExit("S43: the short/long cut-offs are not the CN quartiles printed elsewhere in this supplement")
CORE43["freq"] = [float(LF10.loc[(i, j)]) for i, j in zip(CORE43.i, CORE43.j)]
CORE43["cls"] = np.where(CORE43.median_length_mm <= TH0.short_max_mm, "short", np.where(CORE43.median_length_mm > TH0.long_min_mm, "long", "mid"))
t43 = pd.DataFrame([{"Nodes": f"{r_.i}–{r_.j}", "Region i": NODE43.loc[int(r_.i), "name"], "Region j": NODE43.loc[int(r_.j), "name"],
                     "Network i": nets(r_.net_i), "Network j": nets(r_.net_j), "Exception frequency": f"{r_.freq:.3f}",
                     "MNI distance (mm)": f"{r_.median_length_mm:.1f}", "Class": r_.cls}
                    for r_ in CORE43.sort_values(["i", "j"]).itertuples()])
_mst43 = set(pd.read_csv(chain.aroot() / "00_master/master_cohort.csv", usecols=["subject_id"]).subject_id)
N_LAB43 = int(covall.reindex(list(_mst43)).group.isin(GR).sum()); N_UNL43 = len(_mst43) - N_LAB43
NP0_43 = sum(int(v) for v in json.load(open(P3 / "results/summary_uniform_v3.json"))["n_P0"].values())
if NP0_43 != N_LAB43:
    raise SystemExit(f"S43: Phase 3's pooled sample ({NP0_43}) is not the participants of the cohort with a diagnosis ({N_LAB43})")
N_EVERY43 = int((CORE43.freq >= 1 - 1e-12).sum())
item("Supplementary Table S43. The edges of the exception core.",
     f"The {len(CORE43)} edges that are exceptions in more than half of the {N_LF10} participants not enrolled with subjective memory "
     "concern (one session each, all ADNI phases), by node number. The core is defined without the diagnosis, so it includes the "
     f"{N_UNL43} participants without a CN, MCI or AD diagnosis at the scan; defined in the {NP0_43} participants with a diagnosis at the "
     f"scan (the pooled sample), it has the same {len(CORE43)} edges. Exception frequency: the share of the {N_LF10} in whom the edge is "
     f"an exception ({N_EVERY43} edges are exceptions in every participant). MNI distance: the distance between the centres of the two "
     f"regions in MNI space; class: short ≤ {TH0.short_max_mm:.1f} mm, long > {TH0.long_min_mm:.1f} mm (control quartiles; Supplementary "
     "Fig. S1), mid-range between. Nodes: the AAL3 region numbers of the analysis; networks as in the main analysis.",
     df=t43, size=6.2, rel=False)

# ---------------- S44-S50 (iteration 6, new): the post hoc analyses added in the revision, from their run outputs (it6_tabs.py; the same
# functions build the Phase 11 report's tables). S50 (tract-segment control) only when its results exist (RESULTS_B2.md).
import it6_tabs as T6
NEW6 = []
for k6_, f6_ in T6.TABLES.items():
    t6_ = f6_()
    if t6_ is None:
        continue
    assert t6_["title"].startswith(f"Supplementary Table S{k6_}. ")
    item(t6_["title"], t6_["legend"], parts=t6_["parts"], rel=False)
    NEW6.append(k6_)
assert NEW6[:6] == [44, 45, 46, 47, 48, 49] and NEW6 in ([44, 45, 46, 47, 48, 49], [44, 45, 46, 47, 48, 49, 50])
assert (50 in NEW6) == T6.b2_available()
ROMANO_REF = ("Romano J, Kromrey JD, Coraggio J, Skowronek J. Appropriate statistics for ordinal level data: Should we really be "
              "using t-test and Cohen's d for evaluating group differences on the NSSE and other surveys? Annual meeting of the Florida "
              "Association of Institutional Research; 2006; Cocoa Beach, Florida.")                    # as the manuscript cites it
BY_REF = ("Benjamini Y, Yekutieli D. The control of the false discovery rate in multiple testing under dependency. Ann Stat. "
          "2001;29:1165–1188. https://doi.org/10.1214/aos/1013699998")                        # S49 (the main text no longer cites it)
PAPKE_REF = ("Papke LE, Wooldridge JM. Econometric methods for fractional response variables with an application to 401(k) plan "
             "participation rates. J Appl Econom. 1996;11:619–632. https://doi.org/10.1002/(SICI)1099-1255(199611)11:6<619::AID-JAE418>3.0.CO;2-1")

# ---------------- the references cited in the legends of Supplementary Tables S36, S36b (Winkler), S45 (Papke and Wooldridge), S47
# (Romano) and S49 (Benjamini and Yekutieli); iteration 6
for cite_ in ("Papke and Wooldridge 1996", "Benjamini and Yekutieli 2001", "Romano et al. 2006"):
    assert cite_ in "\n".join(p_.text for p_ in doc.paragraphs), f"{cite_} is not cited"
doc.add_heading("Supplementary references", level=1)
for ref_ in (BY_REF, PAPKE_REF, ROMANO_REF, WINKLER_REF):                                   # alphabetical
    pp = doc.add_paragraph(); rr = pp.add_run(ref_); rr.font.size = Pt(9)


# ---------------- the opening paragraph: which items are updated and which are new, read from the headings written above
def ranges(v):
    """[25, 26, 27, 29] -> 'S25–S27 and S29'"""
    v = sorted(set(v)); out, i = [], 0
    while i < len(v):
        j = i
        while j + 1 < len(v) and v[j + 1] == v[j] + 1: j += 1
        out.append(f"S{v[i]}" if i == j else f"S{v[i]}–S{v[j]}"); i = j + 1
    return lst(out)


heads = [p_.text for p_ in doc.paragraphs if p_.style.name == "Heading 2"]
figs_ = [(int(m.group(1)), "(updated)" in h) for h in heads for m in [re.match(r"Supplementary Fig\. S(\d+)\b", h)] if m]
tabs_ = [(int(m.group(1)), m.group(2), "(updated)" in h) for h in heads for m in [re.match(r"Supplementary Table S(\d+)([a-z]?)\b", h)] if m]
TNAME = {1: "predictor families", 23: "diffusion acquisition"}
upd_t = [n_ for n_, b_, u_ in tabs_ if u_ and not b_]; new_t = [n_ for n_, b_, u_ in tabs_ if not u_ and not b_ and n_ < 44]
new6_t = [n_ for n_, b_, u_ in tabs_ if not u_ and not b_ and n_ >= 44]                          # iteration 6
assert new6_t == NEW6, (new6_t, NEW6)
new_tb = [f"S{n_}{b_}" for n_, b_, u_ in tabs_ if not u_ and b_]; new_f = [n_ for n_, u_ in figs_ if not u_]
upd_f = [n_ for n_, u_ in figs_ if u_]
ARMS_ = [a_ for a_ in ("S39", "S40") if any(h.startswith(f"Supplementary Table {a_}.") for h in heads)]
RANKED = list(range(5, 23)); assert all(n_ in upd_t for n_ in RANKED), upd_t       # S5–S22: the ranked matrices (12 Nov)
upd_items = [("S5–S22 (the complete ranked connectome-metric matrices, recomputed for the primary sample)" if n_ == 5 else None)
             if n_ in RANKED else f"S{n_}" + (f" ({TNAME[n_]})" if n_ in TNAME else "") for n_ in upd_t]
intro = (" Supplementary " + ("Tables " if len(upd_t) > 1 else "Table ") + lst([x_ for x_ in upd_items if x_])
         + (f" and Supplementary Fig{'s' if len(upd_f) > 1 else ''}. {ranges(upd_f)}" if upd_f else "")
         + (" are" if len(upd_t) + len(upd_f) > 1 else " is") + " updated for the sessions analysed here; "
         + lst([f"Supplementary Figs. {ranges(new_f)}" if new_f else "", f"Tables {ranges(new_t)}" + (f" (with {lst(new_tb)})" if new_tb else "") if new_t else ""])
         + " are new and supersede Supplementary Tables S2–S4 and S24 and Supplementary Figs. S1–S3 of the originally submitted "
           "Supplementary Information."
         + (f" Supplementary Tables {lst(ARMS_)} repeat the leading effects and the network counts without the {len(fl)} flagged sessions "
            "(Supplementary Table S41) and with the first three million streamlines of each tractogram."
            if len(ARMS_) == 2 else "")
         # iteration 6: the new tables of this version
         + f" Supplementary Tables {ranges(new6_t)} are new in this version. They report the post hoc analyses added in the revision, "
           "requested after the results had been seen and each run once with its rules fixed in advance: "
         + lst([x_ for x_ in [
               "a strongest-edges comparator for the exception core (S44)" if 44 in new6_t else "",
               "beta regression and a decomposition of core coverage by edge density and total SIFT2 (S45)" if 45 in new6_t else "",
               "the length analyses with edge length measured along the streamlines (S46)" if 46 in new6_t else "",
               "equivalence tests of the short-minus-long difference (S47)" if 47 in new6_t else "",
               "prediction with within-fold vendor harmonisation, a corrected permutation test, a vendor-indicator baseline and "
               "Extra Trees (S48)" if 48 in new6_t else "",
               "family-wise error control across networks and length-slope tests (S49)" if 49 in new6_t else "",
               "a tract-segment control for partial volume with cerebrospinal fluid and grey matter, for which every session of the primary sample ("
               + str(sum(json.load(open(T6.b2f("summary_b2.json")))["sessions"]["analysed_by_group"].values())) + ") was tracked "
               "again with one million streamlines (S50)" if 50 in new6_t else ""]]) + ".")
rr = INTRO.add_run(intro); rr.italic = True

for what, n_, ex, nbad in CHECKS:
    print(f"CHECK {what}: {n_ - nbad} of {n_} cells agree" + (f"; first differences: {ex}" if nbad else ""))
# the cap245 repeat of Phase 5 removed no edge (it cuts on the MNI ruler, which never reaches 245 mm): never present it as a repeat
# without edges at the tracking limit; and no signed zero ('−0.000', '+0.000') may be printed
ALLTXT = "\n".join([p_.text for p_ in doc.paragraphs] + [c_.text for t_ in doc.tables for r_ in t_.rows for c_ in r_.cells])
bad_cap = sorted(set(re.findall(r"(?i)cap ?245|245 mm|tracking limit", ALLTXT)))
if bad_cap:
    raise SystemExit(f"the document presents the cap245 repeat ({bad_cap}); it removed no edge")
zeros = re.findall(r"[+−-]0\.000(?![0-9])", ALLTXT)
if zeros:
    print(f"WARNING: {len(zeros)} signed zero(s) printed: {zeros[:5]}")
# iteration 5: iteration-4 (enrolment-group) sample sizes and 'enrol' in context, for the builder's own check (each hit must be justified)
for h_ in it5_set.leak_hits(ALLTXT, 50):
    print("LEAK?", h_)
# latest: no internal shorthand ('labels at scan', 're-run', 'iteration') and no 'below zero' for a three-million interval that includes
# zero with most bootstrap seeds (the checker's binding point 1)
_int = sorted(set(re.findall(r"(?i)labels at scan|not re-run|re-run|iteration \d|it5L?_\w+|rc3", ALLTXT)))
if _int:
    raise SystemExit(f"latest: internal wording in the supplement: {_int}")
for c_ in MOST0:
    if re.search(r"below zero[^.;]*at " + CTN[c_] + r"[^.;]*with three million", ALLTXT):
        raise SystemExit(f"binding point 1: the three-million {CTN[c_]} interval is called 'below zero'")
# iteration 6: plain wording of the new tables S44-S50 and of the opening note (BRIEF_plain_wording.md section 1)
_i6 = ALLTXT[ALLTXT.find("Supplementary Table S44. "):ALLTXT.find("Supplementary references")] + "\n" + INTRO.text
JARGON6 = [re.compile(r"(?i)\b(?:the user|sha256|subagents?|critique|frozen|freeze|checker|builder|guard|numbers file|workstream|agent|"
                      r"script|rehearsal|spec|specs|independent check|RR\d|OC\d+|\d{1,2} Nov|November|it6\w*|it5\w*)\b"),
           re.compile(r"(?<!Table )\b(?:A[1-5]|B[12])\b"), re.compile(r"\bR[1-8]\b"), re.compile(r"\bIST\b"), re.compile(r"\bSir\b"),
           re.compile(r"\w\.(?:md|json|py|csv|npz|docx)\b"), re.compile(r"(?i)\b(?:agree|agrees|agreed|robust to|every stage|in every network)\b"),
           re.compile(r"\bstable\b")]
for rx_ in JARGON6:
    m_ = rx_.search(_i6)
    if m_:
        raise SystemExit(f"iteration 6 jargon in the new tables: {_i6[max(0, m_.start() - 60):m_.end() + 40]!r}")
it5_set.guard(doc, "Supplementary_Information")
LS.finalize_properties(doc, "Supplementary Information (revision)")   # latest (FV-04): title property = the heading; no build name
# allow: the one current n that matches an iteration-4 pattern (exception-edge n of the streamline-count variant, Fig. S7 legend)
LS.latest_guard(doc, DOCX.name, allow=[r"streamline count CN 311, MCI 174"])   # latest: removed documents, file names, comparisons
chain.save_new(doc, DOCX)
