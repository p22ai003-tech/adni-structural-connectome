# SPEC A3 — ruler-consistent AAL3 re-analysis (edge length measured along the streamlines)

Post hoc analysis (requested after the results were seen). Plan v2, section 3 A3; critique items 8 and 9. Every rule, seed,
count and path is repeated in SPEC_A3.json; the code files and their sha256 are listed there and checked by the gate.

## Question
The paper measures an edge's length as the MNI distance between the centres of its two regions, the same for every participant.
Does the length result (Table 3's short-minus-long statistic, the slopes per doubling of length, the exception core and its
coverage) change when length is measured along the streamlines instead? Two streamline rulers:
- **PP (per participant):** each participant's own mean streamline length of the edge (IIT_LENGTH_MEASURE=per_person), as the
  DKT analysis already does. An edge's class then depends on how that participant's connections were tracked.
- **CTRL (fixed from controls):** per edge, the median over the reference controls of their mean streamline length
  (IIT_LENGTH_MEASURE=control_median_act, file passed with IIT_LENGTH_REF), the same for every participant, so that an edge's
  class does not depend on a participant's own tracking (or atrophy).

## Data and design (unchanged from the labels-at-scan analysis)
- Connectomes: the act10m_r2 inputs (recipe v4, ACT, 10 M streamlines, SIFT2; `chains/inputs/act10m_r2/aal`, `.../dkt`), 700
  sessions; the same chain settings as act10m_r2 (density floor none, SMC held out, primary sample ADNI-3, 154 nodes, R4 =
  WM Dice ≥ 0, same-visit FastSurfer); only the length measure differs.
- Labels: ADNI diagnosis at the scan (`cohort/dx_at_scan/dx_at_scan.csv`). Primary sample = ADNI-3 after Phase 1 quality control
  with a CN / MCI / AD label (expected CN 316, MCI 176, AD 97); adjusted for age, sex, education (Phase 1's C2). Pooled = all
  ADNI phases (expected CN 324, MCI 186, AD 146). Across-site design as in the paper.
- **MNI** comparator = the existing labels-at-scan run of act10m_r2 (`phase1to5_dxscan/scan`), read only; its 90% intervals
  come from A4's recomputation (same seeds, same draws).

## Chain roots (new; existing roots are never written)
`/data/derivatives/recipe_v4/chains/act10m_r2_it6_pp` and `.../act10m_r2_it6_ctrl` (real labels), and the rehearsal roots
`act10m_r2_it6_pp_reh`, `act10m_r2_it6_ctrl_reh` (permuted labels). Each: `iit_chain.py init` + exclusions + the 35-stage
tree (`rebuild/build_tree.sh`), i.e. run_chain.sh up to its phases (`A3/a3_root.sh`); the root's own phases on enrolment
labels are not run. Then `A3/p15/it6_run.py`: the labels-at-scan scratch tree (stages 17, 19, 20 rebuilt with the diagnosis
at the scan, `p15_tree.py`) and Phases 1–3 exactly as the labels-at-scan run (13 Phase 1 conditions, B = 2,000; Phase 2 P0, P2,
P10, P11, B = 2,000; Phase 3, R = 500; seeds in the engines: Phase 1 20261024, Phase 2 20261025, Phase 3 20261025; BLAS
threads 1; the same CPU-kernel pinning), through copies of `tools/phase1to5_dxscan/` whose only changes are the guard (write
targets, labels, freeze gate) and the draws hook (bootstrap draws saved; the random stream untouched).

## The control ruler
Reference controls: CN at the scan, ADNI-3, Phase 1 quality control passed (`qc_fail = 0`, `in_cohort = 1`) — the CN group of
the primary analysis (expected 316). Per edge: `iit_chain.control_median_edges` (median over the reference controls having the
edge, `len_mean > 0`; no length when fewer than half of them have it, IIT_LENGTH_MIN_SHARE = 0.5), on the raw act10m_r2
matrices; 13,695 upper-triangle values of the 166-node matrix (`A3/a3_ruler.py`). Edges without a length are left out of
every length-based quantity under this ruler (the chain's rule); their number and the share of participants' present edges
they hold are reported.

## Class boundaries and bins (each ruler's own, by the unchanged rules)
Short ≤ CN Q1, long > CN Q3 of the pooled upper-triangle lengths of the edges present in CN (stage 17's rule; MNI: 46.65 /
85.06 mm). Phase 2's ten bins = deciles of that ruler's CN edge lengths. Exceptions: SIFT2 weight > mean + 3 SD of the
participant's adaptive equal-count bins of that ruler's length. So the classes are re-derived under each ruler, as DKT does.

## Outputs (`<act10m_r2>/iteration6/A3/tables_real/`; rehearsal: `.../A3/tables_rehearsal/`), by `A3/a3_analysis.py`
1. `a3_short_long.csv` — Table 3's statistic (Phase 2 P2, quartile boundaries of the ruler): mean |δ| short, long, difference,
   95% interval (2,000 resamples, Phase 2's seed), cells with short > long; the exception-edge statistic (Phase 1 C2). With A4's
   rules: 90% interval, equivalence bound (max |90% limit|), TOST at ±0.05.
2. `a3_slopes.csv`, `a3_slopes_compare.csv` — the rank-based slope per doubling (I_delta, permutation p, bootstrap 95% and 90%
   intervals, equivalence bound) and the mixed-model interaction (reference), P2, whole brain and limbic; BH q across the 12
   tests of a region (as the paper).
3. `a3_core.csv`, `a3_core_overlap.csv`, `a3_core_mni_classes.csv` — the exception core (edges exceptional in more than half of
   the pooled labelled cohort, Phase 3 P0), its size, Jaccard and Dice with the MNI core (193 edges) and between the streamline
   cores, its length mix; coverage in the primary sample (Phase 1 C2: δ, p, BH q over the three contrasts — Table 6's
   statistic), the held-out-CN version (Phase 3 B, 500 splits) and the version adjusted for density and total weight (Phase 3 F).
4. Reclassification (present edges: count > 0 and SIFT2 > 0, 154 nodes; per participant): share of MNI-short edges whose PP
   length exceeds 85.06 mm (the MNI long boundary), and the share whose PP class is long; the same two for CTRL; MNI-long edges short by PP;
   share of edges keeping their class; class Jaccard (short sets, long sets) MNI–PP, MNI–CTRL, PP–CTRL; CTRL edges without a
   length. Per group (primary sample) and pooled: mean, SD, median; participant × present-edge cross-tables MNI × PP,
   MNI × CTRL, PP × CTRL per group; group tests on each per-participant share (C2 adjustment, Cliff's δ, Brunner–Munzel, BH
   over the three contrasts). Sensitivity for weak edges: (a) PP shares on edges with ≥ 5 streamlines in that participant;
   (b) a control ruler from controls with ≥ 5 streamlines on the edge: edges defined, class changes, edge-set Jaccard.
5. `a3_meta.json`: rulers, boundaries, reproduction of the 95% intervals from the draws, check that the quality-control flags
   of the new roots equal the labels-at-scan run's.

## Reading rules (fixed before the run)
- **RR1 (all edges, Table 3).** Per ruler and contrast, the 95% interval's category: short larger (lower limit > 0), long larger
  (upper limit < 0), neither. "The all-edge result does not depend on the ruler" for a streamline ruler only if all three
  contrasts are "neither", as under MNI; otherwise name each contrast that is not, with its direction. The equivalence bound
  and TOST at ±0.05 are reported with A4's wording; nothing else is claimed from them.
- **RR2 (exception edges).** The same categories, reported per contrast as the same as or different from MNI's.
- **RR3 (slopes).** Per region, the cells with permutation p < 0.05 (with their sign) and those with BH q < 0.05 across the 12
  tests: "unchanged" only if both sets, with signs, equal MNI's; otherwise list the cells gained and lost. The mixed model is
  reported, not read.
- **RR4 (core and coverage).** Jaccard and Dice are reported without a threshold. Coverage (C2): "unchanged" only if the contrasts
  with q < 0.05 are the same as under MNI (MNI: none) and, for those, δ has the same sign; δ of every contrast is reported.
  Held-out CN and density-adjusted versions reported, not read.
- **RR5 (reclassification).** Shares are descriptive. Group dependence of the PP classes is read from four per-participant
  quantities — MNI-short edges long by PP, MNI-long edges short by PP, short-class Jaccard MNI–PP, long-class Jaccard MNI–PP — and
  for CTRL from the share of present edges without a length: a contrast with BH q < 0.05 is reported as "class membership differs
  between these groups" for that quantity, with its δ. Other quantities descriptive.
- **RR6.** No statement on which ruler is right; Results wording names the ruler ("with length measured along the streamlines,
  per participant / fixed from the controls"). A rehearsal result is never quoted.

## Rehearsal (before the freeze)
Permuted labels: the chain's own permutation of the 671-participant master cohort (SC_LABELS=shuffled, SC_LABEL_SEED=20261118),
with the diagnosis at the scan moved by the same donor map (`A3/a3_labels.py`; checked against each rehearsal root's donor
map); the control ruler built from the permuted controls. Both rehearsal roots run to the end, then `a3_analysis.py rehearsal`
and A4's code on both roots. The draws hook was checked there: with it off, Phase 1 C2 and Phase 2 P2 write byte-identical
result files (`p15/it6_hooktest.py`). The rehearsal phases started once the tree's stage 20 was written (its remaining stages
are machine learning, not read by Phases 1–3); the real roots wait for the whole tree.

## Choices made here (beyond the plan)
1. New roots are siblings of act10m_r2 in `chains/` (the labels-at-scan guard requires `chains/<root>/phase1to5_dxscan/scan`);
   they read act10m_r2's input folders, so the matrices are the same files.
2. Only the tree is built on each root (no Phase 1–7 on enrolment labels); Phases 1–3 run once, on labels at the scan.
3. Reference controls of the control ruler = the primary analysis's CN group (ADNI-3, QC passed); minimum share 0.5 (the
   chain's default).
4. Each ruler keeps its own boundaries and bins by the unchanged rules (CN Q1/Q3; CN deciles); the MNI boundaries are applied to
   streamline lengths only in the one reclassification share the plan names (> 85.06 mm).
5. Group tests on the reclassification shares (C2 adjustment, BH over three contrasts) to read the group dependence that the
   per-participant ruler can introduce (critique item 8).
6. Weak-edge sensitivity at 5 streamlines, computed on the reclassification only (no third chain root).
7. A4's 90% intervals and equivalence bounds added to A3's rows (critique item 7).
8. All 13 Phase 1 conditions run (the merge and table scripts expect them); only C2 (and C0 for coverage) are reported.
