# SPEC A1 — Strongest-edges backbone as a comparator for the exception core (iteration 6)

Status: post hoc (requested in the internal review after the results were seen). Rules below are fixed before the run on
the real labels; the run happens once, gated by the sha256 of this file and SPEC_A1.json (T/iteration6/FREEZE_it6.md).
Plan: T/iteration6/PLAN_iteration6.md v2, sections 2 and 3 A1; critique item 10.

## Question
Is the shared exception core (edges much stronger than their length predicts, by the 3-SD-in-length-bin rule) anything
more than "the strongest edges"? Compare it with cores built from each participant's strongest edges, on composition and on
the group difference in coverage.

## Inputs (read only; sha256 in SPEC_A1.json)
- Edge file: SCAN/phase2/edges_uniform_v3.npz — per participant × edge SIFT2 weight (`fd`) and MNI distance (`len`).
- Groups (ADNI diagnosis at the scan), age, sex, education: SCAN/phase1/covariates.csv; QC flags: SCAN/phase1/qc.csv.
- Each participant's distance fit: SCAN/scratch_tree/17_edr_exceptions/edr_exception_subject_level_fd_sum_len_mean.csv
  (`edr_intercept`, `edr_slope`: least squares of log weight on MNI distance).
- Length classes: SCAN/scratch_tree/17_edr_exceptions/edr_exception_thresholds.csv (short ≤ 46.652 mm, long > 85.059 mm;
  quartiles of the controls' edges).
- Reference core: SCAN/phase3/results/core_edges_uniform_v3.csv (193 edges). The run refuses if the recomputed core differs.
SCAN = /data/derivatives/recipe_v4/chains/act10m_r2/phase1to5_dxscan/scan.

## Samples
- Core definition: the 671 participants not enrolled with SMC (qc `in_cohort` = 1); no diagnosis used.
- Group comparisons: primary sample = ADNI-3 after quality control with a CN, MCI or AD diagnosis at the scan
  (CN 316, MCI 176, AD 97).

## Sets per participant (i), over present edges (streamlines > 0) of the 154 estimable regions
- X_i (EDR exceptions): weight > bin mean + 3 SD (ddof 1) within the participant's adaptive equal-count length bins
  (≥ 120 edges per bin, at most 30 bins; bins with < 20 edges hold no exceptions); exactly the Phase 3 engine's rule.
  N_i = |X_i|.
- (a) B_i^a: the N_i edges with the largest SIFT2 weight (ties: lower edge index first).
- (b) B_i^b: the N edges with the largest SIFT2 weight, N = median of N_i over the 671 (fixed for everyone).
- (c) B_i^c: the N_i edges with the largest residual log w − (edr_intercept_i + edr_slope_i × MNI distance)
  ("strong for its length" without the bin rule; ties: lower edge index).
Edge index = position in the upper triangle of the 166-region matrix (the edge file's order).

## Cores, composition
- Core of each set type = edges in the set of more than half of the 671. EDR core must equal the 193 reference edges.
- Per core: size; Jaccard and Dice with the EDR core; number and share of short / mid / long edges (MNI distance classes
  above); within-network edges; median MNI distance; Jaccard between the comparator cores.
- Per participant: J_i = |X_i ∩ B_i| / |X_i ∪ B_i| for (a), (b), (c); by group in the primary sample (median, quartiles,
  mean) and over the 671; C2 group effects of J_i reported as descriptive (no reading rule).

## Coverage and its group effects
- Coverage_i of a core = share of the core's edges that are in participant i's set of the same type.
- C2 (Phase 1): coverage ~ group + age + sex + education fitted in the primary sample, covariate part subtracted; Cliff's δ
  (positive = lower coverage in the later group), Brunner–Munzel p, Benjamini–Hochberg q over the three contrasts
  (CN–MCI, CN–AD, MCI–AD).
- Two levels: "cov" (age, sex, education) and "cov_conn" (+ edge density = share of the 11,781 region pairs with
  streamlines, + log of the summed SIFT2 weights, as Phase 3 F / Supplementary Table S32).
- Group-stratified participant bootstrap (B = 2,000) of every δ (cores fixed; the covariate fit repeated in each resample);
  percentile 95% interval.

## Decision quantity and reading rule (frozen)
- Δδ = δ(EDR core) − δ(comparator core), per contrast, from the same bootstrap resamples (paired); percentile 95% interval.
- Decision row: comparator (a), level "cov". All other comparator × level rows are secondary: same computation and wording,
  no decision.
- Reading, per contrast:
  - interval entirely above 0: "the EDR core has the larger δ: its coverage is lower in the later group by more than the
    strongest-edges core's";
  - interval entirely below 0: "the strongest-edges core has the larger δ";
  - interval includes 0: "the two cores' coverage differences cannot be told apart" (the exception rule is then not shown
    to add group sensitivity beyond the strongest edges, nor shown not to); the interval is reported.
- No Jaccard threshold. No statement that either core is disease-specific, whatever the outcome.

## Controls-only versions (non-circular; Phase 3 B design)
- 500 splits: the 316 CN of the primary sample permuted; the first 158 define the core of each set type (edges in the set of
  more than half of them); coverage compared between the other 158 CN and all MCI and AD (C2, both levels). The same splits
  serve all four set types (paired).
- Reported per core type, level and contrast: median δ, 2.5–97.5% range over splits, median p, share of splits with p < 0.05
  ("supported" when more than half, Phase 3's rule), median core size, median Jaccard with the full-sample core of the same
  type and with the same split's EDR core; per split Δδ (EDR − comparator): median, 2.5–97.5% range, share > 0.

## Within site (extra column; across-site design stays primary, decision D2)
- Least squares of coverage (percentage points) on group + centred age, sex, education (+ density and log total SIFT2 for
  "cov_conn") + site fixed effects (ADNI site = first three digits of the participant ID; reference = largest site); HC3
  covariance, participants alone at a site get weight 0; normal 95% interval; later − earlier (negative = lower coverage in
  the later group). Same design as Phase 7's H6.
- Paired: coverage of each core standardised on the CN of the primary sample (z); least squares of z_EDR − z_comparator on
  the same design = difference in SMD (negative = the EDR core's coverage is lower in the later group by more).
- Reported beside the across-site results; it does not enter the reading rule.

## Settings and seeds
k = 3.0 SD; min 120 edges per bin; at most 30 bins; B = 2,000 (seed 2026111801, split over 16 workers by
numpy SeedSequence.spawn); 500 controls-only splits (seed 2026111802, same scheme); 16 worker processes, BLAS threads 1.

## Outputs (CH/iteration6/A1/results/; no participant identifiers)
A1_cores.csv, A1_core_edges.csv, A1_participant_jaccard.csv, A1_coverage_c2.csv, A1_delta_difference.csv,
A1_controls_only.csv, A1_within_site.csv, A1_per_participant.csv (rows by position in the edge file, no IDs),
RUN_RECORD.json (gate line, code and input sha256, reading outcomes). Results text: T/iteration6/A1/RESULTS_A1.md.

## Checks run before the freeze (w1_repro.py; known iteration-5 numbers only)
193-edge core reproduced edge by edge (on the 671 and on the 656 with a diagnosis); coverage equals Phase 1's values
(max difference 6e-17); C2 δ +0.059 / +0.161 / +0.102 and q 0.283 / 0.056 / 0.251 reproduced (difference 1e-16);
Phase 3 A and F (S32) for the primary sample reproduced; Phase 7 H6 within-site OLS/HC3 reproduced (5e-15); stage 17 EDR
fits reproduced (1e-8); Phase 3's controls-only medians reproduced within 0.004 with another seed.

## Choices made here (beyond the plan)
1. Candidate edges for the top-N sets = the participant's present edges among the 154 regions; ties broken by edge index.
2. Fixed N for (b) = median exception count over the 671 (an integer; 230 in the pre-freeze check).
3. (c) uses stage 17's fit; within a participant the intercept does not change the ranking.
4. Cores are defined once on the 671 and held fixed in the bootstrap, which therefore covers sampling of the compared
   participants, not of the core definition; the controls-only splits cover the definition.
5. Decision comparator = (a) at level "cov"; (b), (c) and the connectivity-adjusted level are secondary.
6. Per-participant Jaccard is also compared between groups by C2, as a descriptive table.
7. Exception flags come from the edge file as in the Phase 3 engine (this is what defines the published core and
   coverage). They equal stage 17's flags in 670 of 671 participants; one participant differs by one edge at the cut
   (storage precision); the core and every coverage value of Phases 1 and 3 are reproduced exactly.
8. Density = share of the 11,781 pairs of the 154 regions (Phase 3 divided by the 13,695 cells of the 166-region matrix:
   a constant factor, identical adjustment). Total weight = log of the summed SIFT2 weights, not multiplied by μ.
9. Within-site column for coverage of every core and for the paired SMD difference (cheap; same design as Phase 7 H6).
