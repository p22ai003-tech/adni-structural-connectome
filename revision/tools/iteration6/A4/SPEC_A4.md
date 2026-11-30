# SPEC A4 — equivalence (TOST) of the short-minus-long difference, and equivalence bounds of the length slopes

Post hoc analysis (requested after the results were seen; the ±0.05 margin was chosen after the 95% intervals were known).
Plan v2, section 3 A4; critique item 7. Every rule, seed, count and path is repeated in SPEC_A4.json; the code files and their
sha256 are listed there and checked by the gate.

## Question
Is the short-minus-long difference in mean |δ| (Table 3, Supplementary Table S29) not only "not different from zero" but
small: does its 90% interval lie within ±0.05? For every row, what is the smallest margin at which it would?

## Source: the same bootstrap resamples as the published intervals
- Labels at the scan; the existing labels-at-scan run of act10m_r2 (`phase1to5_dxscan/scan`) is the source of every input:
  Phase 1's `covariates.csv`, `qc.csv`, `features_published.csv`, `features_qc.csv`, `features_consistent_edges_qc.csv`,
  Phase 2's `edges_uniform_v3.npz` (copied into the recomputation folder, sha256 checked), the scratch tree (read only).
- The engines are re-run unchanged except for a hook that saves the bootstrap draws: Phase 2 P0 and P2 (seed 20261025, one
  generator consumed in order by the slope and cut-off blocks, B = 2,000) and Phase 1 C0–C8 (seed 20261024, one generator per
  condition, B = 2,000). Same commands, BLAS threads 1, the same CPU-kernel pinning (`A3/p15/it6_run.py a4:run`).
- **Reproduction check (done before the freeze, real labels, draws not saved):** the recomputed result files must equal the
  existing ones byte for byte (`recompute_check95/check95.json`: 24 of 24 identical, 18 Nov). The frozen run repeats the
  check with the draws hook on (the hook must not change a result file), and every 95% interval recomputed from the saved
  draws must equal the stored one exactly.

## Rows
- **All edges:** C0 (pooled) and C2 (primary) from Phase 2's draw (P0 and P2, quartile boundaries) — the canonical rows of
  Table 3 and of S29; C1, C3–C8 from Phase 1's draw (S29). Phase 1's own draws of C0 and C2 are listed as secondary rows.
- **Exception edges:** C0–C8 from Phase 1's draw (S29).
- **Within-site extra column:** P2site (all edges, Phase 2) and C2site (exception edges, Phase 1) = the primary analysis with
  site (the three-digit site code of the ADNI identifier) as fixed effects added to the covariate adjustment (reference = the
  largest site), as the Phase 7 validation adjusted for site; run with the same seeds as new conditions.
- **Other cut-offs of the primary sample** (terciles, quintiles, fixed 70/140 mm; Phase 2 P2's draw), secondary.
- **Slopes:** the rank-based slope per doubling (I_delta, the primary slope test) and the mean-based slope (I), whole brain and
  limbic, four measures, three contrasts; P2 (primary), with P0 and P2site as secondary.
- Each row: estimate, the stored 95% interval, the 95% interval recomputed from the draws, the 90% interval, the bound, TOST.
- **Sign-aligned check:** the same statistic with signed effects (cell e = +δ for FA, −δ for MD, RD, AxD, so e > 0 = abnormal
  in the later group; mean over cells short minus long), from the same draws.

## Definitions
- 90% interval: 5th and 95th percentiles of the 2,000 draws (numpy's linear percentile, as the engines compute their 95%
  intervals; nan-aware for I_delta, as the engine).
- TOST at margin m: two one-sided tests at α = 0.05, equivalent to the 90% interval lying strictly inside (−m, +m).
- Equivalence bound = max(|lower 90% limit|, |upper 90% limit|): the smallest margin at which the row passes.
- Margin for the statement: ±0.05 for the short-minus-long difference. It is post hoc; its justification stands without the
  data: about a third of 0.147, the conventional upper limit of a "negligible" |δ| (Romano et al. 2006). No margin for slopes.

## Reading rules (fixed before the run)
- **R1.** A row "is equivalent within ±0.05" if its 90% interval lies inside (−0.05, +0.05); otherwise "equivalence at ±0.05
  is not shown" (never "not equivalent"). Every row is also given its bound ("within ±b").
- **R2.** "Equivalent in all three contrasts" for a condition and edge set only if all three contrasts pass (intersection–union
  principle: each TOST at α = 0.05, no multiplicity correction); the joint bound = the largest of the three bounds.
- **R3.** The primary statement uses the canonical rows (Table 3 = Phase 2 P2; S29 as printed). Phase 1's own draws of the C0
  and C2 all-edge rows are secondary; if they disagree with the canonical rows on R1, that is reported.
- **R4.** Slopes: the bound per slope, no pass or fail.
- **R5.** Sign-aligned check: for each canonical row, R1 applied to the signed statistic; rows where the two versions differ on
  R1 are listed; the wording of the main statement does not change because of it.
- **R6.** Within-site column: R1–R2 applied in the same way, reported beside the across-site rows; the primary wording uses the
  across-site rows.
- **R7.** Stated limits: mean |δ| is biased upward and not smooth near zero (hence the signed check); the cell-level masking
  of opposite-signed cells inside one mean is not addressed by either version.

## Outputs
`<act10m_r2>/iteration6/A4/recompute_run/` (draws and result files), `<act10m_r2>/iteration6/A4/tables_run/`
(`a4_short_long.csv`, `a4_all_three.csv`, `a4_schemes.csv`, `a4_slopes.csv`, `a4_summary.json`; `A4/a4_tost.py`).
The same code applied to A3's streamline-ruler roots gives A3's 90% intervals and bounds.

## Development
`a4_tost.py` and the draws hook were developed on A3's rehearsal roots (permuted labels): the full engine set of this spec
(P0, P2, P2site, C0–C8, C2site, draws saved; `A3/p15/it6_a4_rehearsal.py`) ran on `act10m_r2_it6_pp_reh`, every stored 95%
interval was reproduced from the draws, and with the hook off Phase 1 C2 and Phase 2 P2 wrote byte-identical result files
(`A3/p15/it6_hooktest.py`). No real-label draws existed before the freeze.

## Choices made here (beyond the plan)
1. The canonical source rule of the iteration-5 documents: C0 and C2 all-edge rows from Phase 2's draw, every other row from
   Phase 1's (Table 3 and S29 as printed); C0q is not an S29 row and is left out.
2. Within-site column = site fixed effects in the covariate adjustment (Phase 7 validation's approach), as new conditions
   P2site and C2site appended to the engines (the other conditions' random streams are unchanged).
3. Sign-aligned check from the same draws; other cut-off schemes and P0 / P2site slopes as secondary rows.
4. TOST pass is strict (interval strictly inside the margin); bound reported to three decimals in the text.
