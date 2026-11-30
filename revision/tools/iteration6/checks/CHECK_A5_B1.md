# Independent re-analysis of A5 and B1 (iteration 6)

Checked: SPEC_A5 and SPEC_B1 (the sha256 of all four spec files equals the freeze lines in T/iteration6/FREEZE_it6.md; the run
codes' sha256 equal the values recorded in each run's notes.json) against RESULTS_A5.md, RESULTS_B1.md and every output under
CH/iteration6/A5/run/ and CH/iteration6/B1/run/. CH = /data/derivatives/recipe_v4/chains/act10m_r2,
T = /home/ec2-user/exp/docs/iit_dipanjan/tools. No participant identifiers below.

## Verdicts

- **A5: confirmed with notes.** The within-fold ComBat was reproduced with this check's own ComBat implementation: the one-fold
  check (3.3) to 1e-14, and all 97 ComBat out-of-fold vectors to 3e-13. All 256 model rows and all 278 comparison rows (gains,
  intervals, share of repeats positive) agree to 6e-14 or exactly, on the same folds and bootstrap resamples. That covers the
  primary gains over diagnosis (R1) and over covariates (R2), the within-group gains (R3), the vendor-indicator baseline (R5)
  and Extra Trees (R6, exact to 0.0). Every observed permutation statistic agrees to 4e-15. The corrected permutation p
  values agree within Monte Carlo error at P = 2,000 on an independent stream. When the run's own shuffle stream is replayed,
  all 41 null distributions are identical, and 40 of 41 p values are identical (D1). All reading-rule outcomes R1–R8 are the
  same. Notes: two of the four R3 verdict changes (CDR sum of boxes in AD, Memory composite in CN) and one R3 "below zero"
  (ADAS-Cog 13 in MCI) rest on interval ends within 0.003 of zero. Under most other bootstrap seeds they do not hold (N1);
  R1, R2, R5 and R6 verdicts hold under every seed tried. The others are smaller points (N2–N6).
- **B1: confirmed with notes.** All 108 network statistics (δ, Brunner–Munzel statistic and p, the paper's q, BH9, BY9,
  BY-paper) and all 24 slopes agree to 4e-15, and with Phase 1's C2 and Phase 2's P2 values. With the spec's streams
  (SeedSequence([20261118, contrast]) and [20261118, 99], one permutation per draw), this check's own Freedman–Lane /
  Westfall–Young code reproduces every permutation and FWER p exactly (difference 0.0). It also reproduces every count and
  every list of networks that lose significance. Independent streams (B = 100,000, and ten runs at B = 10,000) agree within
  Monte Carlo error. Notes: the FA MCI–AD count (3 of 9) and the limbic slope count (3 of 12) sit at the 0.05 line under
  Monte Carlo error (N7, N8). Strong FWER control of the slope families rests on an assumption the complete-null scheme does
  not guarantee (N9).

No disagreement was found in any point estimate, interval, observed statistic, count or reading-rule outcome. The single
numerical difference (D1) is one permutation count that differs because of a floating-point tie.

## How the check was done

- Own code in T/iteration6/checks/a5b1_check/, written from the specs and the Phase 1, 2 and 4 engines
  (T/phase1/p1_engine.py, T/phase1to5_dxscan/p2_engine.py and p4_engine.py, for folds, learner, bootstrap, adjustment and
  slopes) only. The files are chk_env.py, my_combat.py, a5_check.py, b1_check.py, compare_a5.py, compare_b1.py, a5_rules.py,
  a5_stability.py, a5_replay.py, a5_replay_all.py, report_tables.py, b1_tables.py and compose_report.py; outputs are in out/.
  The A5 and B1 run code (a5_engine.py, a5_results.py, b1_engine.py, b1_results.py) was not read at any point (only its
  sha256 was computed). No disagreement needed it.
- Own implementations:
  - ComBat (parametric empirical Bayes, training fit plus the held-out transform described in SPEC_A5 3.2).
  - Training-median imputation and C3's usability rule.
  - Freedman–Lane decompositions and within-stratum shuffles.
  - Cliff's δ by sorted searches; a vectorised Brunner–Munzel (equal to scipy's to 6e-14 relative in p).
  - Covariate adjustment with CN-reference dummies (Phase 1 uses AD-reference; same column space).
  - Westfall–Young step-down / single-step max-T and min-P, BH and BY.
  - All fold, model, bootstrap and permutation loops.
- Libraries are used only where the specs name them: scikit-learn's RidgeCV, RidgeClassifierCV, ExtraTrees, StratifiedKFold,
  SimpleImputer and StandardScaler. neuroCombat 0.2.12 was used only to cross-check the own ComBat on the one check fold
  (agreement 1.4e-12 SD). Two library details were reproduced on purpose so that the comparison could be exact: continuous
  covariates enter its design rounded to float32, and its convergence test divides by the signed previous value. Without the
  float32 rounding, harmonised values move by at most 1.7e-8 (simulated test data); this is immaterial.
- Bootstrap: Phase 4's generator (seed 7 per score × group) was replayed in Phase 4's order, including the draws of its
  permutation test, as SPEC_A5 3.1 requires, so intervals are compared exactly. Their seed stability is examined separately
  (N1).
- Permutations: first this check's own independent streams (A5 P = 2,000; B1 B = 100,000 and ten runs of B = 10,000),
  compared within Monte Carlo error. Then streams that follow the specs' seed descriptions, to test exact reproduction. For
  A5 the key is SeedSequence([20261118, score index × 4 + group index, comparison id]) with the strata in sorted order. This
  reading of "SeedSequence [20261118, score x group, comparison]" was found by trying readings on a few tests. The first
  reading, [seed, score, group, comparison], already matched the one test where the two readings coincide. The run code was
  not consulted.
- Numerical environment as both specs (one thread per process, AVX-512 kernels off, OpenBLAS Zen kernels); at most 48
  workers at nice 10. Wall times on the shared machine: B1 24 s (B = 10,000) and 92 s (B = 100,000); A5 models 337 s; A5
  permutations 1,313 s (P = 2,000) and 300 s (replay, P = 500).

## A5

### A5 table 1: ComBat check (3.3), CDR sum of boxes, repeat 0, fold 0

| Quantity | Original | This check (own ComBat) | Agree |
|---|---|---|---|
| (a) batch-only identity, max / SD | 0 | 0 | yes |
| (b) identity residual, max / SD | 2.06388e-14 | 2.17965e-14 | yes |
| (b) term median / SD | 0.00867649 | 0.00867649 | yes |
| (b) term 99th pct / SD | 0.11146 | 0.11146 | yes |
| (b) term max / SD | 0.44521 | 0.44521 | yes |
| (c) per-feature r, median | 0.999129 | 0.999129 | yes |
| (c) per-feature r, min | 0.993231 | 0.993231 | yes |
| (c) abs diff / SD, median | 0.0182021 | 0.0182021 | yes |
| (c) abs diff / SD, max | 0.429271 | 0.429271 | yes |
| (c) unharmonised vs full fit, median | 0.232101 | 0.232101 | yes |
| delta* range | 0.506507 – 2.216631 | 0.506507 – 2.216631 | yes |
| own ComBat vs neuroCombat 0.2.12 on this fold, max / SD (training; held-out) | — | 1.4e-12; 1.3e-12 | — |

### A5 table 2: models, comparisons and out-of-fold predictions (every row)

| Quantity | Rows / vectors | Max abs difference, original vs this check | Agree |
|---|---|---|---|
| models.csv mean / lo / hi, et combat | — | 0.0e+00 | yes |
| models.csv mean / lo / hi, et none | — | 0.0e+00 | yes |
| models.csv mean / lo / hi, ridge combat | — | 5.6e-14 | yes |
| models.csv mean / lo / hi, ridge none | — | 0.0e+00 | yes |
| models.csv mean / lo / hi, ridge raw | — | 0.0e+00 | yes |
| models.csv rows matched; n equal; max unharmonised features | 256 of 256 | n equal: True; unharmonised 0 / 0 | yes |
| comparisons.csv gain / interval / share positive, new combat | — | 0.0e+00 | yes |
| comparisons.csv gain / interval / share positive, new none | — | 0.0e+00 | yes |
| comparisons.csv gain / interval / share positive, new raw | — | 0.0e+00 | yes |
| comparisons.csv gain / interval / share positive, phase4 combat | — | 5.9e-15 | yes |
| comparisons.csv gain / interval / share positive, phase4 raw | — | 0.0e+00 | yes |
| comparisons.csv rows matched | 278 of 278 | — | yes |
| oof_predictions.npz, ridge none | 41 | 0.0e+00 | yes |
| oof_predictions.npz, ridge raw | 104 | 0.0e+00 | yes |
| oof_predictions.npz, ridge combat | 97 | 3.2e-13 | yes |
| oof_predictions.npz, et none | 7 | 0.0e+00 | yes |
| oof_predictions.npz, et combat | 7 | 0.0e+00 | yes |
| Phase 4 models.csv / comparisons.csv / out-of-fold (primary), raw pipeline | 131 / 125 / 131 | 0.0e+00 / 0.0e+00 / 0.0e+00 | yes |

### A5 table 3: key gains (R1, R2, R5, R6), original vs this check

| Score | Quantity | Original | This check | Max abs diff |
|---|---|---|---|---|
| CDR sum of boxes | R1 gain over diagnosis (ComBat) | -0.008 [-0.031, +0.028] | -0.008 [-0.031, +0.028] | 2.0e-16 |
| CDR sum of boxes | R2 gain over covariates (ComBat) | +0.199 [+0.122, +0.297] | +0.199 [+0.122, +0.297] | 6.0e-16 |
| CDR sum of boxes | R5 connectome over C+Dx+V | -0.004 [-0.025, +0.033] | -0.004 [-0.025, +0.033] | 0.0e+00 |
| CDR sum of boxes | R5 vendor indicators over C+Dx | -0.003 [-0.003, -0.002] | -0.003 [-0.003, -0.002] | 0.0e+00 |
| CDR sum of boxes | R6 ET C+Dx+F1-4 over ridge C+Dx | +0.016 [-0.024, +0.063] | +0.016 [-0.024, +0.063] | 0.0e+00 |
| CDR sum of boxes | R6 ET C+Dx+F1-4 over ET C+Dx | +0.081 [+0.035, +0.123] | +0.081 [+0.035, +0.123] | 0.0e+00 |
| ADAS-Cog 13 | R1 gain over diagnosis (ComBat) | -0.009 [-0.034, +0.034] | -0.009 [-0.034, +0.034] | 4.0e-16 |
| ADAS-Cog 13 | R2 gain over covariates (ComBat) | +0.217 [+0.131, +0.321] | +0.217 [+0.131, +0.321] | 3.1e-16 |
| ADAS-Cog 13 | R5 connectome over C+Dx+V | -0.008 [-0.035, +0.032] | -0.008 [-0.035, +0.032] | 0.0e+00 |
| ADAS-Cog 13 | R5 vendor indicators over C+Dx | +0.0002 [-0.005, +0.006] | +0.0002 [-0.005, +0.006] | 0.0e+00 |
| ADAS-Cog 13 | R6 ET C+Dx+F1-4 over ridge C+Dx | +0.023 [-0.006, +0.056] | +0.023 [-0.006, +0.056] | 0.0e+00 |
| ADAS-Cog 13 | R6 ET C+Dx+F1-4 over ET C+Dx | +0.082 [+0.043, +0.117] | +0.082 [+0.043, +0.117] | 0.0e+00 |
| Memory composite | R1 gain over diagnosis (ComBat) | -0.015 [-0.033, +0.013] | -0.015 [-0.033, +0.013] | 2.0e-16 |
| Memory composite | R2 gain over covariates (ComBat) | +0.164 [+0.113, +0.236] | +0.164 [+0.113, +0.236] | 3.9e-16 |
| Memory composite | R5 connectome over C+Dx+V | -0.011 [-0.027, +0.017] | -0.011 [-0.027, +0.017] | 0.0e+00 |
| Memory composite | R5 vendor indicators over C+Dx | +0.007 [-0.002, +0.016] | +0.007 [-0.002, +0.016] | 0.0e+00 |
| Memory composite | R6 ET C+Dx+F1-4 over ridge C+Dx | -0.004 [-0.024, +0.022] | -0.004 [-0.024, +0.022] | 0.0e+00 |
| Memory composite | R6 ET C+Dx+F1-4 over ET C+Dx | +0.042 [+0.020, +0.067] | +0.042 [+0.020, +0.067] | 0.0e+00 |
| Executive composite | R1 gain over diagnosis (ComBat) | -0.007 [-0.031, +0.036] | -0.007 [-0.031, +0.036] | 1.0e-16 |
| Executive composite | R2 gain over covariates (ComBat) | +0.103 [+0.053, +0.167] | +0.103 [+0.053, +0.167] | 3.9e-16 |
| Executive composite | R5 connectome over C+Dx+V | -0.009 [-0.034, +0.030] | -0.009 [-0.034, +0.030] | 0.0e+00 |
| Executive composite | R5 vendor indicators over C+Dx | -0.002 [-0.008, +0.006] | -0.002 [-0.008, +0.006] | 0.0e+00 |
| Executive composite | R6 ET C+Dx+F1-4 over ridge C+Dx | +0.026 [-0.003, +0.064] | +0.026 [-0.003, +0.064] | 0.0e+00 |
| Executive composite | R6 ET C+Dx+F1-4 over ET C+Dx | +0.057 [+0.022, +0.096] | +0.057 [+0.022, +0.096] | 0.0e+00 |
| MMSE | R1 gain over diagnosis (ComBat) | -0.012 [-0.036, +0.030] | -0.012 [-0.036, +0.030] | 2.0e-16 |
| MMSE | R2 gain over covariates (ComBat) | +0.183 [+0.116, +0.263] | +0.183 [+0.116, +0.263] | 2.1e-16 |
| MMSE | R5 connectome over C+Dx+V | -0.010 [-0.034, +0.027] | -0.010 [-0.034, +0.027] | 0.0e+00 |
| MMSE | R5 vendor indicators over C+Dx | +0.002 [-0.004, +0.009] | +0.002 [-0.004, +0.009] | 0.0e+00 |
| MMSE | R6 ET C+Dx+F1-4 over ridge C+Dx | +0.032 [-0.010, +0.080] | +0.032 [-0.010, +0.080] | 0.0e+00 |
| MMSE | R6 ET C+Dx+F1-4 over ET C+Dx | +0.077 [+0.023, +0.126] | +0.077 [+0.023, +0.126] | 0.0e+00 |
| FAQ | R1 gain over diagnosis (ComBat) | -0.023 [-0.041, +0.013] | -0.023 [-0.041, +0.013] | 1.0e-16 |
| FAQ | R2 gain over covariates (ComBat) | +0.201 [+0.124, +0.298] | +0.201 [+0.124, +0.298] | 2.2e-16 |
| FAQ | R5 connectome over C+Dx+V | -0.018 [-0.037, +0.017] | -0.018 [-0.037, +0.017] | 0.0e+00 |
| FAQ | R5 vendor indicators over C+Dx | -0.001 [-0.004, +0.003] | -0.001 [-0.004, +0.003] | 0.0e+00 |
| FAQ | R6 ET C+Dx+F1-4 over ridge C+Dx | +0.014 [-0.020, +0.060] | +0.014 [-0.020, +0.060] | 0.0e+00 |
| FAQ | R6 ET C+Dx+F1-4 over ET C+Dx | +0.080 [+0.047, +0.113] | +0.080 [+0.047, +0.113] | 0.0e+00 |
| CDR >= 0.5 (AUC) | R1 gain over diagnosis (ComBat) | -0.006 [-0.017, +0.002] | -0.006 [-0.017, +0.002] | 0.0e+00 |
| CDR >= 0.5 (AUC) | R2 gain over covariates (ComBat) | +0.090 [+0.052, +0.135] | +0.090 [+0.052, +0.135] | 0.0e+00 |
| CDR >= 0.5 (AUC) | R5 connectome over C+Dx+V | -0.008 [-0.019, +0.002] | -0.008 [-0.019, +0.002] | 0.0e+00 |
| CDR >= 0.5 (AUC) | R5 vendor indicators over C+Dx | +0.004 [-0.004, +0.011] | +0.004 [-0.004, +0.011] | 0.0e+00 |
| CDR >= 0.5 (AUC) | R6 ET C+Dx+F1-4 over ridge C+Dx | +0.008 [-0.004, +0.020] | +0.008 [-0.004, +0.020] | 0.0e+00 |
| CDR >= 0.5 (AUC) | R6 ET C+Dx+F1-4 over ET C+Dx | +0.006 [-0.005, +0.017] | +0.006 [-0.005, +0.017] | 0.0e+00 |

### A5 table 4: within-group gains (R3), C+F1-4 vs C

| Score | Group | Phase 4 (raw), this check | ComBat, original | ComBat, this check | Verdict (raw -> ComBat) | Max abs diff |
|---|---|---|---|---|---|---|
| CDR sum of boxes | CN | +0.0096 [-0.0324, +0.0388] | -0.0032 [-0.0308, +0.0167] | -0.0032 [-0.0308, +0.0167] | includes 0 -> includes 0  | 1.0e-16 |
| CDR sum of boxes | MCI | -0.0077 [-0.0397, +0.0240] | -0.0005 [-0.0340, +0.0324] | -0.0005 [-0.0340, +0.0324] | includes 0 -> includes 0  | 2.0e-16 |
| CDR sum of boxes | AD | +0.1099 [-0.0008, +0.2374] | +0.1139 [+0.0007, +0.2453] | +0.1139 [+0.0007, +0.2453] | includes 0 -> above **changed** | 5.0e-16 |
| ADAS-Cog 13 | CN | -0.0807 [-0.1215, -0.0155] | -0.0963 [-0.1402, -0.0263] | -0.0963 [-0.1402, -0.0263] | below -> below  | 8.0e-16 |
| ADAS-Cog 13 | MCI | -0.1300 [-0.2453, -0.0133] | -0.1422 [-0.2991, -0.0026] | -0.1422 [-0.2991, -0.0026] | below -> below  | 2.7e-15 |
| ADAS-Cog 13 | AD | +0.0850 [-0.0138, +0.2073] | +0.0844 [-0.0220, +0.1994] | +0.0844 [-0.0220, +0.1994] | includes 0 -> includes 0  | 2.0e-16 |
| Memory composite | CN | -0.0441 [-0.0897, +0.0208] | -0.0669 [-0.1131, -0.0002] | -0.0669 [-0.1131, -0.0002] | includes 0 -> below **changed** | 7.0e-16 |
| Memory composite | MCI | -0.0232 [-0.1144, +0.0952] | -0.0479 [-0.1252, +0.0605] | -0.0479 [-0.1252, +0.0605] | includes 0 -> includes 0  | 1.3e-15 |
| Memory composite | AD | +0.0403 [-0.0024, +0.1980] | +0.0811 [-0.0026, +0.1897] | +0.0811 [-0.0026, +0.1897] | includes 0 -> includes 0  | 4.0e-16 |
| Executive composite | CN | +0.0286 [-0.0131, +0.0776] | +0.0335 [-0.0138, +0.0906] | +0.0335 [-0.0138, +0.0906] | includes 0 -> includes 0  | 0.0e+00 |
| Executive composite | MCI | -0.0590 [-0.1062, -0.0020] | -0.0368 [-0.0938, +0.0220] | -0.0368 [-0.0938, +0.0220] | below -> includes 0 **changed** | 7.0e-16 |
| Executive composite | AD | -0.0183 [-0.0537, +0.0282] | -0.1124 [-0.0820, +0.0222] | -0.1124 [-0.0820, +0.0222] | includes 0 -> includes 0  | 5.9e-15 |
| MMSE | CN | -0.0456 [-0.0790, +0.0026] | -0.0374 [-0.0754, +0.0123] | -0.0374 [-0.0754, +0.0123] | includes 0 -> includes 0  | 6.9e-16 |
| MMSE | MCI | -0.0630 [-0.1651, +0.0384] | -0.1042 [-0.2600, +0.0285] | -0.1042 [-0.2600, +0.0285] | includes 0 -> includes 0  | 5.6e-15 |
| MMSE | AD | +0.0491 [-0.0254, +0.1707] | +0.0657 [-0.0179, +0.1699] | +0.0657 [-0.0179, +0.1699] | includes 0 -> includes 0  | 6.9e-16 |
| FAQ | CN | -0.0121 [-0.0435, +0.0387] | -0.0120 [-0.0513, +0.0402] | -0.0120 [-0.0513, +0.0402] | includes 0 -> includes 0  | 0.0e+00 |
| FAQ | MCI | -0.0056 [-0.0171, +0.0096] | -0.0044 [-0.0119, +0.0062] | -0.0044 [-0.0119, +0.0062] | includes 0 -> includes 0  | 2.0e-16 |
| FAQ | AD | +0.0828 [-0.0065, +0.1803] | +0.0671 [-0.0213, +0.1671] | +0.0671 [-0.0213, +0.1671] | includes 0 -> includes 0  | 2.7e-15 |
| CDR >= 0.5 (AUC) | CN | +0.0517 [-0.0662, +0.2515] | -0.0113 [-0.0877, +0.1982] | -0.0113 [-0.0877, +0.1982] | includes 0 -> includes 0  | 0.0e+00 |
| CDR >= 0.5 (AUC) | MCI | -0.1046 [-0.3544, -0.0326] | -0.0360 [-0.2230, +0.0506] | -0.0360 [-0.2230, +0.0506] | below -> includes 0 **changed** | 0.0e+00 |

### A5 table 5: corrected permutation test (original P = 500; this check P = 2000, own stream)

| Score | Group | Comparison | Observed statistic, original / this check | Null mean, original / this check | p original (count/500) | p this check | Two-sample exact test of equal exceedance rates, p | Agree (MC) |
|---|---|---|---|---|---|---|---|---|
| CDR sum of boxes | all | C+F1-4 vs C (ComBat) | +0.1934 / +0.1934 | -0.0293 / -0.0294 | 0.002 (0) | 0.0005 | 1.00 | yes |
| CDR sum of boxes | all | C+Dx+F1-4 vs C+Dx (ComBat) | -0.0068 / -0.0068 | -0.0438 / -0.0432 | 0.002 (0) | 0.0010 | 1.00 | yes |
| CDR sum of boxes | all | C+Dx+V+F1-4 vs C+Dx+V (raw) | -0.0033 / -0.0033 | -0.0409 / -0.0401 | 0.002 (0) | 0.0010 | 1.00 | yes |
| CDR sum of boxes | CN | C+F1-4 vs C (ComBat) | -0.0046 / -0.0046 | -0.0037 / -0.0037 | 0.561 (280) | 0.5982 | 0.13 | yes |
| CDR sum of boxes | MCI | C+F1-4 vs C (ComBat) | -0.0003 / -0.0003 | -0.0049 / -0.0051 | 0.447 (223) | 0.3868 | 0.02 | no |
| CDR sum of boxes | AD | C+F1-4 vs C (ComBat) | +0.1066 / +0.1066 | -0.0188 / -0.0189 | 0.002 (0) | 0.0010 | 1.00 | yes |
| ADAS-Cog 13 | all | C+F1-4 vs C (ComBat) | +0.2168 / +0.2168 | -0.0441 / -0.0437 | 0.002 (0) | 0.0005 | 1.00 | yes |
| ADAS-Cog 13 | all | C+Dx+F1-4 vs C+Dx (ComBat) | -0.0145 / -0.0145 | -0.0440 / -0.0442 | 0.006 (2) | 0.0025 | 0.34 | yes |
| ADAS-Cog 13 | all | C+Dx+V+F1-4 vs C+Dx+V (raw) | -0.0159 / -0.0159 | -0.0416 / -0.0412 | 0.006 (2) | 0.0070 | 0.75 | yes |
| ADAS-Cog 13 | CN | C+F1-4 vs C (ComBat) | -0.0854 / -0.0854 | -0.0795 / -0.0790 | 0.601 (300) | 0.5847 | 0.54 | yes |
| ADAS-Cog 13 | MCI | C+F1-4 vs C (ComBat) | -0.1159 / -0.1159 | -0.0925 / -0.0946 | 0.752 (376) | 0.7441 | 0.73 | yes |
| ADAS-Cog 13 | AD | C+F1-4 vs C (ComBat) | +0.0853 / +0.0853 | -0.0143 / -0.0147 | 0.004 (1) | 0.0060 | 0.48 | yes |
| Memory composite | all | C+F1-4 vs C (ComBat) | +0.1723 / +0.1723 | -0.0472 / -0.0464 | 0.002 (0) | 0.0005 | 1.00 | yes |
| Memory composite | all | C+Dx+F1-4 vs C+Dx (ComBat) | -0.0120 / -0.0120 | -0.0393 / -0.0392 | 0.008 (3) | 0.0045 | 0.47 | yes |
| Memory composite | all | C+Dx+V+F1-4 vs C+Dx+V (raw) | -0.0076 / -0.0076 | -0.0365 / -0.0371 | 0.004 (1) | 0.0015 | 0.49 | yes |
| Memory composite | CN | C+F1-4 vs C (ComBat) | -0.0785 / -0.0785 | -0.0759 / -0.0778 | 0.543 (271) | 0.4908 | 0.04 | no |
| Memory composite | MCI | C+F1-4 vs C (ComBat) | -0.0768 / -0.0768 | -0.0895 / -0.0886 | 0.309 (154) | 0.2804 | 0.22 | yes |
| Memory composite | AD | C+F1-4 vs C (ComBat) | +0.0830 / +0.0830 | -0.0140 / -0.0119 | 0.004 (1) | 0.0020 | 1.00 | yes |
| Executive composite | all | C+F1-4 vs C (ComBat) | +0.1018 / +0.1018 | -0.0361 / -0.0358 | 0.002 (0) | 0.0005 | 1.00 | yes |
| Executive composite | all | C+Dx+F1-4 vs C+Dx (ComBat) | -0.0068 / -0.0068 | -0.0519 / -0.0519 | 0.004 (1) | 0.0010 | 0.36 | yes |
| Executive composite | all | C+Dx+V+F1-4 vs C+Dx+V (raw) | -0.0088 / -0.0088 | -0.0481 / -0.0479 | 0.004 (1) | 0.0015 | 0.49 | yes |
| Executive composite | CN | C+F1-4 vs C (ComBat) | +0.0334 / +0.0334 | -0.0088 / -0.0090 | 0.002 (0) | 0.0005 | 1.00 | yes |
| Executive composite | MCI | C+F1-4 vs C (ComBat) | -0.0328 / -0.0328 | -0.0530 / -0.0521 | 0.158 (78) | 0.1829 | 0.17 | yes |
| Executive composite | AD | C+F1-4 vs C (ComBat) | -0.0924 / -0.0924 | -0.0283 / -0.0315 | 0.932 (466) | 0.9330 | 0.92 | yes |
| MMSE | all | C+F1-4 vs C (ComBat) | +0.1865 / +0.1865 | -0.0356 / -0.0367 | 0.002 (0) | 0.0005 | 1.00 | yes |
| MMSE | all | C+Dx+F1-4 vs C+Dx (ComBat) | -0.0087 / -0.0087 | -0.0450 / -0.0454 | 0.006 (2) | 0.0030 | 0.63 | yes |
| MMSE | all | C+Dx+V+F1-4 vs C+Dx+V (raw) | -0.0082 / -0.0082 | -0.0418 / -0.0420 | 0.004 (1) | 0.0010 | 0.36 | yes |
| MMSE | CN | C+F1-4 vs C (ComBat) | -0.0416 / -0.0416 | -0.0509 / -0.0513 | 0.271 (135) | 0.2704 | 1.00 | yes |
| MMSE | MCI | C+F1-4 vs C (ComBat) | -0.1111 / -0.1111 | -0.0485 / -0.0479 | 1.000 (500) | 0.9985 | 1.00 | yes |
| MMSE | AD | C+F1-4 vs C (ComBat) | +0.0685 / +0.0685 | -0.0003 / +0.0009 | 0.006 (2) | 0.0060 | 1.00 | yes |
| FAQ | all | C+F1-4 vs C (ComBat) | +0.2061 / +0.2061 | -0.0323 / -0.0328 | 0.002 (0) | 0.0005 | 1.00 | yes |
| FAQ | all | C+Dx+F1-4 vs C+Dx (ComBat) | -0.0200 / -0.0200 | -0.0450 / -0.0442 | 0.014 (6) | 0.0200 | 0.35 | yes |
| FAQ | all | C+Dx+V+F1-4 vs C+Dx+V (raw) | -0.0159 / -0.0159 | -0.0398 / -0.0402 | 0.018 (8) | 0.0120 | 0.37 | yes |
| FAQ | CN | C+F1-4 vs C (ComBat) | -0.0101 / -0.0101 | -0.0128 / -0.0125 | 0.275 (137) | 0.2919 | 0.47 | yes |
| FAQ | MCI | C+F1-4 vs C (ComBat) | -0.0093 / -0.0093 | -0.0083 / -0.0091 | 0.671 (335) | 0.6402 | 0.23 | yes |
| FAQ | AD | C+F1-4 vs C (ComBat) | +0.0838 / +0.0838 | -0.0239 / -0.0262 | 0.002 (0) | 0.0015 | 1.00 | yes |
| CDR >= 0.5 (AUC) | all | C+F1-4 vs C (ComBat) | +0.0837 / +0.0837 | -0.0449 / -0.0444 | 0.002 (0) | 0.0005 | 1.00 | yes |
| CDR >= 0.5 (AUC) | all | C+Dx+F1-4 vs C+Dx (ComBat) | -0.0093 / -0.0093 | -0.0028 / -0.0027 | 0.838 (419) | 0.8531 | 0.40 | yes |
| CDR >= 0.5 (AUC) | all | C+Dx+V+F1-4 vs C+Dx+V (raw) | -0.0109 / -0.0109 | -0.0040 / -0.0049 | 0.884 (442) | 0.8456 | 0.03 | no |
| CDR >= 0.5 (AUC) | CN | C+F1-4 vs C (ComBat) | -0.0288 / -0.0288 | -0.0352 / -0.0366 | 0.443 (221) | 0.4533 | 0.69 | yes |
| CDR >= 0.5 (AUC) | MCI | C+F1-4 vs C (ComBat) | -0.0197 / -0.0197 | -0.0304 / -0.0230 | 0.445 (222) | 0.4958 | 0.04 | no |

observed statistic max abs diff: 4.3e-15; tests with exact-test p < 0.05: 4 of 41
exact replay of the run stream (key [20261118, score x 4 + group, comparison], P = 500): p identical in 40 of 41; null mean max abs diff 5.0e-16

### Reading rules (SPEC_A5 section 5), from this check's numbers

| Rule | Run's outcome | This check | Agree |
|---|---|---|---|
| R1 | Every interval of the four primary scores includes zero (none above): Table 7's conclusion holds under within-fold harmonisation | Same intervals (table 3) | yes |
| R2 | All four primary lower limits above zero: the manuscript's statement holds | Same | yes |
| R3 | Intervals excluding zero with ComBat: CDR sum of boxes in AD (above); ADAS-Cog 13 in CN and in MCI, Memory composite in CN (below). Verdicts that change against Phase 4: CDR sum of boxes AD, Memory CN, Executive MCI, CDR >= 0.5 MCI | Same four and same four changes (table 4); see N1 for their stability | yes |
| R4 | Not all six continuous scores have p <= 0.010 (FAQ 0.014): the manuscript's sentence is replaced by the new values | Independent P = 2,000: FAQ 0.020 (39 of 2,000; exact 95% interval 0.014–0.027), others 0.001–0.0045 (upper 95% limits <= 0.008); CDR >= 0.5 0.853. Same outcome. Replay: identical p | yes |
| R5 | No primary interval above zero for the connectome over C+Dx+V; vendor indicators: CDR sum of boxes below zero, the others include zero | Same | yes |
| R6 | No Extra Trees interval above zero; best baseline ridge C+Dx, except CDR >= 0.5 (ET C+Dx) | Same baseline choice and intervals | yes |
| R8 | ComBat check (a) and (b) pass | (a) 0, (b) 2.2e-14 with the own implementation; the library reproduces the run's values | yes |

The interval strings of R1–R6 in RESULTS_A5.md, and every R² / AUC value in its tables 2–4, were matched against this
check's numbers programmatically (a5_rules.py and an inline check): no mismatch.

## B1

### B1 table 1: statistics and family-wise p of the 108 network tests and the 24 slope tests

| Quantity | Original vs this check (spec stream), max abs diff | Original vs this check (independent B = 100,000) | Agree |
|---|---|---|---|
| networks: delta | 1.1e-16 | (deterministic) | yes |
| networks: bm_stat | 3.6e-15 | (deterministic) | yes |
| networks: p | 3.9e-16 | (deterministic) | yes |
| networks: q_paper_bh | 2.8e-16 | (deterministic) | yes |
| networks: q_bh_9networks | 6.7e-16 | (deterministic) | yes |
| networks: q_by_9networks | 4.2e-16 | (deterministic) | yes |
| networks: q_by_paper | 4.4e-16 | (deterministic) | yes |
| networks: p_perm_unadjusted | 0.0e+00 | max abs z 3.17; abs z > 1.96 in 2 of 108 | yes |
| networks: p_fwer_maxT_stepdown | 0.0e+00 | max abs z 1.30; abs z > 1.96 in 0 of 108 | yes |
| networks: p_fwer_maxT_singlestep | 0.0e+00 | max abs z 1.54; abs z > 1.96 in 0 of 108 | yes |
| networks: p_fwer_minP_stepdown | 0.0e+00 | max abs z 1.31; abs z > 1.96 in 0 of 108 | yes |
| slopes: I_delta (also vs Phase 2's I_delta: 8.0e-16) | 8.0e-16 | (deterministic) | yes |
| slopes: p_phase2 | 0.0e+00 | (deterministic) | yes |
| slopes: q_paper_bh_12 | 0.0e+00 | (deterministic) | yes |
| slopes: q_by_12 | 0.0e+00 | (deterministic) | yes |
| slopes: p_perm_fl_unadjusted | 0.0e+00 | max abs z 1.82; abs z > 1.96 in 0 of 24 | yes (see note) |
| slopes: p_fwer_minP_stepdown | 0.0e+00 | max abs z 3.55; abs z > 1.96 in 1 of 24 | yes (see note) |
| slopes: p_fwer_minP_singlestep | 0.0e+00 | max abs z 3.55; abs z > 1.96 in 2 of 24 | yes (see note) |
| slopes: q_bh_12_fl | 0.0e+00 | — | yes |
| slopes: q_by_12_fl | 0.0e+00 | — | yes |
| b1_families.csv (12 rows, every count and network list) | identical: True | — | yes |
| b1_slope_families.csv (2 rows) | identical: True | — | yes |

### B1 table 2: networks with step-down max-T FWER p < 0.05 per family

| Measure | Contrast | Paper BH | FWER, original | FWER, this check (spec stream) | FWER, this check (B = 100,000) | FWER in 10 independent B = 10,000 runs | Paper-significant, not FWER (original / this check) |
|---|---|---|---|---|---|---|---|
| FA | CN-MCI | 1 | 0 | 0 | 0 | 0: 10x | Limbic / Limbic |
| MD | CN-MCI | 9 | 9 | 9 | 9 | 9: 10x | — / — |
| RD | CN-MCI | 9 | 9 | 9 | 9 | 9: 10x | — / — |
| AxD | CN-MCI | 9 | 9 | 9 | 9 | 9: 10x | — / — |
| FA | CN-AD | 6 | 6 | 6 | 6 | 6: 10x | — / — |
| MD | CN-AD | 9 | 9 | 9 | 9 | 9: 10x | — / — |
| RD | CN-AD | 9 | 9 | 9 | 9 | 9: 10x | — / — |
| AxD | CN-AD | 9 | 9 | 9 | 9 | 9: 10x | — / — |
| FA | MCI-AD | 4 | 3 | 3 | 3 | 3: 7x, 2: 1x, 1: 2x | Salience_VAN / Salience_VAN |
| MD | MCI-AD | 9 | 9 | 9 | 9 | 9: 10x | — / — |
| RD | MCI-AD | 9 | 9 | 9 | 9 | 9: 10x | — / — |
| AxD | MCI-AD | 9 | 9 | 9 | 9 | 9: 10x | — / — |

### B1 table 3: tests near the 0.05 line

| Test | FWER p, original (B = 10,000) | FWER p, this check B = 100,000 (MC SE) | Range in 10 independent B = 10,000 runs | Runs below 0.05 |
|---|---|---|---|---|
| FA MCI-AD Visual (step-down max-T) | 0.0468 | 0.0465 (0.0007) | 0.0425 – 0.0510 | 8 of 10 |
| FA MCI-AD DMN (step-down max-T) | 0.0475 | 0.0490 (0.0007) | 0.0443 – 0.0535 | 7 of 10 |
| FA MCI-AD Salience_VAN (step-down max-T) | 0.0784 | 0.0803 (0.0009) | 0.0785 – 0.0898 | 0 of 10 |
| FA CN-AD Frontoparietal (step-down max-T) | 0.0370 | 0.0396 (0.0006) | 0.0367 – 0.0416 | 10 of 10 |
| FA CN-MCI Limbic (step-down max-T) | 0.0968 | 0.0969 (0.0009) | 0.0907 – 0.1036 | 0 of 10 |
| slope Limbic MD CN-MCI (step-down min-P) | 0.0423 | 0.0395 | 0.0330 – 0.0502 | 9 of 10 |
| slope Limbic RD CN-MCI (step-down min-P) | 0.0370 | 0.0381 | 0.0337 – 0.0502 | 9 of 10 |
| slope Limbic RD CN-AD (step-down min-P) | 0.0378 | 0.0386 | 0.0340 – 0.0447 | 10 of 10 |
| slope Limbic MD CN-AD (step-down min-P) | 0.0956 | 0.0938 | 0.0810 – 0.1042 | 0 of 10 |
| slope Whole brain FA CN-AD (step-down min-P) | 0.2289 | 0.2133 | 0.2020 – 0.2333 | 0 of 10 |

Slope families: [{"region": "Whole brain", "tests": 12, "uncorrected_phase2": 1, "paper_bh_12": 0, "by_12": 0, "uncorrected_fl": 1, "fwer_minP_stepdown": 0, "fwer_minP_singlestep": 0}, {"region": "Limbic", "tests": 12, "uncorrected_phase2": 5, "paper_bh_12": 4, "by_12": 0, "uncorrected_fl": 5, "fwer_minP_stepdown": 3, "fwer_minP_singlestep": 3}] reps: {"Whole brain": [0, 0, 0, 0, 0, 0, 0, 0, 0, 0], "Limbic": [3, 3, 3, 1, 3, 3, 3, 3, 3, 3]}

B1 reading rules from this check's numbers. R1: FWER count equals the paper's count in 10 of 12 families; FA CN–MCI 0 of 9
(Limbic loses), FA MCI–AD 3 of 9 (Salience_VAN loses). R2: whole-brain slopes 0 of 12, limbic 3 of 12 (MD CN–MCI, RD CN–MCI,
RD CN–AD); the manuscript's whole-brain FA CN–AD slope has FWER p 0.229 (run and replay; 0.213 at B = 100,000, see N8). All
the same as RESULTS_B1.md. The 108 network rows, the 24 slope rows and both family tables of RESULTS_B1.md were matched
against this check's numbers programmatically: no mismatch.

## Disagreements

**D1 (A5, one permutation count, no effect).** CDR >= 0.5 (AUC), C+Dx+F1-4 vs C+Dx, corrected test: the run has p = 0.838
(419 of 500 null values >= observed). The replay of the run's stream with this check's code gives 0.836 (418). The observed
statistic is identical to the last bit (−0.0093279372087318), and the 500 null values agree in mean (5e-16) and in their 95th
percentile. One null value lies 1.7e-17 below the observed statistic here. AUC differences averaged over 5 repeats lie on a
grid of 2.45e-6, so that null value is exactly equal to the observed in exact arithmetic, and rounding order decided ">=".
The spec's rule (#(null >= observed)) counts exact ties, so the run's 0.838 is the intended value. A tolerance in the
comparison (null >= observed − 1e-12) would make it robust. No reading changes (p far above 0.05).

The independent P = 2,000 stream gives exact-test p < 0.05 for the equality of exceedance rates in 4 of 41 tests (about 2
expected). All four are at p 0.39–0.88, and the replay shows identical null distributions for every test. This is Monte Carlo
variation, not a disagreement.

## Notes

**N1 (A5 R3: two verdict changes are bootstrap-seed artefacts).** The R3 verdicts are computed exactly as specified, on
Phase 4's resamples. But two of the four changes rest on interval ends within 0.001 of zero: CDR sum of boxes in AD
(Phase 4 lower end −0.0008 → ComBat +0.0007) and Memory composite in CN (ComBat upper end −0.0002). The same 2,000-resample
interval was recomputed under 200 other seeds on the same out-of-fold predictions. 74 of 82 R1–R6 / R3
comparisons give the run's verdict in at least 95% of seeds. The rows below are the exceptions, plus the four changed R3
verdicts.

| Rule | Score | Group | Comparison | Run's interval | Run's verdict | Seeds giving the run's verdict | Median lower / upper end over seeds (SD) |
|---|---|---|---|---|---|---|---|
| R3 | Memory composite | CN | ridge C+F1-4 (ComBat) vs ridge C | -0.0669 [-0.1131, -0.0002] | below zero | 12% | -0.1121 (0.0017) / +0.0026 (0.0019) |
| R3 (Phase 4) | CDR sum of boxes | AD | ridge C+F1-4 (raw) vs ridge C | +0.1099 [-0.0008, +0.2374] | includes zero | 28% | +0.0021 (0.0037) / +0.2334 (0.0035) |
| R3 | ADAS-Cog 13 | MCI | ridge C+F1-4 (ComBat) vs ridge C | -0.1422 [-0.2991, -0.0026] | below zero | 52% | -0.2956 (0.0050) / -0.0002 (0.0031) |
| R3 | Memory composite | AD | ridge C+F1-4 (ComBat) vs ridge C | +0.0811 [-0.0026, +0.1897] | includes zero | 66% | -0.0012 (0.0030) / +0.1872 (0.0029) |
| R3 (Phase 4) | MMSE | CN | ridge C+F1-4 (raw) vs ridge C | -0.0456 [-0.0790, +0.0026] | includes zero | 77% | -0.0752 (0.0012) / +0.0010 (0.0013) |
| R3 (Phase 4) | FAQ | AD | ridge C+F1-4 (raw) vs ridge C | +0.0828 [-0.0065, +0.1803] | includes zero | 87% | -0.0037 (0.0034) / +0.1811 (0.0026) |
| R3 (Phase 4) | Executive composite | MCI | ridge C+F1-4 (raw) vs ridge C | -0.0590 [-0.1062, -0.0020] | below zero | 88% | -0.1050 (0.0015) / -0.0021 (0.0016) |
| R3 (Phase 4) | Memory composite | AD | ridge C+F1-4 (raw) vs ridge C | +0.0403 [-0.0024, +0.1980] | includes zero | 90% | -0.0031 (0.0031) / +0.1959 (0.0033) |
| R3 | CDR sum of boxes | AD | ridge C+F1-4 (ComBat) vs ridge C | +0.1139 [+0.0007, +0.2453] | above zero | 95% | +0.0056 (0.0036) / +0.2415 (0.0036) |
| R3 | Executive composite | MCI | ridge C+F1-4 (ComBat) vs ridge C | -0.0368 [-0.0938, +0.0220] | includes zero | 100% | -0.0923 (0.0016) / +0.0201 (0.0017) |
| R3 | CDR >= 0.5 (AUC) | MCI | ridge C+F1-4 (ComBat) vs ridge C | -0.0360 [-0.2230, +0.0506] | includes zero | 100% | -0.2269 (0.0047) / +0.0560 (0.0040) |
| R3 (Phase 4) | Memory composite | CN | ridge C+F1-4 (raw) vs ridge C | -0.0441 [-0.0897, +0.0208] | includes zero | 100% | -0.0894 (0.0016) / +0.0241 (0.0020) |
| R3 (Phase 4) | CDR >= 0.5 (AUC) | MCI | ridge C+F1-4 (raw) vs ridge C | -0.1046 [-0.3544, -0.0326] | below zero | 100% | -0.3647 (0.0049) / -0.0292 (0.0049) |

Read:
- **CDR sum of boxes in AD.** The ComBat interval lies above zero in 95% of seeds (median lower end +0.006). Phase 4's own
  interval "includes zero" in only 28% of seeds (median lower end +0.002). Under most seeds both pipelines are above zero, so
  the reported change is an artefact of the specified resamples, not an effect of harmonisation.
- **Memory composite in CN.** The ComBat interval lies below zero in only 12% of seeds (median upper end +0.003); Phase 4's
  "includes zero" is stable. Under most seeds there is no change.
- **ADAS-Cog 13 in MCI.** The ComBat interval is "below zero" in 52% of seeds (upper end −0.003 in the run; median −0.0002).
- **The firm changes.** Executive composite in MCI (Phase 4 "below zero" in 88% of seeds; ComBat "includes zero" in all) and
  CDR >= 0.5 in MCI (both verdicts in all seeds).
- **R1, R2, R5, R6.** All 42 comparisons give the run's verdict in every seed.

Suggested wording: for CDR sum of boxes in AD, Memory in CN and ADAS-Cog 13 in MCI, say the interval end touches zero,
rather than reporting a verdict or a change of verdict. Only the Executive MCI and CDR >= 0.5 MCI changes should be described
as changes. The gains themselves barely move between pipelines (+0.110 → +0.114; −0.044 → −0.067; −0.130 → −0.142).

**N2 (A5 R4 at the 0.010 line).** With P = 500, FAQ's 0.014 (6 null values >= observed) is only 1–2 Monte Carlo SE from
0.010. The independent P = 2,000 stream gives 0.020 (exact 95% interval 0.014–0.027), so "FAQ above 0.010" is firm and the
R4 outcome stands. Memory composite (0.008 in the run; 0.0045 here, upper limit 0.008) stays at or below 0.010.

**N3 (A5 interval construction, carried over from Phase 4; disclosed).** The interval resamples participants' repeat-averaged
out-of-fold predictions without refitting, so it omits training-set variability and is likely too narrow. The point estimate
(mean of per-repeat differences) is a different quantity and can fall outside it (Executive composite in AD:
−0.112 [−0.082, +0.022], stated in RESULTS_A5). This adds to N1: verdicts at an interval end near zero are weak in any case.

**N4 (A5 spec text).** SPEC_A5 section 2 says F3 has "620 missing values in 14 columns". In the primary sample (589) it has
610 in 14 columns; 620 matches none of the obvious subsets (all 670 rows 706; labelled 692; ADNI-3 with any label 624). It is
descriptive only: imputation is done per fold.

**N5 (A5 vendor indicators, CDR sum of boxes).** "Vendor indicators changed prediction" (below zero, −0.003 [−0.003, −0.002])
is a loss of 0.3% of R² from two penalised dummies. The interval is very narrow because both models' predictions are almost
identical, which makes the exclusion of zero technically correct but practically null. It is stable: "below zero" in all 200 seeds.

**N6 (A5 library behaviour, disclosed in part).** neuroCombatFromTraining raises a NumPy DeprecationWarning
(`int(np.where(...)[0])`) and is marked under development. The run's held-out transform equals the disclosed formula
(training mean of the covariate part; whole deviation divided by sqrt(δ*)): this check implemented that formula
independently and matched the library to 1.3e-12 SD on the held-out rows. No feature was left unharmonised in any training
fold (run and check: 0).

**N7 (B1 FA MCI–AD count is at the Monte Carlo edge).** Visual (FWER p 0.0465 at B = 100,000, SE 0.0007) and DMN (0.0490)
lie just below 0.05. In ten independent B = 10,000 runs the count was 3 in 7 runs, 2 in 1 and 1 in 2. "3 of 9" is the best
estimate, but Visual and DMN are effectively at the threshold. Salience_VAN (0.080) losing significance is firm, and so is
FA CN–MCI Limbic (0.097).

**N8 (B1 slope FWER: Monte Carlo error larger than binomial).** The step-down min-P threshold is the observed test's own
permutation p, which is itself estimated. The Monte Carlo SD of an adjusted p is therefore larger than the binomial SD: for
whole-brain FA CN–AD, the SD over ten B = 10,000 runs is 0.0105, against a binomial SD of 0.004. This explains why the
B = 100,000 value (0.213) differs from the run's 0.229 by 3.5 "binomial" SE. The limbic count of 3 held in 9 of 10
independent B = 10,000 runs; the tenth gave 1, with two tests at 0.0502.

**N9 (B1 slope families: weak versus strong FWER).** The slope permutations shuffle residual rows across all three groups
(the family's complete null, as specified). The resulting adjusted p values control the FWER under the complete null. Strong
control for individual tests under step-down needs subset pivotality, and a three-group complete-null permutation does not
guarantee it. If, say, CN and AD truly differ, the shuffled data carry that difference into the null distribution of the
CN–MCI tests. Reading the three limbic slopes (FWER p 0.037–0.042) as individually significant leans on that assumption. The
whole-brain network families permute within the compared pair, so this concern does not apply to them.

**N10 (B1 compliance, no issue).** n is equal across the nine networks of every family (no missing values), so max-T is
primary as the spec says. The bins and centres equal Phase 2's notes. BY = BH on p × Σ1/i, capped. One permutation is shared
by the nine networks and four measures of a contrast, and one sequence by the two slope regions; the exact replay confirms
both.
