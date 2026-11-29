# RESULTS A1 — Strongest-edges backbone as a comparator for the exception core

Post hoc analysis (requested in the internal review after the results were seen). Spec: T/iteration6/A1/SPEC_A1.md and
SPEC_A1.json, frozen 2026-11-18 05:42:25 UTC (FREEZE_it6.md line "A1 …"); run once on the real labels at 05:42:57 UTC
(7 s, 16 processes); the gate, code and input sha256 are in CH/iteration6/A1/results/RUN_RECORD.json.
Labels: ADNI diagnosis at the scan. Cores defined on the 671 participants not enrolled with SMC (no diagnosis used).
Group comparisons: primary sample, ADNI-3 after quality control, CN 316, MCI 176, AD 97.
CH = /data/derivatives/recipe_v4/chains/act10m_r2.

## Checks before the run (CH/iteration6/A1/repro/repro_checks.json; T/iteration6/A1/w1_repro.py)
- The 193-edge exception core was reproduced edge by edge, both on the 671 and on the 656 with a diagnosis. Its length
  mix is 65 short, 87 mid and 41 long edges.
- Coverage equals Phase 1's values (largest difference 6e-17). C2 δ +0.059 / +0.161 / +0.102 with q 0.283 / 0.056 / 0.251
  were reproduced (largest difference 1e-16).
- Phase 3 A and F for the primary sample were reproduced, including S32's −0.036 / −0.057 / −0.020.
- Phase 7's within-site H6 was reproduced (largest difference 5e-15).
- Stage 17's distance fits were reproduced (largest difference 1e-8).
- Exception counts equal stage 17's in 670 of 671 participants; the remaining participant differs by one edge at the cut
  (storage precision, as in the Phase 3 engine).
- Median exception count over the 671: 230 (range 153–264), so N = 230 for variant (b).

## Results
Sign conventions: Cliff's δ positive = lower coverage in the later group; within-site estimates are later − earlier
(negative = lower coverage in the later group). "cov" = adjusted for age, sex and education; "cov_conn" = also for edge
density and log total SIFT2. q = Benjamini–Hochberg over the three contrasts. Bootstrap intervals: 2,000 group-stratified
resamples of the primary sample, cores held fixed.

### Cores (A1_cores.csv)

| Core | Edges | Jaccard with EDR core | Dice with EDR core | Shared edges | Short / mid / long | Shares | Within-network | Median MNI distance (mm) |
|---|---|---|---|---|---|---|---|---|
| EDR exception core | 193 | 1.000 | 1.000 | 193 | 65 / 87 / 41 | 34% / 45% / 21% | 65 | 60.1 |
| (a) top-N_i by SIFT2 weight | 220 | 0.307 | 0.470 | 97 | 178 / 42 / 0 | 81% / 19% / 0% | 91 | 29.2 |
| (b) top-230 by SIFT2 weight | 220 | 0.307 | 0.470 | 97 | 178 / 42 / 0 | 81% / 19% / 0% | 91 | 29.2 |
| (c) top-N_i by residual log weight | 203 | 0.553 | 0.712 | 141 | 104 / 88 / 11 | 51% / 43% / 5% | 69 | 44.9 |

### Per-participant Jaccard of the exception set with each strongest-edges set (A1_participant_jaccard.csv)

| Comparator | CN median [IQR] | MCI | AD | All 671 | C2 δ CN–MCI | C2 δ CN–AD | C2 δ MCI–AD |
|---|---|---|---|---|---|---|---|
| (a) top-N_i by SIFT2 weight | 0.285 [0.274, 0.297] | 0.288 [0.278, 0.302] | 0.291 [0.279, 0.307] | 0.287 [0.275, 0.300] | -0.129 (q 0.025) | -0.182 (q 0.024) | -0.065 (q 0.388) |
| (b) top-230 by SIFT2 weight | 0.287 [0.275, 0.298] | 0.289 [0.276, 0.301] | 0.291 [0.277, 0.301] | 0.288 [0.276, 0.299] | -0.091 (q 0.138) | -0.140 (q 0.128) | -0.054 (q 0.476) |
| (c) top-N_i by residual log weight | 0.530 [0.502, 0.556] | 0.531 [0.498, 0.560] | 0.532 [0.503, 0.558] | 0.529 [0.500, 0.556] | +0.003 (q 0.964) | -0.034 (q 0.927) | -0.036 (q 0.927) |

### Coverage and its group effects, C2 (A1_coverage_c2.csv; δ, BM p, BH q over three contrasts, bootstrap 95% interval)

| Core | Adjusted for | CN–MCI | CN–AD | MCI–AD |
|---|---|---|---|---|
| EDR exception core | age, sex, education | +0.059 [-0.044, +0.169]; p 0.283, q 0.283 | +0.161 [+0.030, +0.300]; p 0.019, q 0.056 | +0.102 [-0.041, +0.256]; p 0.167, q 0.251 |
| EDR exception core | + density + log total SIFT2 | -0.053 [-0.154, +0.060]; p 0.336, q 0.505 | -0.103 [-0.240, +0.057]; p 0.119, q 0.358 | -0.042 [-0.182, +0.117]; p 0.562, q 0.562 |
| (a) top-N_i by SIFT2 weight | age, sex, education | +0.135 [+0.027, +0.239]; p 0.012, q 0.018 | +0.262 [+0.122, +0.397]; p < 0.001, q < 0.001 | +0.142 [-0.014, +0.291]; p 0.058, q 0.058 |
| (a) top-N_i by SIFT2 weight | + density + log total SIFT2 | +0.021 [-0.092, +0.130]; p 0.702, q 0.916 | +0.023 [-0.123, +0.186]; p 0.742, q 0.916 | +0.008 [-0.138, +0.168]; p 0.916, q 0.916 |
| (b) top-230 by SIFT2 weight | age, sex, education | +0.042 [-0.067, +0.156]; p 0.442, q 0.442 | +0.170 [+0.026, +0.314]; p 0.015, q 0.044 | +0.133 [-0.019, +0.276]; p 0.073, q 0.110 |
| (b) top-230 by SIFT2 weight | + density + log total SIFT2 | -0.016 [-0.128, +0.102]; p 0.778, q 0.999 | -0.000 [-0.154, +0.163]; p 0.999, q 0.999 | +0.014 [-0.134, +0.170]; p 0.856, q 0.999 |
| (c) top-N_i by residual log weight | age, sex, education | +0.122 [+0.011, +0.239]; p 0.022, q 0.034 | +0.203 [+0.069, +0.335]; p 0.002, q 0.007 | +0.089 [-0.056, +0.237]; p 0.234, q 0.234 |
| (c) top-N_i by residual log weight | + density + log total SIFT2 | +0.003 [-0.104, +0.122]; p 0.959, q 0.959 | -0.050 [-0.191, +0.113]; p 0.462, q 0.706 | -0.053 [-0.197, +0.108]; p 0.471, q 0.706 |

Mean coverage by group (A1_coverage_c2.csv, mean_coverage_first/second):

| Core | CN | MCI | AD |
|---|---|---|---|
| EDR exception core | 0.8181 | 0.8103 | 0.7994 |
| (a) top-N_i by SIFT2 weight | 0.8971 | 0.8844 | 0.8692 |
| (b) top-230 by SIFT2 weight | 0.8941 | 0.8915 | 0.8843 |
| (c) top-N_i by residual log weight | 0.8561 | 0.8471 | 0.8375 |

### Decision quantity: Δδ = δ(EDR core) − δ(comparator core), paired bootstrap B = 2,000 (A1_delta_difference.csv)

| Comparator | Adjusted for | Contrast | δ EDR | δ comparator | Δδ [95%] | Role | Reading (frozen rule) |
|---|---|---|---|---|---|---|---|
| (a) top-N_i by SIFT2 weight | age, sex, education | CN-MCI | +0.059 | +0.135 | -0.076 [-0.161, +0.009] | decision | the two cores' coverage differences cannot be told apart: the interval includes 0 |
| (a) top-N_i by SIFT2 weight | age, sex, education | CN-AD | +0.161 | +0.262 | -0.101 [-0.199, -0.005] | decision | comparator core has the larger delta: its coverage is lower in the later group by more than the EDR core's |
| (a) top-N_i by SIFT2 weight | age, sex, education | MCI-AD | +0.102 | +0.142 | -0.040 [-0.146, +0.070] | decision | the two cores' coverage differences cannot be told apart: the interval includes 0 |
| (a) top-N_i by SIFT2 weight | + density + log total SIFT2 | CN-MCI | -0.053 | +0.021 | -0.074 [-0.168, +0.023] | secondary | the two cores' coverage differences cannot be told apart: the interval includes 0 |
| (a) top-N_i by SIFT2 weight | + density + log total SIFT2 | CN-AD | -0.103 | +0.023 | -0.126 [-0.243, +0.003] | secondary | the two cores' coverage differences cannot be told apart: the interval includes 0 |
| (a) top-N_i by SIFT2 weight | + density + log total SIFT2 | MCI-AD | -0.042 | +0.008 | -0.050 [-0.178, +0.079] | secondary | the two cores' coverage differences cannot be told apart: the interval includes 0 |
| (b) top-230 by SIFT2 weight | age, sex, education | CN-MCI | +0.059 | +0.042 | +0.016 [-0.103, +0.144] | secondary | the two cores' coverage differences cannot be told apart: the interval includes 0 |
| (b) top-230 by SIFT2 weight | age, sex, education | CN-AD | +0.161 | +0.170 | -0.009 [-0.144, +0.127] | secondary | the two cores' coverage differences cannot be told apart: the interval includes 0 |
| (b) top-230 by SIFT2 weight | age, sex, education | MCI-AD | +0.102 | +0.133 | -0.030 [-0.173, +0.122] | secondary | the two cores' coverage differences cannot be told apart: the interval includes 0 |
| (b) top-230 by SIFT2 weight | + density + log total SIFT2 | CN-MCI | -0.053 | -0.016 | -0.037 [-0.165, +0.089] | secondary | the two cores' coverage differences cannot be told apart: the interval includes 0 |
| (b) top-230 by SIFT2 weight | + density + log total SIFT2 | CN-AD | -0.103 | -0.000 | -0.103 [-0.249, +0.051] | secondary | the two cores' coverage differences cannot be told apart: the interval includes 0 |
| (b) top-230 by SIFT2 weight | + density + log total SIFT2 | MCI-AD | -0.042 | +0.014 | -0.056 [-0.200, +0.109] | secondary | the two cores' coverage differences cannot be told apart: the interval includes 0 |
| (c) top-N_i by residual log weight | age, sex, education | CN-MCI | +0.059 | +0.122 | -0.064 [-0.146, +0.022] | secondary | the two cores' coverage differences cannot be told apart: the interval includes 0 |
| (c) top-N_i by residual log weight | age, sex, education | CN-AD | +0.161 | +0.203 | -0.042 [-0.140, +0.053] | secondary | the two cores' coverage differences cannot be told apart: the interval includes 0 |
| (c) top-N_i by residual log weight | age, sex, education | MCI-AD | +0.102 | +0.089 | +0.014 [-0.084, +0.118] | secondary | the two cores' coverage differences cannot be told apart: the interval includes 0 |
| (c) top-N_i by residual log weight | + density + log total SIFT2 | CN-MCI | -0.053 | +0.003 | -0.056 [-0.144, +0.032] | secondary | the two cores' coverage differences cannot be told apart: the interval includes 0 |
| (c) top-N_i by residual log weight | + density + log total SIFT2 | CN-AD | -0.103 | -0.050 | -0.053 [-0.165, +0.061] | secondary | the two cores' coverage differences cannot be told apart: the interval includes 0 |
| (c) top-N_i by residual log weight | + density + log total SIFT2 | MCI-AD | -0.042 | -0.053 | +0.011 [-0.106, +0.130] | secondary | the two cores' coverage differences cannot be told apart: the interval includes 0 |

### Controls-only cores, 500 splits (A1_controls_only.csv)

| Core | Level | Contrast | Median δ [2.5–97.5%] | Splits p < 0.05 | Supported | Core size | Jaccard with full-sample core | Jaccard with split's EDR core |
|---|---|---|---|---|---|---|---|---|
| EDR exception core | cov | CN-MCI | +0.095 [+0.032, +0.163] | 25.2% | no | 199 | 0.917 | 1.000 |
| EDR exception core | cov | CN-AD | +0.248 [+0.182, +0.323] | 99.6% | yes | 199 | 0.917 | 1.000 |
| EDR exception core | cov | MCI-AD | +0.157 [+0.132, +0.184] | 83.4% | yes | 199 | 0.917 | 1.000 |
| EDR exception core | cov_conn | CN-MCI | -0.006 [-0.077, +0.060] | 0.0% | no | 199 | 0.917 | 1.000 |
| EDR exception core | cov_conn | CN-AD | -0.002 [-0.088, +0.083] | 0.0% | no | 199 | 0.917 | 1.000 |
| EDR exception core | cov_conn | MCI-AD | +0.004 [-0.028, +0.037] | 0.0% | no | 199 | 0.917 | 1.000 |
| (a) top-N_i by SIFT2 weight | cov | CN-MCI | +0.166 [+0.096, +0.241] | 88.8% | yes | 228 | 0.940 | 0.301 |
| (a) top-N_i by SIFT2 weight | cov | CN-AD | +0.305 [+0.241, +0.373] | 100.0% | yes | 228 | 0.940 | 0.301 |
| (a) top-N_i by SIFT2 weight | cov | MCI-AD | +0.158 [+0.137, +0.177] | 85.0% | yes | 228 | 0.940 | 0.301 |
| (a) top-N_i by SIFT2 weight | cov_conn | CN-MCI | +0.062 [-0.001, +0.128] | 3.2% | no | 228 | 0.940 | 0.301 |
| (a) top-N_i by SIFT2 weight | cov_conn | CN-AD | +0.091 [+0.019, +0.167] | 5.6% | no | 228 | 0.940 | 0.301 |
| (a) top-N_i by SIFT2 weight | cov_conn | MCI-AD | +0.035 [+0.013, +0.055] | 0.0% | no | 228 | 0.940 | 0.301 |
| (b) top-230 by SIFT2 weight | cov | CN-MCI | +0.112 [+0.033, +0.183] | 36.0% | no | 224 | 0.943 | 0.302 |
| (b) top-230 by SIFT2 weight | cov | CN-AD | +0.295 [+0.210, +0.367] | 99.8% | yes | 224 | 0.943 | 0.302 |
| (b) top-230 by SIFT2 weight | cov | MCI-AD | +0.187 [+0.153, +0.212] | 99.6% | yes | 224 | 0.943 | 0.302 |
| (b) top-230 by SIFT2 weight | cov_conn | CN-MCI | +0.049 [-0.020, +0.112] | 1.6% | no | 224 | 0.943 | 0.302 |
| (b) top-230 by SIFT2 weight | cov_conn | CN-AD | +0.115 [+0.024, +0.184] | 15.6% | no | 224 | 0.943 | 0.302 |
| (b) top-230 by SIFT2 weight | cov_conn | MCI-AD | +0.064 [+0.030, +0.091] | 0.0% | no | 224 | 0.943 | 0.302 |
| (c) top-N_i by residual log weight | cov | CN-MCI | +0.155 [+0.091, +0.238] | 82.0% | yes | 210 | 0.916 | 0.545 |
| (c) top-N_i by residual log weight | cov | CN-AD | +0.318 [+0.247, +0.395] | 100.0% | yes | 210 | 0.916 | 0.545 |
| (c) top-N_i by residual log weight | cov | MCI-AD | +0.176 [+0.147, +0.203] | 97.8% | yes | 210 | 0.916 | 0.545 |
| (c) top-N_i by residual log weight | cov_conn | CN-MCI | +0.038 [-0.025, +0.115] | 1.4% | no | 210 | 0.916 | 0.545 |
| (c) top-N_i by residual log weight | cov_conn | CN-AD | +0.100 [+0.017, +0.187] | 13.6% | no | 210 | 0.916 | 0.545 |
| (c) top-N_i by residual log weight | cov_conn | MCI-AD | +0.058 [+0.023, +0.086] | 0.0% | no | 210 | 0.916 | 0.545 |

Per-split Δδ (EDR − comparator):

| Comparator | Level | Contrast | Median Δδ [2.5–97.5%] | Splits with Δδ > 0 |
|---|---|---|---|---|
| (a) top-N_i by SIFT2 weight | cov | CN-MCI | -0.069 [-0.128, -0.010] | 1.2% |
| (a) top-N_i by SIFT2 weight | cov | CN-AD | -0.056 [-0.123, +0.006] | 4.0% |
| (a) top-N_i by SIFT2 weight | cov | MCI-AD | +0.001 [-0.035, +0.031] | 52.2% |
| (a) top-N_i by SIFT2 weight | cov_conn | CN-MCI | -0.070 [-0.137, -0.004] | 1.6% |
| (a) top-N_i by SIFT2 weight | cov_conn | CN-AD | -0.095 [-0.171, -0.019] | 1.0% |
| (a) top-N_i by SIFT2 weight | cov_conn | MCI-AD | -0.030 [-0.067, +0.007] | 4.6% |
| (b) top-230 by SIFT2 weight | cov | CN-MCI | -0.016 [-0.086, +0.070] | 32.8% |
| (b) top-230 by SIFT2 weight | cov | CN-AD | -0.048 [-0.117, +0.047] | 14.2% |
| (b) top-230 by SIFT2 weight | cov | MCI-AD | -0.030 [-0.065, +0.009] | 6.0% |
| (b) top-230 by SIFT2 weight | cov_conn | CN-MCI | -0.059 [-0.133, +0.029] | 9.2% |
| (b) top-230 by SIFT2 weight | cov_conn | CN-AD | -0.119 [-0.201, -0.012] | 1.0% |
| (b) top-230 by SIFT2 weight | cov_conn | MCI-AD | -0.060 [-0.097, -0.016] | 0.0% |
| (c) top-N_i by residual log weight | cov | CN-MCI | -0.060 [-0.115, -0.007] | 1.4% |
| (c) top-N_i by residual log weight | cov | CN-AD | -0.069 [-0.130, -0.011] | 0.8% |
| (c) top-N_i by residual log weight | cov | MCI-AD | -0.019 [-0.052, +0.012] | 14.4% |
| (c) top-N_i by residual log weight | cov_conn | CN-MCI | -0.047 [-0.106, +0.009] | 5.2% |
| (c) top-N_i by residual log weight | cov_conn | CN-AD | -0.101 [-0.173, -0.032] | 0.0% |
| (c) top-N_i by residual log weight | cov_conn | MCI-AD | -0.052 [-0.091, -0.015] | 0.4% |

### Within site, least squares with HC3 (A1_within_site.csv; later − earlier)

| Quantity | Level | Unit | CN–MCI | CN–AD | MCI–AD |
|---|---|---|---|---|---|
| coverage EDR | cov | percentage points (later - earlier) | -0.38 [-1.36, +0.60] | -0.92 [-2.16, +0.31] | -0.54 [-1.99, +0.91] |
| coverage EDR | cov_conn | percentage points (later - earlier) | +0.43 [-0.32, +1.18] | +0.47 [-0.54, +1.49] | +0.04 [-0.96, +1.04] |
| coverage a_topN_weight | cov | percentage points (later - earlier) | -0.65 [-1.43, +0.13] | -1.68 [-2.71, -0.64] | -1.02 [-2.26, +0.21] |
| coverage a_topN_weight | cov_conn | percentage points (later - earlier) | +0.05 [-0.53, +0.63] | -0.47 [-1.29, +0.35] | -0.52 [-1.36, +0.32] |
| coverage b_fixedN_weight | cov | percentage points (later - earlier) | -0.01 [-0.54, +0.52] | -0.66 [-1.35, +0.03] | -0.65 [-1.43, +0.13] |
| coverage b_fixedN_weight | cov_conn | percentage points (later - earlier) | +0.22 [-0.25, +0.69] | -0.29 [-0.97, +0.40] | -0.50 [-1.19, +0.19] |
| coverage c_topN_residual | cov | percentage points (later - earlier) | -0.69 [-1.52, +0.14] | -1.00 [-2.04, +0.03] | -0.31 [-1.54, +0.91] |
| coverage c_topN_residual | cov_conn | percentage points (later - earlier) | -0.08 [-0.74, +0.59] | +0.03 [-0.87, +0.92] | +0.10 [-0.80, +1.00] |
| SMD EDR minus SMD a_topN_weight | cov | SD of CN (later - earlier) | +0.08 [-0.05, +0.20] | +0.21 [+0.06, +0.37] | +0.14 [-0.03, +0.30] |
| SMD EDR minus SMD a_topN_weight | cov_conn | SD of CN (later - earlier) | +0.08 [-0.05, +0.20] | +0.21 [+0.05, +0.37] | +0.13 [-0.03, +0.30] |
| SMD EDR minus SMD b_fixedN_weight | cov | SD of CN (later - earlier) | -0.07 [-0.25, +0.11] | +0.04 [-0.18, +0.26] | +0.12 [-0.12, +0.35] |
| SMD EDR minus SMD b_fixedN_weight | cov_conn | SD of CN (later - earlier) | +0.01 [-0.16, +0.19] | +0.20 [-0.02, +0.41] | +0.18 [-0.04, +0.41] |
| SMD EDR minus SMD c_topN_residual | cov | SD of CN (later - earlier) | +0.07 [-0.04, +0.19] | +0.03 [-0.12, +0.18] | -0.04 [-0.20, +0.12] |
| SMD EDR minus SMD c_topN_residual | cov_conn | SD of CN (later - earlier) | +0.10 [-0.01, +0.22] | +0.09 [-0.06, +0.24] | -0.01 [-0.17, +0.14] |

Notes on the tables (facts, no further inference):
- Variants (a) and (b) give the same 220-edge core: per-participant N_i and a fixed N of 230 select the same edges in more
  than half of the 671. Their coverage values differ, because the per-participant sets differ.
- The EDR row adjusted for density and total SIFT2 (−0.053 / −0.103 / −0.042) uses the pooled 193-edge core, the core of
  Phase 1 C2. S32 (−0.036 / −0.057 / −0.020) uses the 193-edge core recomputed in the primary sample (191 edges shared).
- The controls-only EDR medians (+0.095 / +0.248 / +0.157) differ from Phase 3's (+0.099 / +0.250 / +0.158) only in the
  random splits (different seed).

## What the frozen reading rule says
Decision rows: comparator (a), the top-N_i edges by SIFT2 weight, adjusted for age, sex and education
(A1_delta_difference.csv, role = decision; Δδ = δ(EDR core) − δ(comparator core), paired bootstrap 95% interval).
- CN–MCI: Δδ −0.076 [−0.161, +0.009]. The two cores' coverage differences cannot be told apart.
- CN–AD: Δδ −0.101 [−0.199, −0.005]. The strongest-edges core has the larger δ: its coverage is lower in AD than in CN by
  more than the exception core's (δ +0.262 against +0.161).
- MCI–AD: Δδ −0.040 [−0.146, +0.070]. The two cores' coverage differences cannot be told apart.
- In no contrast does the exception core show the larger coverage difference. The rule makes no disease-specificity claim
  for either core.
- Secondary rows use the same rule but carry no decision. All 15 have intervals that include 0: comparators (b) and (c),
  and the density- and weight-adjusted level of (a).
- The within-site paired difference is reported beside the decision and is not part of the rule. SMD(EDR) − SMD(a) at
  CN–AD is +0.21 [+0.06, +0.37]. Under this sign convention a positive value means the strongest-edges core's coverage is
  lower in AD by more, the same direction as the decision row.
