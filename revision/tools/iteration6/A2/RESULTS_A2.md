# RESULTS A2 — Core-coverage modelling

Post hoc analysis (requested in the internal review after the results were seen). Spec: T/iteration6/A2/SPEC_A2.md and
SPEC_A2.json, frozen 2026-11-18 05:42:25 UTC (FREEZE_it6.md line "A2 …"); run once on the real labels at 05:43 UTC
(about 40 s, 16 processes); the gate, code and input sha256 are in CH/iteration6/A2/results/RUN_RECORD.json.
Labels: ADNI diagnosis at the scan. Primary sample: ADNI-3 after quality control, CN 316, MCI 176, AD 97 (n = 589).
Outcome: coverage of the pooled 193-edge exception core, defined on the 671 participants not enrolled with SMC.
CH = /data/derivatives/recipe_v4/chains/act10m_r2.

The checks before the run are those of RESULTS_A1 (CH/iteration6/A1/repro/repro_checks.json). In addition, this code's
fractional-logit AME reproduces Phase 7's quasi-binomial AME of H6 (largest difference 1e-16).
No bootstrap or split fit failed: 0 of 2,000 × 4 AME fits, 0 of 5,000 × 3 mediation fits and 0 of 500 × 4 split fits.

Method notes for the write-up, from the spec:
- This is a cross-sectional decomposition, not a causal mediation analysis.
- Both mediators largely index tractography output. Summed SIFT2, not multiplied by μ, is close to the number of assigned
  streamlines; edge density is near saturation (about 0.89). Both enter the exception rule's bin means and SDs.
- The confounder model adds medial temporal volume, which is itself plausibly affected by diagnosis, so it is a
  conditional decomposition.

## Results
Sign conventions: AMEs, mediation effects and within-site estimates are later − earlier in percentage points of coverage
(negative = lower coverage in the later group). C2 Cliff's δ (expected-coverage null) is positive = lower in the later
group. Intervals: percentile 95% over group-stratified participant-bootstrap resamples (2,000 for the AMEs, 5,000 for the
mediation), unless stated otherwise.

### AMEs of diagnosis on coverage, percentage points, later − earlier (A2_beta_ame.csv; bootstrap B = 2,000)

| Model | Terms | Contrast | AME [95% bootstrap] | Delta-method SE | Failed fits | Reading (frozen rule) |
|---|---|---|---|---|---|---|
| beta | M0 without connectivity | CN-MCI | -0.66 [-1.51, +0.13] | 0.47 | 0 | no coverage difference shown |
| beta | M0 without connectivity | CN-AD | -1.44 [-2.63, -0.28] | 0.59 | 0 | lower coverage in the later group, accounted for by edge density and total SIFT2 in this model |
| beta | M0 without connectivity | MCI-AD | -0.79 [-2.10, +0.50] | 0.63 | 0 | no coverage difference shown |
| beta | M1 with connectivity | CN-MCI | +0.21 [-0.47, +0.86] | 0.34 | 0 | no coverage difference shown |
| beta | M1 with connectivity | CN-AD | +0.33 [-0.55, +1.19] | 0.43 | 0 | lower coverage in the later group, accounted for by edge density and total SIFT2 in this model |
| beta | M1 with connectivity | MCI-AD | +0.13 [-0.78, +1.05] | 0.44 | 0 | no coverage difference shown |
| fractional_logit | M0 without connectivity | CN-MCI | -0.69 [-1.65, +0.23] | 0.52 | 0 | no coverage difference shown |
| fractional_logit | M0 without connectivity | CN-AD | -1.61 [-2.93, -0.32] | 0.66 | 0 | lower coverage in the later group, accounted for by edge density and total SIFT2 in this model |
| fractional_logit | M0 without connectivity | MCI-AD | -0.92 [-2.40, +0.53] | 0.70 | 0 | no coverage difference shown |
| fractional_logit | M1 with connectivity | CN-MCI | +0.23 [-0.45, +0.89] | 0.35 | 0 | no coverage difference shown |
| fractional_logit | M1 with connectivity | CN-AD | +0.36 [-0.56, +1.24] | 0.44 | 0 | lower coverage in the later group, accounted for by edge density and total SIFT2 in this model |
| fractional_logit | M1 with connectivity | MCI-AD | +0.13 [-0.82, +1.05] | 0.45 | 0 | no coverage difference shown |

### Controls-only core, 500 splits (A2_beta_ame_controls_only.csv)

| Model | Terms | Contrast | Median AME [2.5–97.5% over splits] | Splits p < 0.05 | … and AME < 0 | Supported | Core size | Failed |
|---|---|---|---|---|---|---|---|---|
| beta | M0 without connectivity | CN-MCI | -1.00 [-1.46, -0.48] | 32.8% | 32.8% | no | 199 | 0 |
| beta | M0 without connectivity | CN-AD | -2.18 [-2.69, -1.67] | 99.8% | 99.8% | yes | 199 | 0 |
| beta | M0 without connectivity | MCI-AD | -1.18 [-1.39, -0.96] | 12.0% | 12.0% | no | 199 | 0 |
| beta | M1 with connectivity | CN-MCI | -0.02 [-0.43, +0.43] | 0.0% | 0.0% | no | 199 | 0 |
| beta | M1 with connectivity | CN-AD | -0.19 [-0.68, +0.34] | 0.0% | 0.0% | no | 199 | 0 |
| beta | M1 with connectivity | MCI-AD | -0.16 [-0.33, +0.02] | 0.0% | 0.0% | no | 199 | 0 |
| fractional_logit | M0 without connectivity | CN-MCI | -0.98 [-1.51, -0.42] | 23.8% | 23.8% | no | 199 | 0 |
| fractional_logit | M0 without connectivity | CN-AD | -2.24 [-2.79, -1.67] | 99.0% | 99.0% | yes | 199 | 0 |
| fractional_logit | M0 without connectivity | MCI-AD | -1.26 [-1.45, -1.05] | 2.2% | 2.2% | no | 199 | 0 |
| fractional_logit | M1 with connectivity | CN-MCI | +0.01 [-0.40, +0.46] | 0.0% | 0.0% | no | 199 | 0 |
| fractional_logit | M1 with connectivity | CN-AD | -0.13 [-0.62, +0.37] | 0.0% | 0.0% | no | 199 | 0 |
| fractional_logit | M1 with connectivity | MCI-AD | -0.15 [-0.30, +0.03] | 0.0% | 0.0% | no | 199 | 0 |

### Mediation (A2_mediation.csv; coverage share × 100 = percentage points for effects; bootstrap B = 5,000)


Variant: main

| Quantity (pp; proportion as a ratio) | CN→MCI | CN→AD | MCI→AD |
|---|---|---|---|
| TE | -0.63 [-1.48, +0.20] | -1.48 [-2.73, -0.31] | -0.85 [-2.22, +0.44] |
| NDE | +0.20 [-0.45, +0.85] | +0.33 [-0.52, +1.18] | +0.13 [-0.81, +1.04] |
| NIE_joint | -0.83 [-1.45, -0.25] | -1.81 [-2.75, -0.97] | -0.98 [-1.98, -0.03] |
| IE_density | -0.87 [-1.40, -0.33] | -1.87 [-2.80, -1.06] | -1.00 [-2.05, -0.04] |
| IE_sift2 | +0.04 [-0.12, +0.20] | +0.06 [-0.18, +0.33] | +0.02 [-0.08, +0.18] |
| TE_lin | -0.69 [-1.63, +0.22] | -1.62 [-2.96, -0.32] | -0.93 [-2.48, +0.56] |
| NDE_lin | +0.30 [-0.39, +1.00] | +0.52 [-0.41, +1.45] | +0.22 [-0.78, +1.16] |
| NIE_lin | -0.98 [-1.74, -0.28] | -2.14 [-3.23, -1.12] | -1.15 [-2.32, -0.04] |
| IE_density_lin | -1.09 [-1.79, -0.41] | -2.31 [-3.38, -1.30] | -1.22 [-2.45, -0.04] |
| IE_sift2_lin | +0.11 [-0.09, +0.31] | +0.18 [-0.15, +0.50] | +0.07 [-0.06, +0.27] |
| proportion_mediated_beta | not reported (TE interval includes 0) | +1.22 [+0.74, +3.87] | not reported (TE interval includes 0) |
| proportion_mediated_linear | not reported (TE interval includes 0) | +1.32 [+0.80, +3.87] | not reported (TE interval includes 0) |

Paths (a: mediator units per contrast; b: per mediator unit, linear = coverage share, beta = logit; b does not depend on the contrast):

| Path | CN→MCI | CN→AD | MCI→AD |
|---|---|---|---|
| a_density | -0.0095 [-0.0159, -0.0035] | -0.0201 [-0.0293, -0.0114] | -0.0106 [-0.0211, -0.0004] |
| a_sift2 | -0.0116 [-0.0175, -0.0061] | -0.0191 [-0.0278, -0.0105] | -0.0075 [-0.0172, +0.0023] |
| b_density_lin | +1.1505 [+0.9601, +1.2718] | +1.1505 [+0.9601, +1.2718] | +1.1505 [+0.9601, +1.2718] |
| b_sift2_lin | -0.0924 [-0.2628, +0.0723] | -0.0924 [-0.2628, +0.0723] | -0.0924 [-0.2628, +0.0723] |
| b_density_beta_logit | +6.1230 [+5.4661, +6.7804] | +6.1230 [+5.4661, +6.7804] | +6.1230 [+5.4661, +6.7804] |
| b_sift2_beta_logit | -0.2169 [-1.1916, +0.6169] | -0.2169 [-1.1916, +0.6169] | -0.2169 [-1.1916, +0.6169] |

Variant: confounders_eTIV_MTLratio_WMDice

| Quantity (pp; proportion as a ratio) | CN→MCI | CN→AD | MCI→AD |
|---|---|---|---|
| TE | -0.04 [-0.78, +0.74] | +0.21 [-1.00, +1.46] | +0.25 [-0.97, +1.47] |
| NDE | +0.11 [-0.54, +0.78] | +0.29 [-0.77, +1.33] | +0.18 [-0.83, +1.13] |
| NIE_joint | -0.15 [-0.57, +0.28] | -0.08 [-0.70, +0.73] | +0.07 [-0.57, +0.87] |
| IE_density | -0.24 [-0.64, +0.17] | -0.18 [-0.81, +0.62] | +0.05 [-0.62, +0.87] |
| IE_sift2 | +0.09 [-0.03, +0.24] | +0.11 [-0.03, +0.32] | +0.02 [-0.09, +0.17] |
| TE_lin | +0.05 [-0.73, +0.90] | +0.40 [-0.98, +1.92] | +0.34 [-1.09, +1.83] |
| NDE_lin | +0.22 [-0.46, +0.91] | +0.46 [-0.70, +1.59] | +0.25 [-0.89, +1.29] |
| NIE_lin | -0.16 [-0.68, +0.38] | -0.06 [-0.82, +1.02] | +0.10 [-0.69, +1.18] |
| IE_density_lin | -0.30 [-0.80, +0.22] | -0.23 [-0.98, +0.84] | +0.07 [-0.75, +1.17] |
| IE_sift2_lin | +0.14 [-0.01, +0.32] | +0.17 [-0.02, +0.44] | +0.03 [-0.13, +0.23] |
| proportion_mediated_beta | not reported (TE interval includes 0) | not reported (TE interval includes 0) | not reported (TE interval includes 0) |
| proportion_mediated_linear | not reported (TE interval includes 0) | not reported (TE interval includes 0) | not reported (TE interval includes 0) |

Paths (a: mediator units per contrast; b: per mediator unit, linear = coverage share, beta = logit; b does not depend on the contrast):

| Path | CN→MCI | CN→AD | MCI→AD |
|---|---|---|---|
| a_density | -0.0030 [-0.0085, +0.0022] | -0.0024 [-0.0109, +0.0077] | +0.0007 [-0.0081, +0.0111] |
| a_sift2 | -0.0078 [-0.0127, -0.0028] | -0.0095 [-0.0183, -0.0008] | -0.0018 [-0.0108, +0.0071] |
| b_density_lin | +0.9813 [+0.6772, +1.1501] | +0.9813 [+0.6772, +1.1501] | +0.9813 [+0.6772, +1.1501] |
| b_sift2_lin | -0.1755 [-0.3714, +0.0184] | -0.1755 [-0.3714, +0.0184] | -0.1755 [-0.3714, +0.0184] |
| b_density_beta_logit | +5.1411 [+4.0170, +5.8096] | +5.1411 [+4.0170, +5.8096] | +5.1411 [+4.0170, +5.8096] |
| b_sift2_beta_logit | -0.7427 [-1.8524, +0.2367] | -0.7427 [-1.8524, +0.2367] | -0.7427 [-1.8524, +0.2367] |

Variant: mediator_mu_x_total_SIFT2

| Quantity (pp; proportion as a ratio) | CN→MCI | CN→AD | MCI→AD |
|---|---|---|---|
| TE | -0.63 [-1.48, +0.20] | -1.47 [-2.71, -0.30] | -0.84 [-2.20, +0.42] |
| NDE | +0.26 [-0.38, +0.92] | +0.55 [-0.27, +1.38] | +0.30 [-0.59, +1.18] |
| NIE_joint | -0.90 [-1.46, -0.34] | -2.03 [-2.91, -1.19] | -1.14 [-2.14, -0.19] |
| IE_density | -0.86 [-1.41, -0.32] | -1.83 [-2.68, -1.03] | -0.98 [-1.97, -0.04] |
| IE_sift2 | -0.04 [-0.15, +0.04] | -0.19 [-0.39, -0.05] | -0.15 [-0.36, -0.02] |
| TE_lin | -0.69 [-1.63, +0.22] | -1.62 [-2.96, -0.32] | -0.93 [-2.48, +0.56] |
| NDE_lin | +0.40 [-0.30, +1.10] | +0.78 [-0.14, +1.67] | +0.38 [-0.58, +1.30] |
| NIE_lin | -1.09 [-1.80, -0.41] | -2.40 [-3.46, -1.39] | -1.31 [-2.48, -0.16] |
| IE_density_lin | -1.05 [-1.75, -0.38] | -2.23 [-3.25, -1.25] | -1.18 [-2.34, -0.04] |
| IE_sift2_lin | -0.04 [-0.15, +0.04] | -0.17 [-0.43, +0.01] | -0.13 [-0.38, +0.01] |
| proportion_mediated_beta | not reported (TE interval includes 0) | +1.38 [+0.86, +4.49] | not reported (TE interval includes 0) |
| proportion_mediated_linear | not reported (TE interval includes 0) | +1.48 [+0.92, +4.60] | not reported (TE interval includes 0) |

Paths (a: mediator units per contrast; b: per mediator unit, linear = coverage share, beta = logit; b does not depend on the contrast):

| Path | CN→MCI | CN→AD | MCI→AD |
|---|---|---|---|
| a_density | -0.0095 [-0.0159, -0.0035] | -0.0201 [-0.0293, -0.0114] | -0.0106 [-0.0211, -0.0004] |
| a_sift2 | -0.0138 [-0.0405, +0.0122] | -0.0658 [-0.0984, -0.0332] | -0.0520 [-0.0886, -0.0157] |
| b_density_lin | +1.1098 [+0.8924, +1.2406] | +1.1098 [+0.8924, +1.2406] | +1.1098 [+0.8924, +1.2406] |
| b_sift2_lin | +0.0259 [-0.0019, +0.0608] | +0.0259 [-0.0019, +0.0608] | +0.0259 [-0.0019, +0.0608] |
| b_density_beta_logit | +6.0297 [+5.1802, +6.6697] | +6.0297 [+5.1802, +6.6697] | +6.0297 [+5.1802, +6.6697] |
| b_sift2_beta_logit | +0.1949 [+0.0537, +0.3618] | +0.1949 [+0.0537, +0.3618] | +0.1949 [+0.0537, +0.3618] |

### Mediation reading (A2_mediation_reading.csv)

| variant | contrast | TE_call | NDE_call | NIE_joint_call | IE_density_call | IE_sift2_call | agree_beta_linear_TE | agree_beta_linear_NDE | agree_beta_linear_NIE_joint | proportion_mediated_reported |
|---|---|---|---|---|---|---|---|---|---|---|
| main | CN-MCI | includes 0 | includes 0 | below 0 | below 0 | includes 0 | True | True | True | False |
| main | CN-AD | below 0 | includes 0 | below 0 | below 0 | includes 0 | True | True | True | True |
| main | MCI-AD | includes 0 | includes 0 | below 0 | below 0 | includes 0 | True | True | True | False |
| confounders_eTIV_MTLratio_WMDice | CN-MCI | includes 0 | includes 0 | includes 0 | includes 0 | includes 0 | False | True | True | False |
| confounders_eTIV_MTLratio_WMDice | CN-AD | includes 0 | includes 0 | includes 0 | includes 0 | includes 0 | True | True | True | False |
| confounders_eTIV_MTLratio_WMDice | MCI-AD | includes 0 | includes 0 | includes 0 | includes 0 | includes 0 | True | True | True | False |
| mediator_mu_x_total_SIFT2 | CN-MCI | includes 0 | includes 0 | below 0 | below 0 | includes 0 | True | True | True | False |
| mediator_mu_x_total_SIFT2 | CN-AD | below 0 | includes 0 | below 0 | below 0 | below 0 | True | True | True | True |
| mediator_mu_x_total_SIFT2 | MCI-AD | includes 0 | includes 0 | below 0 | below 0 | below 0 | True | True | True | False |

### Expected-coverage null (A2_expected_coverage_null.csv; C2 δ positive = lower in the later group)

| Core | Quantity | Contrast | Mean, earlier group | Mean, later group | δ |
|---|---|---|---|---|---|
| pooled 193 | observed | CN-MCI | 0.8181 | 0.8103 | +0.059; p 0.283, q 0.283 |
| pooled 193 | observed | CN-AD | 0.8181 | 0.7994 | +0.161; p 0.019, q 0.056 |
| pooled 193 | observed | MCI-AD | 0.8103 | 0.7994 | +0.102; p 0.167, q 0.251 |
| pooled 193 | expected_bins | CN-MCI | 0.0242 | 0.0239 | +0.114; p 0.032, q 0.096 |
| pooled 193 | expected_bins | CN-AD | 0.0242 | 0.0239 | +0.064; p 0.336, q 0.504 |
| pooled 193 | expected_bins | MCI-AD | 0.0239 | 0.0239 | -0.047; p 0.529, q 0.529 |
| pooled 193 | observed_minus_expected_bins | CN-MCI | 0.7940 | 0.7864 | +0.057; p 0.294, q 0.294 |
| pooled 193 | observed_minus_expected_bins | CN-AD | 0.7940 | 0.7755 | +0.162; p 0.018, q 0.055 |
| pooled 193 | observed_minus_expected_bins | MCI-AD | 0.7864 | 0.7755 | +0.103; p 0.163, q 0.244 |
| pooled 193 | expected_bins_x_decile | CN-MCI | 0.2438 | 0.2406 | +0.124; p 0.020, q 0.059 |
| pooled 193 | expected_bins_x_decile | CN-AD | 0.2438 | 0.2407 | +0.060; p 0.372, q 0.434 |
| pooled 193 | expected_bins_x_decile | MCI-AD | 0.2406 | 0.2407 | -0.058; p 0.434, q 0.434 |
| pooled 193 | observed_minus_expected_bins_x_decile | CN-MCI | 0.5743 | 0.5697 | +0.039; p 0.473, q 0.473 |
| pooled 193 | observed_minus_expected_bins_x_decile | CN-AD | 0.5743 | 0.5587 | +0.174; p 0.012, q 0.035 |
| pooled 193 | observed_minus_expected_bins_x_decile | MCI-AD | 0.5697 | 0.5587 | +0.134; p 0.071, q 0.106 |
| controls-only | observed | CN-MCI | 0.8098 | 0.7966 | +0.099 [+0.035, +0.162]; p<0.05 in 22.4%; supported no |
| controls-only | observed | CN-AD | 0.8098 | 0.7804 | +0.250 [+0.181, +0.316]; p<0.05 in 99.6%; supported yes |
| controls-only | observed | MCI-AD | 0.7966 | 0.7804 | +0.157 [+0.131, +0.183]; p<0.05 in 84.4%; supported yes |
| controls-only | expected_bins | CN-MCI | 0.0241 | 0.0238 | +0.121 [+0.053, +0.190]; p<0.05 in 45.4%; supported no |
| controls-only | expected_bins | CN-AD | 0.0241 | 0.0238 | +0.073 [+0.005, +0.142]; p<0.05 in 2.0%; supported no |
| controls-only | expected_bins | MCI-AD | 0.0238 | 0.0238 | -0.042 [-0.054, -0.031]; p<0.05 in 0.0%; supported no |
| controls-only | observed_minus_expected_bins | CN-MCI | 0.7858 | 0.7728 | +0.097 [+0.033, +0.161]; p<0.05 in 21.0%; supported no |
| controls-only | observed_minus_expected_bins | CN-AD | 0.7858 | 0.7566 | +0.251 [+0.182, +0.318]; p<0.05 in 99.6%; supported yes |
| controls-only | observed_minus_expected_bins | MCI-AD | 0.7728 | 0.7566 | +0.160 [+0.133, +0.187]; p<0.05 in 87.6%; supported yes |
| controls-only | expected_bins_x_decile | CN-MCI | 0.2434 | 0.2398 | +0.131 [+0.065, +0.202]; p<0.05 in 59.0%; supported yes |
| controls-only | expected_bins_x_decile | CN-AD | 0.2434 | 0.2396 | +0.075 [+0.014, +0.140]; p<0.05 in 1.2%; supported no |
| controls-only | expected_bins_x_decile | MCI-AD | 0.2398 | 0.2396 | -0.053 [-0.066, -0.038]; p<0.05 in 0.0%; supported no |
| controls-only | observed_minus_expected_bins_x_decile | CN-MCI | 0.5665 | 0.5569 | +0.083 [+0.016, +0.141]; p<0.05 in 9.6%; supported no |
| controls-only | observed_minus_expected_bins_x_decile | CN-AD | 0.5665 | 0.5408 | +0.271 [+0.196, +0.337]; p<0.05 in 100.0%; supported yes |
| controls-only | observed_minus_expected_bins_x_decile | MCI-AD | 0.5569 | 0.5408 | +0.191 [+0.159, +0.219]; p<0.05 in 100.0%; supported yes |

### Expected-coverage reading (A2_expected_coverage_reading.csv)

| contrast | null | reading |
|---|---|---|
| CN-MCI | bins (primary) | no coverage difference supported in this contrast; nothing to decompose |
| CN-MCI | bins x weight decile (alternative) | no coverage difference supported in this contrast; nothing to decompose |
| CN-AD | bins (primary) | the difference lies in which edges carry the exceptions, not in how many exceptions the length bins hold |
| CN-AD | bins x weight decile (alternative) | the difference lies in which edges carry the exceptions, not in how many exceptions the length bins hold |
| MCI-AD | bins (primary) | the difference lies in which edges carry the exceptions, not in how many exceptions the length bins hold |
| MCI-AD | bins x weight decile (alternative) | the difference lies in which edges carry the exceptions, not in how many exceptions the length bins hold |

### Within site (A2_within_site.csv; percentage points, later − earlier, HC3 95%)

| Level | CN–MCI | CN–AD | MCI–AD |
|---|---|---|---|
| cov | -0.38 [-1.36, +0.60]; p 0.443 | -0.92 [-2.16, +0.31]; p 0.143 | -0.54 [-1.99, +0.91]; p 0.467 |
| cov_conn | +0.43 [-0.32, +1.18]; p 0.262 | +0.47 [-0.54, +1.49]; p 0.362 | +0.04 [-0.96, +1.04]; p 0.934 |

Notes on the tables (facts, no further inference):
- In the AME table the reading column is per contrast, from M0 and M1 together, so both rows of a contrast carry the same
  text.
- Under the bins null the expected coverage is about 2.4%, close to each participant's overall exception rate. Observed −
  expected is therefore close to the observed coverage.
- The within-site rows are, by design, the same model as Phase 7's H6 and give the same numbers: CN–AD −0.92 [−2.16, +0.31]
  and, with density and total weight, +0.47 [−0.54, +1.49].
- The proportion mediated exceeds 1 where the direct effect has the opposite sign to the total effect.

## What the frozen reading rules say
Beta regression (main), with M0 = no connectivity terms and M1 = with edge density and log total SIFT2:
- CN–MCI: no coverage difference shown. M0 AME −0.66 [−1.51, +0.13] percentage points (pp).
- CN–AD: lower coverage in AD, accounted for by edge density and total SIFT2 in this model. M0 −1.44 [−2.63, −0.28] pp;
  M1 +0.33 [−0.55, +1.19] pp.
- MCI–AD: no coverage difference shown. M0 −0.79 [−2.10, +0.50] pp.

Robustness rows:
- Fractional logit: the same call in every contrast. CN–AD M0 −1.61 [−2.93, −0.32] pp, M1 +0.36 [−0.56, +1.24] pp.
- Controls-only core (500 splits, Phase 3's rule):
  - CN–AD M0 is supported (p < 0.05 in 99.8% of splits, median −2.18 pp) and M1 is not (0%). This agrees with the main call.
  - CN–MCI (32.8%) and MCI–AD (12.0%) are not supported, which agrees with "no coverage difference shown".
  - No discrepancy with the main call.

Mediation (main model; beta g-computation; percentage points):
- CN→AD. The total effect −1.48 [−2.73, −0.31] is below 0. The direct effect +0.33 [−0.52, +1.18] includes 0. The joint
  indirect effect through edge density and log total SIFT2, −1.81 [−2.75, −0.97], is below 0. Through density alone it is
  −1.87 [−2.80, −1.06]; through log total SIFT2 alone +0.06 [−0.18, +0.33], which includes 0. The proportion mediated is
  reported because the total-effect interval excludes 0: 1.22 [0.74, 3.87].
- CN→MCI. Total effect −0.63 [−1.48, +0.20], which includes 0, so the proportion mediated is not reported. Direct effect
  +0.20 [−0.45, +0.85] includes 0. Joint indirect effect −0.83 [−1.45, −0.25] is below 0, through density.
- MCI→AD. Total effect −0.85 [−2.22, +0.44] includes 0 (not reported). Direct effect +0.13 [−0.81, +1.04] includes 0.
  Joint indirect effect −0.98 [−1.98, −0.03] is below 0, through density.
- Beta and linear versions agree (same sign, same interval call) on the total, direct and joint indirect effects in all
  three contrasts.

Mediation sensitivity models:
- Confounder model (adding eTIV, MTL volume ratio and WM Dice): every total, direct and indirect interval includes 0 in
  every contrast, and no proportion mediated is reported. Beta and linear disagree on one point: the sign of the CN→MCI
  total-effect point estimate (−0.04 against +0.05). Both intervals include 0.
- Mediator μ × total SIFT2: the same calls as the main model for the total, direct and joint indirect effects. The
  indirect effect through log(μ × total SIFT2) alone is below 0 for CN→AD (−0.19 [−0.39, −0.05]) and MCI→AD
  (−0.15 [−0.36, −0.02]); the main model's log total SIFT2 path includes 0. CN→AD proportion mediated: 1.38 [0.86, 4.49].
- Wording for all of this, per the spec: a cross-sectional decomposition; the mediators largely index tractography output;
  no causal language.

Expected-coverage null (controls-only core, 500 splits; primary strata = the rule's own length bins):
- CN–MCI: no coverage difference supported in this contrast (observed: p < 0.05 in 22.4% of splits), so there is nothing
  to decompose.
- CN–AD: the difference lies in which edges carry the exceptions, not in how many exceptions the length bins hold.
  - Observed: supported (99.6%).
  - Observed − expected: supported (99.6%).
  - Expected: not supported (2.0%).
- MCI–AD: the same reading. Observed 84.4%, observed − expected 87.6%, expected 0.0%.
- The alternative strata (length bin × weight decile) give the same readings. Here the expected coverage is supported for
  CN–MCI (59.0% of splits), but that contrast has no supported observed difference.
- Context, not part of the rule: Phase 1's primary C2 test of MCI–AD coverage does not reach q < 0.05 (q = 0.251; this
  file, pooled-core rows).
