# Results A4 — equivalence of the short-minus-long difference (TOST) and the equivalence bounds of the length slopes

Post hoc analysis (requested after the results were seen; the ±0.05 margin was chosen after the 95% intervals were known). Specification: `tools/iteration6/A4/SPEC_A4.md` (frozen). Labels: diagnosis at the scan. Each row's 90% interval comes from the same 2,000 bootstrap resamples as its published 95% interval (the engines re-run with their seeds).

Checks: 240 of 240 stored 95% intervals reproduced exactly from the saved draws (`a4_summary.json`); the result files of the recomputation are byte-identical to the published run's (`recompute_run/check95.json`, and `recompute_check95/check95.json` before the freeze).

Definitions: 90% interval = 5th–95th percentile of the draws; bound = max(|lower|, |upper|) of the 90% interval, the smallest margin at which TOST passes; TOST at ±0.05 passes when the 90% interval lies inside (−0.05, +0.05). Positive difference = larger effects on short-range edges.

## What the reading rules say (SPEC_A4 R1–R7)

- **R1–R2, Table 3 (primary, all edges):** equivalent within ±0.05 in all three contrasts; joint bound 0.038 (largest in MCI–AD).
- **R2, all edges:** all three contrasts within ±0.05 in 6 of 9 conditions; not shown for C5 + MTL volume + WMH (joint bound 0.064, MCI–AD); C7 amyloid-defined groups (joint bound 0.080, MCI–AD); C8 Siemens only (joint bound 0.062, MCI–AD).
- **R2, exception edges:** all three contrasts within ±0.05 in 0 of 9 conditions; not shown for C0 pooled (joint bound 0.140, CN–AD); C1 ADNI-3, unadjusted (joint bound 0.122, CN–AD); C2 primary (joint bound 0.110, CN–AD); C3 + vendor ComBat (joint bound 0.107, CN–AD); C4 propensity-matched (joint bound 0.120, CN–AD); C5 + MTL volume + WMH (joint bound 0.074, MCI–AD); C6 consistent edges (joint bound 0.110, CN–AD); C7 amyloid-defined groups (joint bound 0.148, CN–MCI); C8 Siemens only (joint bound 0.091, CN–AD).
- **R1, single rows (across site):** 24 of 54 canonical rows within ±0.05; equivalence not shown for C0 pooled exception CN–MCI (bound 0.060); C0 pooled exception CN–AD (bound 0.140); C0 pooled exception MCI–AD (bound 0.114); C1 ADNI-3, unadjusted exception CN–MCI (bound 0.061); C1 ADNI-3, unadjusted exception CN–AD (bound 0.122); C1 ADNI-3, unadjusted exception MCI–AD (bound 0.107); C2 primary exception CN–MCI (bound 0.056); C2 primary exception CN–AD (bound 0.110); C2 primary exception MCI–AD (bound 0.096); C3 + vendor ComBat exception CN–MCI (bound 0.065); C3 + vendor ComBat exception CN–AD (bound 0.107); C3 + vendor ComBat exception MCI–AD (bound 0.075); C4 propensity-matched exception CN–AD (bound 0.120); C4 propensity-matched exception MCI–AD (bound 0.066); C5 + MTL volume + WMH all CN–AD (bound 0.055); C5 + MTL volume + WMH all MCI–AD (bound 0.064); C5 + MTL volume + WMH exception CN–AD (bound 0.053); C5 + MTL volume + WMH exception MCI–AD (bound 0.074); C6 consistent edges exception CN–MCI (bound 0.056); C6 consistent edges exception CN–AD (bound 0.110); C6 consistent edges exception MCI–AD (bound 0.096); C7 amyloid-defined groups all CN–MCI (bound 0.073); C7 amyloid-defined groups all MCI–AD (bound 0.080); C7 amyloid-defined groups exception CN–MCI (bound 0.148); C7 amyloid-defined groups exception CN–AD (bound 0.126); C7 amyloid-defined groups exception MCI–AD (bound 0.074); C8 Siemens only all MCI–AD (bound 0.062); C8 Siemens only exception CN–MCI (bound 0.062); C8 Siemens only exception CN–AD (bound 0.091); C8 Siemens only exception MCI–AD (bound 0.068).
- **R3:** Phase 1's own draws of the C0 and C2 all-edge rows agree with the canonical rows on R1 in 6 of 6 rows.
- **R4:** slopes are given bounds only (tables above); no margin and no pass or fail.
- **R5:** the sign-aligned statistic differs from the |δ| version on R1 in 2 of 54 canonical across-site rows; the main statement is unchanged by it.
- **R6, within site (site fixed effects):** exception edges: not shown in all three (joint bound 0.097); all edges: not shown in all three (joint bound 0.059).
- **R7:** mean |δ| is biased upward and not smooth near zero (hence the signed check); the masking of opposite-signed cells inside one mean is not addressed by either version.

## All edges (Table 3 = C2; Supplementary Table S29): short minus long, mean |δ|

| Condition | Contrast | n | Draw | Difference [95% CI] | 90% CI | Bound | Within ±0.05 |
|---|---|---|---|---|---|---|---|
| C0 pooled | CN–MCI | 324/186 | Phase 2 draw | +0.002 [−0.020, +0.027] | [−0.016, +0.024] | 0.024 | yes |
| C0 pooled | CN–AD | 324/146 | Phase 2 draw | −0.018 [−0.037, +0.002] | [−0.034, −0.001] | 0.034 | yes |
| C0 pooled | MCI–AD | 186/146 | Phase 2 draw | −0.018 [−0.045, +0.009] | [−0.041, +0.004] | 0.041 | yes |
| C1 ADNI-3, unadjusted | CN–MCI | 316/176 | Phase 1 draw | +0.003 [−0.019, +0.027] | [−0.016, +0.024] | 0.024 | yes |
| C1 ADNI-3, unadjusted | CN–AD | 316/97 | Phase 1 draw | −0.009 [−0.033, +0.018] | [−0.030, +0.014] | 0.030 | yes |
| C1 ADNI-3, unadjusted | MCI–AD | 176/97 | Phase 1 draw | −0.010 [−0.041, +0.022] | [−0.036, +0.017] | 0.036 | yes |
| C2 primary | CN–MCI | 316/176 | Phase 2 draw | +0.002 [−0.022, +0.028] | [−0.018, +0.024] | 0.024 | yes |
| C2 primary | CN–AD | 316/97 | Phase 2 draw | −0.007 [−0.034, +0.023] | [−0.029, +0.018] | 0.029 | yes |
| C2 primary | MCI–AD | 176/97 | Phase 2 draw | −0.009 [−0.042, +0.026] | [−0.038, +0.022] | 0.038 | yes |
| C3 + vendor ComBat | CN–MCI | 316/176 | Phase 1 draw | −0.012 [−0.040, +0.017] | [−0.035, +0.014] | 0.035 | yes |
| C3 + vendor ComBat | CN–AD | 316/97 | Phase 1 draw | −0.017 [−0.047, +0.015] | [−0.041, +0.010] | 0.041 | yes |
| C3 + vendor ComBat | MCI–AD | 176/97 | Phase 1 draw | +0.000 [−0.035, +0.039] | [−0.029, +0.033] | 0.033 | yes |
| C4 propensity-matched | CN–MCI | 168/168 | Phase 1 draw | +0.001 [−0.027, +0.027] | [−0.022, +0.023] | 0.023 | yes |
| C4 propensity-matched | CN–AD | 154/77 | Phase 1 draw | −0.005 [−0.035, +0.026] | [−0.031, +0.021] | 0.031 | yes |
| C4 propensity-matched | MCI–AD | 142/71 | Phase 1 draw | +0.002 [−0.029, +0.037] | [−0.025, +0.031] | 0.031 | yes |
| C5 + MTL volume + WMH | CN–MCI | 305/173 | Phase 1 draw | +0.003 [−0.024, +0.028] | [−0.020, +0.025] | 0.025 | yes |
| C5 + MTL volume + WMH | CN–AD | 305/94 | Phase 1 draw | −0.031 [−0.060, +0.001] | [−0.055, −0.005] | 0.055 | not shown |
| C5 + MTL volume + WMH | MCI–AD | 173/94 | Phase 1 draw | −0.036 [−0.070, +0.000] | [−0.064, −0.005] | 0.064 | not shown |
| C6 consistent edges | CN–MCI | 316/176 | Phase 1 draw | +0.001 [−0.024, +0.026] | [−0.019, +0.023] | 0.023 | yes |
| C6 consistent edges | CN–AD | 316/97 | Phase 1 draw | −0.005 [−0.034, +0.027] | [−0.029, +0.021] | 0.029 | yes |
| C6 consistent edges | MCI–AD | 176/97 | Phase 1 draw | −0.007 [−0.041, +0.031] | [−0.037, +0.024] | 0.037 | yes |
| C7 amyloid-defined groups | CN–MCI | 146/39 | Phase 1 draw | −0.036 [−0.082, +0.024] | [−0.073, +0.017] | 0.073 | not shown |
| C7 amyloid-defined groups | CN–AD | 146/48 | Phase 1 draw | −0.012 [−0.053, +0.040] | [−0.045, +0.034] | 0.045 | yes |
| C7 amyloid-defined groups | MCI–AD | 39/48 | Phase 1 draw | +0.028 [−0.037, +0.090] | [−0.024, +0.080] | 0.080 | not shown |
| C8 Siemens only | CN–MCI | 205/117 | Phase 1 draw | −0.005 [−0.038, +0.031] | [−0.033, +0.025] | 0.033 | yes |
| C8 Siemens only | CN–AD | 205/56 | Phase 1 draw | +0.004 [−0.032, +0.040] | [−0.026, +0.034] | 0.034 | yes |
| C8 Siemens only | MCI–AD | 117/56 | Phase 1 draw | +0.023 [−0.022, +0.070] | [−0.014, +0.062] | 0.062 | not shown |
| C2 + site fixed effects (within site) | CN–MCI | 316/176 | Phase 2 draw | −0.009 [−0.039, +0.023] | [−0.034, +0.019] | 0.034 | yes |
| C2 + site fixed effects (within site) | CN–AD | 316/97 | Phase 2 draw | +0.008 [−0.022, +0.041] | [−0.018, +0.035] | 0.035 | yes |
| C2 + site fixed effects (within site) | MCI–AD | 176/97 | Phase 2 draw | +0.029 [−0.013, +0.065] | [−0.006, +0.059] | 0.059 | not shown |

Source: `/data/derivatives/recipe_v4/chains/act10m_r2/iteration6/A4/tables_run/a4_short_long.csv`, columns estimate, lo95, hi95, lo90, hi90, bound, tost_005 (rows canonical = True, edges = all).

## Exception edges (Supplementary Table S29): short minus long, mean |δ|

| Condition | Contrast | n | Draw | Difference [95% CI] | 90% CI | Bound | Within ±0.05 |
|---|---|---|---|---|---|---|---|
| C0 pooled | CN–MCI | 324/186 | Phase 1 draw | −0.031 [−0.065, +0.008] | [−0.060, +0.001] | 0.060 | not shown |
| C0 pooled | CN–AD | 324/146 | Phase 1 draw | −0.111 [−0.145, −0.074] | [−0.140, −0.080] | 0.140 | not shown |
| C0 pooled | MCI–AD | 186/146 | Phase 1 draw | −0.083 [−0.122, −0.037] | [−0.114, −0.043] | 0.114 | not shown |
| C1 ADNI-3, unadjusted | CN–MCI | 316/176 | Phase 1 draw | −0.032 [−0.068, +0.006] | [−0.061, +0.000] | 0.061 | not shown |
| C1 ADNI-3, unadjusted | CN–AD | 316/97 | Phase 1 draw | −0.087 [−0.129, −0.045] | [−0.122, −0.053] | 0.122 | not shown |
| C1 ADNI-3, unadjusted | MCI–AD | 176/97 | Phase 1 draw | −0.065 [−0.115, −0.012] | [−0.107, −0.020] | 0.107 | not shown |
| C2 primary | CN–MCI | 316/176 | Phase 1 draw | −0.026 [−0.063, +0.014] | [−0.056, +0.007] | 0.056 | not shown |
| C2 primary | CN–AD | 316/97 | Phase 1 draw | −0.071 [−0.118, −0.029] | [−0.110, −0.037] | 0.110 | not shown |
| C2 primary | MCI–AD | 176/97 | Phase 1 draw | −0.057 [−0.104, −0.003] | [−0.096, −0.011] | 0.096 | not shown |
| C3 + vendor ComBat | CN–MCI | 316/176 | Phase 1 draw | −0.032 [−0.072, +0.007] | [−0.065, +0.001] | 0.065 | not shown |
| C3 + vendor ComBat | CN–AD | 316/97 | Phase 1 draw | −0.068 [−0.115, −0.025] | [−0.107, −0.030] | 0.107 | not shown |
| C3 + vendor ComBat | MCI–AD | 176/97 | Phase 1 draw | −0.036 [−0.083, +0.014] | [−0.075, +0.008] | 0.075 | not shown |
| C4 propensity-matched | CN–MCI | 168/168 | Phase 1 draw | −0.019 [−0.057, +0.021] | [−0.049, +0.015] | 0.049 | yes |
| C4 propensity-matched | CN–AD | 154/77 | Phase 1 draw | −0.080 [−0.127, −0.028] | [−0.120, −0.035] | 0.120 | not shown |
| C4 propensity-matched | MCI–AD | 142/71 | Phase 1 draw | −0.032 [−0.075, +0.031] | [−0.066, +0.022] | 0.066 | not shown |
| C5 + MTL volume + WMH | CN–MCI | 305/173 | Phase 1 draw | +0.009 [−0.028, +0.047] | [−0.022, +0.041] | 0.041 | yes |
| C5 + MTL volume + WMH | CN–AD | 305/94 | Phase 1 draw | −0.016 [−0.059, +0.030] | [−0.053, +0.024] | 0.053 | not shown |
| C5 + MTL volume + WMH | MCI–AD | 173/94 | Phase 1 draw | −0.029 [−0.083, +0.023] | [−0.074, +0.014] | 0.074 | not shown |
| C6 consistent edges | CN–MCI | 316/176 | Phase 1 draw | −0.026 [−0.063, +0.014] | [−0.056, +0.007] | 0.056 | not shown |
| C6 consistent edges | CN–AD | 316/97 | Phase 1 draw | −0.071 [−0.118, −0.029] | [−0.110, −0.037] | 0.110 | not shown |
| C6 consistent edges | MCI–AD | 176/97 | Phase 1 draw | −0.057 [−0.104, −0.003] | [−0.096, −0.011] | 0.096 | not shown |
| C7 amyloid-defined groups | CN–MCI | 146/39 | Phase 1 draw | −0.099 [−0.160, −0.004] | [−0.148, −0.017] | 0.148 | not shown |
| C7 amyloid-defined groups | CN–AD | 146/48 | Phase 1 draw | −0.076 [−0.136, −0.010] | [−0.126, −0.021] | 0.126 | not shown |
| C7 amyloid-defined groups | MCI–AD | 39/48 | Phase 1 draw | −0.007 [−0.082, +0.084] | [−0.074, +0.069] | 0.074 | not shown |
| C8 Siemens only | CN–MCI | 205/117 | Phase 1 draw | −0.025 [−0.070, +0.025] | [−0.062, +0.016] | 0.062 | not shown |
| C8 Siemens only | CN–AD | 205/56 | Phase 1 draw | −0.047 [−0.100, +0.008] | [−0.091, −0.003] | 0.091 | not shown |
| C8 Siemens only | MCI–AD | 117/56 | Phase 1 draw | −0.024 [−0.079, +0.035] | [−0.068, +0.027] | 0.068 | not shown |
| C2 + site fixed effects (within site) | CN–MCI | 316/176 | Phase 1 draw | −0.050 [−0.089, −0.009] | [−0.082, −0.016] | 0.082 | not shown |
| C2 + site fixed effects (within site) | CN–AD | 316/97 | Phase 1 draw | −0.060 [−0.105, −0.016] | [−0.097, −0.023] | 0.097 | not shown |
| C2 + site fixed effects (within site) | MCI–AD | 176/97 | Phase 1 draw | −0.012 [−0.058, +0.036] | [−0.051, +0.029] | 0.051 | not shown |

Source: `/data/derivatives/recipe_v4/chains/act10m_r2/iteration6/A4/tables_run/a4_short_long.csv`, columns estimate, lo95, hi95, lo90, hi90, bound, tost_005 (rows canonical = True, edges = exception).

## Equivalent in all three contrasts (intersection–union, each TOST at α = 0.05, no multiplicity correction)

| Condition | Edges | Draw | All three within ±0.05 | Joint bound (largest) | Signed: all three | Signed joint bound |
|---|---|---|---|---|---|---|
| C0 pooled | exception | Phase 1 draw | no | 0.140 (CN–AD) | no | 0.140 |
| C1 ADNI-3, unadjusted | all | Phase 1 draw | yes | 0.036 (MCI–AD) | yes | 0.036 |
| C1 ADNI-3, unadjusted | exception | Phase 1 draw | no | 0.122 (CN–AD) | no | 0.126 |
| C2 primary | exception | Phase 1 draw | no | 0.110 (CN–AD) | no | 0.115 |
| C3 + vendor ComBat | all | Phase 1 draw | yes | 0.041 (CN–AD) | yes | 0.043 |
| C3 + vendor ComBat | exception | Phase 1 draw | no | 0.107 (CN–AD) | no | 0.111 |
| C4 propensity-matched | all | Phase 1 draw | yes | 0.031 (MCI–AD) | yes | 0.033 |
| C4 propensity-matched | exception | Phase 1 draw | no | 0.120 (CN–AD) | no | 0.134 |
| C5 + MTL volume + WMH | all | Phase 1 draw | no | 0.064 (MCI–AD) | no | 0.066 |
| C5 + MTL volume + WMH | exception | Phase 1 draw | no | 0.074 (MCI–AD) | no | 0.079 |
| C6 consistent edges | all | Phase 1 draw | yes | 0.037 (MCI–AD) | yes | 0.038 |
| C6 consistent edges | exception | Phase 1 draw | no | 0.110 (CN–AD) | no | 0.115 |
| C7 amyloid-defined groups | all | Phase 1 draw | no | 0.080 (MCI–AD) | no | 0.089 |
| C7 amyloid-defined groups | exception | Phase 1 draw | no | 0.148 (CN–MCI) | no | 0.188 |
| C8 Siemens only | all | Phase 1 draw | no | 0.062 (MCI–AD) | no | 0.063 |
| C8 Siemens only | exception | Phase 1 draw | no | 0.091 (CN–AD) | no | 0.095 |
| C2 + site fixed effects (within site) | exception | Phase 1 draw | no | 0.097 (CN–AD) | no | 0.105 |
| C0 pooled | all | Phase 2 draw | yes | 0.041 (MCI–AD) | yes | 0.041 |
| C2 primary | all | Phase 2 draw | yes | 0.038 (MCI–AD) | yes | 0.038 |
| C2 + site fixed effects (within site) | all | Phase 2 draw | no | 0.059 (MCI–AD) | no | 0.057 |

Source: `/data/derivatives/recipe_v4/chains/act10m_r2/iteration6/A4/tables_run/a4_all_three.csv`.

## Secondary: Phase 1's own draws of the C0 and C2 all-edge rows (not printed in the paper)

| Condition | Contrast | Difference [95% CI] | 90% CI | Bound | Within ±0.05 |
|---|---|---|---|---|---|
| C0 pooled | CN–MCI | +0.002 [−0.019, +0.026] | [−0.016, +0.023] | 0.023 | yes |
| C0 pooled | CN–AD | −0.018 [−0.037, +0.002] | [−0.034, −0.001] | 0.034 | yes |
| C0 pooled | MCI–AD | −0.018 [−0.045, +0.008] | [−0.042, +0.004] | 0.042 | yes |
| C2 primary | CN–MCI | +0.002 [−0.022, +0.028] | [−0.019, +0.025] | 0.025 | yes |
| C2 primary | CN–AD | −0.007 [−0.035, +0.026] | [−0.030, +0.019] | 0.030 | yes |
| C2 primary | MCI–AD | −0.008 [−0.043, +0.028] | [−0.036, +0.022] | 0.036 | yes |
| C2 + site fixed effects (within site) | CN–MCI | −0.009 [−0.038, +0.022] | [−0.033, +0.018] | 0.033 | yes |
| C2 + site fixed effects (within site) | CN–AD | +0.008 [−0.023, +0.042] | [−0.018, +0.036] | 0.036 | yes |
| C2 + site fixed effects (within site) | MCI–AD | +0.029 [−0.010, +0.064] | [−0.004, +0.060] | 0.060 | not shown |

Source: `/data/derivatives/recipe_v4/chains/act10m_r2/iteration6/A4/tables_run/a4_short_long.csv`, rows canonical = False.

## Sign-aligned check (cell e = +δ for FA, −δ for MD, RD, AxD; e > 0 = abnormal in the later group)

| Condition | Edges | Contrast | Signed difference [95% CI] | 90% CI | Bound | Signed within ±0.05 | |δ| within ±0.05 |
|---|---|---|---|---|---|---|---|
| C0 pooled | exception | CN–MCI | −0.026 [−0.065, +0.014] | [−0.059, +0.007] | 0.059 | not shown | not shown |
| C0 pooled | exception | CN–AD | −0.111 [−0.145, −0.076] | [−0.140, −0.081] | 0.140 | not shown | not shown |
| C0 pooled | exception | MCI–AD | −0.089 [−0.139, −0.042] | [−0.131, −0.051] | 0.131 | not shown | not shown |
| C1 ADNI-3, unadjusted | all | CN–MCI | +0.004 [−0.020, +0.029] | [−0.017, +0.024] | 0.024 | yes | yes |
| C1 ADNI-3, unadjusted | all | CN–AD | −0.009 [−0.033, +0.017] | [−0.030, +0.012] | 0.030 | yes | yes |
| C1 ADNI-3, unadjusted | all | MCI–AD | −0.010 [−0.041, +0.021] | [−0.036, +0.016] | 0.036 | yes | yes |
| C1 ADNI-3, unadjusted | exception | CN–MCI | −0.028 [−0.068, +0.010] | [−0.060, +0.004] | 0.060 | not shown | not shown |
| C1 ADNI-3, unadjusted | exception | CN–AD | −0.091 [−0.132, −0.048] | [−0.126, −0.056] | 0.126 | not shown | not shown |
| C1 ADNI-3, unadjusted | exception | MCI–AD | −0.066 [−0.120, −0.012] | [−0.113, −0.022] | 0.113 | not shown | not shown |
| C2 primary | exception | CN–MCI | −0.023 [−0.066, +0.019] | [−0.058, +0.011] | 0.058 | not shown | not shown |
| C2 primary | exception | CN–AD | −0.077 [−0.123, −0.034] | [−0.115, −0.039] | 0.115 | not shown | not shown |
| C2 primary | exception | MCI–AD | −0.056 [−0.113, −0.003] | [−0.104, −0.012] | 0.104 | not shown | not shown |
| C3 + vendor ComBat | all | CN–MCI | −0.013 [−0.043, +0.017] | [−0.039, +0.012] | 0.039 | yes | yes |
| C3 + vendor ComBat | all | CN–AD | −0.018 [−0.050, +0.013] | [−0.043, +0.008] | 0.043 | yes | yes |
| C3 + vendor ComBat | all | MCI–AD | +0.000 [−0.036, +0.038] | [−0.031, +0.032] | 0.032 | yes | yes |
| C3 + vendor ComBat | exception | CN–MCI | −0.031 [−0.075, +0.011] | [−0.068, +0.004] | 0.068 | not shown | not shown |
| C3 + vendor ComBat | exception | CN–AD | −0.073 [−0.121, −0.027] | [−0.111, −0.034] | 0.111 | not shown | not shown |
| C3 + vendor ComBat | exception | MCI–AD | −0.037 [−0.093, +0.014] | [−0.084, +0.007] | 0.084 | not shown | not shown |
| C4 propensity-matched | all | CN–MCI | −0.002 [−0.031, +0.027] | [−0.027, +0.023] | 0.027 | yes | yes |
| C4 propensity-matched | exception | CN–MCI | −0.020 [−0.062, +0.023] | [−0.056, +0.016] | 0.056 | not shown | yes |
| C4 propensity-matched | all | CN–AD | −0.007 [−0.038, +0.024] | [−0.033, +0.019] | 0.033 | yes | yes |
| C4 propensity-matched | exception | CN–AD | −0.090 [−0.144, −0.037] | [−0.134, −0.046] | 0.134 | not shown | not shown |
| C4 propensity-matched | all | MCI–AD | +0.002 [−0.031, +0.038] | [−0.025, +0.032] | 0.032 | yes | yes |
| C4 propensity-matched | exception | MCI–AD | −0.038 [−0.098, +0.022] | [−0.089, +0.013] | 0.089 | not shown | not shown |
| C5 + MTL volume + WMH | all | CN–MCI | +0.005 [−0.026, +0.033] | [−0.021, +0.028] | 0.028 | yes | yes |
| C5 + MTL volume + WMH | all | CN–AD | −0.031 [−0.060, −0.000] | [−0.055, −0.006] | 0.055 | not shown | not shown |
| C5 + MTL volume + WMH | all | MCI–AD | −0.036 [−0.072, −0.003] | [−0.066, −0.008] | 0.066 | not shown | not shown |
| C5 + MTL volume + WMH | exception | CN–MCI | +0.012 [−0.031, +0.058] | [−0.024, +0.051] | 0.051 | not shown | yes |
| C5 + MTL volume + WMH | exception | CN–AD | −0.016 [−0.063, +0.030] | [−0.056, +0.023] | 0.056 | not shown | not shown |
| C5 + MTL volume + WMH | exception | MCI–AD | −0.029 [−0.088, +0.026] | [−0.079, +0.017] | 0.079 | not shown | not shown |
| C6 consistent edges | all | CN–MCI | +0.003 [−0.025, +0.030] | [−0.021, +0.026] | 0.026 | yes | yes |
| C6 consistent edges | all | CN–AD | −0.005 [−0.035, +0.026] | [−0.030, +0.020] | 0.030 | yes | yes |
| C6 consistent edges | all | MCI–AD | −0.007 [−0.043, +0.030] | [−0.038, +0.024] | 0.038 | yes | yes |
| C6 consistent edges | exception | CN–MCI | −0.023 [−0.066, +0.019] | [−0.058, +0.011] | 0.058 | not shown | not shown |
| C6 consistent edges | exception | CN–AD | −0.077 [−0.123, −0.034] | [−0.115, −0.039] | 0.115 | not shown | not shown |
| C6 consistent edges | exception | MCI–AD | −0.056 [−0.113, −0.003] | [−0.104, −0.012] | 0.104 | not shown | not shown |
| C7 amyloid-defined groups | all | CN–MCI | −0.043 [−0.095, +0.016] | [−0.089, +0.003] | 0.089 | not shown | not shown |
| C7 amyloid-defined groups | all | CN–AD | −0.013 [−0.056, +0.032] | [−0.050, +0.025] | 0.0499 | yes | yes |
| C7 amyloid-defined groups | all | MCI–AD | +0.028 [−0.041, +0.094] | [−0.028, +0.083] | 0.083 | not shown | not shown |
| C7 amyloid-defined groups | exception | CN–MCI | −0.113 [−0.198, −0.031] | [−0.188, −0.043] | 0.188 | not shown | not shown |
| C7 amyloid-defined groups | exception | CN–AD | −0.083 [−0.147, −0.019] | [−0.137, −0.028] | 0.137 | not shown | not shown |
| C7 amyloid-defined groups | exception | MCI–AD | +0.019 [−0.081, +0.119] | [−0.065, +0.103] | 0.103 | not shown | not shown |
| C8 Siemens only | all | CN–MCI | −0.010 [−0.044, +0.027] | [−0.039, +0.021] | 0.039 | yes | yes |
| C8 Siemens only | all | CN–AD | +0.004 [−0.033, +0.039] | [−0.026, +0.034] | 0.034 | yes | yes |
| C8 Siemens only | all | MCI–AD | +0.023 [−0.023, +0.071] | [−0.016, +0.063] | 0.063 | not shown | not shown |
| C8 Siemens only | exception | CN–MCI | −0.030 [−0.078, +0.026] | [−0.071, +0.016] | 0.071 | not shown | not shown |
| C8 Siemens only | exception | CN–AD | −0.052 [−0.104, +0.001] | [−0.095, −0.007] | 0.095 | not shown | not shown |
| C8 Siemens only | exception | MCI–AD | −0.020 [−0.088, +0.038] | [−0.075, +0.029] | 0.075 | not shown | not shown |
| C2 + site fixed effects (within site) | exception | CN–MCI | −0.057 [−0.101, −0.015] | [−0.094, −0.023] | 0.094 | not shown | not shown |
| C2 + site fixed effects (within site) | exception | CN–AD | −0.068 [−0.114, −0.022] | [−0.105, −0.030] | 0.105 | not shown | not shown |
| C2 + site fixed effects (within site) | exception | MCI–AD | −0.013 [−0.067, +0.040] | [−0.059, +0.031] | 0.059 | not shown | not shown |
| C0 pooled | all | CN–MCI | +0.003 [−0.021, +0.028] | [−0.017, +0.024] | 0.024 | yes | yes |
| C0 pooled | all | CN–AD | −0.018 [−0.037, +0.002] | [−0.034, −0.001] | 0.034 | yes | yes |
| C0 pooled | all | MCI–AD | −0.018 [−0.045, +0.009] | [−0.041, +0.004] | 0.041 | yes | yes |
| C2 primary | all | CN–MCI | +0.003 [−0.024, +0.030] | [−0.020, +0.026] | 0.026 | yes | yes |
| C2 primary | all | CN–AD | −0.007 [−0.035, +0.021] | [−0.031, +0.016] | 0.031 | yes | yes |
| C2 primary | all | MCI–AD | −0.009 [−0.043, +0.025] | [−0.038, +0.020] | 0.038 | yes | yes |
| C2 + site fixed effects (within site) | all | CN–MCI | −0.009 [−0.039, +0.023] | [−0.034, +0.019] | 0.034 | yes | yes |
| C2 + site fixed effects (within site) | all | CN–AD | +0.006 [−0.026, +0.038] | [−0.020, +0.033] | 0.033 | yes | yes |
| C2 + site fixed effects (within site) | all | MCI–AD | +0.025 [−0.015, +0.064] | [−0.009, +0.057] | 0.057 | not shown | not shown |

Rows where the two versions differ on R1: 2 (C4 propensity-matched exception CN-MCI; C5 + MTL volume + WMH exception CN-MCI). Source: `/data/derivatives/recipe_v4/chains/act10m_r2/iteration6/A4/tables_run/a4_short_long.csv`, columns signed_*.

## Secondary: other class boundaries, primary sample (Phase 2 P2's draw)

| Sample | Boundaries | Contrast | Difference [95% CI] | 90% CI | Bound | Within ±0.05 |
|---|---|---|---|---|---|---|
| primary (P2) | Terciles | CN–MCI | +0.003 [−0.018, +0.025] | [−0.014, +0.022] | 0.022 | yes |
| primary (P2) | Terciles | CN–AD | −0.001 [−0.025, +0.024] | [−0.020, +0.020] | 0.020 | yes |
| primary (P2) | Terciles | MCI–AD | −0.003 [−0.032, +0.027] | [−0.028, +0.023] | 0.028 | yes |
| primary (P2) | Quintiles | CN–MCI | +0.004 [−0.023, +0.031] | [−0.018, +0.028] | 0.028 | yes |
| primary (P2) | Quintiles | CN–AD | −0.005 [−0.033, +0.027] | [−0.030, +0.022] | 0.030 | yes |
| primary (P2) | Quintiles | MCI–AD | −0.008 [−0.045, +0.031] | [−0.039, +0.025] | 0.039 | yes |
| primary (P2) | Fixed 70 / 140 mm | CN–MCI | +0.118 [+0.072, +0.161] | [+0.077, +0.156] | 0.156 | not shown |
| primary (P2) | Fixed 70 / 140 mm | CN–AD | +0.161 [+0.107, +0.215] | [+0.116, +0.205] | 0.205 | not shown |
| primary (P2) | Fixed 70 / 140 mm | MCI–AD | +0.065 [−0.009, +0.123] | [+0.002, +0.114] | 0.114 | not shown |

Source: `/data/derivatives/recipe_v4/chains/act10m_r2/iteration6/A4/tables_run/a4_schemes.csv`.

## Slopes per doubling of length, primary sample: equivalence bounds (no margin)

| Region | Measure | Contrast | Rank-based slope I_δ [95% CI] | Perm. p | 90% CI | Bound | Mean-based slope I [95% CI] | Bound (I) |
|---|---|---|---|---|---|---|---|---|
| Whole brain | FA | CN–MCI | +0.021 [−0.009, +0.052] | 0.138 | [−0.004, +0.046] | 0.046 | +0.023 [−0.022, +0.067] | 0.061 |
| Whole brain | FA | CN–AD | +0.038 [+0.003, +0.075] | 0.030 | [+0.009, +0.069] | 0.069 | +0.055 [+0.001, +0.111] | 0.102 |
| Whole brain | FA | MCI–AD | +0.018 [−0.025, +0.059] | 0.398 | [−0.017, +0.053] | 0.053 | +0.032 [−0.029, +0.091] | 0.083 |
| Whole brain | MD | CN–MCI | +0.002 [−0.025, +0.030] | 0.892 | [−0.022, +0.024] | 0.024 | −0.005 [−0.056, +0.049] | 0.049 |
| Whole brain | MD | CN–AD | −0.018 [−0.045, +0.008] | 0.232 | [−0.040, +0.005] | 0.040 | −0.053 [−0.127, +0.018] | 0.112 |
| Whole brain | MD | MCI–AD | −0.022 [−0.056, +0.012] | 0.247 | [−0.050, +0.007] | 0.050 | −0.048 [−0.129, +0.032] | 0.119 |
| Whole brain | RD | CN–MCI | −0.005 [−0.034, +0.023] | 0.699 | [−0.029, +0.018] | 0.029 | −0.015 [−0.068, +0.038] | 0.061 |
| Whole brain | RD | CN–AD | −0.024 [−0.050, +0.002] | 0.122 | [−0.045, −0.003] | 0.045 | −0.060 [−0.132, +0.016] | 0.120 |
| Whole brain | RD | MCI–AD | −0.020 [−0.055, +0.013] | 0.310 | [−0.049, +0.009] | 0.049 | −0.044 [−0.126, +0.037] | 0.109 |
| Whole brain | AxD | CN–MCI | +0.015 [−0.011, +0.041] | 0.282 | [−0.007, +0.037] | 0.037 | +0.019 [−0.034, +0.072] | 0.064 |
| Whole brain | AxD | CN–AD | −0.010 [−0.035, +0.017] | 0.531 | [−0.031, +0.012] | 0.031 | −0.032 [−0.102, +0.048] | 0.096 |
| Whole brain | AxD | MCI–AD | −0.017 [−0.052, +0.017] | 0.400 | [−0.047, +0.012] | 0.047 | −0.051 [−0.136, +0.032] | 0.121 |
| Limbic | FA | CN–MCI | −0.008 [−0.036, +0.021] | 0.592 | [−0.033, +0.017] | 0.033 | −0.022 [−0.073, +0.027] | 0.065 |
| Limbic | FA | CN–AD | −0.018 [−0.055, +0.019] | 0.282 | [−0.050, +0.013] | 0.050 | −0.067 [−0.141, +0.002] | 0.126 |
| Limbic | FA | MCI–AD | −0.007 [−0.050, +0.038] | 0.749 | [−0.044, +0.030] | 0.044 | −0.045 [−0.122, +0.035] | 0.112 |
| Limbic | MD | CN–MCI | −0.037 [−0.065, −0.011] | 0.004 | [−0.060, −0.015] | 0.060 | −0.096 [−0.154, −0.039] | 0.144 |
| Limbic | MD | CN–AD | −0.041 [−0.070, −0.011] | 0.005 | [−0.065, −0.016] | 0.065 | −0.182 [−0.271, −0.102] | 0.254 |
| Limbic | MD | MCI–AD | −0.017 [−0.056, +0.021] | 0.363 | [−0.048, +0.013] | 0.048 | −0.086 [−0.180, +0.001] | 0.162 |
| Limbic | RD | CN–MCI | −0.036 [−0.063, −0.009] | 0.008 | [−0.059, −0.014] | 0.059 | −0.094 [−0.152, −0.039] | 0.142 |
| Limbic | RD | CN–AD | −0.045 [−0.076, −0.017] | 0.002 | [−0.072, −0.021] | 0.072 | −0.191 [−0.281, −0.112] | 0.264 |
| Limbic | RD | MCI–AD | −0.020 [−0.056, +0.014] | 0.279 | [−0.051, +0.008] | 0.051 | −0.098 [−0.192, −0.006] | 0.176 |
| Limbic | AxD | CN–MCI | −0.031 [−0.062, −0.001] | 0.048 | [−0.058, −0.005] | 0.058 | −0.085 [−0.144, −0.020] | 0.135 |
| Limbic | AxD | CN–AD | −0.028 [−0.063, +0.006] | 0.128 | [−0.057, +0.000] | 0.057 | −0.131 [−0.226, −0.034] | 0.208 |
| Limbic | AxD | MCI–AD | −0.011 [−0.056, +0.031] | 0.632 | [−0.048, +0.024] | 0.048 | −0.046 [−0.148, +0.057] | 0.135 |

Source: `/data/derivatives/recipe_v4/chains/act10m_r2/iteration6/A4/tables_run/a4_slopes.csv` (condition = P2); I_δ in units of δ per doubling, I in control SD per doubling; positive = larger effects on longer edges.

## Slopes per doubling of length, pooled sample (secondary): equivalence bounds (no margin)

| Region | Measure | Contrast | Rank-based slope I_δ [95% CI] | Perm. p | 90% CI | Bound | Mean-based slope I [95% CI] | Bound (I) |
|---|---|---|---|---|---|---|---|---|
| Whole brain | FA | CN–MCI | +0.027 [−0.001, +0.058] | 0.061 | [+0.003, +0.053] | 0.053 | +0.041 [−0.005, +0.087] | 0.081 |
| Whole brain | FA | CN–AD | +0.049 [+0.022, +0.078] | 0.001 | [+0.027, +0.072] | 0.072 | +0.129 [+0.081, +0.174] | 0.168 |
| Whole brain | FA | MCI–AD | +0.030 [−0.000, +0.060] | 0.074 | [+0.004, +0.056] | 0.056 | +0.089 [+0.036, +0.143] | 0.134 |
| Whole brain | MD | CN–MCI | −0.000 [−0.024, +0.021] | 0.978 | [−0.020, +0.018] | 0.020 | −0.001 [−0.048, +0.046] | 0.039 |
| Whole brain | MD | CN–AD | −0.014 [−0.032, +0.002] | 0.179 | [−0.029, +0.000] | 0.029 | −0.049 [−0.102, +0.003] | 0.094 |
| Whole brain | MD | MCI–AD | −0.018 [−0.043, +0.006] | 0.193 | [−0.039, +0.003] | 0.039 | −0.048 [−0.105, +0.009] | 0.094 |
| Whole brain | RD | CN–MCI | −0.011 [−0.035, +0.014] | 0.385 | [−0.032, +0.010] | 0.032 | −0.014 [−0.063, +0.035] | 0.053 |
| Whole brain | RD | CN–AD | −0.017 [−0.035, +0.000] | 0.129 | [−0.031, −0.002] | 0.031 | −0.045 [−0.096, +0.007] | 0.088 |
| Whole brain | RD | MCI–AD | −0.014 [−0.041, +0.012] | 0.306 | [−0.036, +0.008] | 0.036 | −0.032 [−0.093, +0.026] | 0.084 |
| Whole brain | AxD | CN–MCI | +0.012 [−0.009, +0.033] | 0.303 | [−0.005, +0.030] | 0.030 | +0.025 [−0.019, +0.069] | 0.063 |
| Whole brain | AxD | CN–AD | −0.020 [−0.039, −0.002] | 0.060 | [−0.036, −0.006] | 0.036 | −0.056 [−0.110, −0.002] | 0.101 |
| Whole brain | AxD | MCI–AD | −0.036 [−0.062, −0.008] | 0.009 | [−0.059, −0.013] | 0.059 | −0.081 [−0.141, −0.023] | 0.130 |
| Limbic | FA | CN–MCI | −0.007 [−0.035, +0.021] | 0.586 | [−0.031, +0.017] | 0.031 | −0.017 [−0.064, +0.031] | 0.057 |
| Limbic | FA | CN–AD | +0.011 [−0.017, +0.036] | 0.424 | [−0.012, +0.033] | 0.033 | +0.022 [−0.037, +0.076] | 0.068 |
| Limbic | FA | MCI–AD | +0.023 [−0.012, +0.057] | 0.189 | [−0.005, +0.051] | 0.051 | +0.038 [−0.026, +0.103] | 0.093 |
| Limbic | MD | CN–MCI | −0.032 [−0.055, −0.009] | 0.008 | [−0.051, −0.013] | 0.051 | −0.079 [−0.129, −0.031] | 0.121 |
| Limbic | MD | CN–AD | −0.017 [−0.037, +0.003] | 0.131 | [−0.034, −0.000] | 0.034 | −0.086 [−0.145, −0.026] | 0.136 |
| Limbic | MD | MCI–AD | +0.013 [−0.015, +0.044] | 0.407 | [−0.011, +0.038] | 0.038 | −0.008 [−0.076, +0.061] | 0.066 |
| Limbic | RD | CN–MCI | −0.037 [−0.061, −0.014] | 0.001 | [−0.056, −0.018] | 0.056 | −0.083 [−0.134, −0.033] | 0.125 |
| Limbic | RD | CN–AD | −0.021 [−0.042, −0.003] | 0.054 | [−0.039, −0.006] | 0.039 | −0.089 [−0.150, −0.031] | 0.141 |
| Limbic | RD | MCI–AD | +0.010 [−0.017, +0.039] | 0.500 | [−0.013, +0.034] | 0.034 | −0.006 [−0.072, +0.065] | 0.062 |
| Limbic | AxD | CN–MCI | −0.016 [−0.043, +0.009] | 0.229 | [−0.038, +0.005] | 0.038 | −0.060 [−0.108, −0.009] | 0.102 |
| Limbic | AxD | CN–AD | −0.006 [−0.031, +0.018] | 0.653 | [−0.027, +0.015] | 0.027 | −0.066 [−0.135, +0.003] | 0.124 |
| Limbic | AxD | MCI–AD | +0.017 [−0.016, +0.051] | 0.338 | [−0.011, +0.046] | 0.046 | −0.006 [−0.082, +0.070] | 0.069 |

Source: `/data/derivatives/recipe_v4/chains/act10m_r2/iteration6/A4/tables_run/a4_slopes.csv` (condition = P0); I_δ in units of δ per doubling, I in control SD per doubling; positive = larger effects on longer edges.

## Slopes per doubling of length, primary + site fixed effects (within site, secondary): equivalence bounds (no margin)

| Region | Measure | Contrast | Rank-based slope I_δ [95% CI] | Perm. p | 90% CI | Bound | Mean-based slope I [95% CI] | Bound (I) |
|---|---|---|---|---|---|---|---|---|
| Whole brain | FA | CN–MCI | +0.018 [−0.018, +0.053] | 0.294 | [−0.011, +0.047] | 0.047 | +0.031 [−0.029, +0.088] | 0.080 |
| Whole brain | FA | CN–AD | +0.032 [−0.006, +0.071] | 0.136 | [+0.000, +0.065] | 0.065 | +0.069 [+0.005, +0.135] | 0.123 |
| Whole brain | FA | MCI–AD | +0.013 [−0.029, +0.053] | 0.565 | [−0.022, +0.047] | 0.047 | +0.038 [−0.038, +0.111] | 0.099 |
| Whole brain | MD | CN–MCI | −0.002 [−0.034, +0.031] | 0.908 | [−0.028, +0.023] | 0.028 | −0.024 [−0.085, +0.034] | 0.077 |
| Whole brain | MD | CN–AD | −0.054 [−0.086, −0.025] | 0.003 | [−0.080, −0.029] | 0.080 | −0.167 [−0.252, −0.078] | 0.239 |
| Whole brain | MD | MCI–AD | −0.070 [−0.113, −0.029] | 0.001 | [−0.106, −0.037] | 0.106 | −0.143 [−0.237, −0.044] | 0.221 |
| Whole brain | RD | CN–MCI | −0.017 [−0.049, +0.014] | 0.296 | [−0.045, +0.009] | 0.045 | −0.039 [−0.105, +0.023] | 0.094 |
| Whole brain | RD | CN–AD | −0.063 [−0.098, −0.032] | 0.003 | [−0.092, −0.036] | 0.092 | −0.180 [−0.270, −0.090] | 0.254 |
| Whole brain | RD | MCI–AD | −0.073 [−0.118, −0.035] | 0.001 | [−0.110, −0.040] | 0.110 | −0.141 [−0.236, −0.046] | 0.221 |
| Whole brain | AxD | CN–MCI | +0.019 [−0.013, +0.049] | 0.248 | [−0.008, +0.044] | 0.044 | +0.011 [−0.047, +0.070] | 0.061 |
| Whole brain | AxD | CN–AD | −0.039 [−0.067, −0.011] | 0.032 | [−0.063, −0.015] | 0.063 | −0.113 [−0.195, −0.023] | 0.180 |
| Whole brain | AxD | MCI–AD | −0.063 [−0.106, −0.026] | 0.004 | [−0.099, −0.031] | 0.099 | −0.125 [−0.214, −0.034] | 0.202 |
| Limbic | FA | CN–MCI | +0.005 [−0.030, +0.042] | 0.761 | [−0.024, +0.036] | 0.036 | +0.002 [−0.062, +0.064] | 0.055 |
| Limbic | FA | CN–AD | −0.034 [−0.079, +0.015] | 0.130 | [−0.072, +0.006] | 0.072 | −0.085 [−0.169, +0.001] | 0.158 |
| Limbic | FA | MCI–AD | −0.046 [−0.100, +0.004] | 0.069 | [−0.091, −0.004] | 0.091 | −0.088 [−0.179, +0.004] | 0.163 |
| Limbic | MD | CN–MCI | −0.030 [−0.063, −0.000] | 0.062 | [−0.057, −0.004] | 0.057 | −0.125 [−0.193, −0.056] | 0.183 |
| Limbic | MD | CN–AD | −0.058 [−0.090, −0.027] | 0.002 | [−0.084, −0.031] | 0.084 | −0.286 [−0.393, −0.190] | 0.376 |
| Limbic | MD | MCI–AD | −0.054 [−0.095, −0.012] | 0.015 | [−0.088, −0.020] | 0.088 | −0.161 [−0.282, −0.048] | 0.260 |
| Limbic | RD | CN–MCI | −0.033 [−0.065, −0.002] | 0.049 | [−0.059, −0.007] | 0.059 | −0.125 [−0.195, −0.057] | 0.185 |
| Limbic | RD | CN–AD | −0.067 [−0.100, −0.035] | 0.001 | [−0.096, −0.039] | 0.096 | −0.317 [−0.426, −0.218] | 0.409 |
| Limbic | RD | MCI–AD | −0.063 [−0.106, −0.023] | 0.005 | [−0.100, −0.029] | 0.100 | −0.192 [−0.307, −0.082] | 0.290 |
| Limbic | AxD | CN–MCI | −0.020 [−0.057, +0.015] | 0.289 | [−0.050, +0.009] | 0.050 | −0.095 [−0.164, −0.020] | 0.152 |
| Limbic | AxD | CN–AD | −0.038 [−0.071, −0.006] | 0.071 | [−0.066, −0.011] | 0.066 | −0.171 [−0.279, −0.058] | 0.263 |
| Limbic | AxD | MCI–AD | −0.029 [−0.077, +0.017] | 0.244 | [−0.069, +0.010] | 0.069 | −0.076 [−0.192, +0.044] | 0.174 |

Source: `/data/derivatives/recipe_v4/chains/act10m_r2/iteration6/A4/tables_run/a4_slopes.csv` (condition = P2site); I_δ in units of δ per doubling, I in control SD per doubling; positive = larger effects on longer edges.


## Run record
- Spec frozen 2026-11-18 06:37 UTC (FREEZE_it6.md, A4 line); recomputation with the draws saved 06:37–06:45 UTC (13 engine runs:
  Phase 2 P0, P2, P2site; Phase 1 C0–C8, C2site; B = 2,000, the engines' seeds); the 24 result files it shares with the paper's
  labels-at-scan run are byte-identical to them (`recompute_run/check95.json`), as in the reproduction check before the freeze.
- Rehearsal on permuted labels (A3's rehearsal root, the same engine set) ran the same code before the freeze; its results are not quoted.
