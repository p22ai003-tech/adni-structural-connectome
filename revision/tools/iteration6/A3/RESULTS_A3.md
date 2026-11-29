# Results A3 — the length analyses with edge length measured along the streamlines

Post hoc analysis (requested after the results were seen). Specification: `tools/iteration6/A3/SPEC_A3.md` (frozen). Labels: diagnosis at the scan; primary sample ADNI-3 adjusted for age, sex and education. Three rulers: the MNI centre distance (the paper), each participant's own mean streamline length (per participant), and the per-edge median streamline length of the 316 controls of the primary sample (fixed from controls). Each ruler has its own class boundaries (control Q1 / Q3) and length bins (control deciles).

## Rulers

| Ruler | Short ≤ (mm) | Long > (mm) | n CN/MCI/AD (primary) | QC flags as the paper's run |
|---|---|---|---|---|
| MNI distance (paper) | 46.7 | 85.1 | 316/176/97 | yes |
| streamline, per participant | 76.5 | 149.6 | 316/176/97 | yes |
| streamline, fixed from controls | 76.7 | 147.4 | 316/176/97 | yes |

Fixed-from-controls ruler: 10320 of 11781 edges have a length (the other 1461 are present in fewer than half of the controls and are left out of every length-based quantity under this ruler); they hold 3.5% of the present participant-edges of the primary sample. Source: `/data/derivatives/recipe_v4/chains/act10m_r2/iteration6/A3/tables_real/a3_ruler_coverage.json`, `a3_meta.json`.

## Short minus long (mean |δ| over network-by-measure cells; positive = larger effects on short-range edges)

| Edges | Ruler | Contrast | Cells | Short mean |δ| | Long mean |δ| | Difference [95% CI] | 95% category | 90% CI | Bound | Within ±0.05 | Cells short > long |
|---|---|---|---|---|---|---|---|---|---|---|---|
| all edges (Table 3) | MNI distance (paper) | CN–MCI | 36 | 0.221 | 0.218 | +0.002 [−0.022, +0.028] | neither | [−0.018, +0.024] | 0.024 | yes | 15 |
| all edges (Table 3) | MNI distance (paper) | CN–AD | 36 | 0.368 | 0.375 | −0.007 [−0.034, +0.023] | neither | [−0.029, +0.018] | 0.029 | yes | 21 |
| all edges (Table 3) | MNI distance (paper) | MCI–AD | 36 | 0.187 | 0.196 | −0.009 [−0.042, +0.026] | neither | [−0.038, +0.022] | 0.038 | yes | 17 |
| all edges (Table 3) | streamline, per participant | CN–MCI | 36 | 0.211 | 0.221 | −0.010 [−0.043, +0.023] | neither | [−0.037, +0.019] | 0.037 | yes | 17 |
| all edges (Table 3) | streamline, per participant | CN–AD | 36 | 0.350 | 0.377 | −0.027 [−0.060, +0.010] | neither | [−0.054, +0.004] | 0.054 | not shown | 11 |
| all edges (Table 3) | streamline, per participant | MCI–AD | 36 | 0.172 | 0.194 | −0.021 [−0.068, +0.021] | neither | [−0.058, +0.015] | 0.058 | not shown | 8 |
| all edges (Table 3) | streamline, fixed from controls | CN–MCI | 36 | 0.214 | 0.220 | −0.005 [−0.036, +0.025] | neither | [−0.031, +0.020] | 0.031 | yes | 18 |
| all edges (Table 3) | streamline, fixed from controls | CN–AD | 36 | 0.360 | 0.374 | −0.013 [−0.044, +0.021] | neither | [−0.039, +0.016] | 0.039 | yes | 16 |
| all edges (Table 3) | streamline, fixed from controls | MCI–AD | 36 | 0.185 | 0.190 | −0.005 [−0.049, +0.036] | neither | [−0.041, +0.029] | 0.041 | yes | 17 |
| exception edges | MNI distance (paper) | CN–MCI | 36 | 0.147 | 0.173 | −0.026 [−0.063, +0.014] | neither | [−0.056, +0.007] | 0.056 | not shown | 15 |
| exception edges | MNI distance (paper) | CN–AD | 36 | 0.241 | 0.312 | −0.071 [−0.118, −0.029] | long larger | [−0.110, −0.037] | 0.110 | not shown | 12 |
| exception edges | MNI distance (paper) | MCI–AD | 36 | 0.113 | 0.169 | −0.057 [−0.104, −0.003] | long larger | [−0.096, −0.011] | 0.096 | not shown | 9 |
| exception edges | streamline, per participant | CN–MCI | 32 | 0.178 | 0.202 | −0.024 [−0.074, +0.028] | neither | [−0.064, +0.021] | 0.064 | not shown | 9 |
| exception edges | streamline, per participant | CN–AD | 32 | 0.257 | 0.319 | −0.062 [−0.105, −0.001] | long larger | [−0.097, −0.010] | 0.097 | not shown | 11 |
| exception edges | streamline, per participant | MCI–AD | 32 | 0.140 | 0.159 | −0.019 [−0.082, +0.040] | neither | [−0.071, +0.030] | 0.071 | not shown | 12 |
| exception edges | streamline, fixed from controls | CN–MCI | 32 | 0.170 | 0.181 | −0.011 [−0.055, +0.041] | neither | [−0.046, +0.033] | 0.046 | yes | 11 |
| exception edges | streamline, fixed from controls | CN–AD | 32 | 0.259 | 0.322 | −0.062 [−0.102, −0.006] | long larger | [−0.095, −0.012] | 0.095 | not shown | 11 |
| exception edges | streamline, fixed from controls | MCI–AD | 32 | 0.132 | 0.171 | −0.039 [−0.092, +0.022] | neither | [−0.083, +0.013] | 0.083 | not shown | 12 |

Source: `/data/derivatives/recipe_v4/chains/act10m_r2/iteration6/A3/tables_real/a3_short_long.csv` (Phase 2 P2 quartiles for all edges; Phase 1 C2 for exception edges; 2,000 resamples, the engines' seeds).

- **RR1, streamline, per participant:** does not depend on the ruler (every contrast 'neither', as under MNI).
- **RR1, streamline, fixed from controls:** does not depend on the ruler (every contrast 'neither', as under MNI).
- **RR2, streamline, per participant:** CN-MCI neither (same as MNI); CN-AD long larger (same as MNI); MCI-AD neither (different from MNI).
- **RR2, streamline, fixed from controls:** CN-MCI neither (same as MNI); CN-AD long larger (same as MNI); MCI-AD neither (different from MNI).

## Slopes per doubling of length (rank-based I_δ; permutation p; BH q over the 12 tests of a region)

| Ruler | Region | Measure | Contrast | I_δ [95% CI] | p | q | 90% CI | Bound | Mixed model coef. | Mixed model p |
|---|---|---|---|---|---|---|---|---|---|---|
| MNI distance (paper) | Whole brain | FA | CN–MCI | +0.021 [−0.009, +0.052] | 0.138 | 0.532 | [−0.004, +0.046] | 0.046 | +0.023 | 0.307 |
| MNI distance (paper) | Whole brain | FA | CN–AD | +0.038 [+0.003, +0.075] | 0.030 | 0.366 | [+0.009, +0.069] | 0.069 | +0.055 | 0.040 |
| MNI distance (paper) | Whole brain | FA | MCI–AD | +0.018 [−0.025, +0.059] | 0.398 | 0.533 | [−0.017, +0.053] | 0.053 | +0.032 | 0.322 |
| MNI distance (paper) | Whole brain | MD | CN–MCI | +0.002 [−0.025, +0.030] | 0.892 | 0.892 | [−0.022, +0.024] | 0.024 | −0.005 | 0.851 |
| MNI distance (paper) | Whole brain | MD | CN–AD | −0.018 [−0.045, +0.008] | 0.232 | 0.532 | [−0.040, +0.005] | 0.040 | −0.053 | 0.105 |
| MNI distance (paper) | Whole brain | MD | MCI–AD | −0.022 [−0.056, +0.012] | 0.247 | 0.532 | [−0.050, +0.007] | 0.050 | −0.048 | 0.229 |
| MNI distance (paper) | Whole brain | RD | CN–MCI | −0.005 [−0.034, +0.023] | 0.699 | 0.762 | [−0.029, +0.018] | 0.029 | −0.015 | 0.563 |
| MNI distance (paper) | Whole brain | RD | CN–AD | −0.024 [−0.050, +0.002] | 0.122 | 0.532 | [−0.045, −0.003] | 0.045 | −0.060 | 0.065 |
| MNI distance (paper) | Whole brain | RD | MCI–AD | −0.020 [−0.055, +0.013] | 0.310 | 0.532 | [−0.049, +0.009] | 0.049 | −0.044 | 0.268 |
| MNI distance (paper) | Whole brain | AxD | CN–MCI | +0.015 [−0.011, +0.041] | 0.282 | 0.532 | [−0.007, +0.037] | 0.037 | +0.019 | 0.463 |
| MNI distance (paper) | Whole brain | AxD | CN–AD | −0.010 [−0.035, +0.017] | 0.531 | 0.637 | [−0.031, +0.012] | 0.031 | −0.032 | 0.345 |
| MNI distance (paper) | Whole brain | AxD | MCI–AD | −0.017 [−0.052, +0.017] | 0.400 | 0.533 | [−0.047, +0.012] | 0.047 | −0.051 | 0.203 |
| MNI distance (paper) | Limbic | FA | CN–MCI | −0.008 [−0.036, +0.021] | 0.592 | 0.689 | [−0.033, +0.017] | 0.033 | −0.022 | 0.373 |
| MNI distance (paper) | Limbic | FA | CN–AD | −0.018 [−0.055, +0.019] | 0.282 | 0.423 | [−0.050, +0.013] | 0.050 | −0.067 | 0.028 |
| MNI distance (paper) | Limbic | FA | MCI–AD | −0.007 [−0.050, +0.038] | 0.749 | 0.749 | [−0.044, +0.030] | 0.044 | −0.045 | 0.255 |
| MNI distance (paper) | Limbic | MD | CN–MCI | −0.037 [−0.065, −0.011] | 0.004 | 0.020 | [−0.060, −0.015] | 0.060 | −0.096 | 3.7e-04 |
| MNI distance (paper) | Limbic | MD | CN–AD | −0.041 [−0.070, −0.011] | 0.005 | 0.020 | [−0.065, −0.016] | 0.065 | −0.182 | 1.1e-07 |
| MNI distance (paper) | Limbic | MD | MCI–AD | −0.017 [−0.056, +0.021] | 0.363 | 0.484 | [−0.048, +0.013] | 0.048 | −0.086 | 0.058 |
| MNI distance (paper) | Limbic | RD | CN–MCI | −0.036 [−0.063, −0.009] | 0.008 | 0.024 | [−0.059, −0.014] | 0.059 | −0.094 | 3.7e-04 |
| MNI distance (paper) | Limbic | RD | CN–AD | −0.045 [−0.076, −0.017] | 0.002 | 0.020 | [−0.072, −0.021] | 0.072 | −0.191 | 8.1e-09 |
| MNI distance (paper) | Limbic | RD | MCI–AD | −0.020 [−0.056, +0.014] | 0.279 | 0.423 | [−0.051, +0.008] | 0.051 | −0.098 | 0.030 |
| MNI distance (paper) | Limbic | AxD | CN–MCI | −0.031 [−0.062, −0.001] | 0.048 | 0.115 | [−0.058, −0.005] | 0.058 | −0.085 | 0.005 |
| MNI distance (paper) | Limbic | AxD | CN–AD | −0.028 [−0.063, +0.006] | 0.128 | 0.257 | [−0.057, +0.000] | 0.057 | −0.131 | 9.1e-04 |
| MNI distance (paper) | Limbic | AxD | MCI–AD | −0.011 [−0.056, +0.031] | 0.632 | 0.689 | [−0.048, +0.024] | 0.048 | −0.046 | 0.346 |
| streamline, per participant | Whole brain | FA | CN–MCI | +0.018 [−0.014, +0.050] | 0.232 | 0.643 | [−0.009, +0.045] | 0.045 | +0.021 | 0.402 |
| streamline, per participant | Whole brain | FA | CN–AD | +0.020 [−0.016, +0.060] | 0.268 | 0.643 | [−0.010, +0.054] | 0.054 | +0.029 | 0.316 |
| streamline, per participant | Whole brain | FA | MCI–AD | +0.003 [−0.041, +0.045] | 0.883 | 0.892 | [−0.035, +0.039] | 0.039 | +0.008 | 0.805 |
| streamline, per participant | Whole brain | MD | CN–MCI | +0.010 [−0.018, +0.038] | 0.486 | 0.729 | [−0.014, +0.033] | 0.033 | +0.022 | 0.419 |
| streamline, per participant | Whole brain | MD | CN–AD | +0.015 [−0.012, +0.044] | 0.341 | 0.682 | [−0.008, +0.039] | 0.039 | +0.052 | 0.144 |
| streamline, per participant | Whole brain | MD | MCI–AD | +0.014 [−0.020, +0.049] | 0.483 | 0.729 | [−0.015, +0.044] | 0.044 | +0.030 | 0.493 |
| streamline, per participant | Whole brain | RD | CN–MCI | +0.004 [−0.026, +0.033] | 0.793 | 0.892 | [−0.021, +0.028] | 0.028 | +0.007 | 0.804 |
| streamline, per participant | Whole brain | RD | CN–AD | +0.003 [−0.024, +0.031] | 0.845 | 0.892 | [−0.021, +0.026] | 0.026 | +0.020 | 0.575 |
| streamline, per participant | Whole brain | RD | MCI–AD | +0.003 [−0.034, +0.036] | 0.892 | 0.892 | [−0.028, +0.032] | 0.032 | +0.013 | 0.769 |
| streamline, per participant | Whole brain | AxD | CN–MCI | +0.022 [−0.007, +0.051] | 0.140 | 0.560 | [−0.002, +0.046] | 0.046 | +0.051 | 0.067 |
| streamline, per participant | Whole brain | AxD | CN–AD | +0.036 [+0.008, +0.064] | 0.027 | 0.324 | [+0.013, +0.059] | 0.059 | +0.113 | 0.003 |
| streamline, per participant | Whole brain | AxD | MCI–AD | +0.031 [−0.006, +0.070] | 0.137 | 0.560 | [−0.002, +0.062] | 0.062 | +0.062 | 0.174 |
| streamline, per participant | Limbic | FA | CN–MCI | −0.008 [−0.035, +0.020] | 0.573 | 0.894 | [−0.031, +0.016] | 0.031 | −0.024 | 0.290 |
| streamline, per participant | Limbic | FA | CN–AD | −0.019 [−0.053, +0.017] | 0.236 | 0.567 | [−0.048, +0.010] | 0.048 | −0.060 | 0.026 |
| streamline, per participant | Limbic | FA | MCI–AD | −0.010 [−0.051, +0.032] | 0.658 | 0.894 | [−0.044, +0.025] | 0.044 | −0.036 | 0.296 |
| streamline, per participant | Limbic | MD | CN–MCI | −0.025 [−0.053, −0.000] | 0.052 | 0.210 | [−0.048, −0.005] | 0.048 | −0.077 | 0.005 |
| streamline, per participant | Limbic | MD | CN–AD | −0.019 [−0.046, +0.009] | 0.186 | 0.559 | [−0.041, +0.004] | 0.041 | −0.108 | 0.002 |
| streamline, per participant | Limbic | MD | MCI–AD | −0.002 [−0.037, +0.034] | 0.898 | 0.898 | [−0.031, +0.027] | 0.031 | −0.031 | 0.484 |
| streamline, per participant | Limbic | RD | CN–MCI | −0.027 [−0.053, −0.001] | 0.040 | 0.210 | [−0.048, −0.005] | 0.048 | −0.079 | 0.003 |
| streamline, per participant | Limbic | RD | CN–AD | −0.027 [−0.056, +0.000] | 0.047 | 0.210 | [−0.052, −0.004] | 0.052 | −0.129 | 9.3e-05 |
| streamline, per participant | Limbic | RD | MCI–AD | −0.006 [−0.041, +0.026] | 0.745 | 0.894 | [−0.035, +0.021] | 0.035 | −0.050 | 0.254 |
| streamline, per participant | Limbic | AxD | CN–MCI | −0.016 [−0.046, +0.013] | 0.295 | 0.591 | [−0.040, +0.008] | 0.040 | −0.058 | 0.052 |
| streamline, per participant | Limbic | AxD | CN–AD | −0.003 [−0.033, +0.027] | 0.841 | 0.898 | [−0.029, +0.022] | 0.029 | −0.040 | 0.309 |
| streamline, per participant | Limbic | AxD | MCI–AD | +0.008 [−0.031, +0.046] | 0.698 | 0.894 | [−0.025, +0.039] | 0.039 | +0.018 | 0.701 |
| streamline, fixed from controls | Whole brain | FA | CN–MCI | +0.017 [−0.014, +0.049] | 0.242 | 0.746 | [−0.009, +0.045] | 0.045 | +0.017 | 0.495 |
| streamline, fixed from controls | Whole brain | FA | CN–AD | +0.006 [−0.029, +0.043] | 0.733 | 0.800 | [−0.024, +0.037] | 0.037 | +0.009 | 0.766 |
| streamline, fixed from controls | Whole brain | FA | MCI–AD | −0.011 [−0.055, +0.032] | 0.619 | 0.800 | [−0.049, +0.025] | 0.049 | −0.008 | 0.812 |
| streamline, fixed from controls | Whole brain | MD | CN–MCI | +0.013 [−0.014, +0.042] | 0.337 | 0.746 | [−0.010, +0.037] | 0.037 | +0.025 | 0.360 |
| streamline, fixed from controls | Whole brain | MD | CN–AD | +0.000 [−0.025, +0.028] | 0.973 | 0.973 | [−0.022, +0.024] | 0.024 | +0.008 | 0.812 |
| streamline, fixed from controls | Whole brain | MD | MCI–AD | −0.010 [−0.044, +0.025] | 0.606 | 0.800 | [−0.039, +0.019] | 0.039 | −0.017 | 0.699 |
| streamline, fixed from controls | Whole brain | RD | CN–MCI | +0.006 [−0.022, +0.035] | 0.673 | 0.800 | [−0.018, +0.031] | 0.031 | +0.007 | 0.784 |
| streamline, fixed from controls | Whole brain | RD | CN–AD | −0.013 [−0.040, +0.014] | 0.373 | 0.746 | [−0.036, +0.009] | 0.036 | −0.024 | 0.476 |
| streamline, fixed from controls | Whole brain | RD | MCI–AD | −0.018 [−0.053, +0.016] | 0.368 | 0.746 | [−0.048, +0.011] | 0.048 | −0.032 | 0.459 |
| streamline, fixed from controls | Whole brain | AxD | CN–MCI | +0.024 [−0.004, +0.053] | 0.100 | 0.746 | [+0.001, +0.047] | 0.047 | +0.057 | 0.037 |
| streamline, fixed from controls | Whole brain | AxD | CN–AD | +0.024 [−0.004, +0.053] | 0.142 | 0.746 | [+0.001, +0.048] | 0.048 | +0.071 | 0.053 |
| streamline, fixed from controls | Whole brain | AxD | MCI–AD | +0.013 [−0.026, +0.050] | 0.512 | 0.800 | [−0.018, +0.044] | 0.044 | +0.014 | 0.750 |
| streamline, fixed from controls | Limbic | FA | CN–MCI | −0.018 [−0.045, +0.009] | 0.182 | 0.313 | [−0.040, +0.004] | 0.040 | −0.039 | 0.085 |
| streamline, fixed from controls | Limbic | FA | CN–AD | −0.038 [−0.071, −0.004] | 0.024 | 0.058 | [−0.067, −0.008] | 0.067 | −0.094 | 7.0e-04 |
| streamline, fixed from controls | Limbic | FA | MCI–AD | −0.019 [−0.059, +0.023] | 0.376 | 0.525 | [−0.053, +0.016] | 0.053 | −0.055 | 0.131 |
| streamline, fixed from controls | Limbic | MD | CN–MCI | −0.032 [−0.058, −0.008] | 0.009 | 0.038 | [−0.054, −0.012] | 0.054 | −0.087 | 7.2e-04 |
| streamline, fixed from controls | Limbic | MD | CN–AD | −0.030 [−0.057, −0.002] | 0.022 | 0.058 | [−0.052, −0.006] | 0.052 | −0.148 | 5.5e-06 |
| streamline, fixed from controls | Limbic | MD | MCI–AD | −0.008 [−0.042, +0.028] | 0.683 | 0.745 | [−0.037, +0.022] | 0.037 | −0.060 | 0.160 |
| streamline, fixed from controls | Limbic | RD | CN–MCI | −0.033 [−0.058, −0.009] | 0.006 | 0.036 | [−0.054, −0.012] | 0.054 | −0.089 | 3.8e-04 |
| streamline, fixed from controls | Limbic | RD | CN–AD | −0.039 [−0.067, −0.013] | 0.003 | 0.036 | [−0.063, −0.018] | 0.063 | −0.167 | 7.2e-08 |
| streamline, fixed from controls | Limbic | RD | MCI–AD | −0.015 [−0.050, +0.016] | 0.394 | 0.525 | [−0.045, +0.012] | 0.045 | −0.078 | 0.065 |
| streamline, fixed from controls | Limbic | AxD | CN–MCI | −0.022 [−0.051, +0.008] | 0.144 | 0.289 | [−0.047, +0.002] | 0.047 | −0.070 | 0.014 |
| streamline, fixed from controls | Limbic | AxD | CN–AD | −0.009 [−0.041, +0.023] | 0.623 | 0.745 | [−0.036, +0.018] | 0.036 | −0.081 | 0.031 |
| streamline, fixed from controls | Limbic | AxD | MCI–AD | +0.007 [−0.036, +0.048] | 0.757 | 0.757 | [−0.029, +0.041] | 0.041 | −0.011 | 0.809 |

Source: `/data/derivatives/recipe_v4/chains/act10m_r2/iteration6/A3/tables_real/a3_slopes.csv`. Positive = larger effects on longer edges. Bins (control deciles, mm): MNI distance (paper) 30.7 41.3 51.0 58.4 65.1 72.5 80.2 90.5 106.4; streamline, per participant 45.0 67.7 83.9 97.1 110.7 125.6 141.3 158.1 178.0; streamline, fixed from controls 45.3 68.0 83.9 96.1 108.6 123.4 139.5 155.0 171.0.

- MNI, Whole brain: p < 0.05 in 1 (FA CN-AD (+)); BH q < 0.05: none.
- MNI, Limbic: p < 0.05 in 5 (AxD CN-MCI (-), MD CN-AD (-), MD CN-MCI (-), RD CN-AD (-), RD CN-MCI (-)); BH q < 0.05: MD CN-AD (-), MD CN-MCI (-), RD CN-AD (-), RD CN-MCI (-).
- **RR3, streamline, per participant, Whole brain:** changed; p < 0.05: AxD CN-AD (+); BH: none; gained: AxD CN-AD (+); lost: FA CN-AD (+).
- **RR3, streamline, fixed from controls, Whole brain:** changed; p < 0.05: none; BH: none; gained: none; lost: FA CN-AD (+).
- **RR3, streamline, per participant, Limbic:** changed; p < 0.05: RD CN-AD (-), RD CN-MCI (-); BH: none; gained: none; lost: AxD CN-MCI (-), MD CN-AD (-), MD CN-MCI (-).
- **RR3, streamline, fixed from controls, Limbic:** changed; p < 0.05: FA CN-AD (-), MD CN-AD (-), MD CN-MCI (-), RD CN-AD (-), RD CN-MCI (-); BH: MD CN-MCI (-), RD CN-AD (-), RD CN-MCI (-); gained: FA CN-AD (-); lost: AxD CN-MCI (-).

(Mixed model, reported not read: `/data/derivatives/recipe_v4/chains/act10m_r2/iteration6/A3/tables_real/a3_slopes_compare.csv`, test = mixed model.)

## Exception core and coverage

| Core A | Core B | Size A | Size B | Shared | Jaccard | Dice |
|---|---|---|---|---|---|---|
| MNI | PP | 193 | 175 | 78 | 0.269 | 0.424 |
| MNI | CTRL | 193 | 183 | 79 | 0.266 | 0.420 |
| PP | CTRL | 175 | 183 | 162 | 0.827 | 0.905 |

Length mix of each core by the MNI classes (one yardstick):

| Core | Edges | MNI short | MNI mid | MNI long |
|---|---|---|---|---|
| MNI distance (paper) | 193 | 65 | 87 | 41 |
| streamline, per participant | 175 | 45 | 94 | 36 |
| streamline, fixed from controls | 183 | 49 | 98 | 36 |

Coverage of each ruler's core, primary sample (Phase 1 C2 = Table 6's statistic; positive δ = lower coverage in the later group):

| Ruler | Contrast | Core | Own-ruler short/mid/long | δ | p | q | n | Held-out CN core δ (median [2.5–97.5%]) | Share of splits p < .05 | + density + total weight δ |
|---|---|---|---|---|---|---|---|---|---|---|
| MNI distance (paper) | CN–MCI | 193 | 65/87/41 | +0.059 | 0.283 | 0.283 | 316/176 | +0.099 [+0.038, +0.164] | 0.218 | −0.036 (p 0.518) |
| MNI distance (paper) | CN–AD | 193 | 65/87/41 | +0.161 | 0.019 | 0.056 | 316/97 | +0.250 [+0.182, +0.319] | 0.998 | −0.057 (p 0.397) |
| MNI distance (paper) | MCI–AD | 193 | 65/87/41 | +0.102 | 0.167 | 0.251 | 176/97 | +0.158 [+0.131, +0.182] | 0.818 | −0.020 (p 0.787) |
| streamline, per participant | CN–MCI | 175 | 53/88/34 | +0.044 | 0.421 | 0.421 | 316/176 | +0.078 [+0.017, +0.146] | 0.104 | −0.070 (p 0.214) |
| streamline, per participant | CN–AD | 175 | 53/88/34 | +0.229 | 9.0e-04 | 0.003 | 316/97 | +0.289 [+0.233, +0.351] | 1.000 | +0.003 (p 0.962) |
| streamline, per participant | MCI–AD | 175 | 53/88/34 | +0.177 | 0.015 | 0.023 | 176/97 | +0.203 [+0.186, +0.220] | 1.000 | +0.072 (p 0.332) |
| streamline, fixed from controls | CN–MCI | 183 | 57/89/37 | +0.100 | 0.066 | 0.066 | 316/176 | +0.131 [+0.067, +0.200] | 0.564 | −0.023 (p 0.677) |
| streamline, fixed from controls | CN–AD | 183 | 57/89/37 | +0.289 | 3.0e-05 | 9.0e-05 | 316/97 | +0.348 [+0.293, +0.409] | 1.000 | +0.089 (p 0.221) |
| streamline, fixed from controls | MCI–AD | 183 | 57/89/37 | +0.201 | 0.007 | 0.011 | 176/97 | +0.243 [+0.225, +0.259] | 1.000 | +0.102 (p 0.173) |

Source: `/data/derivatives/recipe_v4/chains/act10m_r2/iteration6/A3/tables_real/a3_core.csv`, `a3_core_overlap.csv`, `a3_core_mni_classes.csv`.

- **RR4, streamline, per participant:** coverage changed (q < 0.05 in: CN-AD, MCI-AD).
- **RR4, streamline, fixed from controls:** coverage changed (q < 0.05 in: CN-AD, MCI-AD).

## Reclassification of edges between rulers (present edges, primary sample)

| Per-participant share (mean (SD)) | All | CN | MCI | AD | Pooled, all |
|---|---|---|---|---|---|
| MNI-short edges with own streamline length > 85.1 mm | 0.212 (0.047) | 0.207 (0.047) | 0.215 (0.046) | 0.222 (0.045) | 0.213 |
| MNI-short edges long by the per-participant ruler | 0.022 (0.010) | 0.020 (0.010) | 0.022 (0.009) | 0.025 (0.010) | 0.022 |
| MNI-short edges with control-median length > 85.1 mm | 0.178 (0.004) | 0.177 (0.004) | 0.178 (0.004) | 0.177 (0.004) | 0.177 |
| MNI-short edges long by the fixed-from-controls ruler | 0.007 (0.001) | 0.007 (0.001) | 0.007 (0.001) | 0.007 (0.001) | 0.007 |
| MNI-long edges short by the per-participant ruler | 0.001 (0.002) | 0.001 (0.002) | 0.001 (0.003) | 0.001 (0.002) | 0.001 |
| MNI-long edges short by the fixed ruler | 0.000 (0.000) | 0.000 (0.000) | 0.000 (0.000) | 0.000 (0.000) | 0.000 |
| edges keeping their class, MNI vs per participant | 0.681 (0.019) | 0.685 (0.019) | 0.680 (0.017) | 0.669 (0.019) | 0.680 |
| edges keeping their class, MNI vs fixed | 0.722 (0.003) | 0.723 (0.003) | 0.722 (0.003) | 0.721 (0.004) | 0.722 |
| edges keeping their class, per participant vs fixed | 0.855 (0.032) | 0.858 (0.033) | 0.855 (0.031) | 0.846 (0.030) | 0.854 |
| short-class Jaccard, MNI–per participant | 0.566 (0.018) | 0.570 (0.018) | 0.566 (0.017) | 0.555 (0.018) | 0.565 |
| long-class Jaccard, MNI–per participant | 0.456 (0.048) | 0.461 (0.048) | 0.456 (0.046) | 0.439 (0.048) | 0.454 |
| short-class Jaccard, MNI–fixed | 0.596 (0.004) | 0.596 (0.004) | 0.596 (0.004) | 0.597 (0.005) | 0.596 |
| long-class Jaccard, MNI–fixed | 0.496 (0.008) | 0.497 (0.006) | 0.496 (0.008) | 0.492 (0.011) | 0.496 |
| short-class Jaccard, per participant–fixed | 0.786 (0.037) | 0.790 (0.037) | 0.785 (0.034) | 0.771 (0.037) | 0.783 |
| long-class Jaccard, per participant–fixed | 0.654 (0.065) | 0.654 (0.068) | 0.657 (0.063) | 0.647 (0.057) | 0.653 |
| present edges without a length under the fixed ruler | 0.035 (0.008) | 0.037 (0.008) | 0.034 (0.008) | 0.032 (0.008) | 0.035 |
| ≥ 5 streamlines: MNI-short edges long by the per-participant ruler | 0.007 (0.006) | 0.007 (0.006) | 0.008 (0.006) | 0.009 (0.006) | 0.008 |
| ≥ 5 streamlines: MNI-short edges with own length > 85.1 mm | 0.178 (0.047) | 0.174 (0.047) | 0.181 (0.046) | 0.187 (0.045) | 0.178 |

n: primary 589 (CN 316, MCI 176, AD 97); present edges per participant, median 10062. Source: `/data/derivatives/recipe_v4/chains/act10m_r2/iteration6/A3/tables_real/a3_reclass_participant_summary.csv` (columns <quantity>_mean, _sd).

Group comparisons of the per-participant shares (adjusted for age, sex, education; Cliff's δ, Brunner–Munzel, BH over the three contrasts):

| Quantity | Contrast | δ | p | q |
|---|---|---|---|---|
| present edges without a length under the fixed ruler | CN–MCI | +0.137 | 0.011 | 0.016 |
| present edges without a length under the fixed ruler | CN–AD | +0.278 | 2.8e-05 | 8.5e-05 |
| present edges without a length under the fixed ruler | MCI–AD | +0.157 | 0.034 | 0.034 |
| MNI-short edges with own streamline length > 85.1 mm | CN–MCI | −0.038 | 0.488 | 0.488 |
| MNI-short edges with own streamline length > 85.1 mm | CN–AD | −0.112 | 0.107 | 0.322 |
| MNI-short edges with own streamline length > 85.1 mm | MCI–AD | −0.072 | 0.327 | 0.488 |
| MNI-short edges long by the per-participant ruler | CN–MCI | −0.086 | 0.124 | 0.124 |
| MNI-short edges long by the per-participant ruler | CN–AD | −0.234 | 7.4e-04 | 0.002 |
| MNI-short edges long by the per-participant ruler | MCI–AD | −0.147 | 0.046 | 0.068 |
| MNI-short edges with control-median length > 85.1 mm | CN–MCI | −0.010 | 0.846 | 0.846 |
| MNI-short edges with control-median length > 85.1 mm | CN–AD | +0.019 | 0.778 | 0.846 |
| MNI-short edges with control-median length > 85.1 mm | MCI–AD | +0.027 | 0.719 | 0.846 |
| MNI-short edges long by the fixed-from-controls ruler | CN–MCI | +0.117 | 0.028 | 0.084 |
| MNI-short edges long by the fixed-from-controls ruler | CN–AD | +0.122 | 0.066 | 0.098 |
| MNI-short edges long by the fixed-from-controls ruler | MCI–AD | +0.010 | 0.894 | 0.894 |
| MNI-long edges short by the per-participant ruler | CN–MCI | −0.014 | 0.796 | 0.796 |
| MNI-long edges short by the per-participant ruler | CN–AD | −0.107 | 0.137 | 0.290 |
| MNI-long edges short by the per-participant ruler | MCI–AD | −0.098 | 0.193 | 0.290 |
| MNI-long edges short by the fixed ruler | CN–MCI | +0.000 |  |  |
| MNI-long edges short by the fixed ruler | CN–AD | +0.000 |  |  |
| MNI-long edges short by the fixed ruler | MCI–AD | +0.000 |  |  |
| edges keeping their class, MNI vs per participant | CN–MCI | +0.189 | 3.3e-04 | 3.3e-04 |
| edges keeping their class, MNI vs per participant | CN–AD | +0.502 | 4.0e-17 | 1.2e-16 |
| edges keeping their class, MNI vs per participant | MCI–AD | +0.367 | 1.4e-07 | 2.1e-07 |
| edges keeping their class, MNI vs fixed | CN–MCI | +0.170 | 0.002 | 0.002 |
| edges keeping their class, MNI vs fixed | CN–AD | +0.403 | 2.2e-09 | 6.7e-09 |
| edges keeping their class, MNI vs fixed | MCI–AD | +0.268 | 2.8e-04 | 4.2e-04 |
| edges keeping their class, per participant vs fixed | CN–MCI | +0.118 | 0.027 | 0.027 |
| edges keeping their class, per participant vs fixed | CN–AD | +0.297 | 3.2e-06 | 9.7e-06 |
| edges keeping their class, per participant vs fixed | MCI–AD | +0.206 | 0.005 | 0.007 |
| ≥ 5 streamlines: MNI-short edges long by the per-participant ruler | CN–MCI | −0.013 | 0.822 | 0.822 |
| ≥ 5 streamlines: MNI-short edges long by the per-participant ruler | CN–AD | −0.154 | 0.031 | 0.092 |
| ≥ 5 streamlines: MNI-short edges long by the per-participant ruler | MCI–AD | −0.135 | 0.064 | 0.096 |
| ≥ 5 streamlines: MNI-short edges with own length > 85.1 mm | CN–MCI | −0.021 | 0.710 | 0.710 |
| ≥ 5 streamlines: MNI-short edges with own length > 85.1 mm | CN–AD | −0.089 | 0.204 | 0.485 |
| ≥ 5 streamlines: MNI-short edges with own length > 85.1 mm | MCI–AD | −0.073 | 0.324 | 0.485 |
| short-class Jaccard, MNI–per participant | CN–MCI | +0.106 | 0.053 | 0.053 |
| short-class Jaccard, MNI–per participant | CN–AD | +0.431 | 1.0e-11 | 3.1e-11 |
| short-class Jaccard, MNI–per participant | MCI–AD | +0.343 | 7.9e-07 | 1.2e-06 |
| long-class Jaccard, MNI–per participant | CN–MCI | +0.134 | 0.013 | 0.013 |
| long-class Jaccard, MNI–per participant | CN–AD | +0.349 | 5.9e-08 | 1.8e-07 |
| long-class Jaccard, MNI–per participant | MCI–AD | +0.231 | 0.001 | 0.002 |
| short-class Jaccard, MNI–fixed | CN–MCI | +0.055 | 0.308 | 0.308 |
| short-class Jaccard, MNI–fixed | CN–AD | −0.101 | 0.150 | 0.224 |
| short-class Jaccard, MNI–fixed | MCI–AD | −0.151 | 0.043 | 0.128 |
| long-class Jaccard, MNI–fixed | CN–MCI | +0.044 | 0.421 | 0.421 |
| long-class Jaccard, MNI–fixed | CN–AD | +0.239 | 4.6e-04 | 0.001 |
| long-class Jaccard, MNI–fixed | MCI–AD | +0.192 | 0.009 | 0.013 |
| short-class Jaccard, per participant–fixed | CN–MCI | +0.144 | 0.007 | 0.007 |
| short-class Jaccard, per participant–fixed | CN–AD | +0.339 | 8.9e-08 | 2.7e-07 |
| short-class Jaccard, per participant–fixed | MCI–AD | +0.219 | 0.003 | 0.004 |
| long-class Jaccard, per participant–fixed | CN–MCI | +0.053 | 0.327 | 0.327 |
| long-class Jaccard, per participant–fixed | CN–AD | +0.187 | 0.004 | 0.012 |
| long-class Jaccard, per participant–fixed | MCI–AD | +0.141 | 0.053 | 0.079 |

Source: `/data/derivatives/recipe_v4/chains/act10m_r2/iteration6/A3/tables_real/a3_reclass_group_tests.csv`.

- **RR5, streamline, per participant:** class membership differs between groups for: MNI-short edges long by the per-participant ruler, CN-AD (δ −0.234, q 0.002); short-class Jaccard, MNI–per participant, CN-AD (δ +0.431, q 3.1e-11); short-class Jaccard, MNI–per participant, MCI-AD (δ +0.343, q 1.2e-06); long-class Jaccard, MNI–per participant, CN-MCI (δ +0.134, q 0.013); long-class Jaccard, MNI–per participant, CN-AD (δ +0.349, q 1.8e-07); long-class Jaccard, MNI–per participant, MCI-AD (δ +0.231, q 0.002).
- **RR5, streamline, fixed from controls:** class membership differs between groups for: present edges without a length under the fixed ruler, CN-MCI (δ +0.137, q 0.016); present edges without a length under the fixed ruler, CN-AD (δ +0.278, q 8.5e-05); present edges without a length under the fixed ruler, MCI-AD (δ +0.157, q 0.034).

Weak-edge sensitivity of the fixed ruler (controls with ≥ 5 streamlines on the edge): 7930 edges defined (7930 in both rulers), boundaries 70.6 / 137.2 mm; 770 of the 7930 edges change class; edge-set Jaccard short 0.794, long 0.479; median length change 0.01 mm. Source: `/data/derivatives/recipe_v4/chains/act10m_r2/iteration6/A3/tables_real/a3_ruler_coverage.json`.

Participant × present-edge cross-tables per group (MNI × per participant, MNI × fixed, per participant × fixed): `/data/derivatives/recipe_v4/chains/act10m_r2/iteration6/A3/tables_real/a3_reclass_crosstab.csv`.

- **RR6:** no statement on which ruler is right.


## Conventions and run record
- δ(first, second) = P(first > second) − P(first < second), as in the paper: for the reclassification shares a positive δ means a
  higher share in the first-named group (e.g. CN–AD δ = −0.234 for "MNI-short edges long by the per-participant ruler" = more
  such edges in AD; positive Jaccard δ = class sets closer to the MNI classes in the first-named group).
- A4's rules applied to every condition of each streamline root (C0–C8, all and exception edges, P2 schemes, slopes):
  `/data/derivatives/recipe_v4/chains/act10m_r2/iteration6/A3/tables_real/a4_tost_pp/` and `/data/derivatives/recipe_v4/chains/act10m_r2/iteration6/A3/tables_real/a4_tost_ctrl/` (174 of 174 stored 95% intervals reproduced from the draws on each).
- Run: spec frozen 2026-11-18 06:37 UTC (FREEZE_it6.md, A3 line); control ruler from 316 controls; both trees 35 of 35 stages
  (06:37–08:13 UTC); labels-at-scan Phases 1–3, 54 of 54 stages (08:13–08:27 UTC); every 95% interval of the tables above
  reproduced exactly from the saved draws (18 of 18 short-minus-long rows, 72 of 72 slopes; `a3_meta.json`); the quality-control
  flags and the primary n (CN 316, MCI 176, AD 97) are those of the paper's labels-at-scan run under all three rulers.
- Rehearsal on permuted labels (seed 20261118) ran the same code end to end before the freeze; its results are not quoted.
