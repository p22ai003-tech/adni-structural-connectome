# A5 — Prediction with within-fold vendor harmonisation, a corrected permutation test, a vendor-indicator baseline and Extra Trees

Results of the frozen specification tools/iteration6/A5/SPEC_A5.md (sha256 88fcd97b7ddb…, frozen 2026-11-18T05:56:16Z); code a5_engine.py (sha256 c8128e79dbe6…). Outputs: /data/derivatives/recipe_v4/chains/act10m_r2/iteration6/A5/run/ (models.csv, comparisons.csv, combat_check.json, notes.json). Labels: real. Post hoc analysis.

Primary sample (ADNI-3, diagnosis at the scan, after quality control), the participants with each score; 5-fold cross-validation repeated 20 times with Phase 4's folds; gains are paired differences in out-of-sample R² (AUC for CDR >= 0.5) with 95% intervals from 2,000 participant resamples — the same resamples as the Phase 4 interval of the same comparison. 'Phase 4' columns = the pipeline without harmonisation (identical to Table 7); 'ComBat' = vendor ComBat fitted inside every training fold (diagnosis, sex, age and education protected) and applied to the held-out fold. Permutation p: Phase 4's test (no vendor term) and the corrected test (vendor in the reduced model, shuffles within vendor x diagnosis, whole pipeline re-run; 500 permutations, so the smallest possible p is 0.002). Intervals are not adjusted for the four primary scores.

Run time: 1689 s on 32 processes.

Definitions (Phase 4's): a gain is the mean over the 20 repeats of the per-repeat difference; its interval is the bootstrap of the difference computed on the repeat-averaged predictions. Where per-repeat predictions are unstable (small groups) the mean can fall outside the interval: Executive composite in AD, combat C+F1-4 vs C: -0.112 [-0.082, +0.022]. Every verdict below uses the interval.

## 1. Check of the held-out ComBat transform (one fold)

CDR sum of boxes, repeat 0, fold 0 (457 training, 115 held-out rows, 108 connectome features). Source: combat_check.json.

| Check | Value | Rule |
|---|---|---|
| (a) batch only: held-out transform applied to the training rows vs neuroCombat's output, max abs difference / SD | 0.0e+00 | <= 1e-8: pass |
| (b) with protected covariates: residual of the identity (difference = (covariate part − training mean) x (1/sqrt(delta*) − 1)), max / SD | 2.1e-14 | <= 1e-8: pass |
| (b) size of that term on the training rows, median / 99th percentile / max (in feature SD) | 0.009 / 0.111 / 0.445 | reported |
| delta* (vendor variance factors), range | 0.51 – 2.22 | reported |
| (c) held-out rows vs a fit on training + held-out rows: per-feature correlation, median (min) | 0.9991 (0.9932) | reported |
| (c) abs difference / SD, median (max) | 0.018 (0.43) | reported (unharmonised vs full fit: median 0.232) |

Largest number of connectome features left unharmonised in any training fold (C3's rule: fewer than 3 values or zero SD in a vendor): 0 (models.csv, max_unharmonised_features).

## 2. Table 7 with within-fold ComBat

Source: models.csv (mean), comparisons.csv (diff, diff_lo, diff_hi, perm_p); model keys ridge|none|C+Dx, ridge|raw|… (Phase 4) and ridge|combat|… (ComBat). Phase 4 permutation p from scan/phase4/results/comparisons.csv.

| Score | n (CN / MCI / AD) | C+Dx R² | C+connectome R², Phase 4 / ComBat | C+Dx+connectome R², Phase 4 / ComBat | Gain over diagnosis, Phase 4 | Gain over diagnosis, ComBat | Permutation p, Phase 4 / corrected |
|---|---|---|---|---|---|---|---|
| CDR sum of boxes | 572 (304 / 171 / 97) | 0.647 | 0.245 / 0.241 | 0.642 / 0.639 | -0.005 [-0.028, +0.030] | -0.008 [-0.031, +0.028] | 0.002 / 0.002 |
| ADAS-Cog 13 | 511 (282 / 146 / 83) | 0.659 | 0.323 / 0.318 | 0.652 / 0.650 | -0.006 [-0.032, +0.035] | -0.009 [-0.034, +0.034] | 0.008 / 0.006 |
| Memory composite | 584 (314 / 173 / 97) | 0.627 | 0.338 / 0.334 | 0.620 / 0.612 | -0.007 [-0.025, +0.021] | -0.015 [-0.033, +0.013] | 0.002 / 0.008 |
| Executive composite | 583 (314 / 173 / 96) | 0.352 | 0.155 / 0.159 | 0.342 / 0.345 | -0.010 [-0.035, +0.031] | -0.007 [-0.031, +0.036] | 0.004 / 0.004 |
| MMSE | 582 (313 / 173 / 96) | 0.540 | 0.248 / 0.252 | 0.528 / 0.528 | -0.012 [-0.036, +0.028] | -0.012 [-0.036, +0.030] | 0.004 / 0.006 |
| FAQ | 493 (272 / 136 / 85) | 0.682 | 0.229 / 0.236 | 0.664 / 0.659 | -0.017 [-0.036, +0.016] | -0.023 [-0.041, +0.013] | 0.010 / 0.014 |
| CDR >= 0.5 (AUC) | 572 (304 / 171 / 97) | 0.952 | 0.744 / 0.740 | 0.947 / 0.945 | -0.004 [-0.015, +0.005] | -0.006 [-0.017, +0.002] | 0.770 / 0.838 |

### Gain over covariates alone (C+connectome vs C)

| Score | Gain, Phase 4 | Gain, ComBat | Permutation p, Phase 4 / corrected |
|---|---|---|---|
| CDR sum of boxes | +0.203 [+0.125, +0.301] | +0.199 [+0.122, +0.297] | 0.002 / 0.002 |
| ADAS-Cog 13 | +0.222 [+0.139, +0.322] | +0.217 [+0.131, +0.321] | 0.002 / 0.002 |
| Memory composite | +0.168 [+0.117, +0.240] | +0.164 [+0.113, +0.236] | 0.002 / 0.002 |
| Executive composite | +0.098 [+0.051, +0.159] | +0.103 [+0.053, +0.167] | 0.002 / 0.002 |
| MMSE | +0.179 [+0.114, +0.258] | +0.183 [+0.116, +0.263] | 0.002 / 0.002 |
| FAQ | +0.193 [+0.119, +0.289] | +0.201 [+0.124, +0.298] | 0.002 / 0.002 |
| CDR >= 0.5 (AUC) | +0.094 [+0.056, +0.140] | +0.090 [+0.052, +0.135] | 0.002 / 0.002 |

### Within diagnostic groups (C+connectome vs C)

| Score | Group | n | Gain, Phase 4 | Gain, ComBat | Permutation p, Phase 4 / corrected |
|---|---|---|---|---|---|
| CDR sum of boxes | CN | 304 | +0.010 [-0.032, +0.039] | -0.003 [-0.031, +0.017] | 0.046 / 0.561 |
| CDR sum of boxes | MCI | 171 | -0.008 [-0.040, +0.024] | -0.0005 [-0.034, +0.032] | 0.535 / 0.447 |
| CDR sum of boxes | AD | 97 | +0.110 [-0.001, +0.237] | +0.114 [+0.001, +0.245] | 0.002 / 0.002 |
| ADAS-Cog 13 | CN | 282 | -0.081 [-0.122, -0.015] | -0.096 [-0.140, -0.026] | 0.439 / 0.601 |
| ADAS-Cog 13 | MCI | 146 | -0.130 [-0.245, -0.013] | -0.142 [-0.299, -0.003] | 0.559 / 0.752 |
| ADAS-Cog 13 | AD | 83 | +0.085 [-0.014, +0.207] | +0.084 [-0.022, +0.199] | 0.004 / 0.004 |
| Memory composite | CN | 314 | -0.044 [-0.090, +0.021] | -0.067 [-0.113, -0.0002] | 0.188 / 0.543 |
| Memory composite | MCI | 173 | -0.023 [-0.114, +0.095] | -0.048 [-0.125, +0.060] | 0.136 / 0.309 |
| Memory composite | AD | 97 | +0.040 [-0.002, +0.198] | +0.081 [-0.003, +0.190] | 0.002 / 0.004 |
| Executive composite | CN | 314 | +0.029 [-0.013, +0.078] | +0.034 [-0.014, +0.091] | 0.008 / 0.002 |
| Executive composite | MCI | 173 | -0.059 [-0.106, -0.002] | -0.037 [-0.094, +0.022] | 0.609 / 0.158 |
| Executive composite | AD | 96 | -0.018 [-0.054, +0.028] | -0.112 [-0.082, +0.022] | 0.385 / 0.932 |
| MMSE | CN | 313 | -0.046 [-0.079, +0.003] | -0.037 [-0.075, +0.012] | 0.561 / 0.271 |
| MMSE | MCI | 173 | -0.063 [-0.165, +0.038] | -0.104 [-0.260, +0.028] | 0.970 / 1.000 |
| MMSE | AD | 96 | +0.049 [-0.025, +0.171] | +0.066 [-0.018, +0.170] | 0.046 / 0.006 |
| FAQ | CN | 272 | -0.012 [-0.044, +0.039] | -0.012 [-0.051, +0.040] | 0.325 / 0.275 |
| FAQ | MCI | 136 | -0.006 [-0.017, +0.010] | -0.004 [-0.012, +0.006] | 0.635 / 0.671 |
| FAQ | AD | 85 | +0.083 [-0.007, +0.180] | +0.067 [-0.021, +0.167] | 0.002 / 0.002 |
| CDR >= 0.5 (AUC) | CN | 304 | +0.052 [-0.066, +0.252] | -0.011 [-0.088, +0.198] | 0.168 / 0.443 |
| CDR >= 0.5 (AUC) | MCI | 171 | -0.105 [-0.354, -0.033] | -0.036 [-0.223, +0.051] | 0.780 / 0.445 |

### Nested ladder and single families (ComBat beside Phase 4)

| Score | Comparison | Gain, Phase 4 | Gain, ComBat |
|---|---|---|---|
| CDR sum of boxes | C+F1 vs C | +0.163 [+0.096, +0.235] | +0.176 [+0.102, +0.254] |
| CDR sum of boxes | C+F1-2 vs C+F1 | +0.036 [+0.001, +0.068] | +0.022 [-0.005, +0.050] |
| CDR sum of boxes | C+F1-3 vs C+F1-2 | +0.013 [-0.028, +0.058] | +0.007 [-0.033, +0.045] |
| CDR sum of boxes | C+F1-4 vs C+F1-3 | -0.009 [-0.022, +0.011] | -0.006 [-0.018, +0.015] |
| CDR sum of boxes | C+Dx vs C | +0.605 [+0.547, +0.661] | (no connectome feature) |
| CDR sum of boxes | C+Dx+F1 vs C+Dx | +0.007 [-0.008, +0.025] | +0.008 [-0.008, +0.028] |
| CDR sum of boxes | C+Dx+F1-2 vs C+Dx+F1 | +0.001 [-0.010, +0.015] | -0.004 [-0.014, +0.009] |
| CDR sum of boxes | C+Dx+F1-3 vs C+Dx+F1-2 | -0.003 [-0.015, +0.015] | -0.003 [-0.016, +0.016] |
| CDR sum of boxes | C+Dx+F1-4 vs C+Dx+F1-3 | -0.010 [-0.016, -0.002] | -0.009 [-0.016, +0.0001] |
| CDR sum of boxes | C+Dx+F2 vs C+Dx | +0.010 [-0.011, +0.035] | +0.005 [-0.015, +0.031] |
| CDR sum of boxes | C+Dx+F3 vs C+Dx | -0.002 [-0.020, +0.024] | -0.002 [-0.020, +0.024] |
| CDR sum of boxes | C+Dx+F4 vs C+Dx | -0.0005 [-0.016, +0.019] | +0.001 [-0.016, +0.023] |
| CDR sum of boxes | C+Dx+F1-4 vs C+F1-4 | +0.398 [+0.326, +0.462] | +0.398 [+0.326, +0.466] |
| ADAS-Cog 13 | C+F1 vs C | +0.153 [+0.084, +0.226] | +0.173 [+0.101, +0.249] |
| ADAS-Cog 13 | C+F1-2 vs C+F1 | +0.049 [+0.015, +0.087] | +0.025 [-0.002, +0.060] |
| ADAS-Cog 13 | C+F1-3 vs C+F1-2 | +0.022 [-0.018, +0.067] | +0.020 [-0.020, +0.064] |
| ADAS-Cog 13 | C+F1-4 vs C+F1-3 | -0.002 [-0.017, +0.017] | -0.002 [-0.016, +0.017] |
| ADAS-Cog 13 | C+Dx vs C | +0.557 [+0.486, +0.617] | (no connectome feature) |
| ADAS-Cog 13 | C+Dx+F1 vs C+Dx | +0.005 [-0.010, +0.024] | +0.007 [-0.010, +0.028] |
| ADAS-Cog 13 | C+Dx+F1-2 vs C+Dx+F1 | +0.002 [-0.009, +0.016] | -0.003 [-0.014, +0.010] |
| ADAS-Cog 13 | C+Dx+F1-3 vs C+Dx+F1-2 | -0.005 [-0.022, +0.015] | -0.006 [-0.022, +0.015] |
| ADAS-Cog 13 | C+Dx+F1-4 vs C+Dx+F1-3 | -0.008 [-0.015, +0.002] | -0.007 [-0.013, +0.003] |
| ADAS-Cog 13 | C+Dx+F2 vs C+Dx | +0.008 [-0.013, +0.035] | +0.006 [-0.018, +0.035] |
| ADAS-Cog 13 | C+Dx+F3 vs C+Dx | -0.002 [-0.024, +0.029] | -0.0005 [-0.022, +0.033] |
| ADAS-Cog 13 | C+Dx+F4 vs C+Dx | +0.005 [-0.008, +0.023] | +0.004 [-0.009, +0.022] |
| ADAS-Cog 13 | C+Dx+F1-4 vs C+F1-4 | +0.329 [+0.263, +0.387] | +0.331 [+0.265, +0.390] |
| Memory composite | C+F1 vs C | +0.090 [+0.044, +0.141] | +0.117 [+0.065, +0.168] |
| Memory composite | C+F1-2 vs C+F1 | +0.041 [+0.016, +0.068] | +0.018 [+0.0005, +0.037] |
| Memory composite | C+F1-3 vs C+F1-2 | +0.019 [-0.009, +0.051] | +0.011 [-0.015, +0.042] |
| Memory composite | C+F1-4 vs C+F1-3 | +0.018 [-0.002, +0.042] | +0.018 [-0.0003, +0.040] |
| Memory composite | C+Dx vs C | +0.457 [+0.394, +0.518] | (no connectome feature) |
| Memory composite | C+Dx+F1 vs C+Dx | -0.004 [-0.012, +0.007] | -0.002 [-0.012, +0.010] |
| Memory composite | C+Dx+F1-2 vs C+Dx+F1 | +0.003 [-0.006, +0.013] | -0.004 [-0.011, +0.004] |
| Memory composite | C+Dx+F1-3 vs C+Dx+F1-2 | -0.003 [-0.015, +0.012] | -0.006 [-0.017, +0.011] |
| Memory composite | C+Dx+F1-4 vs C+Dx+F1-3 | -0.002 [-0.011, +0.010] | -0.002 [-0.011, +0.009] |
| Memory composite | C+Dx+F2 vs C+Dx | -0.0002 [-0.013, +0.017] | -0.005 [-0.018, +0.012] |
| Memory composite | C+Dx+F3 vs C+Dx | -0.003 [-0.015, +0.018] | -0.005 [-0.018, +0.016] |
| Memory composite | C+Dx+F4 vs C+Dx | +0.001 [-0.010, +0.016] | -0.002 [-0.013, +0.013] |
| Memory composite | C+Dx+F1-4 vs C+F1-4 | +0.282 [+0.232, +0.326] | +0.278 [+0.230, +0.322] |
| Executive composite | C+F1 vs C | +0.076 [+0.031, +0.127] | +0.099 [+0.048, +0.155] |
| Executive composite | C+F1-2 vs C+F1 | +0.013 [-0.004, +0.032] | +0.005 [-0.010, +0.019] |
| Executive composite | C+F1-3 vs C+F1-2 | +0.021 [-0.002, +0.050] | +0.014 [-0.008, +0.041] |
| Executive composite | C+F1-4 vs C+F1-3 | -0.012 [-0.027, +0.006] | -0.015 [-0.027, +0.002] |
| Executive composite | C+Dx vs C | +0.296 [+0.228, +0.356] | (no connectome feature) |
| Executive composite | C+Dx+F1 vs C+Dx | +0.003 [-0.013, +0.024] | +0.011 [-0.010, +0.035] |
| Executive composite | C+Dx+F1-2 vs C+Dx+F1 | +0.003 [-0.009, +0.016] | -0.0003 [-0.011, +0.012] |
| Executive composite | C+Dx+F1-3 vs C+Dx+F1-2 | -0.0005 [-0.016, +0.020] | -0.002 [-0.016, +0.018] |
| Executive composite | C+Dx+F1-4 vs C+Dx+F1-3 | -0.016 [-0.024, -0.003] | -0.015 [-0.023, -0.003] |
| Executive composite | C+Dx+F2 vs C+Dx | +0.008 [-0.014, +0.034] | +0.013 [-0.010, +0.042] |
| Executive composite | C+Dx+F3 vs C+Dx | -0.001 [-0.021, +0.029] | +0.004 [-0.019, +0.037] |
| Executive composite | C+Dx+F4 vs C+Dx | -0.020 [-0.035, +0.003] | -0.022 [-0.037, -0.001] |
| Executive composite | C+Dx+F1-4 vs C+F1-4 | +0.187 [+0.137, +0.237] | +0.186 [+0.138, +0.235] |
| MMSE | C+F1 vs C | +0.102 [+0.042, +0.167] | +0.133 [+0.067, +0.199] |
| MMSE | C+F1-2 vs C+F1 | +0.030 [-0.004, +0.063] | +0.013 [-0.012, +0.041] |
| MMSE | C+F1-3 vs C+F1-2 | +0.040 [+0.002, +0.075] | +0.029 [-0.006, +0.061] |
| MMSE | C+F1-4 vs C+F1-3 | +0.007 [-0.011, +0.030] | +0.008 [-0.008, +0.030] |
| MMSE | C+Dx vs C | +0.471 [+0.391, +0.540] | (no connectome feature) |
| MMSE | C+Dx+F1 vs C+Dx | -0.001 [-0.015, +0.017] | +0.006 [-0.010, +0.026] |
| MMSE | C+Dx+F1-2 vs C+Dx+F1 | +0.0002 [-0.011, +0.013] | -0.008 [-0.017, +0.004] |
| MMSE | C+Dx+F1-3 vs C+Dx+F1-2 | -0.003 [-0.019, +0.014] | -0.005 [-0.021, +0.013] |
| MMSE | C+Dx+F1-4 vs C+Dx+F1-3 | -0.007 [-0.016, +0.005] | -0.005 [-0.015, +0.007] |
| MMSE | C+Dx+F2 vs C+Dx | +0.001 [-0.017, +0.026] | +0.0003 [-0.019, +0.027] |
| MMSE | C+Dx+F3 vs C+Dx | +0.001 [-0.019, +0.031] | +0.001 [-0.021, +0.032] |
| MMSE | C+Dx+F4 vs C+Dx | -0.003 [-0.015, +0.016] | -0.004 [-0.016, +0.015] |
| MMSE | C+Dx+F1-4 vs C+F1-4 | +0.280 [+0.224, +0.330] | +0.276 [+0.220, +0.327] |
| FAQ | C+F1 vs C | +0.144 [+0.080, +0.217] | +0.170 [+0.097, +0.249] |
| FAQ | C+F1-2 vs C+F1 | +0.035 [+0.0000, +0.069] | +0.022 [-0.005, +0.051] |
| FAQ | C+F1-3 vs C+F1-2 | +0.023 [-0.015, +0.067] | +0.015 [-0.020, +0.053] |
| FAQ | C+F1-4 vs C+F1-3 | -0.009 [-0.023, +0.011] | -0.006 [-0.021, +0.013] |
| FAQ | C+Dx vs C | +0.646 [+0.551, +0.720] | (no connectome feature) |
| FAQ | C+Dx+F1 vs C+Dx | +0.005 [-0.007, +0.020] | +0.006 [-0.007, +0.024] |
| FAQ | C+Dx+F1-2 vs C+Dx+F1 | -0.006 [-0.013, +0.005] | -0.009 [-0.017, +0.002] |
| FAQ | C+Dx+F1-3 vs C+Dx+F1-2 | -0.007 [-0.017, +0.010] | -0.008 [-0.018, +0.009] |
| FAQ | C+Dx+F1-4 vs C+Dx+F1-3 | -0.010 [-0.016, -0.002] | -0.013 [-0.018, -0.004] |
| FAQ | C+Dx+F2 vs C+Dx | -0.001 [-0.017, +0.021] | -0.003 [-0.019, +0.021] |
| FAQ | C+Dx+F3 vs C+Dx | -0.007 [-0.022, +0.018] | -0.008 [-0.025, +0.019] |
| FAQ | C+Dx+F4 vs C+Dx | -0.011 [-0.023, +0.005] | -0.011 [-0.024, +0.005] |
| FAQ | C+Dx+F1-4 vs C+F1-4 | +0.436 [+0.351, +0.501] | +0.423 [+0.339, +0.491] |
| CDR >= 0.5 (AUC) | C+F1 vs C | +0.101 [+0.061, +0.146] | +0.100 [+0.059, +0.143] |
| CDR >= 0.5 (AUC) | C+F1-2 vs C+F1 | +0.007 [-0.002, +0.016] | +0.003 [-0.003, +0.011] |
| CDR >= 0.5 (AUC) | C+F1-3 vs C+F1-2 | -0.0001 [-0.015, +0.015] | -0.002 [-0.016, +0.013] |
| CDR >= 0.5 (AUC) | C+F1-4 vs C+F1-3 | -0.014 [-0.022, -0.004] | -0.011 [-0.021, -0.002] |
| CDR >= 0.5 (AUC) | C+Dx vs C | +0.302 [+0.260, +0.345] | (no connectome feature) |
| CDR >= 0.5 (AUC) | C+Dx+F1 vs C+Dx | +0.003 [-0.007, +0.013] | -0.003 [-0.013, +0.006] |
| CDR >= 0.5 (AUC) | C+Dx+F1-2 vs C+Dx+F1 | -0.003 [-0.008, +0.001] | -0.001 [-0.006, +0.004] |
| CDR >= 0.5 (AUC) | C+Dx+F1-3 vs C+Dx+F1-2 | +0.001 [-0.009, +0.012] | +0.003 [-0.005, +0.015] |
| CDR >= 0.5 (AUC) | C+Dx+F1-4 vs C+Dx+F1-3 | -0.006 [-0.011, -0.002] | -0.006 [-0.011, -0.003] |
| CDR >= 0.5 (AUC) | C+Dx+F2 vs C+Dx | +0.0002 [-0.009, +0.009] | -0.003 [-0.013, +0.004] |
| CDR >= 0.5 (AUC) | C+Dx+F3 vs C+Dx | +0.001 [-0.010, +0.012] | -0.001 [-0.012, +0.010] |
| CDR >= 0.5 (AUC) | C+Dx+F4 vs C+Dx | -0.003 [-0.013, +0.005] | -0.004 [-0.013, +0.004] |
| CDR >= 0.5 (AUC) | C+Dx+F1-4 vs C+F1-4 | +0.203 [+0.165, +0.236] | +0.206 [+0.168, +0.240] |

Ladder steps and single families whose interval excludes zero in either column: CDR sum of boxes C+F1 vs C: Phase 4 +0.163 [+0.096, +0.235], ComBat +0.176 [+0.102, +0.254]; CDR sum of boxes C+F1-2 vs C+F1: Phase 4 +0.036 [+0.001, +0.068], ComBat +0.022 [-0.005, +0.050]; CDR sum of boxes C+Dx+F1-4 vs C+Dx+F1-3: Phase 4 -0.010 [-0.016, -0.002], ComBat -0.009 [-0.016, +0.0001]; ADAS-Cog 13 C+F1 vs C: Phase 4 +0.153 [+0.084, +0.226], ComBat +0.173 [+0.101, +0.249]; ADAS-Cog 13 C+F1-2 vs C+F1: Phase 4 +0.049 [+0.015, +0.087], ComBat +0.025 [-0.002, +0.060]; Memory composite C+F1 vs C: Phase 4 +0.090 [+0.044, +0.141], ComBat +0.117 [+0.065, +0.168]; Memory composite C+F1-2 vs C+F1: Phase 4 +0.041 [+0.016, +0.068], ComBat +0.018 [+0.0005, +0.037]; Executive composite C+F1 vs C: Phase 4 +0.076 [+0.031, +0.127], ComBat +0.099 [+0.048, +0.155]; Executive composite C+Dx+F1-4 vs C+Dx+F1-3: Phase 4 -0.016 [-0.024, -0.003], ComBat -0.015 [-0.023, -0.003]; Executive composite C+Dx+F4 vs C+Dx: Phase 4 -0.020 [-0.035, +0.003], ComBat -0.022 [-0.037, -0.001]; MMSE C+F1 vs C: Phase 4 +0.102 [+0.042, +0.167], ComBat +0.133 [+0.067, +0.199]; MMSE C+F1-3 vs C+F1-2: Phase 4 +0.040 [+0.002, +0.075], ComBat +0.029 [-0.006, +0.061]; FAQ C+F1 vs C: Phase 4 +0.144 [+0.080, +0.217], ComBat +0.170 [+0.097, +0.249]; FAQ C+F1-2 vs C+F1: Phase 4 +0.035 [+0.0000, +0.069], ComBat +0.022 [-0.005, +0.051]; FAQ C+Dx+F1-4 vs C+Dx+F1-3: Phase 4 -0.010 [-0.016, -0.002], ComBat -0.013 [-0.018, -0.004]; CDR >= 0.5 (AUC) C+F1 vs C: Phase 4 +0.101 [+0.061, +0.146], ComBat +0.100 [+0.059, +0.143]; CDR >= 0.5 (AUC) C+F1-4 vs C+F1-3: Phase 4 -0.014 [-0.022, -0.004], ComBat -0.011 [-0.021, -0.002]; CDR >= 0.5 (AUC) C+Dx+F1-4 vs C+Dx+F1-3: Phase 4 -0.006 [-0.011, -0.002], ComBat -0.006 [-0.011, -0.003].

## 3. Vendor-indicator baseline (raw features)

Source: models.csv / comparisons.csv, keys ridge|none|C+Dx+V and ridge|raw|C+Dx+V+F1-4.

| Score | C+Dx R² | C+Dx+V R² | Gain of V over C+Dx | C+Dx+V+connectome R² | Gain over C+Dx+V | Permutation p (corrected) |
|---|---|---|---|---|---|---|
| CDR sum of boxes | 0.647 | 0.644 | -0.003 [-0.003, -0.002] | 0.641 | -0.004 [-0.025, +0.033] | 0.002 |
| ADAS-Cog 13 | 0.659 | 0.659 | +0.0002 [-0.005, +0.006] | 0.651 | -0.008 [-0.035, +0.032] | 0.006 |
| Memory composite | 0.627 | 0.634 | +0.007 [-0.002, +0.016] | 0.623 | -0.011 [-0.027, +0.017] | 0.004 |
| Executive composite | 0.352 | 0.351 | -0.002 [-0.008, +0.006] | 0.342 | -0.009 [-0.034, +0.030] | 0.004 |
| MMSE | 0.540 | 0.542 | +0.002 [-0.004, +0.009] | 0.532 | -0.010 [-0.034, +0.027] | 0.004 |
| FAQ | 0.682 | 0.681 | -0.001 [-0.004, +0.003] | 0.662 | -0.018 [-0.037, +0.017] | 0.018 |
| CDR >= 0.5 (AUC) | 0.952 | 0.956 | +0.004 [-0.004, +0.011] | 0.948 | -0.008 [-0.019, +0.002] | 0.884 |

## 4. Extra Trees on the same folds (ComBat features; 500 trees, min_samples_leaf 5, max_features 0.33; not tuned)

Source: models.csv (mean, lo, hi = 2.5th–97.5th percentile over repeats), comparisons.csv; keys et|none|C+Dx, et|combat|C+Dx+F1-4, ridge|none|C+Dx.

| Score | Ridge C+Dx R² | ET C+Dx R² | ET C+Dx+connectome R² [repeats 2.5–97.5%] | Best baseline | Gain over best baseline | Gain over ridge C+Dx | Gain over ET C+Dx |
|---|---|---|---|---|---|---|---|
| CDR sum of boxes | 0.647 | 0.582 | 0.664 [0.647, 0.673] | ridge C+Dx | +0.016 [-0.024, +0.063] | +0.016 [-0.024, +0.063] | +0.081 [+0.035, +0.123] |
| ADAS-Cog 13 | 0.659 | 0.599 | 0.681 [0.673, 0.689] | ridge C+Dx | +0.023 [-0.006, +0.056] | +0.023 [-0.006, +0.056] | +0.082 [+0.043, +0.117] |
| Memory composite | 0.627 | 0.581 | 0.623 [0.616, 0.631] | ridge C+Dx | -0.004 [-0.024, +0.022] | -0.004 [-0.024, +0.022] | +0.042 [+0.020, +0.067] |
| Executive composite | 0.352 | 0.321 | 0.378 [0.359, 0.391] | ridge C+Dx | +0.026 [-0.003, +0.064] | +0.026 [-0.003, +0.064] | +0.057 [+0.022, +0.096] |
| MMSE | 0.540 | 0.495 | 0.572 [0.551, 0.588] | ridge C+Dx | +0.032 [-0.010, +0.080] | +0.032 [-0.010, +0.080] | +0.077 [+0.023, +0.126] |
| FAQ | 0.682 | 0.616 | 0.696 [0.683, 0.708] | ridge C+Dx | +0.014 [-0.020, +0.060] | +0.014 [-0.020, +0.060] | +0.080 [+0.047, +0.113] |
| CDR >= 0.5 (AUC) | 0.952 | 0.954 | 0.960 [0.956, 0.963] | ET C+Dx | +0.006 [-0.005, +0.017] | +0.008 [-0.004, +0.020] | +0.006 [-0.005, +0.017] |

## 5. Reading rules (SPEC_A5.md section 5) applied

- R1 (gain over diagnosis, ComBat): CDR sum of boxes -0.008 [-0.031, +0.028] (includes zero); ADAS-Cog 13 -0.009 [-0.034, +0.034] (includes zero); Memory composite -0.015 [-0.033, +0.013] (includes zero); Executive composite -0.007 [-0.031, +0.036] (includes zero); MMSE -0.012 [-0.036, +0.030] (includes zero); FAQ -0.023 [-0.041, +0.013] (includes zero); CDR >= 0.5 (AUC) -0.006 [-0.017, +0.002] (includes zero). Every interval of the four primary scores includes zero or lies below it: Table 7's conclusion holds under within-fold harmonisation.
- R2 (gain over covariates alone, ComBat, primary scores): CDR sum of boxes +0.199 [+0.122, +0.297]; ADAS-Cog 13 +0.217 [+0.131, +0.321]; Memory composite +0.164 [+0.113, +0.236]; Executive composite +0.103 [+0.053, +0.167]. All four lower limits are above zero: the manuscript's statement holds.
- R3 (within groups, ComBat): intervals excluding zero: CDR sum of boxes in AD +0.114 [+0.001, +0.245] (above zero); ADAS-Cog 13 in CN -0.096 [-0.140, -0.026] (below zero); ADAS-Cog 13 in MCI -0.142 [-0.299, -0.003] (below zero); Memory composite in CN -0.067 [-0.113, -0.0002] (below zero). Verdicts that differ from Phase 4 (Table 7's analysis): CDR sum of boxes in AD: Phase 4 +0.110 [-0.001, +0.237] (includes zero) -> ComBat +0.114 [+0.001, +0.245] (above zero); Memory composite in CN: Phase 4 -0.044 [-0.090, +0.021] (includes zero) -> ComBat -0.067 [-0.113, -0.0002] (below zero); Executive composite in MCI: Phase 4 -0.059 [-0.106, -0.002] (below zero) -> ComBat -0.037 [-0.094, +0.022] (includes zero); CDR >= 0.5 (AUC) in MCI: Phase 4 -0.105 [-0.354, -0.033] (below zero) -> ComBat -0.036 [-0.223, +0.051] (includes zero). Table 7's 'Gain within MCI' column with ComBat: CDR sum of boxes -0.0005 [-0.034, +0.032]; ADAS-Cog 13 -0.142 [-0.299, -0.003]; Memory composite -0.048 [-0.125, +0.060]; Executive composite -0.037 [-0.094, +0.022]; MMSE -0.104 [-0.260, +0.028]; FAQ -0.004 [-0.012, +0.006]; CDR >= 0.5 (AUC) -0.036 [-0.223, +0.051].
- R4 (corrected permutation test, C+Dx+F1-4 vs C+Dx): CDR sum of boxes p = 0.002; ADAS-Cog 13 p = 0.006; Memory composite p = 0.008; Executive composite p = 0.004; MMSE p = 0.006; FAQ p = 0.014; CDR >= 0.5 (AUC) p = 0.838. Not every continuous score has p <= 0.010: the manuscript's 'p <= 0.010 for every continuous score' is replaced by these values.
- R5 (vendor-indicator baseline): connectome over C+Dx+V: CDR sum of boxes -0.004 [-0.025, +0.033] (p = 0.002); ADAS-Cog 13 -0.008 [-0.035, +0.032] (p = 0.006); Memory composite -0.011 [-0.027, +0.017] (p = 0.004); Executive composite -0.009 [-0.034, +0.030] (p = 0.004); MMSE -0.010 [-0.034, +0.027] (p = 0.004); FAQ -0.018 [-0.037, +0.017] (p = 0.018); CDR >= 0.5 (AUC) -0.008 [-0.019, +0.002] (p = 0.884). No primary interval lies above zero. Vendor indicators over C+Dx: CDR sum of boxes -0.003 [-0.003, -0.002] (below zero); ADAS-Cog 13 +0.0002 [-0.005, +0.006] (includes zero); Memory composite +0.007 [-0.002, +0.016] (includes zero); Executive composite -0.002 [-0.008, +0.006] (includes zero); MMSE +0.002 [-0.004, +0.009] (includes zero); FAQ -0.001 [-0.004, +0.003] (includes zero); CDR >= 0.5 (AUC) +0.004 [-0.004, +0.011] (includes zero).
- R6 (Extra Trees vs the best baseline): CDR sum of boxes +0.016 [-0.024, +0.063] against ridge C+Dx (includes zero); ADAS-Cog 13 +0.023 [-0.006, +0.056] against ridge C+Dx (includes zero); Memory composite -0.004 [-0.024, +0.022] against ridge C+Dx (includes zero); Executive composite +0.026 [-0.003, +0.064] against ridge C+Dx (includes zero); MMSE +0.032 [-0.010, +0.080] against ridge C+Dx (includes zero); FAQ +0.014 [-0.020, +0.060] against ridge C+Dx (includes zero); CDR >= 0.5 (AUC) +0.006 [-0.005, +0.017] against ET C+Dx (includes zero). No interval lies above zero: Extra Trees on the same folds did not improve prediction beyond the best baseline.
- R7: the Phase 4 and ComBat columns are computed on the same participant resamples; their difference is not tested.
- R8: the ComBat check (a) and (b) passed.

