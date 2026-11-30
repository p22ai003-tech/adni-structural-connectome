# B2 — tract-segment CSF / partial-volume control: results

Post hoc analysis, requested in the internal review after the results were seen; rules fixed in SPEC_B2.md before the run. Labels: diagnosis at the scan. Each session was re-tracked with the recipe v4 settings at 1,000,000 streamlines, and every streamline was summarised twice from the same tractogram: (a) over all its points, as the recipe does, and (b) over its points in voxels whose FAST white-matter fraction exceeds 0.90. Group effects follow Phase 1's condition C2 (primary sample, adjusted for age, sex and education; Cliff's δ, negative = higher in the later-stage group; Brunner–Munzel; BH over the three contrasts of each network and measure).

Sessions analysed: 589 (CN 316, MCI 176, AD 97) of 589 listed; failed after retry 0; unfinished at the cutoff 0. Source: summary_b2.json, sessions.

## Processing checks

| Check (per session) | Median | 5th pct | Min | Max |
|---|---|---|---|---|
| FA: r with the recipe run's kept map | 1.000 | 1.000 | 0.983 | 1.000 |
| MD: r with the kept map | 1.000 | 1.000 | 0.920 | 1.000 |
| RD: r with the kept map | 1.000 | 1.000 | 0.916 | 1.000 |
| AD: r with the kept map | 1.000 | 0.999 | 0.929 | 1.000 |
| FA: median absolute voxel difference | 0.001 | 0.000 | 0.000 | 0.010 |
| DWI mask Dice with the kept mask | 1.000 | 1.000 | 0.998 | 1.000 |
| Dice of FAST WM > 0.5 with FA > 0.25 | 0.803 | 0.729 | 0.595 | 0.861 |
| WM fraction > 0.90, mL | 256.176 | 195.964 | 157.960 | 389.608 |
| share of streamline points kept (mean) | 0.549 | 0.505 | 0.436 | 0.631 |
| share of streamlines without a kept point | 0.064 | 0.044 | 0.030 | 0.106 |
| mean CSF fraction along streamlines | 0.014 | 0.011 | 0.008 | 0.026 |
| share of (a) edges with a (b) value | 0.998 | 0.993 | 0.964 | 1.015 |
| edge density, 154 nodes, 1M streamlines | 0.622 | 0.554 | 0.348 | 0.695 |

Source: session_qc_b2.csv (columns fa_r ... density_154). The pre-eddy inputs (noise map, acquisition record, eddy inputs) equal the recipe run's in every analysed session (the session stops otherwise). Eddy has no fixed seed in the recipe, so the re-derived tensor maps agree closely but not exactly.

Three of the 589 sessions have a tensor-map correlation below 0.99 for at least one measure (lowest: FA 0.983, MD 0.920); all pass the session gate (FA r >= 0.95). In one session the WM-restricted sampling gives a value on slightly more edges than the usual sampling (share 1.015): there, about 1% of streamlines get no finite usual FA, because trilinear sampling picks up a few non-finite tensor voxels next to the tracts that nearest-voxel sampling does not touch; the recipe's own sampling behaves the same way. Edge density at 1,000,000 streamlines (median 0.62) is lower than in the paper's 10,000,000-streamline connectomes (about 0.89), so network means rest on fewer, stronger edges. Source: session_qc_b2.csv.

## R1 — does (a) reproduce the paper's network effects?

| Measure | CN–MCI: (a) / paper | CN–AD: (a) / paper | MCI–AD: (a) / paper |
|---|---|---|---|
| FA | 1 / 1 | 6 / 6 | 3 / 4 |
| MD | 9 / 9 | 9 / 9 | 9 / 9 |
| RD | 9 / 9 | 9 / 9 | 9 / 9 |
| AxD | 9 / 9 | 9 / 9 | 9 / 9 |

Networks with q < 0.05 out of 9. Source: r1_reproduction_counts.csv (n_sig_a, n_sig_paper). Over the 108 cells: sign of δ agrees in every cell the paper finds at q < 0.05: yes; largest count difference 1; median |δ(a) − δ(paper)| 0.006; Pearson r of δ 0.999 (r1_reproduction_cells.csv, delta, delta_paper). Reading rule R1: (a) reproduces the paper's network effects.

## R2 — effects under white-matter-restricted sampling (b) against (a)

| Measure | Contrast | Networks q < .05, (a) | Networks q < .05, (b) | Median δ (a) | Median δ (b) | ρ (95% CI) | Reading (rule R2) |
|---|---|---|---|---|---|---|---|
| FA | CN-MCI | 1 | 0 | 0.06 | 0.00 | 0.84 (0.32 to 1.09) | not settled (ρ = 0.84, 0.32 to 1.09) |
| FA | CN-AD | 6 | 6 | 0.19 | 0.16 | 0.88 (0.63 to 1.07) | not settled (ρ = 0.88, 0.63 to 1.07) |
| FA | MCI-AD | 3 | 6 | 0.14 | 0.16 | 1.10 (0.83 to 1.70) | holds under white-matter-restricted sampling |
| MD | CN-MCI | 9 | 8 | -0.29 | -0.23 | 0.75 (0.56 to 0.89) | not settled (ρ = 0.75, 0.56 to 0.89) |
| MD | CN-AD | 9 | 9 | -0.46 | -0.40 | 0.84 (0.72 to 0.94) | not settled (ρ = 0.84, 0.72 to 0.94) |
| MD | MCI-AD | 9 | 9 | -0.22 | -0.21 | 0.96 (0.67 to 1.33) | not settled (ρ = 0.96, 0.67 to 1.33) |
| RD | CN-MCI | 9 | 8 | -0.24 | -0.15 | 0.62 (0.33 to 0.80) | not settled (ρ = 0.62, 0.33 to 0.80) |
| RD | CN-AD | 9 | 9 | -0.41 | -0.33 | 0.79 (0.64 to 0.92) | not settled (ρ = 0.79, 0.64 to 0.92) |
| RD | MCI-AD | 9 | 9 | -0.21 | -0.20 | 1.00 (0.69 to 1.47) | not settled (ρ = 1.00, 0.69 to 1.47) |
| AxD | CN-MCI | 9 | 8 | -0.36 | -0.32 | 0.85 (0.72 to 0.96) | not settled (ρ = 0.85, 0.72 to 0.96) |
| AxD | CN-AD | 9 | 9 | -0.53 | -0.45 | 0.84 (0.73 to 0.93) | not settled (ρ = 0.84, 0.73 to 0.93) |
| AxD | MCI-AD | 9 | 9 | -0.25 | -0.21 | 0.84 (0.51 to 1.07) | not settled (ρ = 0.84, 0.51 to 1.07) |

ρ = Σ sign(δa)·δb / Σ sign(δa)·δa over the networks significant under (a); 2,000 paired within-group bootstrap resamples of the adjusted values, seed 20261118. Source: r2_retained_share.csv (reference = a: n_sig_ref, n_sig_b, rho, lo, hi, reading); median δ over the 9 networks from effects_b2.csv (variant a / b, delta).

Networks reaching q < 0.05 under (b) but not under (a): FA MCI-AD: DorsalAttention;Salience_VAN;Frontoparietal.

### Per network: δ under (a) and (b)

**FA** (δ (a) / δ (b); * q < 0.05)

| Network | CN–MCI | CN–AD | MCI–AD |
|---|---|---|---|
| Visual | 0.08 / 0.01 | 0.25* / 0.19* | 0.17* / 0.19* |
| Somatomotor | 0.01 / -0.06 | 0.10 / 0.06 | 0.09 / 0.12 |
| DorsalAttention | 0.07 / 0.01 | 0.20* / 0.19* | 0.14 / 0.20* |
| Salience_VAN | 0.06 / 0.00 | 0.19* / 0.16* | 0.13 / 0.16* |
| Limbic | 0.12* / 0.10 | 0.33* / 0.30* | 0.21* / 0.21* |
| Frontoparietal | 0.06 / -0.01 | 0.18* / 0.15* | 0.12 / 0.16* |
| DMN | 0.08 / 0.04 | 0.24* / 0.22* | 0.16* / 0.19* |
| Subcortical | -0.01 / -0.06 | 0.07 / 0.08 | 0.09 / 0.14 |
| Cerebellar | -0.02 / -0.02 | 0.11 / 0.12 | 0.14 / 0.14 |

**MD** (δ (a) / δ (b); * q < 0.05)

| Network | CN–MCI | CN–AD | MCI–AD |
|---|---|---|---|
| Visual | -0.31* / -0.20* | -0.46* / -0.38* | -0.21* / -0.22* |
| Somatomotor | -0.27* / -0.20* | -0.44* / -0.36* | -0.21* / -0.21* |
| DorsalAttention | -0.28* / -0.23* | -0.44* / -0.40* | -0.22* / -0.22* |
| Salience_VAN | -0.30* / -0.24* | -0.46* / -0.40* | -0.22* / -0.21* |
| Limbic | -0.32* / -0.27* | -0.51* / -0.42* | -0.25* / -0.19* |
| Frontoparietal | -0.28* / -0.23* | -0.43* / -0.40* | -0.20* / -0.21* |
| DMN | -0.31* / -0.25* | -0.49* / -0.41* | -0.23* / -0.22* |
| Subcortical | -0.29* / -0.18* | -0.49* / -0.39* | -0.24* / -0.23* |
| Cerebellar | -0.15* / -0.07 | -0.36* / -0.26* | -0.21* / -0.19* |

**RD** (δ (a) / δ (b); * q < 0.05)

| Network | CN–MCI | CN–AD | MCI–AD |
|---|---|---|---|
| Visual | -0.26* / -0.13* | -0.43* / -0.32* | -0.20* / -0.22* |
| Somatomotor | -0.21* / -0.11* | -0.36* / -0.27* | -0.18* / -0.18* |
| DorsalAttention | -0.23* / -0.16* | -0.39* / -0.34* | -0.20* / -0.21* |
| Salience_VAN | -0.24* / -0.16* | -0.41* / -0.33* | -0.21* / -0.20* |
| Limbic | -0.28* / -0.22* | -0.48* / -0.39* | -0.24* / -0.20* |
| Frontoparietal | -0.23* / -0.15* | -0.38* / -0.33* | -0.18* / -0.20* |
| DMN | -0.26* / -0.18* | -0.44* / -0.36* | -0.22* / -0.21* |
| Subcortical | -0.24* / -0.11* | -0.43* / -0.31* | -0.23* / -0.22* |
| Cerebellar | -0.11* / -0.04 | -0.32* / -0.24* | -0.21* / -0.20* |

**AxD** (δ (a) / δ (b); * q < 0.05)

| Network | CN–MCI | CN–AD | MCI–AD |
|---|---|---|---|
| Visual | -0.36* / -0.27* | -0.50* / -0.40* | -0.21* / -0.19* |
| Somatomotor | -0.34* / -0.31* | -0.53* / -0.45* | -0.25* / -0.21* |
| DorsalAttention | -0.36* / -0.34* | -0.52* / -0.46* | -0.24* / -0.20* |
| Salience_VAN | -0.37* / -0.34* | -0.54* / -0.47* | -0.26* / -0.21* |
| Limbic | -0.37* / -0.33* | -0.54* / -0.43* | -0.25* / -0.16* |
| Frontoparietal | -0.37* / -0.35* | -0.52* / -0.48* | -0.23* / -0.21* |
| DMN | -0.38* / -0.32* | -0.54* / -0.45* | -0.26* / -0.22* |
| Subcortical | -0.34* / -0.26* | -0.55* / -0.47* | -0.27* / -0.23* |
| Cerebellar | -0.20* / -0.09 | -0.37* / -0.26* | -0.18* / -0.16* |

Source: effects_b2.csv (variant, feature WB|network|measure, contrast, delta, q).

## R3 — paired difference d = (b) − (a)

71 of 108 cells reach q < 0.05:

| Measure | Network | Contrast | δ of d | q |
|---|---|---|---|---|
| FA | Visual | CN-MCI | -0.23 | 0.000 |
| FA | Somatomotor | CN-MCI | -0.21 | 0.000 |
| FA | DorsalAttention | CN-MCI | -0.17 | 0.006 |
| FA | Salience_VAN | CN-MCI | -0.15 | 0.020 |
| FA | Frontoparietal | CN-MCI | -0.19 | 0.002 |
| FA | DMN | CN-MCI | -0.17 | 0.008 |
| MD | Visual | CN-MCI | 0.31 | 0.000 |
| MD | Somatomotor | CN-MCI | 0.25 | 0.000 |
| MD | DorsalAttention | CN-MCI | 0.25 | 0.000 |
| MD | Salience_VAN | CN-MCI | 0.28 | 0.000 |
| MD | Limbic | CN-MCI | 0.28 | 0.000 |
| MD | Frontoparietal | CN-MCI | 0.25 | 0.000 |
| MD | DMN | CN-MCI | 0.30 | 0.000 |
| MD | Subcortical | CN-MCI | 0.32 | 0.000 |
| MD | Cerebellar | CN-MCI | 0.17 | 0.009 |
| RD | Visual | CN-MCI | 0.31 | 0.000 |
| RD | Somatomotor | CN-MCI | 0.26 | 0.000 |
| RD | DorsalAttention | CN-MCI | 0.25 | 0.000 |
| RD | Salience_VAN | CN-MCI | 0.27 | 0.000 |
| RD | Limbic | CN-MCI | 0.27 | 0.000 |
| RD | Frontoparietal | CN-MCI | 0.26 | 0.000 |
| RD | DMN | CN-MCI | 0.30 | 0.000 |
| RD | Subcortical | CN-MCI | 0.32 | 0.000 |
| RD | Cerebellar | CN-MCI | 0.16 | 0.017 |
| AxD | Visual | CN-MCI | 0.30 | 0.000 |
| AxD | Somatomotor | CN-MCI | 0.22 | 0.000 |
| AxD | DorsalAttention | CN-MCI | 0.22 | 0.000 |
| AxD | Salience_VAN | CN-MCI | 0.26 | 0.000 |
| AxD | Limbic | CN-MCI | 0.27 | 0.000 |
| AxD | Frontoparietal | CN-MCI | 0.22 | 0.000 |
| AxD | DMN | CN-MCI | 0.29 | 0.000 |
| AxD | Subcortical | CN-MCI | 0.28 | 0.000 |
| AxD | Cerebellar | CN-MCI | 0.17 | 0.008 |
| MD | Visual | CN-AD | 0.41 | 0.000 |
| MD | Somatomotor | CN-AD | 0.40 | 0.000 |
| MD | DorsalAttention | CN-AD | 0.37 | 0.000 |
| MD | Salience_VAN | CN-AD | 0.42 | 0.000 |
| MD | Limbic | CN-AD | 0.45 | 0.000 |
| MD | Frontoparietal | CN-AD | 0.37 | 0.000 |
| MD | DMN | CN-AD | 0.43 | 0.000 |
| MD | Subcortical | CN-AD | 0.44 | 0.000 |
| MD | Cerebellar | CN-AD | 0.17 | 0.024 |
| RD | Visual | CN-AD | 0.39 | 0.000 |
| RD | Somatomotor | CN-AD | 0.37 | 0.000 |
| RD | DorsalAttention | CN-AD | 0.34 | 0.000 |
| RD | Salience_VAN | CN-AD | 0.39 | 0.000 |
| RD | Limbic | CN-AD | 0.42 | 0.000 |
| RD | Frontoparietal | CN-AD | 0.35 | 0.000 |
| RD | DMN | CN-AD | 0.40 | 0.000 |
| RD | Subcortical | CN-AD | 0.41 | 0.000 |
| AxD | Visual | CN-AD | 0.43 | 0.000 |
| AxD | Somatomotor | CN-AD | 0.43 | 0.000 |
| AxD | DorsalAttention | CN-AD | 0.40 | 0.000 |
| AxD | Salience_VAN | CN-AD | 0.46 | 0.000 |
| AxD | Limbic | CN-AD | 0.47 | 0.000 |
| AxD | Frontoparietal | CN-AD | 0.36 | 0.000 |
| AxD | DMN | CN-AD | 0.47 | 0.000 |
| AxD | Subcortical | CN-AD | 0.45 | 0.000 |
| AxD | Cerebellar | CN-AD | 0.18 | 0.021 |
| MD | Salience_VAN | MCI-AD | 0.18 | 0.014 |
| MD | Limbic | MCI-AD | 0.21 | 0.004 |
| MD | DMN | MCI-AD | 0.16 | 0.036 |
| RD | Limbic | MCI-AD | 0.19 | 0.012 |
| AxD | Visual | MCI-AD | 0.17 | 0.021 |
| AxD | Somatomotor | MCI-AD | 0.23 | 0.002 |
| AxD | DorsalAttention | MCI-AD | 0.20 | 0.007 |
| AxD | Salience_VAN | MCI-AD | 0.25 | 0.001 |
| AxD | Limbic | MCI-AD | 0.25 | 0.001 |
| AxD | Frontoparietal | MCI-AD | 0.18 | 0.017 |
| AxD | DMN | MCI-AD | 0.22 | 0.003 |
| AxD | Subcortical | MCI-AD | 0.19 | 0.008 |

Direction: restricting to white-matter points lowers MD, RD and AxD and raises FA in every group. For MD, RD and AxD, δ of d is positive in every cell with q < 0.05: the restriction lowers these diffusivities more in the later-stage group (more in MCI and AD than in CN, and more in AD than in MCI). For FA (CN–MCI only), δ of d is negative: the restriction raises FA more in MCI than in CN. Source: effects_b2.csv (variant d, delta, q).

| Measure (networks with q < .05 for d) | CN–MCI | CN–AD | MCI–AD |
|---|---|---|---|
| FA | 6 | 0 | 0 |
| MD | 9 | 9 | 3 |
| RD | 9 | 8 | 1 |
| AxD | 9 | 9 | 8 |

## Sensitivity — reference sampled without interpolation (a_nn)

| Measure | Contrast | Networks q < .05, (a_nn) | Networks q < .05, (b) | ρ (95% CI) | Reading |
|---|---|---|---|---|---|
| FA | CN-MCI | 1 | 0 | 0.90 (0.42 to 1.21) | not settled (ρ = 0.90, 0.42 to 1.21) |
| FA | CN-AD | 6 | 6 | 0.92 (0.68 to 1.13) | not settled (ρ = 0.92, 0.68 to 1.13) |
| FA | MCI-AD | 3 | 6 | 1.12 (0.85 to 1.75) | holds under white-matter-restricted sampling |
| MD | CN-MCI | 9 | 8 | 0.78 (0.60 to 0.92) | not settled (ρ = 0.78, 0.60 to 0.92) |
| MD | CN-AD | 9 | 9 | 0.87 (0.75 to 0.96) | not settled (ρ = 0.87, 0.75 to 0.96) |
| MD | MCI-AD | 9 | 9 | 0.99 (0.72 to 1.38) | not settled (ρ = 0.99, 0.72 to 1.38) |
| RD | CN-MCI | 8 | 8 | 0.67 (0.40 to 0.85) | not settled (ρ = 0.67, 0.40 to 0.85) |
| RD | CN-AD | 9 | 9 | 0.83 (0.68 to 0.95) | not settled (ρ = 0.83, 0.68 to 0.95) |
| RD | MCI-AD | 9 | 9 | 1.03 (0.74 to 1.54) | not settled (ρ = 1.03, 0.74 to 1.54) |
| AxD | CN-MCI | 9 | 8 | 0.86 (0.74 to 0.97) | not settled (ρ = 0.86, 0.74 to 0.97) |
| AxD | CN-AD | 9 | 9 | 0.86 (0.75 to 0.94) | not settled (ρ = 0.86, 0.75 to 0.94) |
| AxD | MCI-AD | 9 | 9 | 0.86 (0.55 to 1.10) | not settled (ρ = 0.86, 0.55 to 1.10) |

Source: r2_retained_share.csv (reference = a_nn). Secondary: (b) and its reference both without interpolation.

## Share of points kept, by group (descriptive)

Mean network keep share (share of each streamline's points in voxels with WM fraction > 0.90, averaged as the network values): CN 0.672, MCI 0.656, AD 0.654 (summary_b2.json, group_means_raw.keep).

C2 effects on the network keep share (positive δ: more points kept in the earlier-stage group), networks with q < 0.05: CN-MCI: 4 of 9; median δ 0.13; CN-AD: 2 of 9; median δ 0.13; MCI-AD: 0 of 9; median δ -0.00 (effects_b2.csv, variant keep).

## Sessions, disk and temporary files

All 589 sessions of the primary sample (CN 316, MCI 176, AD 97) finished; none failed and none was left out, so the cutoff rule was not needed. Three sessions were the pipeline's test sessions (one per vendor), run with the same pipeline before the full run; the other 586 used the frozen copy (summary_b2.json, code.session_code). The 1,000,000-streamline tractograms, FODs, 5TT images, raw and preprocessed DWI, eddy images and temporary files were deleted once each session's outputs were written, as the spec says (none remain). What is kept: per session, the edge matrices, per-streamline arrays, tissue fractions, tensor maps and QC, about 0.1 GB each, 56 GB in all under /data/derivatives/recipe_v4/iteration6_csf/; the analysis outputs (2.7 MB) under /data/derivatives/recipe_v4/chains/act10m_r2/iteration6/B2/.

Beyond the plan (SPEC_B2.md, choices made): 1,000,000 streamlines instead of 3,000,000 (for time; the comparison is paired within one tractogram); edge values are the recipe's unweighted streamline means; (b) is the plan's ratio of value x mask and mask without interpolation, with (a) sampled as the recipe does and the interpolation-matched pair reported as the sensitivity analysis.

## What the reading rule says

- R1: (a) reproduces the paper's network effects.
- R2, FA CN-MCI: not settled (ρ = 0.84, 0.32 to 1.09).
- R2, FA CN-AD: not settled (ρ = 0.88, 0.63 to 1.07).
- R2, FA MCI-AD: holds under white-matter-restricted sampling.
- R2, MD CN-MCI: not settled (ρ = 0.75, 0.56 to 0.89).
- R2, MD CN-AD: not settled (ρ = 0.84, 0.72 to 0.94).
- R2, MD MCI-AD: not settled (ρ = 0.96, 0.67 to 1.33).
- R2, RD CN-MCI: not settled (ρ = 0.62, 0.33 to 0.80).
- R2, RD CN-AD: not settled (ρ = 0.79, 0.64 to 0.92).
- R2, RD MCI-AD: not settled (ρ = 1.00, 0.69 to 1.47).
- R2, AxD CN-MCI: not settled (ρ = 0.85, 0.72 to 0.96).
- R2, AxD CN-AD: not settled (ρ = 0.84, 0.73 to 0.93).
- R2, AxD MCI-AD: not settled (ρ = 0.84, 0.51 to 1.07).
- R3: 71 of 108 network cells show a group difference in d at q < 0.05.
