# B1 — Family-wise error control across the nine networks (Westfall–Young max-T, Freedman–Lane permutation)

Results of the frozen specification tools/iteration6/B1/SPEC_B1.md (sha256 a251582efe26…, frozen 2026-11-18T05:56:16Z); code b1_engine.py (sha256 8dbe4dfdddba…). Outputs: /data/derivatives/recipe_v4/chains/act10m_r2/iteration6/B1/run/. Labels: real. Post hoc analysis. Primary sample (ADNI-3, diagnosis at the scan, after quality control; CN 316, MCI 176, AD 97), adjusted for age, sex and education as Phase 1's C2. 10,000 permutations (smallest attainable p = 1/10,001). Run time 18 s on 32 processes.

Families. The paper's BH family for whole-brain measures is the three pairwise contrasts of one network and measure (no correction across networks). Here each measure x contrast is a family of nine networks: FWER by Westfall–Young step-down max-T on |Brunner–Munzel statistic| (n is equal in all nine networks); BH and BY over the nine networks; BY over the paper's family. Counts are networks with p (q) < 0.05.

## 1. Whole-brain families: network counts

Source: b1_families.csv (columns paper_bh, bh_9, by_9, by_paper, fwer_primary, fwer_maxT_singlestep, fwer_minP_stepdown, uncorrected, paper_networks_losing_fwer).

| Measure | Contrast | Paper BH (3 contrasts) | BY (3 contrasts) | BH (9 networks) | BY (9 networks) | FWER step-down max-T | FWER single-step | FWER step-down min-P | Uncorrected p < 0.05 | Paper-significant, not FWER |
|---|---|---|---|---|---|---|---|---|---|---|
| FA | CN-MCI | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | Limbic |
| MD | CN-MCI | 9 | 9 | 9 | 9 | 9 | 9 | 9 | 9 | — |
| RD | CN-MCI | 9 | 9 | 9 | 8 | 9 | 8 | 9 | 9 | — |
| AxD | CN-MCI | 9 | 9 | 9 | 9 | 9 | 9 | 9 | 9 | — |
| FA | CN-AD | 6 | 5 | 6 | 5 | 6 | 6 | 6 | 6 | — |
| MD | CN-AD | 9 | 9 | 9 | 9 | 9 | 9 | 9 | 9 | — |
| RD | CN-AD | 9 | 9 | 9 | 9 | 9 | 9 | 9 | 9 | — |
| AxD | CN-AD | 9 | 9 | 9 | 9 | 9 | 9 | 9 | 9 | — |
| FA | MCI-AD | 4 | 3 | 1 | 0 | 3 | 1 | 3 | 5 | Salience_VAN |
| MD | MCI-AD | 9 | 9 | 9 | 9 | 9 | 9 | 9 | 9 | — |
| RD | MCI-AD | 9 | 9 | 9 | 9 | 9 | 9 | 9 | 9 | — |
| AxD | MCI-AD | 9 | 9 | 9 | 9 | 9 | 9 | 9 | 9 | — |

## 2. Whole-brain families: every network

Source: b1_networks.csv (delta, bm_stat, p, q_paper_bh, q_bh_9networks, q_by_9networks, q_by_paper, p_perm_unadjusted, p_fwer_maxT_stepdown, p_fwer_maxT_singlestep, p_fwer_minP_stepdown). Negative delta = higher in the later group.

| Measure | Contrast | Network | δ | BM p | Paper q | BH9 q | BY9 q | Perm. p | FWER p (step-down max-T) | FWER p (single-step) |
|---|---|---|---|---|---|---|---|---|---|---|
| FA | CN-MCI | Visual | +0.081 | 0.131 | 0.131 | 0.448 | 1.000 | 0.1449 | 0.2946 | 0.3111 |
| FA | CN-MCI | Somatomotor | +0.008 | 0.876 | 0.876 | 0.943 | 1.000 | 0.8825 | 0.9624 | 0.9999 |
| FA | CN-MCI | DorsalAttention | +0.058 | 0.279 | 0.279 | 0.611 | 1.000 | 0.2886 | 0.5009 | 0.5627 |
| FA | CN-MCI | Salience_VAN | +0.052 | 0.340 | 0.340 | 0.611 | 1.000 | 0.3532 | 0.5737 | 0.6463 |
| FA | CN-MCI | Limbic | +0.115 | 0.032 | 0.032 | 0.292 | 0.825 | 0.0362 | 0.0968 | 0.0968 |
| FA | CN-MCI | Frontoparietal | +0.045 | 0.411 | 0.411 | 0.616 | 1.000 | 0.4213 | 0.6479 | 0.7404 |
| FA | CN-MCI | DMN | +0.078 | 0.149 | 0.149 | 0.448 | 1.000 | 0.1586 | 0.3052 | 0.3468 |
| FA | CN-MCI | Subcortical | -0.004 | 0.943 | 0.943 | 0.943 | 1.000 | 0.9419 | 0.9624 | 1.0000 |
| FA | CN-MCI | Cerebellar | -0.030 | 0.577 | 0.577 | 0.742 | 1.000 | 0.5861 | 0.8029 | 0.9122 |
| MD | CN-MCI | Visual | -0.307 | 1.75e-09 | 2.63e-09 | 7.89e-09 | 2.23e-08 | ≤ 1.0e-04 | ≤ 1.0e-04 | ≤ 1.0e-04 |
| MD | CN-MCI | Somatomotor | -0.264 | 5.63e-07 | 8.45e-07 | 6.34e-07 | 1.79e-06 | ≤ 1.0e-04 | ≤ 1.0e-04 | ≤ 1.0e-04 |
| MD | CN-MCI | DorsalAttention | -0.276 | 1.22e-07 | 1.82e-07 | 1.56e-07 | 4.42e-07 | ≤ 1.0e-04 | ≤ 1.0e-04 | ≤ 1.0e-04 |
| MD | CN-MCI | Salience_VAN | -0.294 | 1.25e-08 | 1.88e-08 | 2.82e-08 | 7.98e-08 | ≤ 1.0e-04 | ≤ 1.0e-04 | ≤ 1.0e-04 |
| MD | CN-MCI | Limbic | -0.317 | 5.27e-10 | 7.91e-10 | 4.74e-09 | 1.34e-08 | ≤ 1.0e-04 | ≤ 1.0e-04 | ≤ 1.0e-04 |
| MD | CN-MCI | Frontoparietal | -0.276 | 1.21e-07 | 1.81e-07 | 1.56e-07 | 4.42e-07 | ≤ 1.0e-04 | ≤ 1.0e-04 | ≤ 1.0e-04 |
| MD | CN-MCI | DMN | -0.305 | 2.69e-09 | 4.04e-09 | 8.08e-09 | 2.29e-08 | ≤ 1.0e-04 | ≤ 1.0e-04 | ≤ 1.0e-04 |
| MD | CN-MCI | Subcortical | -0.290 | 2.03e-08 | 3.04e-08 | 3.65e-08 | 1.03e-07 | ≤ 1.0e-04 | ≤ 1.0e-04 | ≤ 1.0e-04 |
| MD | CN-MCI | Cerebellar | -0.174 | 0.001 | 0.002 | 0.001 | 0.004 | 0.0015 | 0.0015 | 0.0050 |
| RD | CN-MCI | Visual | -0.264 | 3.29e-07 | 4.93e-07 | 1.48e-06 | 4.19e-06 | ≤ 1.0e-04 | ≤ 1.0e-04 | ≤ 1.0e-04 |
| RD | CN-MCI | Somatomotor | -0.208 | 1.01e-04 | 1.52e-04 | 1.14e-04 | 3.23e-04 | 0.0003 | 0.0003 | 0.0006 |
| RD | CN-MCI | DorsalAttention | -0.225 | 2.12e-05 | 3.18e-05 | 3.18e-05 | 9.00e-05 | 0.0002 | 0.0002 | 0.0003 |
| RD | CN-MCI | Salience_VAN | -0.236 | 7.37e-06 | 1.11e-05 | 1.33e-05 | 3.75e-05 | 0.0002 | 0.0002 | 0.0002 |
| RD | CN-MCI | Limbic | -0.278 | 6.99e-08 | 1.05e-07 | 6.29e-07 | 1.78e-06 | ≤ 1.0e-04 | ≤ 1.0e-04 | ≤ 1.0e-04 |
| RD | CN-MCI | Frontoparietal | -0.218 | 4.14e-05 | 6.22e-05 | 5.33e-05 | 1.51e-04 | 0.0003 | 0.0003 | 0.0004 |
| RD | CN-MCI | DMN | -0.257 | 8.18e-07 | 1.23e-06 | 2.46e-06 | 6.95e-06 | ≤ 1.0e-04 | ≤ 1.0e-04 | ≤ 1.0e-04 |
| RD | CN-MCI | Subcortical | -0.243 | 3.76e-06 | 5.64e-06 | 8.46e-06 | 2.39e-05 | ≤ 1.0e-04 | 0.0002 | 0.0002 |
| RD | CN-MCI | Cerebellar | -0.127 | 0.020 | 0.020 | 0.020 | 0.057 | 0.0259 | 0.0259 | 0.0593 |
| AxD | CN-MCI | Visual | -0.356 | 1.66e-12 | 2.49e-12 | 2.99e-12 | 8.44e-12 | ≤ 1.0e-04 | ≤ 1.0e-04 | ≤ 1.0e-04 |
| AxD | CN-MCI | Somatomotor | -0.339 | 4.91e-11 | 7.37e-11 | 5.52e-11 | 1.56e-10 | ≤ 1.0e-04 | ≤ 1.0e-04 | ≤ 1.0e-04 |
| AxD | CN-MCI | DorsalAttention | -0.353 | 6.49e-12 | 9.73e-12 | 9.73e-12 | 2.75e-11 | ≤ 1.0e-04 | ≤ 1.0e-04 | ≤ 1.0e-04 |
| AxD | CN-MCI | Salience_VAN | -0.365 | 4.85e-13 | 7.28e-13 | 1.46e-12 | 4.12e-12 | ≤ 1.0e-04 | ≤ 1.0e-04 | ≤ 1.0e-04 |
| AxD | CN-MCI | Limbic | -0.373 | 1.52e-13 | 2.28e-13 | 1.20e-12 | 3.39e-12 | ≤ 1.0e-04 | ≤ 1.0e-04 | ≤ 1.0e-04 |
| AxD | CN-MCI | Frontoparietal | -0.363 | 9.71e-13 | 1.46e-12 | 2.18e-12 | 6.18e-12 | ≤ 1.0e-04 | ≤ 1.0e-04 | ≤ 1.0e-04 |
| AxD | CN-MCI | DMN | -0.369 | 2.66e-13 | 3.99e-13 | 1.20e-12 | 3.39e-12 | ≤ 1.0e-04 | ≤ 1.0e-04 | ≤ 1.0e-04 |
| AxD | CN-MCI | Subcortical | -0.338 | 4.77e-11 | 7.15e-11 | 5.52e-11 | 1.56e-10 | ≤ 1.0e-04 | ≤ 1.0e-04 | ≤ 1.0e-04 |
| AxD | CN-MCI | Cerebellar | -0.233 | 1.24e-05 | 1.87e-05 | 1.24e-05 | 3.52e-05 | ≤ 1.0e-04 | ≤ 1.0e-04 | ≤ 1.0e-04 |
| FA | CN-AD | Visual | +0.255 | 8.16e-05 | 2.45e-04 | 3.64e-04 | 0.001 | 0.0002 | 0.0007 | 0.0007 |
| FA | CN-AD | Somatomotor | +0.101 | 0.126 | 0.265 | 0.162 | 0.457 | 0.1413 | 0.2357 | 0.3076 |
| FA | CN-AD | DorsalAttention | +0.198 | 0.003 | 0.008 | 0.005 | 0.014 | 0.0055 | 0.0118 | 0.0152 |
| FA | CN-AD | Salience_VAN | +0.205 | 0.002 | 0.005 | 0.004 | 0.010 | 0.0039 | 0.0084 | 0.0104 |
| FA | CN-AD | Limbic | +0.325 | 4.76e-07 | 1.43e-06 | 4.28e-06 | 1.21e-05 | ≤ 1.0e-04 | ≤ 1.0e-04 | ≤ 1.0e-04 |
| FA | CN-AD | Frontoparietal | +0.163 | 0.012 | 0.037 | 0.018 | 0.052 | 0.0189 | 0.0370 | 0.0480 |
| FA | CN-AD | DMN | +0.248 | 1.21e-04 | 3.64e-04 | 3.64e-04 | 0.001 | 0.0004 | 0.0011 | 0.0013 |
| FA | CN-AD | Subcortical | +0.089 | 0.167 | 0.251 | 0.167 | 0.473 | 0.1951 | 0.2357 | 0.3916 |
| FA | CN-AD | Cerebellar | +0.093 | 0.145 | 0.217 | 0.163 | 0.461 | 0.1677 | 0.2357 | 0.3489 |
| MD | CN-AD | Visual | -0.465 | 3.16e-14 | 9.47e-14 | 9.41e-14 | 2.66e-13 | ≤ 1.0e-04 | ≤ 1.0e-04 | ≤ 1.0e-04 |
| MD | CN-AD | Somatomotor | -0.444 | 9.43e-12 | 2.83e-11 | 1.41e-11 | 4.00e-11 | ≤ 1.0e-04 | ≤ 1.0e-04 | ≤ 1.0e-04 |
| MD | CN-AD | DorsalAttention | -0.440 | 2.60e-11 | 7.79e-11 | 3.34e-11 | 9.45e-11 | ≤ 1.0e-04 | ≤ 1.0e-04 | ≤ 1.0e-04 |
| MD | CN-AD | Salience_VAN | -0.458 | 3.70e-12 | 1.11e-11 | 6.65e-12 | 1.88e-11 | ≤ 1.0e-04 | ≤ 1.0e-04 | ≤ 1.0e-04 |
| MD | CN-AD | Limbic | -0.498 | 4.50e-15 | 1.35e-14 | 2.02e-14 | 5.72e-14 | ≤ 1.0e-04 | ≤ 1.0e-04 | ≤ 1.0e-04 |
| MD | CN-AD | Frontoparietal | -0.433 | 6.60e-11 | 1.98e-10 | 7.42e-11 | 2.10e-10 | ≤ 1.0e-04 | ≤ 1.0e-04 | ≤ 1.0e-04 |
| MD | CN-AD | DMN | -0.477 | 4.18e-14 | 1.25e-13 | 9.41e-14 | 2.66e-13 | ≤ 1.0e-04 | ≤ 1.0e-04 | ≤ 1.0e-04 |
| MD | CN-AD | Subcortical | -0.492 | 5.04e-16 | 1.51e-15 | 4.54e-15 | 1.28e-14 | ≤ 1.0e-04 | ≤ 1.0e-04 | ≤ 1.0e-04 |
| MD | CN-AD | Cerebellar | -0.375 | 3.95e-09 | 1.18e-08 | 3.95e-09 | 1.12e-08 | ≤ 1.0e-04 | ≤ 1.0e-04 | ≤ 1.0e-04 |
| RD | CN-AD | Visual | -0.431 | 2.73e-12 | 8.18e-12 | 8.18e-12 | 2.31e-11 | ≤ 1.0e-04 | ≤ 1.0e-04 | ≤ 1.0e-04 |
| RD | CN-AD | Somatomotor | -0.373 | 1.65e-08 | 4.95e-08 | 1.86e-08 | 5.25e-08 | ≤ 1.0e-04 | ≤ 1.0e-04 | ≤ 1.0e-04 |
| RD | CN-AD | DorsalAttention | -0.391 | 3.44e-09 | 1.03e-08 | 5.16e-09 | 1.46e-08 | ≤ 1.0e-04 | ≤ 1.0e-04 | ≤ 1.0e-04 |
| RD | CN-AD | Salience_VAN | -0.410 | 6.13e-10 | 1.84e-09 | 1.10e-09 | 3.12e-09 | ≤ 1.0e-04 | ≤ 1.0e-04 | ≤ 1.0e-04 |
| RD | CN-AD | Limbic | -0.472 | 8.41e-14 | 2.52e-13 | 7.57e-13 | 2.14e-12 | ≤ 1.0e-04 | ≤ 1.0e-04 | ≤ 1.0e-04 |
| RD | CN-AD | Frontoparietal | -0.379 | 1.20e-08 | 3.59e-08 | 1.54e-08 | 4.35e-08 | ≤ 1.0e-04 | ≤ 1.0e-04 | ≤ 1.0e-04 |
| RD | CN-AD | DMN | -0.438 | 3.82e-12 | 1.15e-11 | 8.60e-12 | 2.43e-11 | ≤ 1.0e-04 | ≤ 1.0e-04 | ≤ 1.0e-04 |
| RD | CN-AD | Subcortical | -0.437 | 2.26e-12 | 6.78e-12 | 8.18e-12 | 2.31e-11 | ≤ 1.0e-04 | ≤ 1.0e-04 | ≤ 1.0e-04 |
| RD | CN-AD | Cerebellar | -0.337 | 1.64e-07 | 4.93e-07 | 1.64e-07 | 4.65e-07 | ≤ 1.0e-04 | ≤ 1.0e-04 | ≤ 1.0e-04 |
| AxD | CN-AD | Visual | -0.493 | 5.31e-15 | 1.59e-14 | 7.97e-15 | 2.25e-14 | ≤ 1.0e-04 | ≤ 1.0e-04 | ≤ 1.0e-04 |
| AxD | CN-AD | Somatomotor | -0.523 | 5.96e-16 | 1.79e-15 | 1.46e-15 | 4.14e-15 | ≤ 1.0e-04 | ≤ 1.0e-04 | ≤ 1.0e-04 |
| AxD | CN-AD | DorsalAttention | -0.512 | 7.63e-15 | 2.29e-14 | 8.59e-15 | 2.43e-14 | ≤ 1.0e-04 | ≤ 1.0e-04 | ≤ 1.0e-04 |
| AxD | CN-AD | Salience_VAN | -0.525 | 1.82e-15 | 5.47e-15 | 3.28e-15 | 9.29e-15 | ≤ 1.0e-04 | ≤ 1.0e-04 | ≤ 1.0e-04 |
| AxD | CN-AD | Limbic | -0.530 | 1.91e-16 | 5.74e-16 | 8.60e-16 | 2.43e-15 | ≤ 1.0e-04 | ≤ 1.0e-04 | ≤ 1.0e-04 |
| AxD | CN-AD | Frontoparietal | -0.515 | 6.52e-15 | 1.95e-14 | 8.38e-15 | 2.37e-14 | ≤ 1.0e-04 | ≤ 1.0e-04 | ≤ 1.0e-04 |
| AxD | CN-AD | DMN | -0.523 | 6.51e-16 | 1.95e-15 | 1.46e-15 | 4.14e-15 | ≤ 1.0e-04 | ≤ 1.0e-04 | ≤ 1.0e-04 |
| AxD | CN-AD | Subcortical | -0.552 | 8.04e-21 | 2.41e-20 | 7.24e-20 | 2.05e-19 | ≤ 1.0e-04 | ≤ 1.0e-04 | ≤ 1.0e-04 |
| AxD | CN-AD | Cerebellar | -0.409 | 1.37e-10 | 4.12e-10 | 1.37e-10 | 3.89e-10 | ≤ 1.0e-04 | ≤ 1.0e-04 | ≤ 1.0e-04 |
| FA | MCI-AD | Visual | +0.176 | 0.015 | 0.023 | 0.054 | 0.152 | 0.0162 | 0.0468 | 0.0501 |
| FA | MCI-AD | Somatomotor | +0.098 | 0.177 | 0.265 | 0.177 | 0.500 | 0.1781 | 0.2131 | 0.4021 |
| FA | MCI-AD | DorsalAttention | +0.151 | 0.038 | 0.058 | 0.069 | 0.196 | 0.0380 | 0.0868 | 0.1067 |
| FA | MCI-AD | Salience_VAN | +0.154 | 0.033 | 0.049 | 0.069 | 0.196 | 0.0344 | 0.0784 | 0.0938 |
| FA | MCI-AD | Limbic | +0.215 | 0.003 | 0.004 | 0.024 | 0.069 | 0.0031 | 0.0105 | 0.0105 |
| FA | MCI-AD | Frontoparietal | +0.126 | 0.080 | 0.121 | 0.103 | 0.293 | 0.0832 | 0.1278 | 0.2044 |
| FA | MCI-AD | DMN | +0.171 | 0.018 | 0.027 | 0.054 | 0.152 | 0.0197 | 0.0475 | 0.0568 |
| FA | MCI-AD | Subcortical | +0.100 | 0.159 | 0.251 | 0.177 | 0.500 | 0.1582 | 0.2131 | 0.3692 |
| FA | MCI-AD | Cerebellar | +0.135 | 0.059 | 0.176 | 0.088 | 0.249 | 0.0549 | 0.1198 | 0.1533 |
| MD | MCI-AD | Visual | -0.209 | 0.005 | 0.005 | 0.005 | 0.014 | 0.0051 | 0.0105 | 0.0149 |
| MD | MCI-AD | Somatomotor | -0.218 | 0.003 | 0.003 | 0.005 | 0.014 | 0.0042 | 0.0092 | 0.0114 |
| MD | MCI-AD | DorsalAttention | -0.214 | 0.004 | 0.004 | 0.005 | 0.014 | 0.0051 | 0.0105 | 0.0142 |
| MD | MCI-AD | Salience_VAN | -0.225 | 0.003 | 0.003 | 0.005 | 0.014 | 0.0042 | 0.0089 | 0.0110 |
| MD | MCI-AD | Limbic | -0.240 | 0.001 | 0.001 | 0.005 | 0.014 | 0.0015 | 0.0048 | 0.0053 |
| MD | MCI-AD | Frontoparietal | -0.204 | 0.007 | 0.007 | 0.007 | 0.019 | 0.0083 | 0.0105 | 0.0208 |
| MD | MCI-AD | DMN | -0.225 | 0.002 | 0.002 | 0.005 | 0.014 | 0.0028 | 0.0075 | 0.0090 |
| MD | MCI-AD | Subcortical | -0.243 | 8.54e-04 | 8.54e-04 | 0.005 | 0.014 | 0.0012 | 0.0038 | 0.0038 |
| MD | MCI-AD | Cerebellar | -0.206 | 0.004 | 0.004 | 0.005 | 0.014 | 0.0033 | 0.0105 | 0.0137 |
| RD | MCI-AD | Visual | -0.202 | 0.006 | 0.006 | 0.009 | 0.024 | 0.0069 | 0.0124 | 0.0184 |
| RD | MCI-AD | Somatomotor | -0.188 | 0.011 | 0.011 | 0.012 | 0.035 | 0.0116 | 0.0150 | 0.0315 |
| RD | MCI-AD | DorsalAttention | -0.203 | 0.007 | 0.007 | 0.009 | 0.024 | 0.0077 | 0.0124 | 0.0204 |
| RD | MCI-AD | Salience_VAN | -0.213 | 0.004 | 0.004 | 0.008 | 0.022 | 0.0057 | 0.0109 | 0.0151 |
| RD | MCI-AD | Limbic | -0.237 | 0.001 | 0.001 | 0.008 | 0.022 | 0.0016 | 0.0059 | 0.0059 |
| RD | MCI-AD | Frontoparietal | -0.184 | 0.014 | 0.014 | 0.014 | 0.039 | 0.0153 | 0.0153 | 0.0395 |
| RD | MCI-AD | DMN | -0.217 | 0.003 | 0.003 | 0.008 | 0.022 | 0.0041 | 0.0102 | 0.0119 |
| RD | MCI-AD | Subcortical | -0.226 | 0.002 | 0.002 | 0.008 | 0.022 | 0.0021 | 0.0074 | 0.0078 |
| RD | MCI-AD | Cerebellar | -0.208 | 0.003 | 0.005 | 0.008 | 0.022 | 0.0033 | 0.0109 | 0.0126 |
| AxD | MCI-AD | Visual | -0.211 | 0.005 | 0.005 | 0.005 | 0.015 | 0.0056 | 0.0097 | 0.0168 |
| AxD | MCI-AD | Somatomotor | -0.246 | 9.01e-04 | 9.01e-04 | 0.003 | 0.007 | 0.0009 | 0.0031 | 0.0033 |
| AxD | MCI-AD | DorsalAttention | -0.235 | 0.002 | 0.002 | 0.003 | 0.007 | 0.0023 | 0.0053 | 0.0075 |
| AxD | MCI-AD | Salience_VAN | -0.252 | 1.00e-03 | 1.00e-03 | 0.003 | 0.007 | 0.0011 | 0.0033 | 0.0039 |
| AxD | MCI-AD | Limbic | -0.242 | 0.001 | 0.001 | 0.003 | 0.007 | 0.0014 | 0.0043 | 0.0051 |
| AxD | MCI-AD | Frontoparietal | -0.235 | 0.002 | 0.002 | 0.003 | 0.007 | 0.0022 | 0.0053 | 0.0080 |
| AxD | MCI-AD | DMN | -0.240 | 0.002 | 0.002 | 0.003 | 0.007 | 0.0016 | 0.0048 | 0.0064 |
| AxD | MCI-AD | Subcortical | -0.266 | 2.47e-04 | 2.47e-04 | 0.002 | 0.006 | 0.0003 | 0.0013 | 0.0013 |
| AxD | MCI-AD | Cerebellar | -0.193 | 0.008 | 0.008 | 0.008 | 0.023 | 0.0093 | 0.0097 | 0.0286 |

## 3. Length-slope families (per region, 12 tests: four measures in three contrasts)

Network-level slopes do not exist (Phase 2 computes slopes for the whole brain and the limbic region only); the families are the paper's. I_delta = change in signed δ per doubling of length (positive = larger effect on longer connections). Phase 2 p: its 2,000 label permutations; paper q = BH over the 12 tests of the region on Phase 2's p. Perm. p: the Freedman–Lane complete-null permutation here; FWER: Westfall–Young step-down min-P. Source: b1_slopes.csv, b1_slope_families.csv.

| Region | Measure | Contrast | I_delta | Phase 2 p | Paper q (BH 12) | BY 12 | Perm. p | FWER p (step-down) | FWER p (single-step) |
|---|---|---|---|---|---|---|---|---|---|
| Whole brain | FA | CN-MCI | +0.021 | 0.138 | 0.532 | 1.000 | 0.1627 | 0.5934 | 0.6180 |
| Whole brain | FA | CN-AD | +0.038 | 0.030 | 0.366 | 1.000 | 0.0416 | 0.2289 | 0.2289 |
| Whole brain | FA | MCI-AD | +0.018 | 0.398 | 0.533 | 1.000 | 0.3582 | 0.7744 | 0.8980 |
| Whole brain | MD | CN-MCI | +0.002 | 0.892 | 0.892 | 1.000 | 0.8875 | 0.8875 | 1.0000 |
| Whole brain | MD | CN-AD | -0.018 | 0.232 | 0.532 | 1.000 | 0.2909 | 0.7273 | 0.8322 |
| Whole brain | MD | MCI-AD | -0.022 | 0.247 | 0.532 | 1.000 | 0.2090 | 0.6322 | 0.7128 |
| Whole brain | RD | CN-MCI | -0.005 | 0.699 | 0.762 | 1.000 | 0.6951 | 0.8382 | 0.9984 |
| Whole brain | RD | CN-AD | -0.024 | 0.122 | 0.532 | 1.000 | 0.1659 | 0.5934 | 0.6261 |
| Whole brain | RD | MCI-AD | -0.020 | 0.310 | 0.532 | 1.000 | 0.2816 | 0.7273 | 0.8195 |
| Whole brain | AxD | CN-MCI | +0.015 | 0.282 | 0.532 | 1.000 | 0.2673 | 0.7273 | 0.7997 |
| Whole brain | AxD | CN-AD | -0.010 | 0.531 | 0.637 | 1.000 | 0.5669 | 0.8382 | 0.9864 |
| Whole brain | AxD | MCI-AD | -0.017 | 0.400 | 0.533 | 1.000 | 0.3496 | 0.7744 | 0.8909 |
| Limbic | FA | CN-MCI | -0.008 | 0.592 | 0.689 | 1.000 | 0.6022 | 0.9239 | 0.9908 |
| Limbic | FA | CN-AD | -0.018 | 0.282 | 0.423 | 1.000 | 0.3416 | 0.7382 | 0.8828 |
| Limbic | FA | MCI-AD | -0.007 | 0.749 | 0.749 | 1.000 | 0.7119 | 0.9239 | 0.9988 |
| Limbic | MD | CN-MCI | -0.037 | 0.004 | 0.020 | 0.062 | 0.0060 | 0.0423 | 0.0442 |
| Limbic | MD | CN-AD | -0.041 | 0.005 | 0.020 | 0.062 | 0.0158 | 0.0956 | 0.1059 |
| Limbic | MD | MCI-AD | -0.017 | 0.363 | 0.484 | 1.000 | 0.3235 | 0.7380 | 0.8658 |
| Limbic | RD | CN-MCI | -0.036 | 0.008 | 0.024 | 0.074 | 0.0049 | 0.0370 | 0.0370 |
| Limbic | RD | CN-AD | -0.045 | 0.002 | 0.020 | 0.062 | 0.0052 | 0.0378 | 0.0388 |
| Limbic | RD | MCI-AD | -0.020 | 0.279 | 0.423 | 1.000 | 0.2364 | 0.6235 | 0.7586 |
| Limbic | AxD | CN-MCI | -0.031 | 0.048 | 0.115 | 0.357 | 0.0476 | 0.2371 | 0.2658 |
| Limbic | AxD | CN-AD | -0.028 | 0.128 | 0.257 | 0.797 | 0.1600 | 0.5266 | 0.6150 |
| Limbic | AxD | MCI-AD | -0.011 | 0.632 | 0.689 | 1.000 | 0.5968 | 0.9239 | 0.9900 |

| Region | Tests | Phase 2 p < 0.05 | Paper BH q < 0.05 | BY q < 0.05 | Perm. p < 0.05 | FWER step-down < 0.05 | FWER single-step < 0.05 |
|---|---|---|---|---|---|---|---|
| Whole brain | 12 | 1 | 0 | 0 | 1 | 0 | 0 |
| Limbic | 12 | 5 | 4 | 0 | 5 | 3 | 3 |

## 4. Reading rules (SPEC_B1.md section 5) applied

- R1: in 10 of 12 whole-brain families the FWER count equals the paper's count (MD CN-MCI 9; RD CN-MCI 9; AxD CN-MCI 9; FA CN-AD 6; MD CN-AD 9; RD CN-AD 9; AxD CN-AD 9; MD MCI-AD 9; RD MCI-AD 9; AxD MCI-AD 9): unchanged under family-wise control across networks.
  - FA CN-MCI: 0 of 9 networks under family-wise control (paper 1); losing: Limbic.
  - FA MCI-AD: 3 of 9 networks under family-wise control (paper 4); losing: Salience_VAN.
- R2 (Whole brain): 0 of 12 slope tests with FWER p < 0.05 (paper BH 0, BY 0, Phase 2 uncorrected 1).
- R2 (Limbic): 3 of 12 slope tests with FWER p < 0.05 (paper BH 4, BY 0, Phase 2 uncorrected 5): MD CN-MCI I_delta -0.037, FWER p 0.0423; RD CN-MCI I_delta -0.036, FWER p 0.0370; RD CN-AD I_delta -0.045, FWER p 0.0378.
  - Whole-brain FA CN–AD (manuscript: p = 0.030, q = 0.366): FWER p 0.2289; new unadjusted permutation p 0.0416.
- R3: the paper's q values are those of Phase 1 / Phase 2 (not recomputed from the new permutation p).

