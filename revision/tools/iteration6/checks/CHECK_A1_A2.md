# Independent re-analysis of A1 and A2 (iteration 6)

Checked: SPEC_A1 / SPEC_A2 (frozen; sha256 of both spec files, both run codes and all six inputs equal the freeze line and the
RUN_RECORD files) against RESULTS_A1.md, RESULTS_A2.md and every CSV under CH/iteration6/A1/results/ and A2/results/.
CH = /data/derivatives/recipe_v4/chains/act10m_r2. No participant identifiers below.

## Verdicts

- **A1: confirmed with notes.** Cores, edge lists, length mix, Jaccard / Dice, per-participant coverage and Jaccard, every C2
  δ / p / q, the within-site rows and the decision quantity Δδ were reproduced exactly. All bootstrap and controls-only results
  agree to Monte Carlo precision. Replaying the original run's random stream through this check's own code reproduces every
  interval to 5e-11. The frozen rule's outcome is the same: CN–MCI and MCI–AD cannot be told apart, and at CN–AD the
  strongest-edges core has the larger δ. That CN–AD call holds in 98 of 100 reruns with other seeds. Note: one secondary row
  sits on the boundary (Disagreement 3). S3 is a statistical note.
- **A2: confirmed with notes.** The beta-regression AMEs with and without the connectivity terms agree to 6e-6 percentage
  points, and their delta-method SEs to 3e-7. All mediation estimates (total, direct, joint and single-mediator indirect, the
  linear check, paths, proportion mediated) agree to 1e-4 relative or better. The expected-coverage null by group and the
  within-site rows are exact. Every bootstrap and split interval agrees to Monte Carlo precision, and exactly (1.7e-4 relative)
  when the original random stream is replayed. All reading-rule outcomes are the same (beta AMEs, fractional logit,
  controls-only, mediation calls and agreement flags, expected-coverage readings). The notes are statistical (S1, S2), not
  errors in following the spec.

No disagreement was found in any point estimate, p, q, core, edge list or reading-rule outcome.

## How the check was done

- Own code, written from the specs and the Phase 1 / Phase 3 engine definitions only:
  T/iteration6/checks/a1a2_check/chk_common.py (data, exception rule, C2, BH, HC3 within-site), chk_models.py (own beta
  regression MLE by Newton–Raphson with analytic Hessian; own quasi-binomial IRLS; AMEs and delta-method SEs), a1_check.py,
  a2_check.py, compare_a1.py, compare_a2.py, call_stability.py, side_claims_a1.py, a1_exact_stream.py (replay, diagnosis),
  report_tables.py, compose_report.py.
- Cliff's δ is counted with sorted searches, not the engines' rank formula. Brunner–Munzel is scipy's. As a library cross-check,
  the own beta MLE agrees with statsmodels' BetaModel to 1e-6 in the parameters.
- The bootstraps and splits use the spec's seeds, counts and 16 streams from SeedSequence.spawn, with this check's own draw
  scheme. Agreement to Monte Carlo precision: an original percentile end must lie within the 95% band of order statistics of
  this check's distribution, ranks B·p ± 1.96·√2·√(B·p(1−p)), which allows for Monte Carlo error in both runs. Medians and
  shares of splits: within 3·√2 Monte Carlo SDs.
- A1 only: 100 further reruns of the paired bootstrap with other seeds, to measure the Monte Carlo SD of every interval end
  and how often each call changes.
- Diagnosis, after this check's own numbers existed: the original code was read for its seeding and resampling only
  (SeedSequence(seed).spawn(16) → default_rng(int(generate_state(1)[0])), rng.choice within CN, MCI, AD, rng.permutation of the
  CN for splits), plus its beta-fit call for Disagreement 2 (statsmodels BetaModel, default BFGS). This check's code was then
  rerun on exactly that random stream ("replay", out_replay/).
- CPU: 16 processes at nice 10. Outputs: a1a2_check/out/ (own seeds) and out_replay/ (replayed stream), 13 MB in total, no
  identifiers.

## Side claims in the results files, re-derived

- 193-edge core rebuilt edge by edge, identical to phase3/results/core_edges_uniform_v3.csv on the 671, and also on the 656
  with a diagnosis.
- Exception counts: median 230, range 153–264 over the 671, so N = 230 for (b). Equal to stage 17's in 670 of 671, the
  remaining one off by one edge.
- Stage 17's distance fit is least squares of the natural log of the weight on MNI distance over present edges (refit agrees
  to 1e-10), as (c) assumes.
- S32 (core recomputed in the primary sample: 193 edges, 191 shared; δ −0.036 / −0.057 / −0.020) reproduced. Phase 3 B
  controls-only medians (+0.099 / +0.250 / +0.158) read from its results file.
- WM Dice (qc.csv reg_fa_corr_rebuild) equals qc.json wm_dice in all 700 sessions; μ present in all 700.

## A1 — verified quantities (original / this check)

Cores (A1_cores.csv):

| Core | Size | Short/mid/long | Jaccard / Dice with EDR | Shared | Within-network | Median mm | Original = mine |
|---|---|---|---|---|---|---|---|
| EDR | 193 / 193 | 65/87/41 / 65/87/41 | 1.000, 1.000 / 1.000, 1.000 | 193 / 193 | 65 / 65 | 60.1 / 60.1 | yes |
| a_topN_weight | 220 / 220 | 178/42/0 / 178/42/0 | 0.307, 0.470 / 0.307, 0.470 | 97 / 97 | 91 / 91 | 29.2 / 29.2 | yes |
| b_fixedN_weight | 220 / 220 | 178/42/0 / 178/42/0 | 0.307, 0.470 / 0.307, 0.470 | 97 / 97 | 91 / 91 | 29.2 / 29.2 | yes |
| c_topN_residual | 203 / 203 | 104/88/11 / 104/88/11 | 0.553, 0.712 / 0.553, 0.712 | 141 / 141 | 69 / 69 | 44.9 / 44.9 | yes |

Per-participant Jaccard of the exception set with each strongest-edges set (A1_participant_jaccard.csv):

| Comparator | Median J_i CN / MCI / AD / 671 (original) | (mine) | C2 δ CN–MCI / CN–AD / MCI–AD (original; q) | (mine; q) | Agree |
|---|---|---|---|---|---|
| a_topN_weight | 0.285 / 0.288 / 0.291 / 0.287 | 0.285 / 0.288 / 0.291 / 0.287 | -0.129 (0.025) / -0.182 (0.024) / -0.065 (0.388) | -0.129 (0.025) / -0.182 (0.024) / -0.065 (0.388) | yes |
| b_fixedN_weight | 0.287 / 0.289 / 0.291 / 0.288 | 0.287 / 0.289 / 0.291 / 0.288 | -0.091 (0.138) / -0.140 (0.128) / -0.054 (0.476) | -0.091 (0.138) / -0.140 (0.128) / -0.054 (0.476) | yes |
| c_topN_residual | 0.530 / 0.531 / 0.532 / 0.529 | 0.530 / 0.531 / 0.532 / 0.529 | +0.003 (0.964) / -0.034 (0.927) / -0.036 (0.927) | +0.003 (0.964) / -0.034 (0.927) / -0.036 (0.927) | yes |

Coverage per participant (589 rows of A1_per_participant.csv: exception count, density, log total SIFT2, the four coverages,
the three Jaccards): largest relative difference ≤ 1e-9 (the CSVs hold 10 significant digits).

Coverage C2, δ / Brunner–Munzel p / BH q over three contrasts and the group-stratified bootstrap 95% interval (B = 2,000,
seed 2026111801; A1_coverage_c2.csv). "Own-seed interval vs MC band" is the Monte Carlo agreement test. "Replayed stream" is
this check's code on the original random stream.

| Core | Level | Contrast | δ orig / mine | p orig / mine | q orig / mine | 95% bootstrap orig | mine (own seed) | δ, p, q agree | Own-seed interval vs MC band | Replayed stream: interval identical |
|---|---|---|---|---|---|---|---|---|---|---|
| EDR | cov | CN-MCI | +0.059 / +0.059 | 0.2825 / 0.2825 | 0.2825 / 0.2825 | [-0.044, +0.169] | [-0.047, +0.169] | yes | in band | yes |
| EDR | cov | CN-AD | +0.161 / +0.161 | 0.0187 / 0.0187 | 0.0560 / 0.0560 | [+0.030, +0.300] | [+0.028, +0.302] | yes | in band | yes |
| EDR | cov | MCI-AD | +0.102 / +0.102 | 0.1670 / 0.1670 | 0.2505 / 0.2505 | [-0.041, +0.256] | [-0.038, +0.247] | yes | in band | yes |
| EDR | cov_conn | CN-MCI | -0.053 / -0.053 | 0.3365 / 0.3365 | 0.5047 / 0.5047 | [-0.154, +0.060] | [-0.156, +0.058] | yes | in band | yes |
| EDR | cov_conn | CN-AD | -0.103 / -0.103 | 0.1194 / 0.1194 | 0.3582 / 0.3582 | [-0.240, +0.057] | [-0.237, +0.050] | yes | in band | yes |
| EDR | cov_conn | MCI-AD | -0.042 / -0.042 | 0.5618 / 0.5618 | 0.5618 / 0.5618 | [-0.182, +0.117] | [-0.187, +0.108] | yes | in band | yes |
| a_topN_weight | cov | CN-MCI | +0.135 / +0.135 | 0.0119 / 0.0119 | 0.0178 / 0.0178 | [+0.027, +0.239] | [+0.027, +0.243] | yes | in band | yes |
| a_topN_weight | cov | CN-AD | +0.262 / +0.262 | 0.0001 / 0.0001 | 0.0003 / 0.0003 | [+0.122, +0.397] | [+0.128, +0.394] | yes | in band | yes |
| a_topN_weight | cov | MCI-AD | +0.142 / +0.142 | 0.0577 / 0.0577 | 0.0577 / 0.0577 | [-0.014, +0.291] | [-0.001, +0.290] | yes | in band | yes |
| a_topN_weight | cov_conn | CN-MCI | +0.021 / +0.021 | 0.7021 / 0.7021 | 0.9162 / 0.9162 | [-0.092, +0.130] | [-0.094, +0.139] | yes | in band | yes |
| a_topN_weight | cov_conn | CN-AD | +0.023 / +0.023 | 0.7420 / 0.7420 | 0.9162 / 0.9162 | [-0.123, +0.186] | [-0.121, +0.173] | yes | in band | yes |
| a_topN_weight | cov_conn | MCI-AD | +0.008 / +0.008 | 0.9162 / 0.9162 | 0.9162 / 0.9162 | [-0.138, +0.168] | [-0.143, +0.155] | yes | in band | yes |
| b_fixedN_weight | cov | CN-MCI | +0.042 / +0.042 | 0.4421 / 0.4421 | 0.4421 / 0.4421 | [-0.067, +0.156] | [-0.066, +0.161] | yes | in band | yes |
| b_fixedN_weight | cov | CN-AD | +0.170 / +0.170 | 0.0146 / 0.0146 | 0.0437 / 0.0437 | [+0.026, +0.314] | [+0.029, +0.316] | yes | in band | yes |
| b_fixedN_weight | cov | MCI-AD | +0.133 / +0.133 | 0.0731 / 0.0731 | 0.1097 / 0.1097 | [-0.019, +0.276] | [-0.016, +0.281] | yes | in band | yes |
| b_fixedN_weight | cov_conn | CN-MCI | -0.016 / -0.016 | 0.7784 / 0.7784 | 0.9993 / 0.9993 | [-0.128, +0.102] | [-0.131, +0.102] | yes | in band | yes |
| b_fixedN_weight | cov_conn | CN-AD | -0.000 / -0.000 | 0.9993 / 0.9993 | 0.9993 / 0.9993 | [-0.154, +0.163] | [-0.156, +0.155] | yes | in band | yes |
| b_fixedN_weight | cov_conn | MCI-AD | +0.014 / +0.014 | 0.8563 / 0.8563 | 0.9993 / 0.9993 | [-0.134, +0.170] | [-0.136, +0.165] | yes | in band | yes |
| c_topN_residual | cov | CN-MCI | +0.122 / +0.122 | 0.0225 / 0.0225 | 0.0337 / 0.0337 | [+0.011, +0.239] | [+0.016, +0.231] | yes | in band | yes |
| c_topN_residual | cov | CN-AD | +0.203 / +0.203 | 0.0024 / 0.0024 | 0.0072 / 0.0072 | [+0.069, +0.335] | [+0.065, +0.330] | yes | in band | yes |
| c_topN_residual | cov | MCI-AD | +0.089 / +0.089 | 0.2339 / 0.2339 | 0.2339 / 0.2339 | [-0.056, +0.237] | [-0.059, +0.233] | yes | in band | yes |
| c_topN_residual | cov_conn | CN-MCI | +0.003 / +0.003 | 0.9585 / 0.9585 | 0.9585 / 0.9585 | [-0.104, +0.122] | [-0.101, +0.117] | yes | in band | yes |
| c_topN_residual | cov_conn | CN-AD | -0.050 / -0.050 | 0.4619 / 0.4619 | 0.7061 / 0.7061 | [-0.191, +0.113] | [-0.192, +0.097] | yes | in band | yes |
| c_topN_residual | cov_conn | MCI-AD | -0.053 / -0.053 | 0.4707 / 0.4707 | 0.7061 / 0.7061 | [-0.197, +0.108] | [-0.205, +0.096] | yes | outside band | yes |

Decision quantity Δδ = δ(EDR core) − δ(comparator), paired bootstrap (A1_delta_difference.csv). Decision rows: comparator (a),
level cov.

| Comparator | Level | Contrast | Role | Δδ orig / mine | 95% orig | 95% mine | MC SD of ends (100 reruns) | Reading orig / mine | Runs (of 100, other seeds) giving 'cannot be told apart' | Point + reading agree | Own-seed ends vs MC band | Replayed stream: identical |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| a_topN_weight | cov | CN-MCI | decision | -0.076 / -0.076 | [-0.1611, +0.0087] | [-0.1599, +0.0109] | 0.0027, 0.0027 | cannot be told apart / cannot be told apart | 100 | yes | in band | yes |
| a_topN_weight | cov | CN-AD | decision | -0.101 / -0.101 | [-0.1987, -0.0046] | [-0.1954, -0.0083] | 0.0027, 0.0029 | strongest-edges core larger δ / strongest-edges core larger δ | 2 | yes | in band | yes |
| a_topN_weight | cov | MCI-AD | decision | -0.040 / -0.040 | [-0.1456, +0.0698] | [-0.1386, +0.0659] | 0.0033, 0.0030 | cannot be told apart / cannot be told apart | 100 | yes | in band | yes |
| a_topN_weight | cov_conn | CN-MCI | secondary | -0.074 / -0.074 | [-0.1681, +0.0232] | [-0.1668, +0.0230] | 0.0026, 0.0029 | cannot be told apart / cannot be told apart | 100 | yes | in band | yes |
| a_topN_weight | cov_conn | CN-AD | secondary | -0.126 / -0.126 | [-0.2430, +0.0033] | [-0.2476, +0.0011] | 0.0035, 0.0032 | cannot be told apart / cannot be told apart | 9 | yes | in band | yes |
| a_topN_weight | cov_conn | MCI-AD | secondary | -0.050 / -0.050 | [-0.1781, +0.0787] | [-0.1695, +0.0771] | 0.0034, 0.0037 | cannot be told apart / cannot be told apart | 100 | yes | in band | yes |
| b_fixedN_weight | cov | CN-MCI | secondary | +0.016 / +0.016 | [-0.1034, +0.1439] | [-0.0973, +0.1327] | 0.0037, 0.0035 | cannot be told apart / cannot be told apart | 100 | yes | in band | yes |
| b_fixedN_weight | cov | CN-AD | secondary | -0.009 / -0.009 | [-0.1440, +0.1268] | [-0.1517, +0.1285] | 0.0042, 0.0041 | cannot be told apart / cannot be told apart | 100 | yes | in band | yes |
| b_fixedN_weight | cov | MCI-AD | secondary | -0.030 / -0.030 | [-0.1728, +0.1219] | [-0.1777, +0.1135] | 0.0044, 0.0041 | cannot be told apart / cannot be told apart | 100 | yes | in band | yes |
| b_fixedN_weight | cov_conn | CN-MCI | secondary | -0.037 / -0.037 | [-0.1646, +0.0895] | [-0.1591, +0.0861] | 0.0035, 0.0040 | cannot be told apart / cannot be told apart | 100 | yes | in band | yes |
| b_fixedN_weight | cov_conn | CN-AD | secondary | -0.103 / -0.103 | [-0.2487, +0.0510] | [-0.2468, +0.0492] | 0.0044, 0.0045 | cannot be told apart / cannot be told apart | 100 | yes | in band | yes |
| b_fixedN_weight | cov_conn | MCI-AD | secondary | -0.056 / -0.056 | [-0.1998, +0.1093] | [-0.2040, +0.0989] | 0.0050, 0.0043 | cannot be told apart / cannot be told apart | 100 | yes | in band | yes |
| c_topN_residual | cov | CN-MCI | secondary | -0.064 / -0.064 | [-0.1458, +0.0219] | [-0.1415, +0.0221] | 0.0023, 0.0023 | cannot be told apart / cannot be told apart | 100 | yes | in band | yes |
| c_topN_residual | cov | CN-AD | secondary | -0.042 / -0.042 | [-0.1395, +0.0531] | [-0.1319, +0.0546] | 0.0030, 0.0034 | cannot be told apart / cannot be told apart | 100 | yes | in band | yes |
| c_topN_residual | cov | MCI-AD | secondary | +0.014 / +0.014 | [-0.0835, +0.1176] | [-0.0841, +0.1112] | 0.0033, 0.0029 | cannot be told apart / cannot be told apart | 100 | yes | in band | yes |
| c_topN_residual | cov_conn | CN-MCI | secondary | -0.056 / -0.056 | [-0.1438, +0.0319] | [-0.1380, +0.0309] | 0.0024, 0.0026 | cannot be told apart / cannot be told apart | 100 | yes | in band | yes |
| c_topN_residual | cov_conn | CN-AD | secondary | -0.053 / -0.053 | [-0.1650, +0.0606] | [-0.1558, +0.0618] | 0.0034, 0.0039 | cannot be told apart / cannot be told apart | 100 | yes | outside band | yes |
| c_topN_residual | cov_conn | MCI-AD | secondary | +0.011 / +0.011 | [-0.1060, +0.1296] | [-0.0982, +0.1304] | 0.0034, 0.0036 | cannot be told apart / cannot be told apart | 100 | yes | in band | yes |

Controls-only (500 splits, seed 2026111802), level cov, selected rows (all 264 values are in the summary below):

| Core | Contrast | Median δ orig / mine | Share p<0.05 orig / mine | Supported orig / mine | Per-split Δδ (EDR − core) median orig / mine |
|---|---|---|---|---|---|
| EDR | CN-MCI | +0.095 / +0.100 | 0.252 / 0.236 | no / no | — |
| EDR | CN-AD | +0.248 / +0.252 | 0.996 / 1.000 | yes / yes | — |
| EDR | MCI-AD | +0.157 / +0.158 | 0.834 / 0.866 | yes / yes | — |
| (a) top-N_i weight | CN-MCI | +0.166 / +0.167 | 0.888 / 0.896 | yes / yes | −0.069 / −0.068 |
| (a) top-N_i weight | CN-AD | +0.305 / +0.308 | 1.000 / 1.000 | yes / yes | −0.056 / −0.058 |
| (a) top-N_i weight | MCI-AD | +0.158 / +0.159 | 0.850 / 0.858 | yes / yes | +0.001 / +0.000 |
| (b) top-230 weight | CN-MCI | +0.112 / +0.112 | 0.360 / 0.366 | no / no | −0.016 / −0.014 |
| (c) top-N_i residual | CN-AD | +0.318 / +0.316 | 1.000 / 1.000 | yes / yes | −0.069 / −0.066 |

Within site (OLS, site fixed effects, HC3; A1_within_site.csv): all 42 rows × (estimate, lo, hi, p) exact to 1e-7, e.g.
coverage of the EDR core CN–AD −0.92 [−2.16, +0.31] pp; SMD(EDR) − SMD(a) CN–AD +0.21 [+0.06, +0.37].

Every compared value, A1:

| Section | Check | Values compared | Agree |
|---|---|---|---|
| cores | exact (≤1e-9, CSV precision) | 60 | 60 |
| core edges | exact (≤1e-9, CSV precision) | 9 | 9 |
| per participant | exact (≤1e-9, CSV precision) | 12 | 12 |
| participant Jaccard | exact (≤1e-9, CSV precision) | 87 | 87 |
| coverage C2 | exact (≤1e-9, CSV precision) | 168 | 168 |
| coverage C2 bootstrap | Monte Carlo band (95%) | 48 | 47 |
| delta difference | exact (≤1e-9, CSV precision) | 54 | 54 |
| delta difference | Monte Carlo band (95%) | 36 | 35 |
| delta difference | Monte Carlo SD (3√2·SD) | 18 | 18 |
| delta difference | same text / call | 18 | 18 |
| controls-only | Monte Carlo SD (3√2·SD) | 84 | 84 |
| controls-only | Monte Carlo band (95%) | 84 | 84 |
| controls-only | same text / call | 24 | 24 |
| controls-only | absolute tolerance | 72 | 72 |
| within site | exact (≤1e-9, CSV precision) | 168 | 168 |

Every compared value, A1, replayed random stream (Monte Carlo checks become exact):

| Section | Check | Values compared | Agree |
|---|---|---|---|
| cores | exact (≤1e-9, CSV precision) | 60 | 60 |
| core edges | exact (≤1e-9, CSV precision) | 9 | 9 |
| per participant | exact (≤1e-9, CSV precision) | 12 | 12 |
| participant Jaccard | exact (≤1e-9, CSV precision) | 87 | 87 |
| coverage C2 | exact (≤1e-9, CSV precision) | 168 | 168 |
| coverage C2 bootstrap | relative tolerance | 48 | 48 |
| delta difference | exact (≤1e-9, CSV precision) | 54 | 54 |
| delta difference | relative tolerance | 54 | 54 |
| delta difference | same text / call | 18 | 18 |
| controls-only | relative tolerance | 168 | 168 |
| controls-only | same text / call | 24 | 24 |
| controls-only | absolute tolerance | 72 | 72 |
| within site | exact (≤1e-9, CSV precision) | 168 | 168 |

## A2 — verified quantities (original / this check)

Average marginal effects of diagnosis, percentage points, later − earlier (A2_beta_ame.csv; bootstrap B = 2,000, seed
2026111811; M0 = without, M1 = with edge density and log total SIFT2):

| Model | Terms | Contrast | AME pp orig / mine | SE orig / mine | 95% bootstrap orig | mine (own seed) | Reading (orig = mine) | Point, SE, reading agree | Own-seed ends vs MC band | Replayed stream: identical |
|---|---|---|---|---|---|---|---|---|---|---|
| beta | M0 | CN-MCI | -0.6588 / -0.6588 | 0.4670 / 0.4670 | [-1.51, +0.13] | [-1.52, +0.20] | same | yes | outside band | yes |
| beta | M0 | CN-AD | -1.4448 / -1.4448 | 0.5907 / 0.5907 | [-2.63, -0.28] | [-2.68, -0.32] | same | yes | in band | yes |
| beta | M0 | MCI-AD | -0.7860 / -0.7860 | 0.6290 / 0.6290 | [-2.10, +0.50] | [-2.16, +0.48] | same | yes | in band | yes |
| beta | M1 | CN-MCI | +0.2056 / +0.2056 | 0.3442 / 0.3442 | [-0.47, +0.86] | [-0.48, +0.86] | same | yes | in band | yes |
| beta | M1 | CN-AD | +0.3332 / +0.3332 | 0.4299 / 0.4299 | [-0.55, +1.19] | [-0.56, +1.17] | same | yes | in band | yes |
| beta | M1 | MCI-AD | +0.1276 / +0.1276 | 0.4428 / 0.4428 | [-0.78, +1.05] | [-0.78, +1.03] | same | yes | in band | yes |
| fractional_logit | M0 | CN-MCI | -0.6867 / -0.6867 | 0.5181 / 0.5181 | [-1.65, +0.23] | [-1.65, +0.30] | same | yes | outside band | yes |
| fractional_logit | M0 | CN-AD | -1.6087 / -1.6087 | 0.6577 / 0.6577 | [-2.93, -0.32] | [-2.98, -0.37] | same | yes | in band | yes |
| fractional_logit | M0 | MCI-AD | -0.9221 / -0.9221 | 0.6981 / 0.6981 | [-2.40, +0.53] | [-2.43, +0.52] | same | yes | in band | yes |
| fractional_logit | M1 | CN-MCI | +0.2341 / +0.2341 | 0.3516 / 0.3516 | [-0.45, +0.89] | [-0.47, +0.90] | same | yes | in band | yes |
| fractional_logit | M1 | CN-AD | +0.3603 / +0.3603 | 0.4396 / 0.4396 | [-0.56, +1.24] | [-0.53, +1.20] | same | yes | in band | yes |
| fractional_logit | M1 | MCI-AD | +0.1262 / +0.1262 | 0.4516 / 0.4516 | [-0.82, +1.05] | [-0.81, +1.03] | same | yes | in band | yes |

Controls-only core, 500 splits (A2_beta_ame_controls_only.csv; seed 2026111812):

| Model | Terms | Contrast | Median AME orig / mine | Share p<0.05 orig / mine | Supported orig / mine | Own-seed: within MC tolerance | Replayed stream: identical |
|---|---|---|---|---|---|---|---|
| beta | M0 | CN-MCI | -1.00 / -0.97 | 0.328 / 0.316 | False / False | yes | yes |
| beta | M0 | CN-AD | -2.18 / -2.14 | 0.998 / 1.000 | True / True | yes | yes |
| beta | M0 | MCI-AD | -1.18 / -1.18 | 0.120 / 0.118 | False / False | yes | yes |
| beta | M1 | CN-MCI | -0.02 / -0.01 | 0.000 / 0.000 | False / False | yes | yes |
| beta | M1 | CN-AD | -0.19 / -0.17 | 0.000 / 0.004 | False / False | yes | yes |
| beta | M1 | MCI-AD | -0.16 / -0.15 | 0.000 / 0.000 | False / False | yes | yes |
| fractional_logit | M0 | CN-MCI | -0.98 / -0.96 | 0.238 / 0.226 | False / False | yes | yes |
| fractional_logit | M0 | CN-AD | -2.24 / -2.23 | 0.990 / 0.992 | True / True | yes | yes |
| fractional_logit | M0 | MCI-AD | -1.26 / -1.25 | 0.022 / 0.036 | False / False | yes | yes |
| fractional_logit | M1 | CN-MCI | +0.01 / +0.02 | 0.000 / 0.000 | False / False | one end outside band | yes |
| fractional_logit | M1 | CN-AD | -0.13 / -0.12 | 0.000 / 0.002 | False / False | yes | yes |
| fractional_logit | M1 | MCI-AD | -0.15 / -0.14 | 0.000 / 0.000 | False / False | one end outside band | yes |

Mediation (A2_mediation.csv; percentage points; bootstrap B = 5,000, seed 2026111813). Main model in full; for the two
sensitivity models the beta-model effects (their linear checks, a- and b-paths and proportions mediated are in the counts
below and all agree):

| Variant | Contrast | Quantity | Estimate orig / mine (pp; ratio for proportion) | 95% orig | 95% mine (own seed) | Call orig / mine | Estimate + call agree | Own-seed ends vs MC band | Replayed stream: identical |
|---|---|---|---|---|---|---|---|---|---|
| main | CN-MCI | TE | -0.633 / -0.633 | [-1.48, +0.20] | [-1.51, +0.21] | includes 0 / includes 0 | yes | in band | yes |
| main | CN-MCI | NDE | +0.201 / +0.201 | [-0.45, +0.85] | [-0.47, +0.84] | includes 0 / includes 0 | yes | in band | yes |
| main | CN-MCI | NIE_joint | -0.834 / -0.834 | [-1.45, -0.25] | [-1.44, -0.26] | below 0 / below 0 | yes | in band | yes |
| main | CN-MCI | IE_density | -0.872 / -0.872 | [-1.40, -0.33] | [-1.41, -0.34] | below 0 / below 0 | yes | in band | yes |
| main | CN-MCI | IE_sift2 | +0.037 / +0.037 | [-0.12, +0.20] | [-0.13, +0.20] | includes 0 / includes 0 | yes | in band | yes |
| main | CN-MCI | TE_lin | -0.686 / -0.686 | [-1.63, +0.22] | [-1.66, +0.24] | includes 0 / includes 0 | yes | in band | yes |
| main | CN-MCI | NDE_lin | +0.298 / +0.298 | [-0.39, +1.00] | [-0.40, +0.98] | includes 0 / includes 0 | yes | in band | yes |
| main | CN-MCI | NIE_lin | -0.985 / -0.985 | [-1.74, -0.28] | [-1.73, -0.28] | below 0 / below 0 | yes | in band | yes |
| main | CN-MCI | proportion_mediated_beta | +1.318 / +1.318 | [-6.11, +9.14] | [-5.24, +7.58] | includes 0 / includes 0 | yes | outside band | yes |
| main | CN-MCI | proportion_mediated_linear | +1.435 / +1.435 | [-7.14, +8.93] | [-6.37, +7.87] | includes 0 / includes 0 | yes | in band | yes |
| main | CN-AD | TE | -1.483 / -1.483 | [-2.73, -0.31] | [-2.75, -0.33] | below 0 / below 0 | yes | in band | yes |
| main | CN-AD | NDE | +0.326 / +0.326 | [-0.52, +1.18] | [-0.54, +1.14] | includes 0 / includes 0 | yes | in band | yes |
| main | CN-AD | NIE_joint | -1.808 / -1.808 | [-2.75, -0.97] | [-2.73, -0.98] | below 0 / below 0 | yes | in band | yes |
| main | CN-AD | IE_density | -1.874 / -1.874 | [-2.80, -1.06] | [-2.77, -1.07] | below 0 / below 0 | yes | in band | yes |
| main | CN-AD | IE_sift2 | +0.061 / +0.061 | [-0.18, +0.33] | [-0.18, +0.33] | includes 0 / includes 0 | yes | in band | yes |
| main | CN-AD | TE_lin | -1.617 / -1.617 | [-2.96, -0.32] | [-3.00, -0.34] | below 0 / below 0 | yes | in band | yes |
| main | CN-AD | NDE_lin | +0.519 / +0.519 | [-0.41, +1.45] | [-0.45, +1.38] | includes 0 / includes 0 | yes | in band | yes |
| main | CN-AD | NIE_lin | -2.135 / -2.135 | [-3.23, -1.12] | [-3.19, -1.15] | below 0 / below 0 | yes | in band | yes |
| main | CN-AD | proportion_mediated_beta | +1.220 / +1.220 | [+0.74, +3.87] | [+0.74, +3.57] | above 0 / above 0 | yes | in band | yes |
| main | CN-AD | proportion_mediated_linear | +1.321 / +1.321 | [+0.80, +3.87] | [+0.79, +3.72] | above 0 / above 0 | yes | in band | yes |
| main | MCI-AD | TE | -0.850 / -0.850 | [-2.22, +0.44] | [-2.22, +0.45] | includes 0 / includes 0 | yes | in band | yes |
| main | MCI-AD | NDE | +0.129 / +0.129 | [-0.81, +1.04] | [-0.78, +1.03] | includes 0 / includes 0 | yes | in band | yes |
| main | MCI-AD | NIE_joint | -0.979 / -0.979 | [-1.98, -0.03] | [-1.99, -0.04] | below 0 / below 0 | yes | in band | yes |
| main | MCI-AD | IE_density | -1.005 / -1.005 | [-2.05, -0.04] | [-2.05, -0.06] | below 0 / below 0 | yes | in band | yes |
| main | MCI-AD | IE_sift2 | +0.025 / +0.025 | [-0.08, +0.18] | [-0.08, +0.18] | includes 0 / includes 0 | yes | in band | yes |
| main | MCI-AD | TE_lin | -0.930 / -0.930 | [-2.48, +0.56] | [-2.47, +0.53] | includes 0 / includes 0 | yes | in band | yes |
| main | MCI-AD | NDE_lin | +0.220 / +0.220 | [-0.78, +1.16] | [-0.75, +1.15] | includes 0 / includes 0 | yes | in band | yes |
| main | MCI-AD | NIE_lin | -1.151 / -1.151 | [-2.32, -0.04] | [-2.33, -0.04] | below 0 / below 0 | yes | in band | yes |
| main | MCI-AD | proportion_mediated_beta | +1.152 / +1.152 | [-5.22, +6.87] | [-5.61, +6.93] | includes 0 / includes 0 | yes | in band | yes |
| main | MCI-AD | proportion_mediated_linear | +1.237 / +1.237 | [-5.14, +6.65] | [-4.68, +8.23] | includes 0 / includes 0 | yes | outside band | yes |
| confounders_eTIV_MTLratio_WMDice | CN-MCI | TE | -0.041 / -0.041 | [-0.78, +0.74] | [-0.80, +0.74] | includes 0 / includes 0 | yes | in band | yes |
| confounders_eTIV_MTLratio_WMDice | CN-MCI | NDE | +0.108 / +0.108 | [-0.54, +0.78] | [-0.54, +0.75] | includes 0 / includes 0 | yes | in band | yes |
| confounders_eTIV_MTLratio_WMDice | CN-MCI | NIE_joint | -0.149 / -0.149 | [-0.57, +0.28] | [-0.56, +0.27] | includes 0 / includes 0 | yes | in band | yes |
| confounders_eTIV_MTLratio_WMDice | CN-MCI | IE_density | -0.237 / -0.237 | [-0.64, +0.17] | [-0.64, +0.16] | includes 0 / includes 0 | yes | outside band | yes |
| confounders_eTIV_MTLratio_WMDice | CN-MCI | IE_sift2 | +0.087 / +0.087 | [-0.03, +0.24] | [-0.03, +0.24] | includes 0 / includes 0 | yes | in band | yes |
| confounders_eTIV_MTLratio_WMDice | CN-AD | TE | +0.213 / +0.213 | [-1.00, +1.46] | [-1.03, +1.48] | includes 0 / includes 0 | yes | in band | yes |
| confounders_eTIV_MTLratio_WMDice | CN-AD | NDE | +0.288 / +0.288 | [-0.77, +1.33] | [-0.76, +1.30] | includes 0 / includes 0 | yes | in band | yes |
| confounders_eTIV_MTLratio_WMDice | CN-AD | NIE_joint | -0.076 / -0.076 | [-0.70, +0.73] | [-0.73, +0.74] | includes 0 / includes 0 | yes | in band | yes |
| confounders_eTIV_MTLratio_WMDice | CN-AD | IE_density | -0.182 / -0.182 | [-0.81, +0.62] | [-0.83, +0.62] | includes 0 / includes 0 | yes | in band | yes |
| confounders_eTIV_MTLratio_WMDice | CN-AD | IE_sift2 | +0.106 / +0.106 | [-0.03, +0.32] | [-0.03, +0.32] | includes 0 / includes 0 | yes | in band | yes |
| confounders_eTIV_MTLratio_WMDice | MCI-AD | TE | +0.253 / +0.253 | [-0.97, +1.47] | [-0.96, +1.49] | includes 0 / includes 0 | yes | in band | yes |
| confounders_eTIV_MTLratio_WMDice | MCI-AD | NDE | +0.181 / +0.181 | [-0.83, +1.13] | [-0.82, +1.13] | includes 0 / includes 0 | yes | in band | yes |
| confounders_eTIV_MTLratio_WMDice | MCI-AD | NIE_joint | +0.072 / +0.072 | [-0.57, +0.87] | [-0.57, +0.87] | includes 0 / includes 0 | yes | in band | yes |
| confounders_eTIV_MTLratio_WMDice | MCI-AD | IE_density | +0.052 / +0.052 | [-0.62, +0.87] | [-0.61, +0.85] | includes 0 / includes 0 | yes | in band | yes |
| confounders_eTIV_MTLratio_WMDice | MCI-AD | IE_sift2 | +0.020 / +0.020 | [-0.09, +0.17] | [-0.09, +0.16] | includes 0 / includes 0 | yes | in band | yes |
| mediator_mu_x_total_SIFT2 | CN-MCI | TE | -0.635 / -0.635 | [-1.48, +0.20] | [-1.51, +0.20] | includes 0 / includes 0 | yes | in band | yes |
| mediator_mu_x_total_SIFT2 | CN-MCI | NDE | +0.263 / +0.263 | [-0.38, +0.92] | [-0.41, +0.90] | includes 0 / includes 0 | yes | outside band | yes |
| mediator_mu_x_total_SIFT2 | CN-MCI | NIE_joint | -0.897 / -0.897 | [-1.46, -0.34] | [-1.45, -0.35] | below 0 / below 0 | yes | in band | yes |
| mediator_mu_x_total_SIFT2 | CN-MCI | IE_density | -0.857 / -0.857 | [-1.41, -0.32] | [-1.41, -0.32] | below 0 / below 0 | yes | in band | yes |
| mediator_mu_x_total_SIFT2 | CN-MCI | IE_sift2 | -0.039 / -0.039 | [-0.15, +0.04] | [-0.14, +0.04] | includes 0 / includes 0 | yes | in band | yes |
| mediator_mu_x_total_SIFT2 | CN-AD | TE | -1.474 / -1.474 | [-2.71, -0.30] | [-2.75, -0.32] | below 0 / below 0 | yes | in band | yes |
| mediator_mu_x_total_SIFT2 | CN-AD | NDE | +0.554 / +0.554 | [-0.27, +1.38] | [-0.30, +1.34] | includes 0 / includes 0 | yes | in band | yes |
| mediator_mu_x_total_SIFT2 | CN-AD | NIE_joint | -2.028 / -2.028 | [-2.91, -1.19] | [-2.89, -1.22] | below 0 / below 0 | yes | in band | yes |
| mediator_mu_x_total_SIFT2 | CN-AD | IE_density | -1.827 / -1.827 | [-2.68, -1.03] | [-2.66, -1.05] | below 0 / below 0 | yes | in band | yes |
| mediator_mu_x_total_SIFT2 | CN-AD | IE_sift2 | -0.187 / -0.187 | [-0.39, -0.05] | [-0.40, -0.04] | below 0 / below 0 | yes | in band | yes |
| mediator_mu_x_total_SIFT2 | MCI-AD | TE | -0.839 / -0.839 | [-2.20, +0.42] | [-2.21, +0.44] | includes 0 / includes 0 | yes | in band | yes |
| mediator_mu_x_total_SIFT2 | MCI-AD | NDE | +0.302 / +0.302 | [-0.59, +1.18] | [-0.58, +1.18] | includes 0 / includes 0 | yes | in band | yes |
| mediator_mu_x_total_SIFT2 | MCI-AD | NIE_joint | -1.142 / -1.142 | [-2.14, -0.19] | [-2.17, -0.20] | below 0 / below 0 | yes | in band | yes |
| mediator_mu_x_total_SIFT2 | MCI-AD | IE_density | -0.982 / -0.982 | [-1.97, -0.04] | [-1.97, -0.06] | below 0 / below 0 | yes | in band | yes |
| mediator_mu_x_total_SIFT2 | MCI-AD | IE_sift2 | -0.153 / -0.153 | [-0.36, -0.02] | [-0.36, -0.02] | below 0 / below 0 | yes | in band | yes |

Mediation reading table (A2_mediation_reading.csv): all 81 entries are identical (calls, the beta-versus-linear agreement flags
including the one disagreement in the confounder model at CN→MCI TE, and the proportion-mediated flags).

Expected-coverage null (A2_expected_coverage_null.csv; δ positive = lower in the later group). Per participant, expected_bins
and expected_bins_x_decile agree with A2_per_participant.csv to ≤ 1e-9 relative.

| Core | Quantity | Contrast | Mean earlier / later (orig) | (mine) | δ orig / mine | q or share p<0.05: orig / mine | Supported orig / mine | Agree (pooled: exact; controls-only: own seed within MC tolerance) | Replayed stream: identical |
|---|---|---|---|---|---|---|---|---|---|
| pooled 193 | observed | CN-MCI | 0.8181 / 0.8103 | 0.8181 / 0.8103 | +0.059 / +0.059 | q 0.283 / 0.283 |  | yes | yes |
| pooled 193 | observed | CN-AD | 0.8181 / 0.7994 | 0.8181 / 0.7994 | +0.161 / +0.161 | q 0.056 / 0.056 |  | yes | yes |
| pooled 193 | observed | MCI-AD | 0.8103 / 0.7994 | 0.8103 / 0.7994 | +0.102 / +0.102 | q 0.251 / 0.251 |  | yes | yes |
| pooled 193 | expected_bins | CN-MCI | 0.0242 / 0.0239 | 0.0242 / 0.0239 | +0.114 / +0.114 | q 0.096 / 0.096 |  | yes | yes |
| pooled 193 | expected_bins | CN-AD | 0.0242 / 0.0239 | 0.0242 / 0.0239 | +0.064 / +0.064 | q 0.504 / 0.504 |  | yes | yes |
| pooled 193 | expected_bins | MCI-AD | 0.0239 / 0.0239 | 0.0239 / 0.0239 | -0.047 / -0.047 | q 0.529 / 0.529 |  | yes | yes |
| pooled 193 | observed_minus_expected_bins | CN-MCI | 0.7940 / 0.7864 | 0.7940 / 0.7864 | +0.057 / +0.057 | q 0.294 / 0.294 |  | yes | yes |
| pooled 193 | observed_minus_expected_bins | CN-AD | 0.7940 / 0.7755 | 0.7940 / 0.7755 | +0.162 / +0.162 | q 0.055 / 0.055 |  | yes | yes |
| pooled 193 | observed_minus_expected_bins | MCI-AD | 0.7864 / 0.7755 | 0.7864 / 0.7755 | +0.103 / +0.103 | q 0.244 / 0.244 |  | yes | yes |
| pooled 193 | expected_bins_x_decile | CN-MCI | 0.2438 / 0.2406 | 0.2438 / 0.2406 | +0.124 / +0.124 | q 0.059 / 0.059 |  | yes | yes |
| pooled 193 | expected_bins_x_decile | CN-AD | 0.2438 / 0.2407 | 0.2438 / 0.2407 | +0.060 / +0.060 | q 0.434 / 0.434 |  | yes | yes |
| pooled 193 | expected_bins_x_decile | MCI-AD | 0.2406 / 0.2407 | 0.2406 / 0.2407 | -0.058 / -0.058 | q 0.434 / 0.434 |  | yes | yes |
| pooled 193 | observed_minus_expected_bins_x_decile | CN-MCI | 0.5743 / 0.5697 | 0.5743 / 0.5697 | +0.039 / +0.039 | q 0.473 / 0.473 |  | yes | yes |
| pooled 193 | observed_minus_expected_bins_x_decile | CN-AD | 0.5743 / 0.5587 | 0.5743 / 0.5587 | +0.174 / +0.174 | q 0.035 / 0.035 |  | yes | yes |
| pooled 193 | observed_minus_expected_bins_x_decile | MCI-AD | 0.5697 / 0.5587 | 0.5697 / 0.5587 | +0.134 / +0.134 | q 0.106 / 0.106 |  | yes | yes |
| controls-only | observed | CN-MCI | 0.8098 / 0.7966 | 0.8098 / 0.7968 | +0.099 / +0.096 | 0.224 / 0.238 | False / False | yes | yes |
| controls-only | observed | CN-AD | 0.8098 / 0.7804 | 0.8098 / 0.7804 | +0.250 / +0.249 | 0.996 / 1.000 | True / True | yes | yes |
| controls-only | observed | MCI-AD | 0.7966 / 0.7804 | 0.7968 / 0.7804 | +0.157 / +0.157 | 0.844 / 0.862 | True / True | yes | yes |
| controls-only | expected_bins | CN-MCI | 0.0241 / 0.0238 | 0.0241 / 0.0238 | +0.121 / +0.121 | 0.454 / 0.454 | False / False | yes | yes |
| controls-only | expected_bins | CN-AD | 0.0241 / 0.0238 | 0.0241 / 0.0238 | +0.073 / +0.074 | 0.020 / 0.016 | False / False | yes | yes |
| controls-only | expected_bins | MCI-AD | 0.0238 / 0.0238 | 0.0238 / 0.0238 | -0.042 / -0.042 | 0.000 / 0.000 | False / False | yes | yes |
| controls-only | observed_minus_expected_bins | CN-MCI | 0.7858 / 0.7728 | 0.7856 / 0.7730 | +0.097 / +0.095 | 0.210 / 0.226 | False / False | yes | yes |
| controls-only | observed_minus_expected_bins | CN-AD | 0.7858 / 0.7566 | 0.7856 / 0.7566 | +0.251 / +0.250 | 0.996 / 1.000 | True / True | yes | yes |
| controls-only | observed_minus_expected_bins | MCI-AD | 0.7728 / 0.7566 | 0.7730 / 0.7566 | +0.160 / +0.160 | 0.876 / 0.900 | True / True | yes | yes |
| controls-only | expected_bins_x_decile | CN-MCI | 0.2434 / 0.2398 | 0.2434 / 0.2398 | +0.131 / +0.133 | 0.590 / 0.610 | True / True | yes | yes |
| controls-only | expected_bins_x_decile | CN-AD | 0.2434 / 0.2396 | 0.2434 / 0.2396 | +0.075 / +0.076 | 0.012 / 0.014 | False / False | yes | yes |
| controls-only | expected_bins_x_decile | MCI-AD | 0.2398 / 0.2396 | 0.2398 / 0.2396 | -0.053 / -0.053 | 0.000 / 0.000 | False / False | yes | yes |
| controls-only | observed_minus_expected_bins_x_decile | CN-MCI | 0.5665 / 0.5569 | 0.5664 / 0.5570 | +0.083 / +0.083 | 0.096 / 0.122 | False / False | one end outside band | yes |
| controls-only | observed_minus_expected_bins_x_decile | CN-AD | 0.5665 / 0.5408 | 0.5664 / 0.5409 | +0.271 / +0.269 | 1.000 / 1.000 | True / True | yes | yes |
| controls-only | observed_minus_expected_bins_x_decile | MCI-AD | 0.5569 / 0.5408 | 0.5570 / 0.5409 | +0.191 / +0.191 | 1.000 / 0.998 | True / True | yes | yes |

Expected-coverage readings (A2_expected_coverage_reading.csv): all 6 identical. CN–MCI: nothing to decompose. CN–AD and MCI–AD:
"the difference lies in which edges carry the exceptions, not in how many exceptions the length bins hold", under both strata.

Within site (A2_within_site.csv): 6 rows × 4 values exact, the same numbers as A1's EDR rows and Phase 7 H6 (CN–AD −0.92
[−2.16, +0.31]; with density and total SIFT2 +0.47 [−0.54, +1.49]).

Every compared value, A2:

| Section | Check | Values compared | Agree |
|---|---|---|---|
| per participant | exact (≤1e-9, CSV precision) | 1 | 1 |
| per participant | absolute tolerance | 6 | 6 |
| AME | absolute tolerance | 24 | 24 |
| AME bootstrap | Monte Carlo band (95%) | 24 | 22 |
| AME bootstrap | absolute tolerance | 12 | 12 |
| AME reading | same text / call | 12 | 12 |
| controls-only AME | Monte Carlo SD (3√2·SD) | 36 | 36 |
| controls-only AME | Monte Carlo band (95%) | 24 | 22 |
| controls-only AME | same text / call | 12 | 12 |
| controls-only AME | absolute tolerance | 12 | 12 |
| mediation | relative tolerance | 162 | 162 |
| mediation bootstrap | Monte Carlo band (95%) | 324 | 313 |
| mediation call | same text / call | 162 | 162 |
| mediation reading | same text / call | 81 | 81 |
| null (pooled core) | exact (≤1e-9, CSV precision) | 75 | 75 |
| null (controls-only) | Monte Carlo SD (3√2·SD) | 30 | 30 |
| null (controls-only) | Monte Carlo band (95%) | 30 | 29 |
| null (controls-only) | same text / call | 15 | 15 |
| null (controls-only) | absolute tolerance | 30 | 30 |
| null reading | same text / call | 6 | 6 |
| within site | exact (≤1e-9, CSV precision) | 24 | 24 |

Every compared value, A2, replayed random stream (Monte Carlo checks become exact):

| Section | Check | Values compared | Agree |
|---|---|---|---|
| per participant | exact (≤1e-9, CSV precision) | 1 | 1 |
| per participant | absolute tolerance | 6 | 6 |
| AME | absolute tolerance | 24 | 24 |
| AME bootstrap | relative tolerance | 24 | 24 |
| AME bootstrap | absolute tolerance | 12 | 12 |
| AME reading | same text / call | 12 | 12 |
| controls-only AME | relative tolerance | 60 | 60 |
| controls-only AME | same text / call | 12 | 12 |
| controls-only AME | absolute tolerance | 12 | 12 |
| mediation | relative tolerance | 162 | 162 |
| mediation bootstrap | relative tolerance | 324 | 324 |
| mediation call | same text / call | 162 | 162 |
| mediation reading | same text / call | 81 | 81 |
| null (pooled core) | exact (≤1e-9, CSV precision) | 75 | 75 |
| null (controls-only) | relative tolerance | 60 | 60 |
| null (controls-only) | same text / call | 15 | 15 |
| null (controls-only) | absolute tolerance | 30 | 30 |
| null reading | same text / call | 6 | 6 |
| within site | exact (≤1e-9, CSV precision) | 24 | 24 |


## Disagreements and diagnosis

1. **Interval ends outside the Monte Carlo band with this check's own seeds.**
   - A1: 2 of 84 ends: (c) cov_conn MCI–AD δ upper end, 0.108 against 0.096; (c) cov_conn CN–AD Δδ lower end, −0.165 against
     −0.156.
   - A2: 16 of 402 ends, among them the CN–MCI M0 AME upper end, +0.13 against +0.20 (beta) and +0.23 against +0.30
     (fractional logit). Several proportion-mediated ends also fall outside, and b_density_lin's lower end appears once per
     contrast.
   - Diagnosis: chance. 4% of ends fall outside a 95% band. Replaying the original random stream reproduces every one of them
     (A1 to 5e-11; A2 to 1.7e-4 relative, the remainder being optimiser precision). No call changes.
   - Related: the original A1 intervals sit on average 0.53 Monte Carlo SD wider and 0.55 SD higher than the centre of 100
     reruns. That is unusual for a single run (3–4% of reruns are that far off) but is fully explained by its seed draw: the
     replay is exact. The design is the same as specified: group-stratified resamples, covariate fit repeated, cores fixed,
     np.percentile.
2. **A2 point estimates differ in the 6th significant digit.**
   - Size: AMEs by ≤ 6e-6 pp; mediation quantities by ≤ 1e-4 relative, the largest in the proportion mediated (a ratio) and
     the b-path of log total SIFT2.
   - Diagnosis: the original's statsmodels BFGS stops slightly short of the maximum. On the resamples examined, its gradient
     at the reported optimum is 2e-3 to 5e-3, against < 1e-4 here, and this check's log likelihood is higher every time. No
     effect at any reported precision.
   - On this check's side: an absolute convergence threshold first rejected 53 of 2,000 bootstrap M0 fits that had in fact
     converged (gradient 1.2e-5 at a log likelihood of about 900; same optimum as statsmodels to 1e-6). With a threshold
     relative to the log likelihood there are no failures, as in the original (0 of 2,000 × 4, 5,000 × 3 and 500 × 4).
3. **One secondary A1 row is on the boundary (wording in RESULTS_A1).**
   - The row: (a) top-N_i by weight, adjusted for density and total SIFT2, CN–AD, Δδ −0.126 with 95% [−0.243, +0.003].
     It includes 0 in the original run and with this check's main seed (+0.001), but in 91 of 100 reruns with other seeds
     the upper end is below 0 (mean −0.0036, SD 0.0032).
   - RESULTS_A1's "All 15 [secondary rows] have intervals that include 0" is therefore true of this run but not robust. Better:
     "14 clearly include 0; (a) adjusted for density and total SIFT2 at CN–AD is at the boundary (upper end +0.003)". It is a
     secondary row; no decision changes.
   - The decision rows are robust:
     - CN–AD excludes 0 in 98 of 100 reruns (upper end mean −0.0052, SD 0.0029; original −0.0046).
     - CN–MCI and MCI–AD include 0 in 100 of 100.
4. **Reading text in A1_delta_difference.csv.** The CSV reads "comparator core has the larger delta: its coverage is lower in
   the later group by more than the EDR core's"; the spec's wording is "the strongest-edges core has the larger δ". The meaning
   is the same and RESULTS_A1 uses the spec's wording. Cosmetic.

## Monte Carlo stability of the frozen calls (A2)

From this check's bootstrap and split distributions: the probability that a fresh run with another seed puts an interval end
on the other side of 0, or a share of splits on the other side of one half.

- All AME calls (beta and fractional logit, M0 and M1), all controls-only "supported" calls and all mediation calls for the
  total, direct and indirect effects: below 1%.
- The exceptions:
  - The linear-check indirect effect MCI→AD, upper end −0.04 pp: 3%. If it flipped, the beta-versus-linear agreement flag for
    that row would change.
  - The expected-coverage share for CN–MCI under the bins null, 45.4% of splits: 1.8%. It cannot change the reading, because
    the observed coverage difference is not supported in that contrast.
- Proportion mediated, CN→AD: 1.22 [0.74, 3.87] in the original, [0.74, 3.57] here. The 95% Monte Carlo band of the upper end
  is 3.24–4.13, so the upper end is known only to about ±0.4. Same pattern for the μ × total SIFT2 model (4.49 against 4.18).

## Spec adherence

Every rule I could test is followed, shown by the exact agreement of the numbers it determines:

- A1:
  - Exception rule: present edges, nb = clip(n // 120, 3, 30), quantile bins, bins < 20 edges hold none, mean + 3 SD with
    ddof 1.
  - Core = more than half of the 671. Top-N ties by lower edge index. N = median. (c) from stage 17's fit.
  - Coverage. C2 adjustment with the covariate part subtracted. Cliff's δ sign. BH over three contrasts. Density over 11,781
    pairs; log of the summed SIFT2, not × μ.
  - Bootstrap: group-stratified, covariate fit repeated, cores fixed, percentile intervals. Controls-only 158 / 158, the same
    splits for all four set types.
  - Within site: site = first three ID digits, reference = largest site, HC3 with leverage-1 rows at weight 0. SMD on the
    CN's SD, ddof 1.
- A2:
  - Squeeze with n = participants in the fit (589; 431 in splits). Standardised continuous predictors. AMEs averaged over all
    three groups and × n/(n − 1).
  - Fractional logit on the unsqueezed coverage with Pearson scale. Delta-method p for the splits.
  - Mediation: g-computation over all n × n residual pairs, NDE at the earlier group, single-mediator effects by moving one
    mediator, linear check on raw coverage, b-paths per mediator unit.
  - Proportion mediated only where the total effect's interval excludes 0. Agreement rule as frozen. Sensitivity models as
    specified.
  - Null: p = k_s / n_s with absent edges at 0. Deciles = floor(10 · rank / n_s) with 0-based ascending weight ranks, ties by
    edge index. The spec does not fix the rank origin or direction; the run's choice puts the strongest edges in decile 9.
  - Within site as Phase 7 H6.

Apart from item 4 above, I found nothing in the results that departs from the specs.

## Statistical notes (not deviations)

- **S1. The expected-coverage null is close to uninformative under its primary strata.**
  - Under the bins null, E is 0.024 (SD 0.001, 2% of the SD of the observed coverage, 0.054), so D = O − E correlates 0.99986
    with O. "D supported" then restates "O supported", and "E not supported" is near-automatic.
  - The reading "lies in which edges carry the exceptions, not in how many exceptions the length bins hold" therefore rules
    out only a group difference in per-bin exception rates, which is negligible in size. It does not locate the effect.
  - The bins × weight-decile alternative is similar (corr(O, D) 0.983).
  - Suggested wording: "group differences in how many exceptions each length bin holds do not explain the coverage
    difference".
- **S2. The proportion mediated exceeds 1 and has an unstable upper end.**
  - It exceeds 1 because the direct effect is opposite in sign. Its percentile interval is that of a ratio whose denominator's
    interval approaches 0, and its upper end carries Monte Carlo error of about ±0.4.
  - The indirect and direct effects carry the information. The proportion is better given as "> 1 (direct effect opposite in
    sign)" than as a point with its interval.
- **S3. The A1 bootstrap holds the cores fixed (spec choice 4).** The Δδ interval reflects sampling of the compared
  participants, not of the core definition, and the 671 that define the cores include the primary sample. The controls-only
  splits address both. Their per-split Δδ for comparator (a) points the same way as the decision row: CN–AD median −0.056,
  Δδ > 0 in 4.0% of splits; CN–MCI −0.069, 1.2%.
