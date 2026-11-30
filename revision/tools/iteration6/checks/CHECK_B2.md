# Independent re-analysis of B2 (iteration 6)

Checked: SPEC_B2 (the sha256 of both spec files equals the B2 line in T/iteration6/FREEZE_it6.md; the session list, covariates,
quality-control table, the paper's effects and the network mapping carry the sha256 the spec records) against
T/iteration6/B2/RESULTS_B2.md and every output under CH/iteration6/B2/. CH = /data/derivatives/recipe_v4/chains/act10m_r2,
T = /home/ec2-user/exp/docs/iit_dipanjan/tools. Sessions: all 589 of the primary sample (CN 316, MCI 176, AD 97), none
failed. No participant identifiers below.

## Verdict

**B2: confirmed with notes.**
- **Edge values.** Rebuilt from the per-streamline arrays (not from matrices_b2.npz), they equal the run's matrices in all 589
  sessions, for every variant and measure (difference 0.0). The network values for (a), (a_nn) and (b) agree to 3e-16.
- **Group effects and R1.** Every C2 effect of (a), (b), (a_nn), d and d_nn agrees to 2e-16, with identical q values. R1 is
  the same: (a) reproduces the paper's network effects (no sign disagreement, counts within 1 of 9, r = 0.999).
- **R2 and the sensitivity analysis.** All 24 ρ values agree to 1e-15. All 24 bootstrap intervals agree to 2e-15 once the run's
  draw order is replayed, so all 24 wordings are the same.
- **R3.** 71 of 108 cells, with the same directions.
- **Tissue step.** On 7 sessions, the FAST-to-DWI step, the WM > 0.90 mask and the QC values reproduce to float32 rounding.

Notes:
- The network keep share (a descriptive check) uses a rule that differs slightly from the spec's literal wording (D1); no
  count changes.
- The frozen wording for RD CN–MCI ("not settled") rests on an upper bound of 0.802, against a threshold of 0.80. Under other
  bootstrap seeds, 29% of runs would read "smaller" instead (N1).
- The other notes are statistical (N2–N6).

## How the check was done

- Own code in T/iteration6/checks/b2_check/, written from the spec and from the Phase 1 and recipe definitions it names:
  - Phase 1: p1_engine.adjust and effects; p1_features.networks; p1_audit.mask_values.
  - Recipe: rv4_subject.s7_qc, for the edge-mean rule.
  - Files: b2c_env.py, b2c_sessions.py, b2c_effects.py, b2c_checks.py, b2c_tissue.py, b2c_compare.py, b2c_keep_rule.py,
    b2c_rho_replay.py, b2c_seed_cells.py and b2c_report.py; outputs in out/.
- The B2 run code and the B2 results were not opened until every number of this check had been written (out/, 04:33–04:38
  UTC). After that, only the network-keep-share line of b2_analysis.py was read, to diagnose D1.
- Steps:
  1. Per session, from the per-streamline arrays and the assignments: edge means for (a), (a_nn), (b), the kept share m and the
     CSF fraction. For each edge, the plain mean over the streamlines assigned to two different nodes, of the values that are
     finite and > 0, as the recipe does. For m and CSF the zeros are included, which is what the run's matrices hold (see D1).
     These were compared with matrices_b2.npz in all 589 sessions.
  2. Network values: the whole-brain recipe on the first 154 nodes, with the quartet rule per variant.
  3. C2 effects: Phase 1's adjustment, Cliff's δ by sorted searches, Brunner–Munzel (scipy), BH over the three contrasts.
  4. R1; R2 and the sensitivity analysis with the paired within-group bootstrap on adjusted values (2,000 resamples, seed
     20261118, then 20 other seeds, and 200 seeds for the two cells nearest the thresholds); R3.
  5. Tissue spot-check on 7 sessions (2 per vendor plus one with a 2.5 mm voxel, k = 4). The FAST partial-volume maps were moved
     with the kept T1-to-b0 transform (antsApplyTransforms, linear) onto this check's own grid, tiling each DWI voxel k x k x k,
     and then block-averaged.
- CPU: at most 40 processes at nice 10.

## Verified quantities

| Quantity | Original (source) | This check | Agree |
|---|---|---|---|
| Edge means (a), (a_nn), (b) of FA, MD, RD, AxD; n_b; count; len_mean; edge means of m and of the CSF fraction, all 589 sessions | matrices_b2.npz | rebuilt from the per-streamline arrays and assignments: 0.0 for every FA, MD, RD, AxD matrix, n_b, count, len_mean and m; 2.8e-17 for the CSF mean | yes |
| (b) missing exactly when m = 0 (every streamline, every session) | spec 7 | True | yes |
| Network values (a), (a_nn), (b): 589 sessions x 36 | network_values_wide.csv | 2.8e-16; missing pattern identical; quartet rule masks 0 values in each variant | yes |
| Network keep share: 589 x 9 | network_values_wide.csv | 0.040 with the spec's literal rule; 3.3e-16 with the run's rule | see D1 |
| C2 effects (a), (b), (a_nn), d, d_nn: 108 cells each (δ, Brunner–Munzel p, BH q, n) | effects_b2.csv | δ 1.7e-16, p and q equal, n equal, every q < 0.05 call equal | yes |
| C2 effects, network keep share: 27 cells | effects_b2.csv | literal rule: δ 0.011, q 0.092, q < 0.05 calls equal (4 / 2 / 0 networks); run's rule: δ 1.4e-16 | see D1 |
| R1: counts of networks with q < 0.05 per measure x contrast, (a) and paper | r1_reproduction_counts.csv | equal: True | yes |
| R1: sign agreement where paper q < 0.05; largest count difference; median abs(δa − δpaper); Pearson r | RESULTS_B2 R1 | 92 cells, 0 sign disagreements; 1; 0.006; 0.999; reading: reproduces | yes |
| R2 and sensitivity: S per cell and ρ (24 cells) | r2_retained_share.csv | S equal; ρ max abs difference 1.0e-15 | yes |
| R2 and sensitivity: bootstrap 95% intervals (seed 20261118) | r2_retained_share.csv | replay of the run's draw order: 2.0e-15; this check's first draw order (same seed): within Monte Carlo error, max abs z 1.68 | yes |
| R2 and sensitivity wordings (24) | RESULTS_B2 | 24 of 24 with the replayed stream; 23 of 24 with this check's first draw order (RD CN–MCI, see D2) | yes |
| R3: cells with q < 0.05 for d (and d_nn) and their direction | RESULTS_B2 R3 | 71 of 108 (d_nn 68); every diffusivity cell δ > 0, every FA cell δ < 0; counts per measure x contrast equal | yes |
| Session checks: tensor r minima (FA / MD / RD / AD), FAST–FA Dice, share of points kept, streamlines without a kept point, share of (a) edges with a (b) value | session_qc_b2.csv, RESULTS_B2 | 0.983 / 0.920 / 0.916 / 0.929; min 0.595, median 0.803; per-session keep share and no-kept-point share equal to the run's (0.0e+00); (b)/(a) edge share median 0.998, range 0.964–1.015 | yes |
| Gates: noise map, eddy inputs, FA r >= 0.95, Dice >= 0.5, FAST class order, 1,000,000 streamlines | qc/<session>.json | noise max rel. diff 0.0; eddy inputs equal in all; FA r min 0.983; Dice min 0.595; class order ok in all; 1M in all | yes |
| Transcription of RESULTS_B2.md: R2 and sensitivity rows (24), per-network δ rows (36), R3 rows (71) | RESULTS_B2.md | matched programmatically: no mismatch | yes |

### Tissue fractions, white-matter mask and gate (spot-check, 7 sessions)

| Session (vendor, DWI voxel, k) | CSF / GM / WM fraction: max abs diff, r | Class mean T1, own = run | WM > 0.90 mask = run (voxels) | FAST–FA Dice own / run |
|---|---|---|---|---|
| 1 (GE, 2.00 mm, k = 3) | 1.9e-07, r >= 1.000000 | yes | yes (30706) | 0.7752 / 0.7753 |
| 2 (GE, 2.00 mm, k = 3) | 2.0e-07, r >= 1.000000 | yes | yes (26856) | 0.8153 / 0.8156 |
| 3 (Philips, 2.00 mm, k = 3) | 2.0e-07, r >= 1.000000 | yes | yes (31359) | 0.7911 / 0.7909 |
| 4 (Philips, 2.00 mm, k = 3) | 1.8e-07, r >= 1.000000 | yes | yes (33103) | 0.7128 / 0.7128 |
| 5 (Siemens, 2.00 mm, k = 3) | 1.9e-07, r >= 1.000000 | yes | yes (35253) | 0.8241 / 0.8242 |
| 6 (Siemens, 2.00 mm, k = 3) | 1.9e-07, r >= 1.000000 | yes | yes (30351) | 0.7648 / 0.7656 |
| 7 (Siemens, 2.52 mm, k = 4) | 2.0e-07, r >= 1.000000 | yes | yes (16409) | 0.7658 / 0.7654 |

This check's whole-volume FAST–FA Dice agrees with the run's to within 0.0008. The spec does not fix the voxel set, and an
in-mask version differs by up to 0.005. The gate (>= 0.5) is far from every value (589-session minimum 0.595).

## Disagreements

**D1 (network keep share: definition; descriptive check only).** The spec says "Network keep share = the same recipe on the
edge means of m". Taken literally, the recipe keeps only edges whose value is finite and > 0, so an edge whose streamlines
have no kept point at all (edge mean of m = 0) drops out. The run instead counts every assigned edge, zeros included
(b2_analysis.py: `np.where(count > 0, keep_share_mean + 1e-12, 0)`, commented "every assigned edge counts, share 0 included").
Under the run's rule, this check reproduces the run's keep-share values to 3.3e-16 and its C2
effects to 1.4e-16. Under the literal rule, values differ by at most
0.040, with a median of 0. The networks with q < 0.05 are the same (CN–MCI 4, CN–AD 2,
MCI–AD 0), and the group means move by 0.001 (CN 0.6734 / 0.6723,
MCI 0.6573 / 0.6564, AD 0.6553 /
0.6545, literal / run). The run's choice is the better one for a share, because dropping
zero-share edges biases it upward. But it is not what the spec's wording says, and RESULTS_B2 does not state it. Suggest one
clause in the results: "edges whose streamlines keep no point count with share 0".

**D2 (RD CN–MCI wording under a different draw order; resolved).** With the spec's seed but this check's first draw order
(one set of 2,000 resamples per contrast, shared by the four measures), the RD CN–MCI interval was 0.317 to 0.798, which reads
"smaller under white-matter-restricted sampling". The run's interval is 0.332 to 0.802 ("not settled"). Replaying the run's
order (one generator per reference, measures outer, contrasts inner, fresh resamples per cell) reproduces all 24 run intervals
to 2e-15. The run follows the spec; the spec does not fix a draw order, and this cell's wording depends on it (N1).

No other disagreement: every point estimate, p, q, count, ρ and reading-rule outcome agrees.

## Monte Carlo stability of the frozen wordings

The frozen R2 wordings depend on bootstrap percentiles. The same 2,000-resample interval was recomputed under 20 other seeds
for all 24 cells, and under 200 seeds for the two cells nearest a threshold.

| Reference | Measure | Contrast | ρ | Run's interval (frozen wording) | 20 other seeds: lower / upper bound range | 20 other seeds: wordings |
|---|---|---|---|---|---|---|
| a | FA | CN-MCI | 0.844 | 0.315 to 1.095 (not settled) | 0.112–0.325 / 1.083–1.142 | not settled: 20 |
| a | MD | CN-MCI | 0.746 | 0.562 to 0.890 (not settled) | 0.537–0.568 / 0.883–0.901 | not settled: 20 |
| a | RD | CN-MCI | 0.618 | 0.332 to 0.802 (not settled) | 0.272–0.333 / 0.792–0.815 | not settled: 15; smaller under white-matter-restricted sampling: 5 |
| a | AxD | CN-MCI | 0.848 | 0.721 to 0.964 (not settled) | 0.715–0.740 / 0.954–0.967 | not settled: 20 |
| a | FA | CN-AD | 0.876 | 0.627 to 1.065 (not settled) | 0.607–0.646 / 1.050–1.072 | not settled: 20 |
| a | MD | CN-AD | 0.841 | 0.723 to 0.940 (not settled) | 0.710–0.728 / 0.937–0.950 | not settled: 20 |
| a | RD | CN-AD | 0.794 | 0.642 to 0.915 (not settled) | 0.627–0.654 / 0.908–0.922 | not settled: 20 |
| a | AxD | CN-AD | 0.842 | 0.729 to 0.931 (not settled) | 0.724–0.743 / 0.927–0.935 | not settled: 20 |
| a | FA | MCI-AD | 1.102 | 0.829 to 1.700 (holds under white-matter-restricted sampling) | 0.818–0.850 / 1.598–1.778 | holds under white-matter-restricted sampling: 20 |
| a | MD | MCI-AD | 0.960 | 0.673 to 1.328 (not settled) | 0.658–0.710 / 1.262–1.307 | not settled: 20 |
| a | RD | MCI-AD | 0.998 | 0.693 to 1.470 (not settled) | 0.677–0.728 / 1.399–1.467 | not settled: 20 |
| a | AxD | MCI-AD | 0.839 | 0.506 to 1.072 (not settled) | 0.491–0.550 / 1.064–1.102 | not settled: 20 |
| a_nn | FA | CN-MCI | 0.896 | 0.425 to 1.212 (not settled) | 0.238–0.434 / 1.198–1.290 | not settled: 20 |
| a_nn | MD | CN-MCI | 0.776 | 0.596 to 0.920 (not settled) | 0.577–0.604 / 0.910–0.927 | not settled: 20 |
| a_nn | RD | CN-MCI | 0.668 | 0.397 to 0.850 (not settled) | 0.342–0.405 / 0.844–0.868 | not settled: 20 |
| a_nn | AxD | CN-MCI | 0.858 | 0.736 to 0.969 (not settled) | 0.730–0.755 / 0.961–0.972 | not settled: 20 |
| a_nn | FA | CN-AD | 0.920 | 0.680 to 1.126 (not settled) | 0.666–0.700 / 1.109–1.139 | not settled: 20 |
| a_nn | MD | CN-AD | 0.868 | 0.754 to 0.964 (not settled) | 0.745–0.761 / 0.957–0.971 | not settled: 20 |
| a_nn | RD | CN-AD | 0.830 | 0.684 to 0.948 (not settled) | 0.670–0.693 / 0.939–0.954 | not settled: 20 |
| a_nn | AxD | CN-AD | 0.857 | 0.750 to 0.941 (not settled) | 0.747–0.763 / 0.938–0.945 | not settled: 20 |
| a_nn | FA | MCI-AD | 1.115 | 0.846 to 1.750 (holds under white-matter-restricted sampling) | 0.835–0.873 / 1.657–1.827 | holds under white-matter-restricted sampling: 20 |
| a_nn | MD | MCI-AD | 0.993 | 0.723 to 1.383 (not settled) | 0.711–0.752 / 1.320–1.373 | not settled: 20 |
| a_nn | RD | MCI-AD | 1.031 | 0.739 to 1.542 (not settled) | 0.724–0.772 / 1.470–1.540 | not settled: 20 |
| a_nn | AxD | MCI-AD | 0.865 | 0.546 to 1.098 (not settled) | 0.528–0.582 / 1.088–1.129 | not settled: 20 |

200 seeds, reference (a):
- **RD CN–MCI.** Upper bound median 0.803 (range 0.790–0.816); below 0.80, and so
  read "smaller", in 29% of seeds. The frozen "not settled" is the majority outcome but not a robust one.
- **FA MCI–AD.** Lower bound median 0.834 (range 0.786–0.859); at or above 0.80 in
  98.5% of seeds. With all three networks of S significant under (b), "holds" is stable.

Every other wording is the same in all 20 seeds.

## Statistical notes

**N1 (RD CN–MCI is at the 0.80 line).** ρ = 0.62, interval 0.33 to 0.80. The upper bound sits on the threshold that separates
"not settled" from "smaller", and its Monte Carlo spread (about ±0.01) straddles it. Suggest reporting it as "ρ = 0.62
(0.33 to 0.80); the upper bound is at the threshold", rather than leaning on either label. In substance the RD CN–MCI effect
is the one that shrinks most under the restriction (median δ −0.24 → −0.15; Cerebellar drops below q < 0.05).

**N2 (ρ is a ratio).** ρ is a ratio of summed δ values. It is unstable when S is small or the reference effects are weak:
FA CN–MCI has S = Limbic only (ρ = 0.84, 0.32 to 1.09). In some resamples of other streams the denominator was exactly 0,
giving infinite ratios; they are rare and do not affect the percentiles reported. FA MCI–AD's ρ = 1.10 rests on 3 networks,
and (b) adds 3 more at q < 0.05 (DorsalAttention, Salience_VAN, Frontoparietal).

**N3 (part of the shrinkage is interpolation, not the restriction).** (a) is sampled with trilinear interpolation, (b)
without. With the interpolation-matched reference (a_nn), ρ is higher in all 12 cells (by 0.01–0.05; e.g. RD CN–MCI 0.62 →
0.67, FA CN–AD 0.88 → 0.92). So the primary ρ slightly overstates how much of the effect goes with the excluded points. This is
what the spec's sensitivity analysis is for, and it does not change any wording.

**N4 (what is kept differs by group).** The network keep share is lower in MCI and AD (q < 0.05 in 4 CN–MCI and 2 CN–AD
networks; group means about 0.67 / 0.66 / 0.65). So (b) averages over somewhat different tract portions by group. R3's
finding (the restriction lowers MD, RD and AxD more in the later-stage groups) is what more partial-volume contamination of the
usual mean in atrophic brains would produce. It is also partly a difference in which points are averaged. R3's frozen wording
("a group difference in how much the restriction changes the value") says no more than that, correctly.

**N5 (1M streamlines).** Edge density at 1,000,000 streamlines (median about 0.62) is lower than in the paper's 10M
connectomes (about 0.89), so network means rest on fewer, stronger edges. R1 still holds (r = 0.999 with the paper's δ), and
the comparison of (b) with (a) is within one tractogram, so this does not affect the reading.

**N6 (bootstrap on fixed adjusted values).** As in Phase 1, the bootstrap resamples values adjusted once on the full sample.
The uncertainty of the covariate adjustment is not propagated, so the intervals are slightly too narrow. With 589 participants
and three covariates this is small, but it adds to N1.
