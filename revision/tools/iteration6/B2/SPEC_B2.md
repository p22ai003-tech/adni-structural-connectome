# B2 — tract-segment CSF / partial-volume control (post hoc)

Requested in the internal review after the results were seen; rules fixed here before the full run; run once. Every rule, count, seed
and path is also in SPEC_B2.json. Labels: ADNI diagnosis at the scan.

## Question
Do the network diffusion effects (FA, MD, RD, AxD per network; Phase 1, condition C2) depend on the points of each streamline that lie
in voxels with CSF or grey-matter partial volume? Each streamline is summarised twice from one and the same tractogram: (a) as the
recipe does, over all its points, and (b) over its points in voxels whose FAST white-matter fraction exceeds 0.90. The comparison is
paired within participant.

## Sessions
The primary sample: ADNI-3, quality control passed (Phase 1 qc.csv, qc_fail = 0), age, sex and education present, a diagnosis at the
scan: 589 sessions (CN 316, MCI 176, AD 97; Siemens 378, GE 114, Philips 97). The list (no diagnosis column) is
/data/derivatives/recipe_v4/iteration6_csf/units_b2.csv. Run order, fixed before the run and blind to diagnosis
(/data/derivatives/recipe_v4/iteration6_csf/order_b2.csv): the 6 multi-shell sessions first (about 4 times the eddy time, at
8 threads), then the other 583 in a random order (numpy default_rng(20261118) permutation of the sorted session names).

**Cutoff (fixed before the run).** If not every session has finished by Thu 19 Nov 2026 17:00 IST, the analysis runs on the
sessions finished by then (or by an earlier time the coordinator sets for the deadline); running sessions are stopped. Because the
order was fixed in advance and is random after the first 6, the unfinished sessions are a random subset of the 583; the results
state the number finished per group and that the sample is the finished subset. Failed sessions (after one retry) are reported.

## Per session (b2_session.py; the recipe v4 settings, RECIPE.md, unless stated)
1. Raw DWI from DICOM by dcm2niix; zero-filled scans back on their acquired lines; dwidenoise; mrdegibbs; FSL layout with odd axes
   padded; acqp and index from the sidecar. Checks (the session stops if one fails): the noise map equals the recipe run's kept
   noise map (max relative difference <= 1e-4), and acq.json, acqp, index, bvals and bvecs equal the kept ones.
2. The recipe run's kept topup outputs (Synb0-DisCo + topup) are reused: applytopup for the eddy mask (dwi2mask, dilate), then
   eddy_cpu --repol --slm=linear --data_is_shelled --topup, as the recipe (no --initrand: the recipe sets none).
3. b=1000 shell if multi-shell, N4 (dwibiascorrect ants), dwi2mask, dhollander WM response, CSD lmax 8, tensor maps. Check: the
   re-derived FA, MD, RD and AD are compared with the kept maps inside both masks (Pearson r, median and 99th-percentile absolute
   difference, share of identical voxels, mask Dice), reported per session; the session stops if FA r < 0.95.
4. 5TT: 5ttgen freesurfer -sgm_amyg_hipp on the kept aparc_dwi1mm.nii.gz (the recipe's tissue map, rebuilt exactly).
5. Tracking: tckgen iFOD2 -act -backtrack -crop_at_gmwmi -seed_dynamic, cutoff 0.06, angle 45, 10–250 mm, step 1 mm,
   **1,000,000 streamlines** (not the recipe's 10M: decided 18 Nov 11:00 IST for time; the comparison is paired within one
   tractogram); MRTRIX_RNG_SEED = the recipe's per-session seed (int(md5("<session>:1")[:7], 16)), recorded. Multi-threaded tckgen is
   not bit-reproducible with a fixed seed; the seed is recorded for completeness. tcksift2 -act, mu saved.
6. Tissue fractions: FSL FAST (-t 1 -n 3, defaults otherwise) on the kept t1brain.nii.gz (the FastSurfer-conformed T1 behind the
   5TT); classes checked to order CSF < GM < WM by mean T1 intensity. Each PV map is moved to diffusion space with the recipe run's
   chosen T1-to-b0 transform (align.json) by antsApplyTransforms (linear) onto a grid that tiles every DWI voxel k x k x k
   (k = ceil(largest DWI voxel size / 0.7 mm)), then averaged over each k^3 block onto the DWI grid. WM mask = WM fraction > 0.90.
   Check: Dice(WM fraction > 0.5, FA > 0.25) >= 0.5, else the session stops (wrong transform or grid).
7. Per streamline, by tcksample -stat_tck mean (MRtrix's length-weighted mean of the point samples, as the recipe):
   - (a) FA, MD, RD, AD with trilinear interpolation: the recipe's values;
   - (a_nn) the same without interpolation;
   - m = mean of the WM mask without interpolation = the streamline's share of points (length-weighted) in WM > 0.90 voxels;
   - (b) = mean of (value x mask) without interpolation / m: the mean over the kept points (the plan's "ratio of tcksample means of
     value x mask and of mask, no interpolation"); missing when m = 0;
   - mean CSF and WM fraction (trilinear), descriptive.
8. Assignment: tck2connectome on the kept nodes166.nii.gz (AAL3 in diffusion space), radial search 2 mm, -symmetric -zero_diagonal.
9. Edge values as the recipe's matrices (rv4_subject.s7_qc / rv4_derive.matrices): per edge, the plain mean over the assigned
   streamlines (both ends on two different nodes) of the per-streamline values that are finite and > 0; for (a), (a_nn) and (b)
   separately. (The recipe's microstructure matrices are not SIFT2-weighted: SIFT2 enters fd_sum only; this is followed, not changed.)
   count, fd_sum, len_mean, the edge mean of m, of the CSF fraction, and the number of streamlines behind each (b) edge are kept.
10. Deleted once the outputs are written: raw and preprocessed DWI, eddy images, FOD, 5TT, tractogram, temporaries.

## Network values
p1_features.networks, whole-brain recipe, on the first 154 nodes (SC_N_NODES = 154: the 12 brainstem nuclei at zero): per node the
mean over its off-diagonal edges with a finite value > 0; per network the node means weighted by their edge counts. Nine networks
(Visual, Somatomotor, DorsalAttention, Salience_VAN, Limbic, Frontoparietal, DMN, Subcortical, Cerebellar). Quartet rule of
p1_audit.mask_values: the FA/MD/RD/AxD quartet of a network is set missing when FA > 1 or < 0.05, AxD < RD, or any diffusivity >
3.0e-3 mm²/s; applied to (a), (a_nn) and (b) separately. Network keep share = the same recipe on the edge means of m.

## Group effects (Phase 1 condition C2, p1_engine.py)
Primary sample; value ~ group + age + female + education fitted per feature, covariate terms subtracted (adjust); Cliff's δ(first,
second) (negative = higher in the later-stage group); Brunner–Munzel p; BH over the three contrasts (CN–MCI, CN–AD, MCI–AD) of each
network x measure; a feature enters only with >= 5 values per group. Computed for (a), (b), (a_nn), the paired differences
d = b − a and d_nn = b − a_nn, and the network keep share. A session that fails after its retry is left out and reported.

## Reading rule (fixed before the run)
- **R1, reproduction.** The 108 C2 cells of (a) (9 networks x 4 measures x 3 contrasts) against the paper's
  (SCAN/phase1/effects_long.csv, condition C2, kind WB). (a) "reproduces the paper's network effects" if (i) every cell with the
  paper's q < 0.05 has δ_a of the same sign, and (ii) for every measure x contrast the count of networks with q < 0.05 differs from the
  paper's by at most 2 of 9. Reported with the median |δ_a − δ_paper| and Pearson r over the 108 cells. If R1 fails, this is said
  plainly and B2 is read only as the within-tractogram comparison (b against a).
- **R2, main reading, per measure x contrast.** S = networks with q_a < 0.05; s_n = sign(δ_a,n). Retained share
  ρ = Σ_S s_n δ_b,n / Σ_S s_n δ_a,n. 95% interval: paired participant bootstrap, 2,000 resamples, seed 20261118, resampling within
  each of the two groups, the same resampled participants for (a) and (b), on the adjusted values (as Phase 1's bootstrap). Wording:
  - lower bound >= 0.80 and every network in S has q_b < 0.05 with the same sign: "holds under white-matter-restricted sampling";
  - lower bound >= 0.80 but some network in S has q_b >= 0.05 or a sign change: "holds in size; k of |S| networks fall below q < 0.05";
  - upper bound < 0.80: "smaller under white-matter-restricted sampling (ρ = x): part of the effect goes with the excluded points";
  - otherwise: "not settled (ρ = x, interval)".
  S empty: δ_a, δ_b and counts only. Networks with q_b < 0.05 outside S are listed.
- **R3, paired difference.** C2 effects on d = b − a. A cell with q < 0.05 is reported as a group difference in how much the
  restriction changes the value, with its direction (e.g. the restriction lowers MD more in AD than in CN). Nothing beyond that.
- **Sensitivity (secondary, interpolation matched).** R2 with (a_nn) in place of (a), so that (b) and its reference are both sampled
  without interpolation; reported beside R2, not used for the main wording.
- **Checks reported, not read:** tensor-map agreement with the kept maps; per-session share of points kept; share of streamlines
  without a kept point; edges lost under (b); network keep share by group (C2).

## Choices made here (beyond the plan)
1. 1M streamlines (coordinator, 18 Nov 11:00 IST), recipe seed formula, no eddy --initrand (as the recipe).
2. Edge means unweighted, as the recipe's code (the brief said SIFT2-weighted; the recipe's matrices are not).
3. (b) = the plan's ratio, both terms without interpolation; (a) keeps the recipe's trilinear sampling; the interpolation-matched pair
   (a_nn, b) is the secondary analysis.
4. FAST on the brain-extracted, N4-corrected FastSurfer-conformed T1 (t1brain.nii.gz); supersampling k = ceil(voxel / 0.7 mm).
5. Reading thresholds: ρ >= 0.80 (lower bound) for "holds"; R1 tolerance 2 of 9 networks.
6. Session-level gates: noise map identity, eddy input identity, FA r >= 0.95 with the kept FA, FAST-to-FA Dice >= 0.5.
7. Run order and cutoff (above): eddy costs about 5 thread-hours per session here, so 589 sessions are close to the time available;
   the fixed random order makes an incomplete run a random subset rather than a selected one.

## Outputs
Per session: /data/derivatives/recipe_v4/iteration6_csf/work/<session>/ (matrices_b2.npz, per-streamline arrays, tissue fractions,
tensor maps, QC) and qc/<session>.json. Analysis: /data/derivatives/recipe_v4/chains/act10m_r2/iteration6/B2/ (network values,
effects, ρ, reproduction table, session QC summary). Results: T/iteration6/B2/RESULTS_B2.md.
