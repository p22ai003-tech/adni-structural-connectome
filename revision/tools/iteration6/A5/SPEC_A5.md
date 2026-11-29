# A5 — Prediction fixes (spec)

Plan: tools/iteration6/PLAN_iteration6.md v2, sections 2 and 3 (A5); critique items 1 (blocker: permutation scheme), 2
(protection rule) and 16 (Extra Trees comparator). Every count, seed, path and rule is also in SPEC_A5.json, which the code
reads. Code: a5_engine.py (this folder). Post hoc analysis (requested after the results were seen).

## 1. Question
Does Table 7's conclusion (the connectome adds little to the diagnosis made at the same visit) change when
(a) scanner vendor is harmonised with ComBat inside every training fold, (b) the permutation test keeps the vendor effect
aligned with the vendor labels, (c) vendor indicators enter the baseline instead, or (d) a nonlinear learner (Extra Trees)
is used on the same folds?

## 2. Data and sample
- Phase 4's data under labels at the scan, the version behind Table 7 of manuscript _8:
  CH/phase1to5_dxscan/scan/phase4/p4_data.csv and feature_families.csv (PHC rule "it4", the row nearest the scan within
  180 days; the precision-flag version in phase4_phcfix is the text's sensitivity analysis and is not re-run).
- Primary sample: ADNI-3, diagnosis at the scan CN / MCI / AD, after Phase 1 quality control (589; CN 316, MCI 176, AD 97);
  each score's analysis uses the participants with that score (e.g. CDR sum of boxes 572: CN 304, MCI 171, AD 97).
- Scores: CDR sum of boxes, ADAS-Cog 13, memory and executive composites (primary); MMSE, FAQ (secondary); CDR >= 0.5 (AUC).
- Predictors: C = age, sex, education; Dx = MCI and AD indicators; V = GE and Philips indicators (Siemens reference);
  connectome families F1 (19 whole-brain), F2 (36 short-/long-range), F3 (36 exception-edge; 620 missing values in 14
  columns), F4 (17 architecture + core coverage) — 108 features.

## 3. Methods
### 3.1 Folds, learner, intervals (unchanged from Phase 4)
- 5-fold cross-validation stratified as Phase 4 (diagnosis; diagnosis x outcome for CDR >= 0.5; within a group, above/below
  the median), 20 repeats, fold seeds 0–19; the same folds for every model.
- Ridge: RidgeCV (alphas 10^-3..10^5, 33 values, GCV) or RidgeClassifierCV (balanced), after median imputation and
  standardisation fitted on the training fold.
- Gain = mean over repeats of the paired difference in out-of-sample R² (AUC); 95% interval from 2,000 participant
  resamples (stratified as the folds) of the repeat-averaged out-of-fold predictions.
- Phase 4's random generator (seed 7 per score x group) is replayed in Phase 4's order, including the draws its permutation
  test took, so every interval here uses exactly the participant resamples of the Phase 4 interval it is compared with.

### 3.2 Within-fold ComBat ('combat' pipeline)
Inside every training fold: connectome features imputed with the training-fold medians (training and held-out rows), then
neuroCombat 0.2.12 (empirical Bayes, parametric) fitted on the training rows with batch = vendor and protected covariates
diagnosis (CN / MCI / AD), sex, age and education — in every model, including those without diagnosis as a predictor;
inside a single diagnostic group diagnosis is constant and only sex, age and education are protected. The held-out rows are
harmonised with neuroCombatFromTraining and the training estimates. Then standardisation and ridge as above. Covariates,
diagnosis indicators and vendor indicators are not harmonised. A feature is harmonised only if every vendor in the training
fold has at least 3 non-missing values and a positive SD (condition C3's rule); otherwise it passes through imputed.
Disclosed properties of the held-out transform (installed code, site-packages/neuroCombat/neuroCombat.py lines 449–509):
it does not read the held-out covariates (it uses the training mean of the protected-covariate part), and it divides the
held-out biological deviation by sqrt(delta*) as well as the batch deviation. RidgeCV's internal GCV runs on the whole outer
training fold, so ComBat has seen the rows it uses for the penalty choice (minor; stated).

### 3.3 Verification of neuroCombatFromTraining (one fold; part of the run, gates it)
CDR sum of boxes, repeat 0, fold 0, the 108 features of C+Dx+F1-4:
(a) batch-only fit: neuroCombatFromTraining applied to the training rows must equal neuroCombat's own output
    (max |difference| / feature SD <= 1e-8);
(b) with the protected covariates: neuroCombatFromTraining(training rows) − neuroCombat output must equal
    (covariate part − its training mean) x (1/sqrt(delta*) − 1) (max residual / SD <= 1e-8); the size of this term is reported;
(c) held-out rows: neuroCombatFromTraining against a neuroCombat fit on training + held-out rows together (per-feature
    correlation, |difference| / SD) — reported, not a gate.
If (a) or (b) fails the run stops. On shuffled labels (development): (a) 0, (b) 2.2e-14 (pass); term median 0.010 SD,
99th percentile 0.12 SD, max 0.41 SD; (c) correlation median 0.998 (min 0.974), median |difference| 0.022 SD, 0.7% of
held-out values above 0.25 SD, the largest (3.3 SD) on one session with outlying architecture values (raw z about −9).

### 3.4 Corrected Freedman–Lane permutation test (critique blocker)
For the comparisons Phase 4 permuted: C+F1-4 vs C and C+Dx+F1-4 vs C+Dx (all participants), C+F1-4 vs C within CN, MCI and
AD — all on the 'combat' pipeline — and C+Dx+V+F1-4 vs C+Dx+V (raw features). The connectome block (missing values =
full-sample medians, as Phase 4) is regressed on [1, the smaller model's predictors, vendor indicators]; the residual rows are
shuffled within vendor x diagnosis when diagnosis is in the smaller model, within vendor otherwise (within a diagnostic
group: within vendor); fitted + shuffled residuals go through the whole pipeline (training-median imputation -> ComBat ->
standardisation -> ridge) in every fold of the first 5 repeats. Statistic: mean R² (AUC) over the 5 repeats of the larger
model minus that of the smaller model; observed statistic from the same unshuffled block; P = 500;
p = (1 + #(null >= observed)) / 501. Shuffles from their own generator (SeedSequence [20261118, score x group, comparison]).

### 3.5 Vendor-indicator baseline (the reviewer's)
Ridge on C + Dx + V, and on C + Dx + V + F1-4 (raw, unharmonised features; vendor indicators standardised and penalised with
the other predictors). Comparisons: C+Dx+V vs C+Dx (what vendor adds), C+Dx+V+F1-4 vs C+Dx+V (the connectome over the
vendor-aware baseline; corrected permutation test of 3.4).

### 3.6 Extra Trees on the same folds
ExtraTreesRegressor / ExtraTreesClassifier: 500 trees, min_samples_leaf 5, max_features 0.33, no bootstrap, balanced class
weights for CDR >= 0.5, random_state 6000 + 100 x repeat + fold; no tuning (stated). Models: ET C+Dx (covariates + diagnosis,
training-median imputation) and ET C+Dx+F1-4 (connectome block imputed and ComBat-harmonised as 3.2; no scaling). AUC from
predicted probabilities. Comparisons: ET C+Dx+F1-4 vs ridge C+Dx, vs ET C+Dx, and ET C+Dx vs ridge C+Dx.

### 3.7 Outputs (CH/iteration6/A5/run/)
models.csv (every model: learner, pipeline, mean and 2.5–97.5% of R²/AUC over repeats, maximum number of unharmonised
features in any fit), comparisons.csv (gain, interval, share of repeats positive, permutation p with scheme, strata, observed
and null summaries), oof_predictions.npz, combat_check.json, notes.json (n, seconds, spec and code sha256), DONE.json.
The raw-pipeline rows are recomputed in the run and compared with Phase 4's again (raw_pipeline_vs_phase4.json); the run refuses to finish if any differs by 1e-9 or more.

## 4. Development and checks done before the freeze
- Reproduction (real labels, no ComBat, Phase 4's own permutation scheme): every primary-sample row of Phase 4's models.csv
  (131) and comparisons.csv (125), every out-of-fold vector (131) and all 34 permutation p values reproduced exactly
  (maximum absolute difference 0.0) — CH/iteration6/A5/reproduce/reproduce_check.json. This covers Table 7's gains.
- ComBat check (3.3) and the whole pipeline (P = 500) run on shuffled labels only (diagnosis and every score moved together
  between participants, seed 424242): CH/iteration6/A5/check_dev/, dev_shuffled/ (713 s on 32 processes; at most 2 of the
  108 features left unharmonised in a training fold; corrected permutation p of the seven scores 0.22–0.97, as expected when
  the connectome carries no score information). No real-label result of any new model was computed before the freeze.

## 5. Reading rules (fixed before the run)
R1 Gain over diagnosis (Table 7's key comparison) with within-fold ComBat: C+Dx+F1-4 vs C+Dx. For a score, "the connectome
   improved prediction beyond diagnosis" only if the 95% interval lies above zero; below zero = predicted worse. If every
   interval of the four primary scores includes zero (or lies below), Table 7's conclusion holds under within-fold
   harmonisation. Intervals are not adjusted for the four primary scores (as in the manuscript).
R2 Gain over covariates alone, C+F1-4 vs C (ComBat): the manuscript's "every interval above zero" for the four primary scores
   holds if all four lower limits are above zero.
R3 Within CN, MCI and AD (C+F1-4 vs C, ComBat): the same interval rule; Table 7's "Gain within MCI" column is re-stated.
R4 Corrected permutation test: p < 0.05 is read only as "the connectome carried information beyond the smaller model", not as
   better prediction. The manuscript's "p <= 0.010 for every continuous score (CDR >= 0.5: p = 0.770)" holds if all six
   continuous scores have p <= 0.010 for C+Dx+F1-4 vs C+Dx; otherwise the new values replace it.
R5 Vendor-indicator baseline: C+Dx+V+F1-4 vs C+Dx+V read by R1 (and its permutation p by R4); C+Dx+V vs C+Dx by the same
   interval rule ("vendor indicators changed prediction" only if the interval excludes zero).
R6 Extra Trees: report the absolute R² (AUC) of ET C+Dx+F1-4 and its gain over the best baseline = the higher mean R² (AUC)
   of ridge C+Dx and ET C+Dx for that score (ridge C+Dx is also reported as the plan's comparator). "A nonlinear learner on
   the same folds improved prediction" only if that interval lies above zero. Untuned (stated).
R7 Differences from Table 7's numbers are described as differences on the same resamples; no test of ComBat vs no ComBat.
R8 The check of 3.3 (a)–(b) must pass, otherwise nothing is reported but the failure.

## 6. Choices made here (beyond the plan)
1. Main version = scan/phase4 (PHC rule it4), the folder Table 7 is built from (tools/iteration5/it5L_ms.py); phase4_phcfix
   not re-run; primary sample only (Phase 4's pooled sample not re-run).
2. Only the connectome features are harmonised; imputed values (training medians) are harmonised with the rest and not
   re-imputed after ComBat; C3's usability rule per training fold (unharmonised features counted in models.csv).
3. Diagnosis protected in every model (critique item 2); inside one diagnostic group it is constant and dropped from the
   protected set.
4. Bootstrap: Phase 4's generator replayed (identical resamples to Table 7's intervals); the new comparisons draw fresh
   resamples from the same stream after Phase 4's draws, in the order of SPEC_A5.json; the new permutation shuffles use a
   separate generator so that the bootstrap stream stays Phase 4's.
5. Permutation tests only for the comparisons Phase 4 permuted (on ComBat) plus the vendor-indicator comparison; none for the
   ladder steps, single families or Extra Trees. Decomposition and observed statistic use full-sample-median-imputed
   features, as Phase 4.
6. Vendor-indicator models use raw features (the reviewer's alternative to harmonisation), not ComBat features.
7. Extra Trees: ComBat features; balanced class weights for CDR >= 0.5; no bootstrap; fixed seeds per fold; ET C+Dx added to
   define the best baseline (critique item 16).
8. Numerical environment of the scan run (AVX-512 kernels off, OpenBLAS Haswell/Zen kernels, one thread per process); this
   host is an Intel Xeon 8488C (the scan run was on AMD); the reproduction above shows identical numbers.
9. 32 worker processes (the workstream's CPU share), nice 10; results do not depend on the worker count (every job seeds itself).
