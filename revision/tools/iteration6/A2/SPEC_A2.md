# SPEC A2 — Core-coverage modelling (iteration 6)

Status: post hoc (requested in the internal review after the results were seen). Rules below are fixed before the run on
the real labels; the run happens once, gated by the sha256 of this file and SPEC_A2.json (T/iteration6/FREEZE_it6.md).
Plan: T/iteration6/PLAN_iteration6.md v2, sections 2 and 3 A2; critique items 3, 4, 14, 15.

## Question
How does coverage of the 193-edge exception core relate to diagnosis once its bounded scale, edge density and total SIFT2
weight are modelled; how much of a coverage difference runs alongside density and total weight (a cross-sectional
decomposition); and does any coverage difference lie in where exceptions fall or in how many each length bin holds?

## Inputs (read only; sha256 in SPEC_A2.json)
As SPEC_A1 (edge file, covariates, QC, stage 17 files, reference core), plus: eTIV and the medial temporal volume ratio
(`etiv`, `mtl_ratio` = MTL volume / eTIV × 1000, Phase 1 C5's measure) from SCAN/phase1/covariates.csv; WM Dice
(`reg_fa_corr_rebuild` in SCAN/phase1/qc.csv = the recipe's `wm_dice`); μ (SIFT2 proportionality coefficient, `mu`) from
each session's qc.json in /data/derivatives/recipe_v4/chains/inputs/act10m_r2/aal/.

## Sample and variables
- Primary sample: ADNI-3 after quality control, diagnosis at the scan, CN 316, MCI 176, AD 97 (n = 589).
- Outcome: coverage y = share of the 193 pooled-core edges (defined on the 671 not enrolled with SMC, no diagnosis used)
  that are exceptions in the participant.
- Connectivity terms: edge density (share of the 11,781 region pairs with streamlines) and log total SIFT2 (log of the
  summed SIFT2 weights). Both largely index tractography output: summed SIFT2 (not × μ) is close to the number of assigned
  streamlines (interquartile range about ±2%), density is close to saturation (about 0.89), and both enter the exception
  rule's bin means and SDs. Methods must say so.
- Covariates: age, sex (female), education, vendor (GE, Philips; Siemens = reference).

## 1. Beta regression and average marginal effects (main)
- y squeezed: (y(n − 1) + 0.5)/n, n = participants in the fit. Beta regression, logit mean link, constant precision
  (log link), maximum likelihood (statsmodels BetaModel, BFGS, up to 2,000 iterations). Continuous predictors are
  standardised within the fitting sample (no effect on the AMEs).
- M0: diagnosis + age + sex + education + vendor. M1: M0 + edge density + log total SIFT2.
- AME of a contrast (earlier → later group): mean over all participants of the predicted mean with the group set to the
  later minus set to the earlier group, other variables as observed; back-transformed to the coverage scale (× n/(n − 1));
  percentage points; negative = lower coverage in the later group.
- 95% interval: 2,000 group-stratified participant-bootstrap resamples (percentile); failed fits excluded and counted.
- Robustness (same resamples): fractional logit = binomial quasi-likelihood GLM on y (logit, Pearson-χ² dispersion), same
  AMEs. Controls-only core: 500 splits of the 316 CN (158 define the core: edges that are exceptions in more than half of
  them; the other 158 CN + 176 MCI + 97 AD are compared); M0 and M1 refitted on the 431 compared; AME with delta-method SE
  (normal p); reported: median AME, 2.5–97.5% range over splits, share of splits with p < 0.05 ("supported" when more than
  half, Phase 3's rule).
- Reading rule (main beta model, per contrast; "below/above/includes 0" = the bootstrap interval):
  - M0 below 0 and M1 includes 0: "lower coverage in the later group, accounted for by edge density and total SIFT2 in this
    model";
  - M0 below 0 and M1 below 0: "lower coverage in the later group, not accounted for by the connectivity terms";
  - M0 below 0 and M1 above 0: "lower coverage in the later group; higher after the connectivity terms";
  - M0 includes 0: "no coverage difference shown" (+ the M1 call if its interval excludes 0);
  - M0 above 0: "higher coverage in the later group" (+ the M1 call if its interval excludes 0).
  The fractional-logit and controls-only rows get the same wording as robustness rows; a different call is reported as a
  discrepancy and does not change the main call.

## 2. Mediation (cross-sectional decomposition)
- Exposure: diagnosis (three levels); contrasts CN→MCI, CN→AD, MCI→AD. Mediators (parallel): edge density, log total
  SIFT2. Covariates: age, sex, education, vendor.
- Mediator models: one least-squares model per mediator on diagnosis + covariates. Outcome model: the beta model M1
  (diagnosis + both mediators + covariates; no exposure–mediator interaction).
- Estimation: plug-in g-computation. Q(x, x1, x2) = mean over participants i and over the empirical joint distribution of
  the two mediator residuals (all n residual pairs j) of the predicted coverage with diagnosis x, density at its fitted value
  under x1 plus residual j, log total SIFT2 at its fitted value under x2 plus residual j (an exact integral over the
  empirical residuals: simulation without Monte-Carlo error); back-transformed as above. For a contrast a → b:
  total TE = Q(b,b,b) − Q(a,a,a); natural direct NDE = Q(b,a,a) − Q(a,a,a); joint natural indirect NIE = Q(b,b,b) − Q(b,a,a);
  through density alone Q(b,b,a) − Q(b,a,a); through log total SIFT2 alone Q(b,a,b) − Q(b,a,a) (the two single-mediator
  effects need not add up to the joint one).
- Linear check: least-squares outcome model (same terms); a-paths (mediator models) × b-paths (outcome model); joint
  indirect = sum; direct = diagnosis coefficient; total = direct + joint indirect. Path coefficients are reported in the
  mediators' own units.
- 5,000 group-stratified bootstrap resamples (percentile 95%), every model refitted in each.
- Reported per contrast: TE, NDE, NIE (joint), the two single-mediator indirect effects, the linear counterparts, the
  a- and b-paths. Proportion mediated = NIE/TE reported only where the total effect's interval (same model) excludes 0.
- Agreement check: beta and linear "agree" on TE, NDE and NIE when the point estimates have the same sign and the intervals
  get the same call (below / above / includes 0); disagreements are listed.
- Sensitivity models (same procedure): (i) mediator–outcome confounders eTIV, MTL volume ratio and WM Dice added to the
  mediator and outcome models (MTL volume is itself plausibly affected by diagnosis, so this is a conditional
  decomposition, not a natural-effect estimate); (ii) log(μ × summed SIFT2) replacing log total SIFT2 (μ per session; the
  per-session response functions still limit comparability across participants).
- Reading: for TE, NDE and NIE, "below 0" / "above 0" / "includes 0" from the interval; wording: "a cross-sectional
  decomposition; the mediators largely index tractography output"; no causal language.

## 3. Expected-coverage null (exact, no shuffling)
- For participant i and edge e of the core: p_ie = k_s / n_s, where s is e's length bin in i's own exception rule (the same
  adaptive bins), n_s the present edges of the bin and k_s its exceptions; an edge absent in i has p = 0; a bin with < 20
  edges holds no exceptions. Expected coverage E_i = mean of p_ie over the core edges; observed O_i = coverage; D_i = O_i − E_i.
- Alternative strata (reported beside): length bin × SIFT2-weight decile within the bin (ranks by weight, ties by edge
  index; decile = floor(10 × rank / n_s)).
- Group effects of O, E and D by C2 (Cliff's δ, Brunner–Munzel p, BH over three contrasts; positive = lower in the later
  group), with (a) the controls-only core (500 splits as above; median δ, range, share of splits with p < 0.05) — this is
  the one that is read — and (b) the pooled 193 core for reference (circular: D > 0 by construction).
- Reading rule (controls-only core, per contrast; "supported" = p < 0.05 in more than half of the splits):
  - O not supported: "no coverage difference supported in this contrast; nothing to decompose";
  - O supported, D supported, E not: "the difference lies in which edges carry the exceptions, not in how many exceptions
    the length bins hold";
  - O supported, E supported, D not: "the difference follows how many exceptions the length bins hold (and which core
    edges are present)";
  - O, E and D supported: "both";
  - O supported, neither E nor D: "neither part alone is supported".
  Applied to the primary (bins) null; the alternative (bins × decile) gets the same wording as a secondary row.

## 4. Within site (extra column)
Least squares of coverage (percentage points) with site fixed effects, centred age, sex, education (± edge density and log
total SIFT2), HC3 covariance, normal 95% interval: the design of Phase 7's H6 (vendor not added; site absorbs it). Reported
beside the across-site results; not part of a reading rule.

## Settings and seeds
k = 3.0 SD, ≥ 120 edges per bin, ≤ 30 bins. Bootstrap B = 2,000 (seed 2026111811); controls-only splits 500 (seed
2026111812); mediation bootstrap 5,000 (seed 2026111813); null splits 500 (seed 2026111814). Each seed is split over 16
worker processes by numpy SeedSequence.spawn; BLAS threads 1.

## Outputs (CH/iteration6/A2/results/; no participant identifiers)
A2_beta_ame.csv, A2_beta_ame_controls_only.csv, A2_mediation.csv, A2_mediation_reading.csv, A2_expected_coverage_null.csv,
A2_expected_coverage_reading.csv, A2_within_site.csv, A2_per_participant.csv (rows by position in the edge file, no IDs),
RUN_RECORD.json. Results text: T/iteration6/A2/RESULTS_A2.md.

## Checks run before the freeze
As SPEC_A1 (w1_repro.py), plus: this module's fractional-logit AME code reproduces Phase 7's quasi-binomial AME of H6
(difference 1e-16); WM Dice equals the recipe's qc.json value for every session; μ present for all 700 sessions; the
within-site design reproduces Phase 7's H6 (CN–AD −0.92 percentage points [−2.16, +0.31]; with density and total weight
+0.47 [−0.54, +1.49]). Development of all sections on shuffled labels only.

## Choices made here (beyond the plan)
1. Squeeze n = participants in the fit (589; 431 in controls-only fits); AMEs back-transformed to the coverage scale.
2. AMEs averaged over the whole primary sample (all three groups), not only over the two groups of the contrast.
3. Fractional logit uses the same bootstrap resamples as the beta model.
4. Controls-only robustness: per-split delta-method p and Phase 3's "more than half of the splits" rule, instead of a
   bootstrap within every split.
5. Mediation: no exposure–mediator interaction; residual pairs kept jointly (the two mediators are correlated); natural
   direct effect with mediators at the earlier group; single-mediator indirect effects defined by moving one mediator's mean.
6. Confounder sensitivity uses the MTL volume ratio of Phase 1 C5 (with eTIV also in the model) and adds the confounders to
   both mediator and outcome models.
7. Expected-coverage null: primary strata = the rule's own length bins (plan); the bins × weight-decile alternative from
   the critique is reported beside it, not read.
8. Within-site column = Phase 7's H6 design for the main coverage contrasts (cheap); no within-site beta or mediation model.
