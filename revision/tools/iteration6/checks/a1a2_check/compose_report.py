"""Writes T/iteration6/checks/CHECK_A1_A2.md from the narrative below and the tables of out/report_tables.md."""
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
tab = (HERE / "out/report_tables.md").read_text()
blocks = [b.strip() for b in re.split(r"\n\s*\n", tab) if b.strip().startswith("|")]
heads = {b.splitlines()[0]: b for b in blocks}


def pick(start):
    for h, b in heads.items():
        if h.startswith(start):
            return b
    raise KeyError(start)


def summary(title):
    body = re.search(r"#### " + re.escape(title) + r".*?\n\n(\|.*?)(\n\n|\Z)", tab, re.S).group(1)
    return f"Every compared value, {title.split(':')[0]}:\n\n{body}" if ":" in title else f"Every compared value, {title}:\n\n{body}"


med = pick("| Variant | Contrast | Quantity").splitlines()
keep = med[:2] + [l for l in med[2:] if l.startswith("| main ") or
                  (any(f"| {q} |" in l for q in ("TE", "NDE", "NIE_joint", "IE_density", "IE_sift2")))]
MED = "\n".join(keep)

R = f"""# Independent re-analysis of A1 and A2 (iteration 6)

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

{pick("| Core | Size")}

Per-participant Jaccard of the exception set with each strongest-edges set (A1_participant_jaccard.csv):

{pick("| Comparator | Median J_i")}

Coverage per participant (589 rows of A1_per_participant.csv: exception count, density, log total SIFT2, the four coverages,
the three Jaccards): largest relative difference ≤ 1e-9 (the CSVs hold 10 significant digits).

Coverage C2, δ / Brunner–Munzel p / BH q over three contrasts and the group-stratified bootstrap 95% interval (B = 2,000,
seed 2026111801; A1_coverage_c2.csv). "Own-seed interval vs MC band" is the Monte Carlo agreement test. "Replayed stream" is
this check's code on the original random stream.

{pick("| Core | Level | Contrast | δ orig")}

Decision quantity Δδ = δ(EDR core) − δ(comparator), paired bootstrap (A1_delta_difference.csv). Decision rows: comparator (a),
level cov.

{pick("| Comparator | Level | Contrast | Role")}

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

{summary("A1: every compared value")}

{summary("A1, replayed random stream (Monte Carlo checks become exact)")}

## A2 — verified quantities (original / this check)

Average marginal effects of diagnosis, percentage points, later − earlier (A2_beta_ame.csv; bootstrap B = 2,000, seed
2026111811; M0 = without, M1 = with edge density and log total SIFT2):

{pick("| Model | Terms | Contrast | AME")}

Controls-only core, 500 splits (A2_beta_ame_controls_only.csv; seed 2026111812):

{pick("| Model | Terms | Contrast | Median AME")}

Mediation (A2_mediation.csv; percentage points; bootstrap B = 5,000, seed 2026111813). Main model in full; for the two
sensitivity models the beta-model effects (their linear checks, a- and b-paths and proportions mediated are in the counts
below and all agree):

{MED}

Mediation reading table (A2_mediation_reading.csv): all 81 entries are identical (calls, the beta-versus-linear agreement flags
including the one disagreement in the confounder model at CN→MCI TE, and the proportion-mediated flags).

Expected-coverage null (A2_expected_coverage_null.csv; δ positive = lower in the later group). Per participant, expected_bins
and expected_bins_x_decile agree with A2_per_participant.csv to ≤ 1e-9 relative.

{pick("| Core | Quantity | Contrast")}

Expected-coverage readings (A2_expected_coverage_reading.csv): all 6 identical. CN–MCI: nothing to decompose. CN–AD and MCI–AD:
"the difference lies in which edges carry the exceptions, not in how many exceptions the length bins hold", under both strata.

Within site (A2_within_site.csv): 6 rows × 4 values exact, the same numbers as A1's EDR rows and Phase 7 H6 (CN–AD −0.92
[−2.16, +0.31]; with density and total SIFT2 +0.47 [−0.54, +1.49]).

{summary("A2: every compared value")}

{summary("A2, replayed random stream (Monte Carlo checks become exact)")}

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
"""
(HERE.parent / "CHECK_A1_A2.md").write_text(R)
print("written", HERE.parent / "CHECK_A1_A2.md", len(R.splitlines()), "lines")
