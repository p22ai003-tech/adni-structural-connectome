"""Assemble T/iteration6/checks/CHECK_A5_B1.md from the text below and the generated tables (out/a5_tables.md,
out/b1_tables.md, out/a5_stability.csv)."""
import chk_env as E
import pandas as pd

A5T = open(E.OUT / "a5_tables.md").read().strip()
B1T = open(E.OUT / "b1_tables.md").read().strip()
S = pd.read_csv(E.OUT / "a5_stability.csv")
NAMES = {"cdrsb": "CDR sum of boxes", "adas13": "ADAS-Cog 13", "phc_mem": "Memory composite", "phc_exf": "Executive composite",
         "mmse": "MMSE", "faq": "FAQ", "cdr_impaired": "CDR >= 0.5 (AUC)"}


def short(k):
    l, p, m = k.split("|"); return f"{'ET' if l == 'et' else 'ridge'} {m}" + (" (ComBat)" if p == "combat" else " (raw)" if p == "raw" else "")


sel = S[(S.share_seeds_same_verdict < 0.95) | ((S.rule == "R3") & S.target.isin(["cdrsb", "phc_mem", "phc_exf", "cdr_impaired"]) &
                                               (((S.target == "cdrsb") & (S.group == "AD")) | ((S.target == "phc_mem") & (S.group == "CN")) |
                                                ((S.target == "phc_exf") & (S.group == "MCI")) | ((S.target == "cdr_impaired") & (S.group == "MCI"))))]
sel = pd.concat([sel, S[(S.rule == "R3 (Phase 4)") & (((S.target == "cdrsb") & (S.group == "AD")) | ((S.target == "phc_mem") & (S.group == "CN")) |
                                                     ((S.target == "phc_exf") & (S.group == "MCI")) | ((S.target == "cdr_impaired") & (S.group == "MCI")))]]).drop_duplicates()
lines = ["| Rule | Score | Group | Comparison | Run's interval | Run's verdict | Seeds giving the run's verdict | Median lower / upper end over seeds (SD) |",
         "|---|---|---|---|---|---|---|---|"]
for _, r in sel.sort_values(["share_seeds_same_verdict", "rule"]).iterrows():
    lines.append(f"| {r.rule} | {NAMES[r.target]} | {r.group} | {short(r.model)} vs {short(r.versus)} | {r['diff']:+.4f} [{r.lo_run:+.4f}, {r.hi_run:+.4f}] | "
                 f"{r.verdict_run} | {r.share_seeds_same_verdict:.0%} | {r.lo_seed_median:+.4f} ({r.lo_seed_sd:.4f}) / {r.hi_seed_median:+.4f} ({r.hi_seed_sd:.4f}) |")
STAB = "\n".join(lines)
n_all = len(S); n_stable = int((S.share_seeds_same_verdict >= 0.95).sum())

TEXT = f"""# Independent re-analysis of A5 and B1 (iteration 6)

Checked: SPEC_A5 and SPEC_B1 (the sha256 of all four spec files equals the freeze lines in T/iteration6/FREEZE_it6.md; the run
codes' sha256 equal the values recorded in each run's notes.json) against RESULTS_A5.md, RESULTS_B1.md and every output under
CH/iteration6/A5/run/ and CH/iteration6/B1/run/. CH = /data/derivatives/recipe_v4/chains/act10m_r2,
T = /home/ec2-user/exp/docs/iit_dipanjan/tools. No participant identifiers below.

## Verdicts

- **A5: confirmed with notes.** The within-fold ComBat was reproduced with this check's own ComBat implementation: the one-fold
  check (3.3) to 1e-14, and all 97 ComBat out-of-fold vectors to 3e-13. All 256 model rows and all 278 comparison rows (gains,
  intervals, share of repeats positive) agree to 6e-14 or exactly, on the same folds and bootstrap resamples. That covers the
  primary gains over diagnosis (R1) and over covariates (R2), the within-group gains (R3), the vendor-indicator baseline (R5)
  and Extra Trees (R6, exact to 0.0). Every observed permutation statistic agrees to 4e-15. The corrected permutation p
  values agree within Monte Carlo error at P = 2,000 on an independent stream. When the run's own shuffle stream is replayed,
  all 41 null distributions are identical, and 40 of 41 p values are identical (D1). All reading-rule outcomes R1–R8 are the
  same. Notes: two of the four R3 verdict changes (CDR sum of boxes in AD, Memory composite in CN) and one R3 "below zero"
  (ADAS-Cog 13 in MCI) rest on interval ends within 0.003 of zero. Under most other bootstrap seeds they do not hold (N1);
  R1, R2, R5 and R6 verdicts hold under every seed tried. The others are smaller points (N2–N6).
- **B1: confirmed with notes.** All 108 network statistics (δ, Brunner–Munzel statistic and p, the paper's q, BH9, BY9,
  BY-paper) and all 24 slopes agree to 4e-15, and with Phase 1's C2 and Phase 2's P2 values. With the spec's streams
  (SeedSequence([20261118, contrast]) and [20261118, 99], one permutation per draw), this check's own Freedman–Lane /
  Westfall–Young code reproduces every permutation and FWER p exactly (difference 0.0). It also reproduces every count and
  every list of networks that lose significance. Independent streams (B = 100,000, and ten runs at B = 10,000) agree within
  Monte Carlo error. Notes: the FA MCI–AD count (3 of 9) and the limbic slope count (3 of 12) sit at the 0.05 line under
  Monte Carlo error (N7, N8). Strong FWER control of the slope families rests on an assumption the complete-null scheme does
  not guarantee (N9).

No disagreement was found in any point estimate, interval, observed statistic, count or reading-rule outcome. The single
numerical difference (D1) is one permutation count that differs because of a floating-point tie.

## How the check was done

- Own code in T/iteration6/checks/a5b1_check/, written from the specs and the Phase 1, 2 and 4 engines
  (T/phase1/p1_engine.py, T/phase1to5_dxscan/p2_engine.py and p4_engine.py, for folds, learner, bootstrap, adjustment and
  slopes) only. The files are chk_env.py, my_combat.py, a5_check.py, b1_check.py, compare_a5.py, compare_b1.py, a5_rules.py,
  a5_stability.py, a5_replay.py, a5_replay_all.py, report_tables.py, b1_tables.py and compose_report.py; outputs are in out/.
  The A5 and B1 run code (a5_engine.py, a5_results.py, b1_engine.py, b1_results.py) was not read at any point (only its
  sha256 was computed). No disagreement needed it.
- Own implementations:
  - ComBat (parametric empirical Bayes, training fit plus the held-out transform described in SPEC_A5 3.2).
  - Training-median imputation and C3's usability rule.
  - Freedman–Lane decompositions and within-stratum shuffles.
  - Cliff's δ by sorted searches; a vectorised Brunner–Munzel (equal to scipy's to 6e-14 relative in p).
  - Covariate adjustment with CN-reference dummies (Phase 1 uses AD-reference; same column space).
  - Westfall–Young step-down / single-step max-T and min-P, BH and BY.
  - All fold, model, bootstrap and permutation loops.
- Libraries are used only where the specs name them: scikit-learn's RidgeCV, RidgeClassifierCV, ExtraTrees, StratifiedKFold,
  SimpleImputer and StandardScaler. neuroCombat 0.2.12 was used only to cross-check the own ComBat on the one check fold
  (agreement 1.4e-12 SD). Two library details were reproduced on purpose so that the comparison could be exact: continuous
  covariates enter its design rounded to float32, and its convergence test divides by the signed previous value. Without the
  float32 rounding, harmonised values move by at most 1.7e-8 (simulated test data); this is immaterial.
- Bootstrap: Phase 4's generator (seed 7 per score × group) was replayed in Phase 4's order, including the draws of its
  permutation test, as SPEC_A5 3.1 requires, so intervals are compared exactly. Their seed stability is examined separately
  (N1).
- Permutations: first this check's own independent streams (A5 P = 2,000; B1 B = 100,000 and ten runs of B = 10,000),
  compared within Monte Carlo error. Then streams that follow the specs' seed descriptions, to test exact reproduction. For
  A5 the key is SeedSequence([20261118, score index × 4 + group index, comparison id]) with the strata in sorted order. This
  reading of "SeedSequence [20261118, score x group, comparison]" was found by trying readings on a few tests. The first
  reading, [seed, score, group, comparison], already matched the one test where the two readings coincide. The run code was
  not consulted.
- Numerical environment as both specs (one thread per process, AVX-512 kernels off, OpenBLAS Zen kernels); at most 48
  workers at nice 10. Wall times on the shared machine: B1 24 s (B = 10,000) and 92 s (B = 100,000); A5 models 337 s; A5
  permutations 1,313 s (P = 2,000) and 300 s (replay, P = 500).

## A5

{A5T}

### Reading rules (SPEC_A5 section 5), from this check's numbers

| Rule | Run's outcome | This check | Agree |
|---|---|---|---|
| R1 | Every interval of the four primary scores includes zero (none above): Table 7's conclusion holds under within-fold harmonisation | Same intervals (table 3) | yes |
| R2 | All four primary lower limits above zero: the manuscript's statement holds | Same | yes |
| R3 | Intervals excluding zero with ComBat: CDR sum of boxes in AD (above); ADAS-Cog 13 in CN and in MCI, Memory composite in CN (below). Verdicts that change against Phase 4: CDR sum of boxes AD, Memory CN, Executive MCI, CDR >= 0.5 MCI | Same four and same four changes (table 4); see N1 for their stability | yes |
| R4 | Not all six continuous scores have p <= 0.010 (FAQ 0.014): the manuscript's sentence is replaced by the new values | Independent P = 2,000: FAQ 0.020 (39 of 2,000; exact 95% interval 0.014–0.027), others 0.001–0.0045 (upper 95% limits <= 0.008); CDR >= 0.5 0.853. Same outcome. Replay: identical p | yes |
| R5 | No primary interval above zero for the connectome over C+Dx+V; vendor indicators: CDR sum of boxes below zero, the others include zero | Same | yes |
| R6 | No Extra Trees interval above zero; best baseline ridge C+Dx, except CDR >= 0.5 (ET C+Dx) | Same baseline choice and intervals | yes |
| R8 | ComBat check (a) and (b) pass | (a) 0, (b) 2.2e-14 with the own implementation; the library reproduces the run's values | yes |

The interval strings of R1–R6 in RESULTS_A5.md, and every R² / AUC value in its tables 2–4, were matched against this
check's numbers programmatically (a5_rules.py and an inline check): no mismatch.

## B1

{B1T}

B1 reading rules from this check's numbers. R1: FWER count equals the paper's count in 10 of 12 families; FA CN–MCI 0 of 9
(Limbic loses), FA MCI–AD 3 of 9 (Salience_VAN loses). R2: whole-brain slopes 0 of 12, limbic 3 of 12 (MD CN–MCI, RD CN–MCI,
RD CN–AD); the manuscript's whole-brain FA CN–AD slope has FWER p 0.229 (run and replay; 0.213 at B = 100,000, see N8). All
the same as RESULTS_B1.md. The 108 network rows, the 24 slope rows and both family tables of RESULTS_B1.md were matched
against this check's numbers programmatically: no mismatch.

## Disagreements

**D1 (A5, one permutation count, no effect).** CDR >= 0.5 (AUC), C+Dx+F1-4 vs C+Dx, corrected test: the run has p = 0.838
(419 of 500 null values >= observed). The replay of the run's stream with this check's code gives 0.836 (418). The observed
statistic is identical to the last bit (−0.0093279372087318), and the 500 null values agree in mean (5e-16) and in their 95th
percentile. One null value lies 1.7e-17 below the observed statistic here. AUC differences averaged over 5 repeats lie on a
grid of 2.45e-6, so that null value is exactly equal to the observed in exact arithmetic, and rounding order decided ">=".
The spec's rule (#(null >= observed)) counts exact ties, so the run's 0.838 is the intended value. A tolerance in the
comparison (null >= observed − 1e-12) would make it robust. No reading changes (p far above 0.05).

The independent P = 2,000 stream gives exact-test p < 0.05 for the equality of exceedance rates in 4 of 41 tests (about 2
expected). All four are at p 0.39–0.88, and the replay shows identical null distributions for every test. This is Monte Carlo
variation, not a disagreement.

## Notes

**N1 (A5 R3: two verdict changes are bootstrap-seed artefacts).** The R3 verdicts are computed exactly as specified, on
Phase 4's resamples. But two of the four changes rest on interval ends within 0.001 of zero: CDR sum of boxes in AD
(Phase 4 lower end −0.0008 → ComBat +0.0007) and Memory composite in CN (ComBat upper end −0.0002). The same 2,000-resample
interval was recomputed under 200 other seeds on the same out-of-fold predictions. {n_stable} of {n_all} R1–R6 / R3
comparisons give the run's verdict in at least 95% of seeds. The rows below are the exceptions, plus the four changed R3
verdicts.

{STAB}

Read:
- **CDR sum of boxes in AD.** The ComBat interval lies above zero in 95% of seeds (median lower end +0.006). Phase 4's own
  interval "includes zero" in only 28% of seeds (median lower end +0.002). Under most seeds both pipelines are above zero, so
  the reported change is an artefact of the specified resamples, not an effect of harmonisation.
- **Memory composite in CN.** The ComBat interval lies below zero in only 12% of seeds (median upper end +0.003); Phase 4's
  "includes zero" is stable. Under most seeds there is no change.
- **ADAS-Cog 13 in MCI.** The ComBat interval is "below zero" in 52% of seeds (upper end −0.003 in the run; median −0.0002).
- **The firm changes.** Executive composite in MCI (Phase 4 "below zero" in 88% of seeds; ComBat "includes zero" in all) and
  CDR >= 0.5 in MCI (both verdicts in all seeds).
- **R1, R2, R5, R6.** All 42 comparisons give the run's verdict in every seed.

Suggested wording: for CDR sum of boxes in AD, Memory in CN and ADAS-Cog 13 in MCI, say the interval end touches zero,
rather than reporting a verdict or a change of verdict. Only the Executive MCI and CDR >= 0.5 MCI changes should be described
as changes. The gains themselves barely move between pipelines (+0.110 → +0.114; −0.044 → −0.067; −0.130 → −0.142).

**N2 (A5 R4 at the 0.010 line).** With P = 500, FAQ's 0.014 (6 null values >= observed) is only 1–2 Monte Carlo SE from
0.010. The independent P = 2,000 stream gives 0.020 (exact 95% interval 0.014–0.027), so "FAQ above 0.010" is firm and the
R4 outcome stands. Memory composite (0.008 in the run; 0.0045 here, upper limit 0.008) stays at or below 0.010.

**N3 (A5 interval construction, carried over from Phase 4; disclosed).** The interval resamples participants' repeat-averaged
out-of-fold predictions without refitting, so it omits training-set variability and is likely too narrow. The point estimate
(mean of per-repeat differences) is a different quantity and can fall outside it (Executive composite in AD:
−0.112 [−0.082, +0.022], stated in RESULTS_A5). This adds to N1: verdicts at an interval end near zero are weak in any case.

**N4 (A5 spec text).** SPEC_A5 section 2 says F3 has "620 missing values in 14 columns". In the primary sample (589) it has
610 in 14 columns; 620 matches none of the obvious subsets (all 670 rows 706; labelled 692; ADNI-3 with any label 624). It is
descriptive only: imputation is done per fold.

**N5 (A5 vendor indicators, CDR sum of boxes).** "Vendor indicators changed prediction" (below zero, −0.003 [−0.003, −0.002])
is a loss of 0.3% of R² from two penalised dummies. The interval is very narrow because both models' predictions are almost
identical, which makes the exclusion of zero technically correct but practically null. It is stable: "below zero" in all 200 seeds.

**N6 (A5 library behaviour, disclosed in part).** neuroCombatFromTraining raises a NumPy DeprecationWarning
(`int(np.where(...)[0])`) and is marked under development. The run's held-out transform equals the disclosed formula
(training mean of the covariate part; whole deviation divided by sqrt(δ*)): this check implemented that formula
independently and matched the library to 1.3e-12 SD on the held-out rows. No feature was left unharmonised in any training
fold (run and check: 0).

**N7 (B1 FA MCI–AD count is at the Monte Carlo edge).** Visual (FWER p 0.0465 at B = 100,000, SE 0.0007) and DMN (0.0490)
lie just below 0.05. In ten independent B = 10,000 runs the count was 3 in 7 runs, 2 in 1 and 1 in 2. "3 of 9" is the best
estimate, but Visual and DMN are effectively at the threshold. Salience_VAN (0.080) losing significance is firm, and so is
FA CN–MCI Limbic (0.097).

**N8 (B1 slope FWER: Monte Carlo error larger than binomial).** The step-down min-P threshold is the observed test's own
permutation p, which is itself estimated. The Monte Carlo SD of an adjusted p is therefore larger than the binomial SD: for
whole-brain FA CN–AD, the SD over ten B = 10,000 runs is 0.0105, against a binomial SD of 0.004. This explains why the
B = 100,000 value (0.213) differs from the run's 0.229 by 3.5 "binomial" SE. The limbic count of 3 held in 9 of 10
independent B = 10,000 runs; the tenth gave 1, with two tests at 0.0502.

**N9 (B1 slope families: weak versus strong FWER).** The slope permutations shuffle residual rows across all three groups
(the family's complete null, as specified). The resulting adjusted p values control the FWER under the complete null. Strong
control for individual tests under step-down needs subset pivotality, and a three-group complete-null permutation does not
guarantee it. If, say, CN and AD truly differ, the shuffled data carry that difference into the null distribution of the
CN–MCI tests. Reading the three limbic slopes (FWER p 0.037–0.042) as individually significant leans on that assumption. The
whole-brain network families permute within the compared pair, so this concern does not apply to them.

**N10 (B1 compliance, no issue).** n is equal across the nine networks of every family (no missing values), so max-T is
primary as the spec says. The bins and centres equal Phase 2's notes. BY = BH on p × Σ1/i, capped. One permutation is shared
by the nine networks and four measures of a contrast, and one sequence by the two slope regions; the exact replay confirms
both.
"""
open("/home/ec2-user/exp/docs/iit_dipanjan/tools/iteration6/checks/CHECK_A5_B1.md", "w").write(TEXT)
print("written", len(TEXT.splitlines()), "lines")
