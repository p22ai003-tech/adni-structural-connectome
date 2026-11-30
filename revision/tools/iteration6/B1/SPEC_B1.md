# B1 — Family-wise error control across networks (spec)

Plan: tools/iteration6/PLAN_iteration6.md v2, sections 2 and 3 (B1); critique items 5 (families and the BH comparison) and 6
(permutation scheme with covariates). Every count, seed, path and rule is also in SPEC_B1.json, which the code reads.
Code: b1_engine.py (this folder). Post hoc analysis (requested after the results were seen).

## 1. Question
The paper's whole-brain network counts (Table 2: e.g. "AxD and MD separated CN from MCI in all nine networks") rest on
Benjamini–Hochberg (BH) q values whose family is the three pairwise contrasts of one network and measure — there is no
correction across the nine networks. How many networks survive family-wise error (FWER) control across the nine networks
of each measure x contrast, with the dependence between networks kept by permutation? The same question for the paper's
length-slope families.

## 2. Data and sample
- Phase 1 condition C2 under labels at the scan (CH/phase1to5_dxscan/scan/phase1: covariates.csv, qc.csv, features_qc.csv):
  ADNI-3, quality control passed, diagnosis at the scan CN 316, MCI 176, AD 97; covariates age, sex, education.
- Whole-brain network values WB|<network>|<measure>, nine networks (Visual, Somatomotor, DorsalAttention, Salience_VAN,
  Limbic, Frontoparietal, DMN, Subcortical, Cerebellar), four measures (FA, MD, RD, AxD); no missing values, so n is the same
  in every network (316 / 176 / 97).
- Length slopes: Phase 2 condition P2 (same 589 participants; CH/phase1to5_dxscan/scan/phase2/edges_uniform_v3.npz),
  ten length bins at the deciles of in-cohort CN edge length, two regions (whole brain; limbic = edges with a limbic node).

## 3. Methods
### 3.1 Observed statistics (identical to the paper's)
Phase 1's adjustment (value ~ diagnosis + centred covariates on all C2 participants; covariate part subtracted), then per
network and contrast Cliff's delta and the Brunner–Munzel test (scipy, t distribution). Slopes: Phase 2's I_delta (slope of
signed delta, positive = abnormal in the later group, on centred log2 bin length; Phase 2's adjustment per bin).

### 3.2 Whole-brain families: Freedman–Lane permutation and Westfall–Young max-T
- Families: 12 = 4 measures x 3 contrasts, each over the nine networks.
- Freedman–Lane for contrast a–b: in the two compared groups, value ~ 1 + age + sex + education per network; the residuals
  are permuted with one permutation of the pair's participants, shared by the nine networks (and the four measures) of the
  contrast; fitted + permuted residuals replace the pair's values, the third group keeps its observed values; Phase 1's
  adjustment is re-run on all three groups with the true labels and Brunner–Munzel recomputed. B = 10,000 permutations
  (SeedSequence [20261118, contrast 0/1/2]).
- FWER p: Westfall–Young step-down max-T on |Brunner–Munzel statistic| (n is equal across the nine networks of every
  family; if it were not, step-down min-P on the Brunner–Munzel p values would be primary). p = (1 + count) / (B + 1)
  (smallest attainable 1/10,001). Also reported: single-step max-T, step-down min-P on the Brunner–Munzel p values, the
  unadjusted permutation p.
- FDR beside it: the paper's BH (family = the three contrasts of each network x measure), BH over the nine networks of the
  family, Benjamini–Yekutieli (BY, valid under any dependence) over the nine networks and over the paper's family.

### 3.3 Length-slope families
- Network-level slopes do not exist (Phase 2 computes slopes for the whole brain and the limbic region only), so the
  families are the paper's: per region, the 12 tests of four measures in three contrasts (Methods: "Benjamini–Hochberg q is
  given across the 12 tests of a region").
- Freedman–Lane under the family's complete null (the family spans all three contrasts): per region x measure x bin,
  value ~ 1 + age + sex + education on all three groups; a participant's residual row (all bins) is permuted across all
  participants, one permutation shared by every bin, measure and region; Phase 2's adjustment (true labels), delta per bin
  and the slopes are recomputed. B = 10,000 (SeedSequence [20261118, 99]).
- FWER p: Westfall–Young step-down min-P on per-test permutation p values (rank of |I_delta| among the B + 1 values; max-T on
  |I_delta| is not used because the slopes differ in scale across measures and contrasts); single-step reported.
- Beside it: Phase 2's uncorrected p (2,000 label permutations) with the paper's BH q over the 12 tests, BY over the 12
  tests; BH / BY over the 12 tests on the new unadjusted permutation p.

### 3.4 Outputs (CH/iteration6/B1/run/)
b1_networks.csv (108 rows: delta, BM statistic, p, the paper's q, BH9, BY9, BY of the paper's family, unadjusted permutation
p, the FWER p of each method, n), b1_families.csv (12 rows: counts at 0.05 for every method; networks significant under the
paper's BH that lose FWER significance and the reverse), b1_slopes.csv (24 rows), b1_slope_families.csv (2 rows),
notes.json (n, seconds, spec and code sha256), DONE.json.

## 4. Development and checks done before the freeze
- Reproduction (real labels, observed statistics only, no permutation): the 108 whole-brain delta, p and q equal Phase 1's
  C2 values (max |difference| 1e-16; relative difference of p 6e-13); n equal; the 24 slopes equal Phase 2's I_delta
  (9e-17); bins and centres equal Phase 2's notes; the vectorised Brunner–Munzel used inside the permutations equals
  scipy's (statistic 2e-15, p relative 2e-14) — CH/iteration6/B1/reproduce/reproduce_check.json.
- The permutation machinery is run only on shuffled diagnosis labels (seed 515151) before the freeze: CH/iteration6/B1/dev_shuffled/
  (19 s on 32 processes; the unadjusted permutation p and the Brunner–Munzel p agree, max |difference| 0.010 over the 108 tests).

## 5. Reading rules (fixed before the run)
R1 For each of the 12 whole-brain families: the number of networks with step-down max-T FWER p < 0.05, beside the paper's
   BH count (q < 0.05) and the BH9 / BY9 / BY-paper counts. A Table 2 count (or an "all nine networks" sentence) is
   "unchanged under family-wise control across networks" when the FWER count equals the paper's count; otherwise it is
   restated as "k of 9 networks under family-wise control" and the networks that lose significance are named.
R2 Slopes: per region, the number of tests with step-down min-P FWER p < 0.05 beside the paper's BH count over 12 and BY.
   The manuscript's slope statements (whole-brain FA, CN–AD, p = 0.030, q = 0.366; limbic, "4 of 5 surviving correction
   across the 12 limbic tests") are checked against these counts.
R3 The paper's q values are not recomputed from the new permutation p values; the unadjusted permutation p values are
   reported for reference only.
R4 No other claims (no new effect sizes, no change of family definitions in the paper).

## 6. Choices made here (beyond the plan)
1. Whole-brain families only (plus slopes), as the plan lists; the tract-length and exception families (which the paper
   already corrects across networks) are not included.
2. Reduced model within the two compared groups (critique item 6), with the third group's values kept and Phase 1's
   three-group adjustment re-run, so that the permuted statistic is computed exactly as the observed one.
3. One permutation shared by the nine networks and the four measures of a contrast (valid for each family; saves time);
   one permutation sequence shared by the two slope regions.
4. Step-down max-T primary (strong FWER control under subset pivotality); single-step and min-P reported.
5. Slope families = the paper's region-level 12-test families (network-level slopes do not exist), with the complete-null
   scheme over the three groups and min-P because the slopes differ in scale.
6. BY computed as BH on p x sum_{i<=m} 1/i, capped at 1.
7. Numerical environment of the scan run (AVX-512 kernels off, OpenBLAS Haswell/Zen kernels, one thread); 32 workers, nice 10.
