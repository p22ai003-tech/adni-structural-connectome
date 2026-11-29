# Thesis Appendix A re-run: plan (v2, 10 Nov 2026; v1 critiqued, changes in section 5)

Goal: the 18 tables of the thesis's Appendix A ("Ranked connectome metric tables") recomputed on the current data, with
the same statistics and layout, ready for the integrator. Option C, approved by the user on 10 Nov.

## 0. What the original tables are (found, and reproduced)
- 18 tables: for each of three edge classes, A whole connectome (9 measures: Nodal-eff, Strength, FA, MD, RD, AxD,
  Coupling, Exc-burden, Exc-strength), B short/long-range tracts (8: SR/LR x FA, MD, RD, AxD), C short/long-range EDR
  exceptions (8: SRexc/LRexc x FA, MD, RD, AxD), a ranked matrix (10 networks x measures + Top-3 count) and a
  'Significant signals' list (first 10 rows), each for CN-AD, CN-MCI and MCI-AD. Thesis Tables 13-30 (docx tables 14-31);
  the same 18 are Supplementary Tables S5-S22.
- Code path: statistics files of the published tree (/data/derivatives/qc/analysis_cohort; section 19 by
  connectome_analysis/analysis_network.py; B/C by hcp_analysis/build_range_restricted_networks.py), read by
  connectome_dashboard_core/network_ranked.py::_build, rendered by the web page (apps/connectome_web
  LrSrAnalysisPage.tsx RankedGroupBlock + api.ts formatNumber).
- Reproduction (repro_original.py, repro_stats_layer.py): 1,379 of 1,380 cells exact (text and yellow) in all three copies
  (it5 reviewed thesis, 25 Oct thesis, S5-S22 supplement), and the statistics files regenerate exactly (max |diff| 0) from
  their subject-level files. It needs the reader as it was in late August: (L2) the two exception columns joined regions to
  networks on the node file's region NAMES, which were shifted for matrix rows >= 35 (fixed later: join on the matrix
  index), and, for Table 13 only, (L1) arrows from group means instead of the sign of delta. Unreproducible: Table 13's
  brainstem Top-3 count is blank in all copies (the rule gives 0). Also found: the page counts a not-estimated cell
  (dorsal-attention coupling, '#null') as top-3 (JavaScript null <= 3), so dorsal attention's Top-3 count is 1 too high in
  Tables 13-15.

## 1. Inputs (current)
- Connectomes: recipe v4, ACT 10M, chain `act10m_r2` (700 sessions on the signed recipe; 154 analysed regions).
- Whole-connectome values (Group A, label-free): the chain's frozen tree `act10m_r2/analysis_tree/19_network_analysis/
  functional/network_{graph,microstructure,coupling}_subject.csv` (same code as the original; their stored stats are on
  enrolment groups and are not used; the stats layer reproduces them exactly from these files, checked).
- Labels-at-scan tree `act10m_r2/phase1to5_dxscan/scan/scratch_tree`: stage 17 (exceptions; SR/LR thresholds from the
  324 CN at the scan: SR <= 46.65 mm, LR > 85.06 mm, MNI centre distance) and the B/C subject files
  (network_range_restricted_subject.csv, network_exception_measures_subject.csv; the unchanged builder). Its stored B/C
  stats (pooled 656) regenerate exactly from these files (checked). Section-19 stats are not in it; they are not needed
  as stage outputs (the subject values are label-free and the statistics are computed by this task), so NO stage is
  rebuilt. Nothing is written into frozen or existing folders.
- Labels: ADNI diagnosis at the scan (Phase 1 scan covariates.csv; identical to the scratch tree's master for all 656).

## 2. Choices (defaults proposed; each named)
1. **Sample**: primary = ADNI-3, labels at scan, passing QC: **589 = CN 316 / MCI 176 / AD 97** (the revised results'
   primary sample). The original used the pooled sample (530, all phases, enrolment groups). Pooled 656 = 324/186/146 is
   computed too and saved (CSV/JSON), recommended NOT for the thesis (one sentence in the report): pooling adds 53 ADNI-2
   sessions (48 of them AD) and 14 ADNI-4 sessions, i.e. the protocol confound the revision removed from the primary sample.
2. **Networks: 9.** The brainstem's 12 regions are not among the 154 analysed regions (rows zero in every recipe v4
   matrix), so the brainstem row is dropped from every table (alternative: keep it as a row of '—'). Its zero rows are
   removed before any statistic (otherwise its constant zero strength/degree would enter BH as NaN p values).
3. **Statistics identical**: Cliff's delta (first vs second group), two-sided Brunner-Munzel, unadjusted (as the original;
   main-text Tables 1-3 and Figure 4 are adjusted for age, sex and education; the size of the difference is in section 5).
   BH-FDR families exactly as the original code and the manuscript: whole-connectome measures (Nodal-eff ... Coupling) over
   the three contrasts of each network x measure; Exc-burden, Exc-strength and Groups B, C over the networks of each
   measure within a contrast (now 9). Rule '>= 5 per group' for B, C and the exception columns (else '—'). The functions
   are the original ones, imported (appx_stats.py).
4. **Rank** within each measure by |delta| of the contrast (1 = largest), over the 9 networks; ties keep network order.
5. **Direction** from the sign of delta (↓ = lower in the second group), for every table (Table 13 used means).
6. **Exception columns of Group A**: LR exceptions only, as the original. Exception = an edge whose SIFT2 weight exceeds
   mean + 3 SD of the participant's own edges in the same adaptive distance bin (>= 120 edges; label-free). Exc-burden =
   LR exceptions / LR edges, summed over the network's regions (an edge counts at both ends); Exc-strength = mean weight
   of those exceptions (count-weighted over regions). Regions joined to networks by matrix index (corrected; the original
   was shifted, see 0).
7. **Coupling** = within-network Spearman rho between regional strength and regional mean MD across the network's regions,
   per participant (>= 5 regions with both values); computed identically (section-19 code, recipe v4 tree). Dorsal
   attention has 4 regions: not estimable, shown as '—' (was '#null ↑ ns q=—').
8. **Display** as the original (cell = '#rank arrow stars q=', q 3 decimals >= 0.001 else 1-digit exponent, *** < .001,
   ** < .01, * < .05, ns; yellow = rank <= 3; Top-3 count over the shown columns), with one fix: a not-estimated cell is
   '—' and is not counted.
9. **Columns**: A 9 as original; B and C the 8 diffusion columns as in the current thesis. SR/LR strength and degree are
   computed and kept in the CSVs (shown = false), not rendered. The thesis note that they were removed 'because they do
   not hold when the reconstruction route is controlled' no longer applies (one route) and is not repeated.
10. **Significant signals**: cells with q < 0.05 among the shown columns, by |delta| descending, first 10 (as the thesis);
    the caption says 'the 10 largest of N'; fewer than 10 -> all; none -> the original's sentence.
11. **Captions**: '(primary sample; CN–AD; CN 316, AD 97; ...)' with n per group and the exception-cell n ranges, the BH
    family, the direction legend in every matrix caption (Table 13 lacked it), en dash in contrast labels; no revision
    notes. The A.3/A.5 'Note: ... removed ...' paragraphs are replaced by the section texts of texts.json.
12. **Numbers**: CSVs parsed with float_precision='round_trip' (pandas' default parser is 1 ULP off at times, which moved
    coupling deltas by up to 5e-4 in the original data through tie handling).

## 3. Outputs (new folders only)
- Code: tools/thesis_appendixA/ (this plan, appx_common.py, appx_stats.py, legacy_reader.py, repro_*.py, build_appendixA.py).
- Results: /data/derivatives/recipe_v4/chains/act10m_r2/iteration5_latest/appendixA/: one CSV per table (network,
  measure, rank, direction, stars, q, estimate, n per group, top3 flag), tables.json (title, caption, column order, n's,
  style: header fill E8F1F4 bold, top-3 cells FFFF00 bold, network column bold, top-3 signal rows yellow, font sizes as
  the thesis), stats files, captions + intro text, pooled set in pooled/, reproduction in reproduction_original/.

## 4. Checks
- Input checks above; cross-check of every FA/MD/RD/AxD cell of A, B, C against Phase 1's own engine, condition
  'C1 ADNI-3' (unadjusted, same families): delta, p, q must agree.
- An independent agent recomputes one full table and spot checks in every other table with its own code.

## 5. Critique of v1 (one fresh agent, 10 Nov ~14:45 IST) and what changed (v2)
| # | Critic's point | Severity | Response in v2 |
|---|---|---|---|
| 1 | Unadjusted statistics differ from the main text (Tables 1-3, Figure 4 are adjusted for age, sex, education): 44 of 540 diffusion cells have q < .05 only unadjusted, none the other way; mean abs delta 0.27 vs 0.24; FA CN-MCI 3 networks vs 1 in Table 1 | blocker | Kept unadjusted (identical statistics, option C; the coordinator asked to state the difference): the appendix intro says so with these numbers and lists the two leading cells that differ from Table 3. The adjusted set (Phase 1's adjust(), condition C2) is built too (`primary_adjusted/`, equal to Phase 1 C2 to 1e-16; every first row then equals Table 3's leading cell, except whole-connectome MCI-AD where nodal efficiency, not in Table 3, comes first). Decision for the user. |
| 2 | The frozen section-19 subject files carry the enrolment 'group'; a stray label would grow the 3-contrast BH family | blocker | The file's 'group' is dropped; labels only from Phase 1 scan covariates.csv; every input asserted to hold exactly 316/176/97; node file filtered to the sample; labels exactly {CN, MCI, AD}. |
| 3 | BH families correct but undeclared | should-fix | Stated in every matrix caption and in the intro. |
| 4 | n per group | should-fix | Captions give n per group of the contrast and the exception-cell ranges (Exc-strength 291-316 / 161-176 / 89-97; C 271-316 / 138-176 / 79-97); every CSV row has n per group. |
| 5 | Hiding SR/LR strength and degree has no current reason | should-fix | Kept the thesis's 8 columns with a reason that is true now (the four diffusion measures of the main text); strength/degree are in the CSVs (shown = false). Signals lists use the shown columns (under the page's rule, B MCI-AD would gain 2 strength/degree rows). Decision for the user. |
| 6 | Integrator needs (A1-A18 numbering, main-text sentences citing Appendix A, red text, refs [36-38], ledger, sha256) | should-fix | texts.json: Findings intro, C03-C05 neutral text with optional new values, the Discussion's exception burden/strength count on the primary sample (36 of 108), front-matter note, Methods definitions citing [37, 38], both numberings, numbers ledger; input and code sha256 in tables.json. |
| 7 | Lengths are region-centre distances, not tract lengths | should-fix | A.3 text says so (<= 46.7 / > 85.1 mm, quartiles of the 324 CN at the scan); group labels kept from the template, as in Table 3. |
| 8 | Minor: empty-signals sentence, two meanings of '—', delta = 0 arrow, Top-3 count bold, tolerance | minor | No signals table is empty; '—' occurs only for dorsal-attention coupling (legend in the caption when present); delta = 0 prints '=' (does not occur); style block in tables.json; Phase 1 cross-check agrees to 4e-16. |

## 6. Checks done
- Original reproduced (1,379 / 1,380 cells, three documents); statistics layer reproduced (max |diff| 0).
- Current inputs: the frozen tree's section-19 stats regenerate from its subject files; the scratch tree's B/C and
  group-D stats regenerate from its files; the verbatim copies (exception aggregation, group D) reproduce the originals.
- Every FA/MD/RD/AxD cell of A, B, C equals Phase 1's own engine (C1 primary, C0q pooled, C2 adjusted) to < 1e-15.
- Independent checker (second fresh agent, own code): Table 15 (A MCI-AD) in full and every shown cell of the other 8
  matrices, signal counts and first rows of all 9 signals tables: all deltas, p, q, n, directions, stars match (max
  difference 1.7e-16); only differences are 4 ranks and 1 row order at exact |delta| ties, which the reader breaks by row
  order (the original rule; no tie touches a top-3 cell). Signals CSV column top3 renamed yellow_row after its note.
