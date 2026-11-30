# Cerebral Cortex revision: uniformly rebuilt connectomes and the revision analyses

Code for the revision of the ADNI structural-connectome manuscript (October 2026). The structural connectomes were
rebuilt from the diffusion images of all 530 sessions with one pipeline, and every revision analysis was run on them.

This folder holds **code and output-free notebooks only**. ADNI data, derived matrices, participant-level results, the
participant exclusion list and the manuscript, thesis and report documents are not in the repository (ADNI Data Use
Agreement; the repository's policy of keeping thesis and manuscript documents out). The scripts run from
`docs/iit_dipanjan/tools/` on the analysis machine (that folder is excluded from git); this folder mirrors them, so paths
in the scripts are those of the analysis machine (`/data/derivatives/...`, `/home/ec2-user/exp/...`).

## Layout

| Folder | What it does |
|---|---|
| `tools/rebuild/` | The uniform rebuild. `rb2_subject.py --from-dwi` (one participant): N4, dhollander WM response, single-shell CSD (lmax 8), DTI, 3M iFOD2 streamlines (dynamic seeding, 0.06, 45°, 10–250 mm), SIFT2, tensor sampling along streamlines, AAL3 by FMRIB58→FA SyN registration, assignment within 2 mm, nine matrices; `rb_dk.py` adds the DKT76 parcellation from the same streamlines. `rb3_run_auto.sh` drives all participants. `build_tree.sh` runs the full analysis pipeline (35 stages, ML included) on the connectomes that pass rebuild quality control; `refresh_all.sh` re-runs Phases 1–3 and the notebooks. `rb_act_subject.py` / `rb_act_run.sh`: the ACT re-tracking check (45 participants). `README_rebuild.md`: the rebuild log (participant identifiers replaced by letters). |
| `tools/phase1/` | Confound control: covariates, network features, data audit and quality control (rules R0–R4), 13 conditions (pooled, ADNI-3/4, covariate adjustment, vendor ComBat, propensity matching, atrophy and lesion adjustment, consistent edges, amyloid groups, Siemens only, processing route), tables and verdicts against the earlier estimates. |
| `tools/phase2/` | Length test: edge cache, effect against edge length in ten bins, rank-based slope per doubling of length with bootstrap and permutation, mixed model, alternative short/long boundaries. |
| `tools/phase3/` | Exception-core null models: controls-only core (500 splits), split-half stability, 2.5/3.5 SD thresholds, strength- and length-matched non-core edges, coverage adjusted for total connectivity. Edge weight selectable (`IIT_P3_WEIGHT`). |
| `tools/phase4/` | Incremental prediction: ADNIMERGE2 scores within 180 days of the scan, four feature families, nested ridge models with 20 × 5-fold paired cross-validation, bootstrap intervals, Freedman–Lane permutation, within-diagnosis analyses. |
| `tools/phase5/` | Robustness: DKT network labels by voxel overlap (`p5_dkt_map.py`), Phase 1 features for any parcellation or edge weight (`p5_features.py`, validated against the pipeline to 1e-9), `run_phase5.sh` (DKT, streamline-count and FA weights), `run_cap245.sh` (edges at the 250-mm tracking limit removed), `p5_act.py` (ACT against unconstrained tracking). |
| `tools/phase6/` | Manuscript figures (300 dpi). |
| `tools/phase7/` | `p7_numbers.py`: every number the revised manuscript quotes, from the phase outputs. |
| `tools/iit_chain.py`, `sc_cohort_settings.py` (repository root) | One root variable (`IIT_ROOT`) and one set of settings per chain: density floor, SMC handling, primary sample, length measure, nodes analysed, label hiding. Unset, every script resolves today's paths and settings. Launchers refuse connectomes whose recorded recipe hash differs from the signed recipe, and builders refuse to overwrite a Word file. |
| `tools/narrative_guard.py` | A document builder stops when computed numbers contradict a fixed sentence such as "no crossover" or "at every stage". |
| `tools/run_chain.sh`, `tools/chain_lib.sh`, `tools/test_chain_guards.py` | The whole chain under one root with a ledger of every stage's result; helpers; tests of the guards on invented tables. |
| `notebooks/` | Phase 1–3 notebooks (outputs removed; built by `build_phase*_notebook.py`, kernel with the packages below). |

`tools/docx2txt.py` extracts Word text with insertions and deletions marked. Fix in the pipeline that came with this work:
`hcp_analysis/build_range_restricted_networks.py` no longer stops when a measure is constant in every group.

## Order

1. `tools/rebuild/rb3_run_auto.sh` (all participants), then `tools/rebuild/build_tree.sh` (analysis tree, 35 stages).
2. `tools/rebuild/refresh_all.sh full` (Phases 1–3 and notebooks), `tools/phase4/p4_data.py`, `p4_engine.py 500 20`,
   `p4_tables_figs.py`; `tools/phase5/run_phase5.sh`, `p5_tables_figs.py`, `run_cap245.sh`; `tools/phase6/p6_figures.py`;
   `tools/phase7/p7_numbers.py`.

Environment: Python 3.12 with numpy, pandas, scipy, scikit-learn, statsmodels, neuroCombat, pyreadr, nbformat, matplotlib
and python-docx; the pipeline environment (`.venv_connectome_app`, with nibabel) for the rebuild, the DKT mapping and the
figures; MRtrix3, FSL and ANTs for the rebuild.

## Recipe v4 (November 2026): the connectomes of iteration 4

Iteration 4 of the revision re-processed every session from the raw diffusion DICOMs with one recipe that was fixed and
signed before any result was looked at (`recipe_v4_record/RECIPE.md`). `recipe_v4_record/SIGNED_RECIPE.json` holds the
SHA-256 of the recipe text and of the four run scripts; the committed `tools/recipe_v4/rv4_subject.py`, `rv4_cohort.sh`,
`rv4_t1_ingest.py` and `rv4_clone_start.sh` are those exact files (hashes checked at commit time).

| Step | Script |
|---|---|
| One session, DICOM to connectome: dcm2niix; GE in-plane interpolation undone; dwidenoise; mrdegibbs; Synb0-DisCo + topup from the same-visit T1; eddy with outlier replacement; N4; single-tissue CSD (b = 1000, lmax 8); FastSurfer on the same-visit T1; 5TT; T1 to b = 0 (ANTs rigid or BBR, better white-matter Dice kept); AAL3 through the T1 (SyN); ACT iFOD2, 10 million streamlines with backtracking and GM–WM-interface cropping; SIFT2; matrices of count, SIFT2 weight, mean length and FA/MD/AD/RD sampled along every streamline; QC file | `tools/recipe_v4/rv4_subject.py` |
| Same-visit T1 ingest (IDA download to the stored T1 form) | `rv4_t1_ingest.py` |
| Cohort driver, and the lanes that spread it over several machines | `rv4_cohort.sh`; `rv4_split.py`, `rv4_resplit.py`, `rv4_lanes.sh`, `rv4_clone_start.sh`, `rv4_clone_lanes.sh`, `rv4_pull.sh`, `rv4_overnight.sh` |
| Matrices to the analysis chain's CSVs, and the DKT76 matrices from the same streamlines (refuses unless it reproduces the run's own matrices) | `rv4_derive.py`, `rv4_derive_all.sh` |
| The same-visit FastSurfer outputs the covariates read | `rv4_fs_view.py` |
| Analysis chains (Phases 1–6 under one root, with a ledger): main, and without the flagged sessions | `rv4_chains.sh act10m` and `rv4_chains.sh act10m_noflag`, run with `RV4_SUFFIX=_r2 IIT_FASTSURFER=<root>/derived/fastsurfer_same_visit` for the final roots; `tools/run_chain.sh` |
| Side-by-side summary of the arms | `rv4_findings.py` |

Not in this folder: the iteration-4 document builders (they contain manuscript, thesis and report text), two
operational scripts with machine details (the finish check of the extra machines and the S3 backup), and the run log
(`FREEZE.md`), which names participants; these stay on the analysis machine and its private backup.

Known points about this code, all recorded in the run log:
- `tools/phase5/run_cap245.sh` removes edges by the edge file's `len`. Under recipe v4 that field is the MNI distance between
  region centres, which never reaches 245 mm, so this repeat removes no edges; the documents report the share of present
  edges whose streamlines average 245 mm or more instead (0.07%).
- The Phase 4 permutation test (`tools/phase4/p4_engine.py`) shuffles the residuals of the connectome features after
  regressing them on the smaller model's predictors and adds them back to the fitted part: the Smith procedure in the
  terms of Winkler et al. (2014, NeuroImage 92: 381–397), not the Freedman–Lane test its docstring names. Results unchanged.
- Propensity matching (condition C4) can pick slightly different neighbours on a different CPU (numerical libraries), and
  Phase 4 takes one of two equally near visits for a few participants' composite scores (the sort is not stable).

## Imaging Neuroscience manuscript (November 2026): the code behind every table and figure

The manuscript's results come from recipe v4 (above) and from a re-run of the analysis chain in which each participant's
group is ADNI's diagnosis at the visit nearest the diffusion scan, not the enrolment group. Everything that produced a
number in the manuscript or its Supplementary Information is in `tools/`, byte for byte as it ran. Two scripts were added
afterwards, because the commands they repeat were not kept: `phase1to5_dxscan/independent_check/act3m/code2/c3_seeds_all.sh`
and `c3_seed_summary.py` (see Known points).

### Running it on another machine

The scripts keep the analysis machine's paths (`/home/ec2-user/exp/docs/iit_dipanjan/tools`, `/data/derivatives/...`, the
tool installations). They are not edited because the signed recipe and the frozen post hoc specifications pin several of
them by SHA-256. `make_portable.py` writes a working copy for your machine instead:

```bash
export IIT_DATA=/your/data            # Images/{dti,mri} (ADNI DICOM), adni_downloads/, derivatives/ (written by the code)
export IIT_PY=/your/analysis/venv/bin/python   IIT_APP_PY=/your/pipeline/venv/bin/python
export MRTRIX_BIN=... FSLDIR=... ANTSPATH=... DCM2NIIX=... SYNB0_DIR=... FASTSURFER_HOME=... FASTSURFER_ENV=... FS_LICENSE=...
python revision/make_portable.py --check     # what each location resolves to
python revision/make_portable.py             # writes docs/iit_dipanjan/tools (the layout the scripts expect); run from there
```

Only path strings change in the copy (in `.py`, `.sh` and `.json` files, the frozen specifications included), plus the
hash checks that would otherwise read the copy's own bytes: the signed-recipe check of `rv4_subject.py`, the code checks of
the frozen A1/A2 and A3/A4 analyses, and the freeze gates of A1-A5, B1 and B2. These now hash the released files.
`PORTABLE.json` in the copy lists every replacement and the SHA-256 of each source and copy.
The copy also receives the first submission's group-level results (`reference/legacy_published/`), which the chain
compares with. The fixed DKT region-to-network map (`reference/fixed_inputs/`) is copied to
`<IIT_DATA>/derivatives/connectomes_uniform_v3/`, where Phase 5 and the builders read it, unless that folder already holds it.

Inputs that are not distributed (ADNI Data Use Agreement), relative to the repository root: `cohort/adnimerge/extracted/
ADNIMERGE2/data/*.rda` (the ADNIMERGE2 R package, version 0.1.4, data folder only) and `cohort/dti.csv`,
`cohort/dti_master.csv` (IDA image-search exports of the diffusion series). Under `IIT_DATA`:
- the ADNI DICOMs (`Images/`) and the same-visit T1 downloads (`adni_downloads/t1_same_visit/`);
- the session lists `derivatives/recipe_v4/lists/t1_choice.csv` (the T1 series of each diffusion session, rule in
  `tools/recipe_v4/lists/build_lists.py`, whose first input, the earlier pipeline's list of sessions with an eddy output,
  was a working file that was not kept) and `lists/cohort_units.csv` (those sessions with a same-visit T1; who is left out
  and why: `recipe_v4_record/RECIPE.md`);
- outputs of the first submission's pipeline on this repository's main code, which recipe v4 reuses where they apply:
  corrected T1s (`derivatives/t1_anat/`, `connectome_pipeline/t1_pipeline.py`; a session without one takes the
  same-visit download through `rv4_t1_ingest.py`) and FastSurfer runs (`derivatives/fastsurfer/`, reused only when they
  read the same T1, otherwise FastSurfer runs again). `derivatives/eddy/` and `derivatives/mif_dwi/` serve only the
  reference arm A and a cross-check of the raw volumes; arm C, the recipe, does not need them. The `act3m` chain's Phase 1
  covariates read `derivatives/fastsurfer/` directly (its own source, as it ran).

Environments: Python 3.12 with numpy 2.2.6, pandas 2.3.3, scipy 1.18.1, scikit-learn 1.9.1, statsmodels 0.15.0,
neuroCombat 0.2.12, pyreadr 0.5.7 (reads ADNIMERGE2's .rda files), matplotlib 3.11.2, python-docx 1.2.0 (analysis); the
pipeline environment adds nibabel. Tools: MRtrix3 3.0.7, FSL 6.0.7.18,
ANTs 2.6.5, FastSurfer 2a94ee93, Synb0-DisCo d813f94 (CPU port), dcm2niix v1.0.20260724.

### Order

| Step | Command (from the working copy) | Writes |
|---|---|---|
| 1. Connectomes | `recipe_v4/rv4_cohort.sh all`; `recipe_v4/rv4_derive_all.sh`; `recipe_v4/rv4_fs_view.py <IIT_DATA>/derivatives/recipe_v4/derived/fastsurfer_same_visit` (links each session to the FastSurfer run the recipe used) | per-session matrices (AAL3 166, DKT 76), the chains' inputs, the same-visit FastSurfer folder |
| 2. Chains (enrolment labels, frozen) | `RV4_SUFFIX=_r2 IIT_FASTSURFER=<IIT_DATA>/derivatives/recipe_v4/derived/fastsurfer_same_visit recipe_v4/rv4_chains.sh act10m`, the same for `act10m_noflag`; `recipe_v4/rv4_chains.sh noact3m`, then `act3m` (the 3-million-streamline subset) | `chains/<root>/analysis_tree`, `phase1`..`phase5` |
| 3. Diagnosis at the scan | `phase1/p1_dx_at_scan.py` (rule in its docstring) | `recipe_v4/cohort/dx_at_scan/` |
| 4. The paper's analysis: Phases 1-5 on labels at the scan | `phase1to5_dxscan/p15_tree.py <root> scan` for `act10m_r2`, `act10m_noflag_r2`, `act3m`; `phase1to5_dxscan/p15_run.py --jobs 20 act10m_r2:scan act10m_noflag_r2:scan`; `phase1to5_dxscan/p15_act3m_run.py act3m:scan` | `chains/<root>/phase1to5_dxscan/scan/` |
| 5. Post hoc analyses (frozen; each refuses changed code or specification) | A1 `iteration6/A1/a1_run.py real`; A2 `iteration6/A2/a2_run.py real`; A4 then A3 `iteration6/A4/a4_real.sh`, `iteration6/A3/a3_real.sh`; A5 `iteration6/A5/a5_engine.py run`; B1 `iteration6/B1/b1_engine.py run`; B2 `iteration6/B2/b2_driver.py run` (white-matter sampling, every session) then `iteration6/B2/b2_analysis.py run` | `chains/act10m_r2/iteration6/<ID>/` |
| 6. Tables and figures | see below | Word documents and figure files |

### Where each table and figure comes from

`S` = `chains/act10m_r2/phase1to5_dxscan/scan`, `I6` = `chains/act10m_r2/iteration6`. Builders write Word documents from
earlier drafts, which are not distributed; the numbers they compute themselves are named in the last column.

| Item | Results | Computed by | Built by (numbers computed in the builder) |
|---|---|---|---|
| Table 1 | `S/phase1` covariates and QC, `S/phase4/p4_data.csv`, `dx_at_scan.csv`; `phase7/numbers.json` | phase1to5_dxscan p1_covariates, p1_audit, p4_data; phase1/p1_dx_at_scan; phase7/p7_numbers | iteration5/it5_ms_text.py, it5_ms_post.py, it5L_ms.py (education, primary-sample rows, p values) |
| Table 2 | `S/phase1/effects_long.csv` (C2) | p1_engine, p1_merge | it5_ms_text.py |
| Table 3 | `S/phase2/tables/cutoffs_uniform_v3.csv` | p2_engine, p2_tables_figs | it5L_ms.py |
| Table 4 (length trends) | `S/phase2/tables/interaction_uniform_v3.csv`; `I6/A3/tables_real/a3_slopes.csv`; `S/phase5/dkt/phase2/results/interaction_uniform_v3_dkt_P2.csv` | p2_engine; A3; Phase 5 DKT run | iteration7/it7_rev4.py (DKT q: Benjamini–Hochberg over the 12 whole-brain DKT slope tests) |
| Table 5 | `S/phase1/effects_long.csv` | p1_engine, p1_merge | it5_ms_text.py |
| Table 6 | `S/phase3/results/core_edges_uniform_v3.csv`, scratch tree stage 17 | p3_engine, p15_tree | it5_ms_text.py (exception frequencies over the 671 participants) |
| Table 7 | `S/phase1/effects_long.csv`, `S/phase3/results/B_controls_only_split_uniform_v3.csv`; `numbers.json` | p1_engine, p3_engine, p7_numbers (group means) | it5_ms_text.py |
| Table 8 | `S/phase4/results/models.csv`, `comparisons.csv`, `S/phase4/tables/scores.csv` | p4_data, p4_engine, p4_tables_figs | it5_ms_text.py, it5_ms_post.py |
| Figures 1-6 | the Phase 1-4 outputs above | as above | iteration5/it5L_p6_figures.py (Figure 5: the exception core and the CN-AD differences; the manuscript shows the top of the panel) |
| S1, S20-S40 | Phase 1-5 outputs of `S` and of the no-flag and 3M roots; recipe QC | the chain | iteration6/it6_supp.py (S20, S21 and S38 are counted in the builder; S36 and S40 recompute core frequencies); S35 shares: it5L_supp_figures.py `dkt_shares()` |
| S2-S19 | `iteration5_latest/appendixA/primary_adjusted/` | thesis_appendixA/ | it6_supp.py |
| S41-S47 | `I6/A1`..`I6/B2` | iteration6/A1..B2; checks in iteration6/checks | iteration6/it6_tabs.py |
| S34 (e) | `S/phase5/dkt/phase2/results/interaction_uniform_v3_dkt_P2.csv` | Phase 5 DKT run | iteration7/it7_rev4.py |
| Figures S1-S8 | Phase 1-4 outputs | as above | iteration6/it6_supp.py (S1, S2), iteration5/it5L_supp_figures.py (S3-S5, S7, S8); S6 is `S/phase4/fig_p4_association.png` |

Known points:
- Five q values of S2-S19 that would print as 0.050 are given with four decimals. `it6_supp.py` takes those digits from
  the thesis draft, which took them from `appendixA/primary_adjusted/stats/19_network_analysis/functional/
  network_{range_restricted,exception_measures}_stats.csv` (the thesis builder is not distributed).
- The bootstrap-seed summary quoted with S36 (`chains/act3m/phase1to5_dxscan/independent_check/outputs2/c3_seed_summary.txt`)
  is written by `phase1to5_dxscan/independent_check/act3m/code2/c3_seeds_all.sh`, which runs every per-seed bootstrap of
  that check and then `c3_seed_summary.py`. Both were added to the release afterwards: `c3_seeds.sh` holds only the check's
  last batch of seeds, and the command that wrote the summary was not kept. From the check's own per-seed results,
  `c3_seed_summary.py` reproduces the summary byte for byte. The seed note of S25 comes from
  `phase1to5_dxscan/independent_check/act10m_r2/code/c4_phase1.py`.
- No document reads Phases 4-5 of the 3-million-streamline root on labels at the scan; the published run stopped after
  Phase 3 (`p15_act3m_run.py --only '^(p1_|p2_|p3_)' act3m:scan`).
- `p15_run.py` pins numpy's and OpenBLAS's CPU kernels to those of the machine that produced the frozen results (AMD Zen 3);
  on other processors a few tied values may differ (two equally near PHC visits in Phase 4, propensity-matched neighbours).
  `p15_act3m_run.py` does not pin, because the 3-million-streamline root ran on AMD Zen 4 with AVX-512. On a Zen 3 machine its
  propensity-matched condition (C4) picks different neighbours, and its other results differ by at most 1e-13. No document
  quotes the 3-million C4 rows.

### Checked from a fresh clone

A fresh clone of this repository was run through `make_portable.py` (default layout) on the machine and programs that
produced the published results. Every output went to a separate data folder, with the inputs linked read only; the
published folders were listed before and after and did not change. "Identical" means byte-identical files.

| Step | Re-run against the published result |
|---|---|
| Diagnosis at the scan (`p1_dx_at_scan.py`) | identical |
| Phases 1-5 on labels at the scan, `act10m_r2` and `act10m_noflag_r2` (`p15_tree.py`, `p15_run.py`, 234 stages) | in each root 505 of 521 files identical; the other 16 differ only in run times and file paths, or by at most 8e-14 in scratch-tree stage 17, which no later file inherits |
| `numbers.json` (`iteration5/run_it5L_docs.sh numbers`) | identical |
| Figures 1-6 and Supplementary Figures S3-S5, S7, S8 (`run_it5L_docs.sh it5L_p6_figures.py`, `it5L_supp_figures.py`) | every image identical; the figure notes differ only in a path. `it5L_supp_figures.py` then stops at S38's shares, whose inputs are not distributed (`reference/fixed_inputs/README.md`) |
| Phases 1-3 of `act3m` (`p15_act3m_run.py`) and its document numbers (`p15_act3m_compare.py`) | every document number and verdict identical; the propensity-matched condition C4 differs and the other results differ by at most 1e-13 (CPU kernels, see above) |
| Bootstrap-seed check of S36 (`c3_seeds_all.sh`) | all 32 per-seed results identical; summary identical (its six lines on the switch-off run need that run, which was not repeated) |
| A1, A2, A3, A4, A5, B1 | every result file identical except one A3 value that differs by 2e-16; A4's recomputation reproduces 240 of 240 values; the run records differ in times, paths and the copy's own code hashes |
| B2 (`b2_analysis.py`, on the published white-matter samples) | identical, or within 3e-16 |
| One session from DICOM to matrices (`rv4_subject.py`, ACT arm, 10 million streamlines) | runs with the signed code, but not bit for bit: ANTs' multithreaded registrations (inside Synb0-DisCo, and T1 to b=0) move by up to 0.02 mm between runs and the tractography follows. On the edges present in both runs the streamline-weight matrix correlates at r = 0.9997; edges present in only one run hold 0.015% of the weight (at most 9 streamlines each); density 0.858 against 0.856 |
| `test_chain_guards.py`; `pytest`; source lock | 88 of 88 (document builders not in the repository skipped); 182 passed, 28 skipped; current |

Not repeated: the cohort's imaging (702 sessions), B2's per-session white-matter sampling (`b2_driver.py`), the rehearsal
runs on shuffled labels, and the document builders, which edit drafts that are not distributed.
