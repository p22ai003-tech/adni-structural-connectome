"""W2 specs: write SPEC_<ID>.json (every rule, seed, count, path, and the sha256 of the frozen code), and freeze.

  it6_spec.py json A3|A4      write the JSON (refused once the ID is frozen)
  it6_spec.py freeze A3|A4    append '<ID> <UTC time> sha256(md) sha256(json)' to tools/iteration6/FREEZE_it6.md
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import it6_common as C  # noqa: E402

COMMON = dict(
    labels="ADNI diagnosis at the scan: /data/derivatives/recipe_v4/cohort/dx_at_scan/dx_at_scan.csv",
    primary_sample="ADNI-3 after Phase 1 quality control, CN/MCI/AD at the scan; expected CN 316, MCI 176, AD 97",
    pooled_sample="all ADNI phases in the analysis cohort, CN/MCI/AD at the scan; expected CN 324, MCI 186, AD 146",
    adjustment="age, sex, education (Phase 1's C2: value ~ group + covariates, covariate part subtracted)",
    design="across-site (as the paper); A4 adds a within-site column",
    post_hoc=True,
    engine_seeds=dict(phase1=20261024, phase2=20261025, phase3=20261025),
    bootstrap_B=2000, phase3_splits_R=500,
    cpu_env=dict(NPY_DISABLE_CPU_FEATURES="AVX512F AVX512CD AVX512_KNL AVX512_KNM AVX512_SKX AVX512_CLX AVX512_CNL AVX512_ICL",
                 OPENBLAS_CORETYPE="ZEN", BLAS_threads=1),
    labels_at_scan_run=str(C.SCAN),
)
CODE = {
    "A3": ["iteration6/A3/it6_common.py", "iteration6/A3/a3_labels.py", "iteration6/A3/a3_ruler.py", "iteration6/A3/a3_root.sh",
           "iteration6/A3/a3_real.sh", "iteration6/A3/a3_analysis.py", "iteration6/A4/tost_lib.py", "iteration6/A4/a4_tost.py",
           *[f"iteration6/A3/p15/{f}" for f in ("it6_run.py", "p15_guard.py", "p15_tree.py", "p1_covariates.py", "p1_features.py",
                                                  "p1_audit.py", "p1_engine.py", "p1_merge.py", "p1_tables_figs.py", "p2_edges.py",
                                                  "p2_engine.py", "p2_tables_figs.py", "p3_engine.py", "p3_tables_figs.py")]],
    "A4": ["iteration6/A3/it6_common.py", "iteration6/A3/p15/it6_run.py", "iteration6/A3/p15/p15_guard.py", "iteration6/A3/p15/p1_engine.py",
           "iteration6/A3/p15/p2_engine.py", "iteration6/A4/tost_lib.py", "iteration6/A4/a4_tost.py", "iteration6/A4/a4_real.sh"],
}
RECORD_ONLY = ["iit_chain.py", "chain_lib.sh", "rebuild/build_tree.sh", "/home/ec2-user/exp/sc_cohort_settings.py",
               "iteration6/A3/a3_results.py", "iteration6/A4/a4_results.py", "iteration6/A3/p15/it6_hooktest.py",
               "iteration6/A3/p15/it6_a4_rehearsal.py", "iteration6/A3/it6_spec.py"]

A3 = dict(
    id="A3", title="Ruler-consistent AAL3 re-analysis (length along the streamlines)", spec_md="SPEC_A3.md", **COMMON,
    rulers=dict(
        MNI=dict(measure="mni_distance", source=str(C.SCAN), boundaries_mm=[46.65212815, 85.05919601], note="the paper; read only"),
        PP=dict(measure="per_person", root="act10m_r2_it6_pp", note="each participant's own mean streamline length"),
        CTRL=dict(measure="control_median_act", root="act10m_r2_it6_ctrl", ruler_file=str(C.RULER_FILE["act10m_r2_it6_ctrl"]),
                  reference_controls="CN at the scan, ADNI-3, Phase 1 QC passed (qc_fail 0, in_cohort 1); expected 316",
                  function="iit_chain.control_median_edges on the raw act10m_r2 matrices", min_share=0.5)),
    roots=dict(
        parent=str(C.CHAINS), real=["act10m_r2_it6_pp", "act10m_r2_it6_ctrl"], rehearsal=["act10m_r2_it6_pp_reh", "act10m_r2_it6_ctrl_reh"],
        inputs=dict(aal=str(C.INPUTS / "aal"), dkt=str(C.INPUTS / "dkt")),
        settings=dict(SC_DENSITY_FLOOR="none", SC_SMC="hold_out", IIT_PRIMARY_SAMPLE="adni3", SC_N_NODES=154, IIT_R4_FIELD="wm_dice",
                      IIT_R4_MIN=0, IIT_FASTSURFER=C.FASTSURFER, SC_LABELS="real (rehearsal: shuffled)", SC_LABEL_SEED_rehearsal=C.SEED_REHEARSAL),
        steps=["iit_chain.py init", "exclusions", "rebuild/build_tree.sh (35 stages)", "p15_tree.py <root> scan (stages 17/19/20 on labels at the scan)",
               "Phase 1: p1_covariates, p1_features, p1_audit, p1_engine C0 C0q C1-C11 (B 2000), p1_merge, p1_tables",
               "Phase 2: p2_edges, p2_engine P0 P2 P10 P11 (B 2000), p2_tables", "Phase 3: p3_engine (R 500), p3_tables"],
        draws_saved=True),
    rehearsal=dict(labels="chain permutation of the 671-participant master cohort, seed 20261118; diagnosis at the scan moved with the same donor map",
                   labels_file=str(C.DX_SHUFFLED), ruler_file=str(C.RULER_FILE["act10m_r2_it6_ctrl_reh"]), output=str(C.OUT["A3"] / "tables_rehearsal")),
    boundaries="short <= CN Q1, long > CN Q3 of pooled upper-triangle lengths of CN-present edges (stage 17), per ruler",
    phase2_bins="ten bins at the deciles of the ruler's CN edge lengths",
    exceptions="SIFT2 > mean + 3 SD within <= 30 adaptive equal-count bins (>= 120 edges) of the ruler's length, per participant",
    core="edges exceptional in more than half of the pooled labelled cohort (Phase 3 P0)",
    reclassification=dict(present="count > 0 and SIFT2 > 0 (len and fd finite in Phase 2's edge cache), first 154 nodes",
                          mni_long_boundary_mm=85.05919601, min_count_sensitivity=5,
                          group_test="per-participant share, C2 adjustment, Cliff's delta + Brunner-Munzel, BH over the three contrasts",
                          read_quantities_pp=["mni_short_pp_long", "mni_long_pp_short", "jaccard_sr_mni_pp", "jaccard_lr_mni_pp"],
                          read_quantities_ctrl=["ctrl_no_length_share"]),
    outputs=dict(real=str(C.OUT["A3"] / "tables_real"), tables=["a3_short_long.csv", "a3_slopes.csv", "a3_slopes_compare.csv", "a3_core.csv",
                 "a3_core_overlap.csv", "a3_core_mni_classes.csv", "a3_reclass_participant_summary.csv", "a3_reclass_group_tests.csv",
                 "a3_reclass_crosstab.csv", "a3_ruler_coverage.json", "a3_meta.json"], tost=["a4_tost_pp/", "a4_tost_ctrl/"]),
    reading_rules=dict(
        RR1="all-edge short-minus-long (Phase 2 P2 quartiles): 95% CI category per contrast (short larger: lo > 0; long larger: hi < 0; "
            "neither); 'does not depend on the ruler' only if all three are 'neither' as under MNI; else name contrast and direction",
        RR2="exception edges (Phase 1 C2 EX): same categories, per contrast same as / different from MNI",
        RR3="slopes I_delta per region: cells with permutation p < 0.05 (sign) and BH q < 0.05 over 12; 'unchanged' only if both sets with "
            "signs equal MNI's; else list gained / lost; mixed model reported, not read",
        RR4="core: Jaccard / Dice reported, no threshold; coverage C2: 'unchanged' only if the contrasts with q < 0.05 are "
            "the same as under MNI and, for those, the sign of delta is the same; held-out CN and density-adjusted reported, not read",
        RR5="reclassification descriptive; group dependence read from the listed quantities: a contrast with BH q < 0.05 = 'class membership "
            "differs between these groups' for that quantity",
        RR6="no statement on which ruler is right; wording names the ruler; rehearsal results never quoted"),
    tost="A4's rules (tost_lib.py): 90% percentile interval, bound = max |limit|, TOST strict inside +-0.05",
)

A4 = dict(
    id="A4", title="TOST equivalence of the short-minus-long difference; equivalence bounds of the slopes", spec_md="SPEC_A4.md", **COMMON,
    source=dict(inputs_copied={"phase1": ["covariates.csv", "qc.csv", "features_published.csv", "features_qc.csv", "features_consistent_edges_qc.csv"],
                               "phase2": ["edges_uniform_v3.npz"]},
                tree=str(C.SCAN / "scratch_tree"), chain_root=str(C.CH),
                phase2_conditions=["P0", "P2", "P2site"], phase1_conditions=["C0", "C1", "C2", "C3", "C4", "C5", "C6", "C7", "C8", "C2site"],
                reproduction_check=dict(folder=str(C.OUT["A4"] / "recompute_check95"), result="24 of 24 result files byte-identical (18 Nov, before the freeze)",
                                        repeated_in_frozen_run=True)),
    canonical_rows=dict(all_edges={"C0": "Phase 2 P0 quartiles", "C2": "Phase 2 P2 quartiles (Table 3)", "C1,C3-C8": "Phase 1 draw"},
                        exception_edges="Phase 1 draw, C0-C8", secondary=["Phase 1 draw of C0 and C2 all edges", "P2 terciles, quintiles, fixed 70/140 mm",
                                                                           "slopes of P0 and P2site"],
                        within_site=["P2site", "C2site"]),
    within_site="site = first three digits of the ADNI identifier, fixed effects added to the C2 covariate adjustment, reference = largest site",
    interval90="5th and 95th percentiles of the 2,000 draws (numpy linear; nan-aware for I_delta)",
    tost=dict(margin=0.05, rule="90% interval strictly inside (-0.05, +0.05)", alpha=0.05,
              margin_justification="about a third of 0.147, the conventional upper limit of a negligible |delta| (Romano et al. 2006); post hoc"),
    bound="max(|lower 90% limit|, |upper 90% limit|)",
    signed_check="cell e = +delta (FA), -delta (MD, RD, AxD); mean over cells short minus long; same draws",
    slopes=dict(statistics=["I_delta (rank-based, per doubling)", "I (mean-based)"], regions=["Whole brain", "Limbic"], margin=None),
    reading_rules=dict(
        R1="row equivalent within +-0.05 if its 90% interval lies inside (-0.05, +0.05); otherwise 'equivalence at +-0.05 is not shown'; bound for every row",
        R2="'equivalent in all three contrasts' only if all three pass (intersection-union, no multiplicity correction); joint bound = largest of three",
        R3="primary statement from the canonical rows; disagreements of Phase 1's own C0/C2 all-edge draws on R1 are reported",
        R4="slopes: bound only, no pass/fail",
        R5="signed check: rows where signed and absolute versions differ on R1 listed; main wording unchanged",
        R6="within-site column reported beside the across-site rows; primary wording from the across-site rows",
        R7="limits stated: |delta| bias near zero; cell-level masking not addressed"),
    outputs=dict(recompute=str(C.OUT["A4"] / "recompute_run"), tables=str(C.OUT["A4"] / "tables_run")),
)


def write_json(ident: str) -> None:
    if C.frozen(ident):
        raise SystemExit(f"{ident} is frozen; the JSON is not rewritten")
    spec = dict(A3=A3, A4=A4)[ident]
    spec = dict(spec, code_sha256={f: C.sha256(C.T / f) for f in CODE[ident]},
                recorded_not_gated_sha256={f: C.sha256(Path(f) if f.startswith("/") else C.T / f) for f in RECORD_ONLY},
                written_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
    md, js = C.spec_files(ident)
    js.write_text(json.dumps(spec, indent=1) + "\n")
    print(f"wrote {js}")


def freeze(ident: str) -> None:
    md, js = C.spec_files(ident)
    if C.frozen(ident):
        raise SystemExit(f"{ident} is already frozen")
    spec = json.loads(js.read_text())
    stale = [f for f, h in spec["code_sha256"].items() if C.sha256(C.T / f) != h]
    if stale:
        raise SystemExit(f"code changed since the JSON was written: {stale}; run 'json {ident}' first")
    line = f"{ident} {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} {C.sha256(md)} {C.sha256(js)}"
    with open(C.FREEZE, "a") as f:
        f.write(line + "\n")
    C.gate(ident)
    print(line)


if __name__ == "__main__":
    if len(sys.argv) != 3 or sys.argv[1] not in ("json", "freeze") or sys.argv[2] not in ("A3", "A4"):
        raise SystemExit(__doc__)
    (write_json if sys.argv[1] == "json" else freeze)(sys.argv[2])
