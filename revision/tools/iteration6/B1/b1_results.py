"""Builds RESULTS_B1.md from the B1 outputs (numbers read from the run's CSV / JSON files; reading rules of SPEC_B1.md
section 5 applied mechanically).

    python -I b1_results.py run            -> tools/iteration6/B1/RESULTS_B1.md   (from CH/iteration6/B1/run/)
    python -I b1_results.py dev_shuffled   -> CH/iteration6/B1/dev_shuffled/RESULTS_dev.md
"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd

HERE = Path(__file__).resolve().parent
SPEC = json.load(open(HERE / "SPEC_B1.json"))
WHICH = sys.argv[1] if len(sys.argv) > 1 else "run"
R = Path(SPEC["outputs"]["root"]) / WHICH
OUTF = HERE / "RESULTS_B1.md" if WHICH == "run" else R / "RESULTS_dev.md"
N = pd.read_csv(R / "b1_networks.csv"); F = pd.read_csv(R / "b1_families.csv")
S = pd.read_csv(R / "b1_slopes.csv"); SF = pd.read_csv(R / "b1_slope_families.csv"); NT = json.load(open(R / "notes.json"))
A = SPEC["alpha"]; B = NT["nperm"]
p_ = lambda v: "n/a" if not np.isfinite(v) else (f"{v:.2e}" if v < 1e-3 else f"{v:.3f}")
pp = lambda v: "n/a" if not np.isfinite(v) else (f"< {1 / (B + 1) * 1.0001:.1e}".replace("< ", "≤ ") if v <= 1 / (B + 1) + 1e-15 else f"{v:.4f}")
L = []; w = L.append
w("# B1 — Family-wise error control across the nine networks (Westfall–Young max-T, Freedman–Lane permutation)")
w("")
w(f"Results of the frozen specification tools/iteration6/B1/SPEC_B1.md (sha256 {NT['spec_md_sha256'][:12]}…, frozen "
  f"{NT['frozen_at']}); code b1_engine.py (sha256 {NT['engine_sha256'][:12]}…). Outputs: {R}/. Labels: {NT['labels']}. "
  f"Post hoc analysis. Primary sample (ADNI-3, diagnosis at the scan, after quality control; CN {NT['n']['CN']}, "
  f"MCI {NT['n']['MCI']}, AD {NT['n']['AD']}), adjusted for age, sex and education as Phase 1's C2. {B:,} permutations "
  f"(smallest attainable p = 1/{B + 1:,}). Run time {NT['seconds_total']} s on {NT['workers']} processes.")
w("")
w("Families. The paper's BH family for whole-brain measures is the three pairwise contrasts of one network and measure (no "
  "correction across networks). Here each measure x contrast is a family of nine networks: FWER by Westfall–Young step-down "
  "max-T on |Brunner–Munzel statistic| (n is equal in all nine networks); BH and BY over the nine networks; BY over the "
  "paper's family. Counts are networks with p (q) < 0.05.")
w("")
w("## 1. Whole-brain families: network counts")
w("")
w("Source: b1_families.csv (columns paper_bh, bh_9, by_9, by_paper, fwer_primary, fwer_maxT_singlestep, fwer_minP_stepdown, "
  "uncorrected, paper_networks_losing_fwer).")
w("")
w("| Measure | Contrast | Paper BH (3 contrasts) | BY (3 contrasts) | BH (9 networks) | BY (9 networks) | FWER step-down max-T | FWER single-step | FWER step-down min-P | Uncorrected p < 0.05 | Paper-significant, not FWER |")
w("|---|---|---|---|---|---|---|---|---|---|---|")
for r in F.itertuples():
    lose = r.paper_networks_losing_fwer if isinstance(r.paper_networks_losing_fwer, str) and r.paper_networks_losing_fwer else "—"
    w(f"| {r.measure} | {r.contrast} | {r.paper_bh} | {r.by_paper} | {r.bh_9} | {r.by_9} | {r.fwer_primary} | {r.fwer_maxT_singlestep} | "
      f"{r.fwer_minP_stepdown} | {r.uncorrected} | {lose} |")
w("")
w("## 2. Whole-brain families: every network")
w("")
w("Source: b1_networks.csv (delta, bm_stat, p, q_paper_bh, q_bh_9networks, q_by_9networks, q_by_paper, p_perm_unadjusted, "
  "p_fwer_maxT_stepdown, p_fwer_maxT_singlestep, p_fwer_minP_stepdown). Negative delta = higher in the later group.")
w("")
w("| Measure | Contrast | Network | δ | BM p | Paper q | BH9 q | BY9 q | Perm. p | FWER p (step-down max-T) | FWER p (single-step) |")
w("|---|---|---|---|---|---|---|---|---|---|---|")
for r in N.itertuples():
    w(f"| {r.measure} | {r.contrast} | {r.network} | {r.delta:+.3f} | {p_(r.p)} | {p_(r.q_paper_bh)} | {p_(r.q_bh_9networks)} | "
      f"{p_(r.q_by_9networks)} | {pp(r.p_perm_unadjusted)} | {pp(r.p_fwer_maxT_stepdown)} | {pp(r.p_fwer_maxT_singlestep)} |")
w("")
w("## 3. Length-slope families (per region, 12 tests: four measures in three contrasts)")
w("")
w("Network-level slopes do not exist (Phase 2 computes slopes for the whole brain and the limbic region only); the families "
  "are the paper's. I_delta = change in signed δ per doubling of length (positive = larger effect on longer connections). "
  "Phase 2 p: its 2,000 label permutations; paper q = BH over the 12 tests of the region on Phase 2's p. Perm. p: the "
  "Freedman–Lane complete-null permutation here; FWER: Westfall–Young step-down min-P. Source: b1_slopes.csv, b1_slope_families.csv.")
w("")
w("| Region | Measure | Contrast | I_delta | Phase 2 p | Paper q (BH 12) | BY 12 | Perm. p | FWER p (step-down) | FWER p (single-step) |")
w("|---|---|---|---|---|---|---|---|---|---|")
for r in S.itertuples():
    w(f"| {r.region} | {r.measure} | {r.contrast} | {r.I_delta:+.3f} | {p_(r.p_phase2)} | {p_(r.q_paper_bh_12)} | {p_(r.q_by_12)} | "
      f"{pp(r.p_perm_fl_unadjusted)} | {pp(r.p_fwer_minP_stepdown)} | {pp(r.p_fwer_minP_singlestep)} |")
w("")
w("| Region | Tests | Phase 2 p < 0.05 | Paper BH q < 0.05 | BY q < 0.05 | Perm. p < 0.05 | FWER step-down < 0.05 | FWER single-step < 0.05 |")
w("|---|---|---|---|---|---|---|---|")
for r in SF.itertuples():
    w(f"| {r.region} | {r.tests} | {r.uncorrected_phase2} | {r.paper_bh_12} | {r.by_12} | {r.uncorrected_fl} | {r.fwer_minP_stepdown} | {r.fwer_minP_singlestep} |")
w("")
w("## 4. Reading rules (SPEC_B1.md section 5) applied")
w("")
same = F[F.fwer_primary == F.paper_bh]; diff = F[F.fwer_primary != F.paper_bh]
w(f"- R1: in {len(same)} of 12 whole-brain families the FWER count equals the paper's count"
  + (f" ({'; '.join(f'{r.measure} {r.contrast} {r.paper_bh}' for r in same.itertuples())}): unchanged under family-wise control across networks." if len(same) else "."))
for r in diff.itertuples():
    lose = r.paper_networks_losing_fwer if isinstance(r.paper_networks_losing_fwer, str) else ""
    gainn = r.fwer_but_not_paper_bh if isinstance(r.fwer_but_not_paper_bh, str) else ""
    w(f"  - {r.measure} {r.contrast}: {r.fwer_primary} of 9 networks under family-wise control (paper {r.paper_bh})"
      + (f"; losing: {lose}" if lose else "") + (f"; FWER-significant but not paper-significant: {gainn}" if gainn else "") + ".")
for r in SF.itertuples():
    sig = S[(S.region == r.region) & (S.p_fwer_minP_stepdown < A)]
    w(f"- R2 ({r.region}): {r.fwer_minP_stepdown} of {r.tests} slope tests with FWER p < 0.05 (paper BH {r.paper_bh_12}, BY {r.by_12}, "
      f"Phase 2 uncorrected {r.uncorrected_phase2})" + (": " + "; ".join(f"{x.measure} {x.contrast} I_delta {x.I_delta:+.3f}, FWER p {pp(x.p_fwer_minP_stepdown)}"
                                                                         for x in sig.itertuples()) if len(sig) else "") + ".")
fa = S[(S.region == "Whole brain") & (S.measure == "FA") & (S.contrast == "CN-AD")].iloc[0]
w(f"  - Whole-brain FA CN–AD (manuscript: p = 0.030, q = 0.366): FWER p {pp(fa.p_fwer_minP_stepdown)}; new unadjusted permutation p {pp(fa.p_perm_fl_unadjusted)}.")
w("- R3: the paper's q values are those of Phase 1 / Phase 2 (not recomputed from the new permutation p).")
w("")
OUTF.write_text("\n".join(L) + "\n")
print(f"wrote {OUTF}")
