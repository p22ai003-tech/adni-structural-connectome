"""Builds RESULTS_A5.md from the A5 outputs (every number read from the run's CSV / JSON files; reading rules of SPEC_A5.md
section 5 applied mechanically).

    python -I a5_results.py run            -> tools/iteration6/A5/RESULTS_A5.md   (from CH/iteration6/A5/run/)
    python -I a5_results.py dev_shuffled   -> CH/iteration6/A5/dev_shuffled/RESULTS_dev.md (development check of this script)
"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd

HERE = Path(__file__).resolve().parent
SPEC = json.load(open(HERE / "SPEC_A5.json"))
WHICH = sys.argv[1] if len(sys.argv) > 1 else "run"
R = Path(SPEC["outputs"]["root"]) / WHICH
P4 = Path(SPEC["inputs"]["phase4_dir"])
OUTF = HERE / "RESULTS_A5.md" if WHICH == "run" else R / "RESULTS_dev.md"
M = pd.read_csv(R / "models.csv"); Cp = pd.read_csv(R / "comparisons.csv")
CC = json.load(open(R / "combat_check.json")); NT = json.load(open(R / "notes.json"))
C4 = pd.read_csv(P4 / "results" / "comparisons.csv"); C4 = C4[C4["sample"] == "primary"]
NAMES = {"cdrsb": "CDR sum of boxes", "adas13": "ADAS-Cog 13", "phc_mem": "Memory composite", "phc_exf": "Executive composite",
         "mmse": "MMSE", "faq": "FAQ", "cdr_impaired": "CDR >= 0.5 (AUC)"}
PRIM = SPEC["primary_targets"]; CONT = [t for t, k in SPEC["targets"].items() if k == "reg"]
s3 = lambda v: "n/a" if not np.isfinite(v) else (f"{v:+.3f}" if abs(v) >= 0.0005 else f"{v:+.4f}")
r3 = lambda v: f"{v:.3f}"
pf = lambda v: "n/a" if not np.isfinite(v) else f"{v:.3f}"


def mrow(t, g, mk):
    l, p, m = mk.split("|")
    x = M[(M.target == t) & (M.group == g) & (M.learner == l) & (M.pipeline == p) & (M.model == m)]
    assert len(x) == 1, (t, g, mk, len(x)); return x.iloc[0]


def crow(t, g, a, b):
    x = Cp[(Cp.target == t) & (Cp.group == g) & (Cp.model == a) & (Cp.versus == b)]
    assert len(x) == 1, (t, g, a, b, len(x)); return x.iloc[0]


def gain(r):
    return f"{s3(r['diff'])} [{s3(r.diff_lo)}, {s3(r.diff_hi)}]"


def verdict(r):
    return "above zero" if r.diff_lo > 0 else ("below zero" if r.diff_hi < 0 else "includes zero")


def nstr(t, g="all"):
    n = NT["n"][f"{t}|{g}"]; return f"{sum(n.values())} ({n['CN']} / {n['MCI']} / {n['AD']})" if g == "all" else str(sum(n.values()))


RAW, CMB = "ridge|raw|", "ridge|combat|"
L = []
w = L.append
w("# A5 — Prediction with within-fold vendor harmonisation, a corrected permutation test, a vendor-indicator baseline and Extra Trees")
w("")
w(f"Results of the frozen specification tools/iteration6/A5/SPEC_A5.md (sha256 {NT['spec_md_sha256'][:12]}…, frozen "
  f"{NT['frozen_at']}); code a5_engine.py (sha256 {NT['engine_sha256'][:12]}…). Outputs: {R}/ "
  f"(models.csv, comparisons.csv, combat_check.json, notes.json). Labels: {NT['labels']}. Post hoc analysis.")
w("")
w("Primary sample (ADNI-3, diagnosis at the scan, after quality control), the participants with each score; 5-fold "
  "cross-validation repeated 20 times with Phase 4's folds; gains are paired differences in out-of-sample R² (AUC for "
  "CDR >= 0.5) with 95% intervals from 2,000 participant resamples — the same resamples as the Phase 4 interval of the same "
  "comparison. 'Phase 4' columns = the pipeline without harmonisation (identical to Table 7); 'ComBat' = vendor ComBat "
  "fitted inside every training fold (diagnosis, sex, age and education protected) and applied to the held-out fold. "
  "Permutation p: Phase 4's test (no vendor term) and the corrected test (vendor in the reduced model, shuffles within "
  "vendor x diagnosis, whole pipeline re-run; 500 permutations, so the smallest possible p is 0.002). Intervals are not "
  "adjusted for the four primary scores.")
w("")
w(f"Run time: {NT['seconds_total']} s on {NT['workers']} processes.")
w("")
out_ = Cp[(Cp["diff"] < Cp.diff_lo) | (Cp["diff"] > Cp.diff_hi)]
w("Definitions (Phase 4's): a gain is the mean over the 20 repeats of the per-repeat difference; its interval is the "
  "bootstrap of the difference computed on the repeat-averaged predictions. Where per-repeat predictions are unstable "
  "(small groups) the mean can fall outside the interval: " + ("; ".join(
      f"{NAMES[r[1].target]} in {r[1].group}, {r[1].model.split('|')[1]} {r[1].model.split('|')[2]} vs {r[1].versus.split('|')[2]}: {s3(r[1]['diff'])} [{s3(r[1].diff_lo)}, {s3(r[1].diff_hi)}]"
      for r in out_.iterrows()) if len(out_) else "no such case") + ". Every verdict below uses the interval.")
w("")
# ---------------------------------------------------------------- check
w("## 1. Check of the held-out ComBat transform (one fold)")
w("")
w(f"CDR sum of boxes, repeat {CC['repeat']}, fold {CC['fold']} ({CC['n_train']} training, {CC['n_test']} held-out rows, "
  f"{CC['n_features']} connectome features). Source: combat_check.json.")
w("")
w("| Check | Value | Rule |")
w("|---|---|---|")
w(f"| (a) batch only: held-out transform applied to the training rows vs neuroCombat's output, max abs difference / SD | "
  f"{CC['a_batch_only_max_abs_diff_over_sd']:.1e} | <= 1e-8: {'pass' if CC['pass_a'] else 'FAIL'} |")
w(f"| (b) with protected covariates: residual of the identity (difference = (covariate part − training mean) x (1/sqrt(delta*) − 1)), max / SD | "
  f"{CC['b_identity_max_abs_residual_over_sd']:.1e} | <= 1e-8: {'pass' if CC['pass_b'] else 'FAIL'} |")
w(f"| (b) size of that term on the training rows, median / 99th percentile / max (in feature SD) | "
  f"{CC['b_term_abs_over_sd_median']:.3f} / {CC['b_term_abs_over_sd_p99']:.3f} / {CC['b_term_abs_over_sd_max']:.3f} | reported |")
w(f"| delta* (vendor variance factors), range | {CC['delta_star_range'][0]:.2f} – {CC['delta_star_range'][1]:.2f} | reported |")
w(f"| (c) held-out rows vs a fit on training + held-out rows: per-feature correlation, median (min) | "
  f"{CC['c_test_vs_full_fit_r_median']:.4f} ({CC['c_test_vs_full_fit_r_min']:.4f}) | reported |")
w(f"| (c) abs difference / SD, median (max) | {CC['c_test_vs_full_fit_abs_diff_over_sd_median']:.3f} "
  f"({CC['c_test_vs_full_fit_abs_diff_over_sd_max']:.2f}) | reported (unharmonised vs full fit: median "
  f"{CC['c_reference_unharmonised_vs_full_fit_abs_diff_over_sd_median']:.3f}) |")
w("")
mu = M[M.pipeline == "combat"].max_unharmonised_features.max()
w(f"Largest number of connectome features left unharmonised in any training fold (C3's rule: fewer than 3 values or zero SD "
  f"in a vendor): {int(mu)} (models.csv, max_unharmonised_features).")
w("")
# ---------------------------------------------------------------- Table 7
w("## 2. Table 7 with within-fold ComBat")
w("")
w("Source: models.csv (mean), comparisons.csv (diff, diff_lo, diff_hi, perm_p); model keys ridge|none|C+Dx, ridge|raw|… "
  "(Phase 4) and ridge|combat|… (ComBat). Phase 4 permutation p from scan/phase4/results/comparisons.csv.")
w("")
w("| Score | n (CN / MCI / AD) | C+Dx R² | C+connectome R², Phase 4 / ComBat | C+Dx+connectome R², Phase 4 / ComBat | "
  "Gain over diagnosis, Phase 4 | Gain over diagnosis, ComBat | Permutation p, Phase 4 / corrected |")
w("|---|---|---|---|---|---|---|---|")
for t in SPEC["targets"]:
    a = crow(t, "all", RAW + "C+Dx+F1-4", "ridge|none|C+Dx"); b = crow(t, "all", CMB + "C+Dx+F1-4", "ridge|none|C+Dx")
    w(f"| {NAMES[t]} | {nstr(t)} | {r3(mrow(t, 'all', 'ridge|none|C+Dx')['mean'])} | "
      f"{r3(mrow(t, 'all', RAW + 'C+F1-4')['mean'])} / {r3(mrow(t, 'all', CMB + 'C+F1-4')['mean'])} | "
      f"{r3(mrow(t, 'all', RAW + 'C+Dx+F1-4')['mean'])} / {r3(mrow(t, 'all', CMB + 'C+Dx+F1-4')['mean'])} | {gain(a)} | {gain(b)} | "
      f"{pf(C4[(C4.target == t) & (C4.group == 'all') & (C4.model == 'C+Dx+F1-4') & (C4.versus == 'C+Dx')].perm_p.iloc[0])} / {pf(b.perm_p)} |")
w("")
w("### Gain over covariates alone (C+connectome vs C)")
w("")
w("| Score | Gain, Phase 4 | Gain, ComBat | Permutation p, Phase 4 / corrected |")
w("|---|---|---|---|")
for t in SPEC["targets"]:
    a = crow(t, "all", RAW + "C+F1-4", "ridge|none|C"); b = crow(t, "all", CMB + "C+F1-4", "ridge|none|C")
    w(f"| {NAMES[t]} | {gain(a)} | {gain(b)} | {pf(C4[(C4.target == t) & (C4.group == 'all') & (C4.model == 'C+F1-4') & (C4.versus == 'C')].perm_p.iloc[0])} / {pf(b.perm_p)} |")
w("")
w("### Within diagnostic groups (C+connectome vs C)")
w("")
w("| Score | Group | n | Gain, Phase 4 | Gain, ComBat | Permutation p, Phase 4 / corrected |")
w("|---|---|---|---|---|---|")
for t in SPEC["targets"]:
    for g in SPEC["within_groups"]:
        x = Cp[(Cp.target == t) & (Cp.group == g)]
        if not len(x): continue
        a = crow(t, g, RAW + "C+F1-4", "ridge|none|C"); b = crow(t, g, CMB + "C+F1-4", "ridge|none|C")
        p4 = C4[(C4.target == t) & (C4.group == g)].perm_p.iloc[0]
        w(f"| {NAMES[t]} | {g} | {int(b.n)} | {gain(a)} | {gain(b)} | {pf(p4)} / {pf(b.perm_p)} |")
w("")
w("### Nested ladder and single families (ComBat beside Phase 4)")
w("")
w("| Score | Comparison | Gain, Phase 4 | Gain, ComBat |")
w("|---|---|---|---|")
for t in SPEC["targets"]:
    for a, b in SPEC["phase4"]["compare"]:
        if a in ("C+F1-4", "C+Dx+F1-4") and b in ("C", "C+Dx"): continue
        ka = ("ridge|none|" if a in ("C", "C+Dx") else RAW) + a; kb = ("ridge|none|" if b in ("C", "C+Dx") else RAW) + b
        x = crow(t, "all", ka, kb)
        y = crow(t, "all", ka.replace("|raw|", "|combat|"), kb.replace("|raw|", "|combat|")) if "|raw|" in ka else None
        w(f"| {NAMES[t]} | {a} vs {b} | {gain(x)} | {gain(y) if y is not None else '(no connectome feature)'} |")
w("")
lad = []
for t in SPEC["targets"]:
    for a, b in SPEC["phase4"]["compare"]:
        if a in ("C+F1-4", "C+Dx+F1-4") and b in ("C", "C+Dx") or a == "C+Dx" or b == "C+F1-4": continue
        ka = RAW + a; kb = ("ridge|none|" if b in ("C", "C+Dx") else RAW) + b
        x, y = crow(t, "all", ka, kb), crow(t, "all", ka.replace("|raw|", "|combat|"), kb.replace("|raw|", "|combat|"))
        if verdict(x) != "includes zero" or verdict(y) != "includes zero":
            lad.append(f"{NAMES[t]} {a} vs {b}: Phase 4 {gain(x)}, ComBat {gain(y)}")
w("Ladder steps and single families whose interval excludes zero in either column: " + ("; ".join(lad) if lad else "none") + ".")
w("")
# ---------------------------------------------------------------- vendor baseline
w("## 3. Vendor-indicator baseline (raw features)")
w("")
w("Source: models.csv / comparisons.csv, keys ridge|none|C+Dx+V and ridge|raw|C+Dx+V+F1-4.")
w("")
w("| Score | C+Dx R² | C+Dx+V R² | Gain of V over C+Dx | C+Dx+V+connectome R² | Gain over C+Dx+V | Permutation p (corrected) |")
w("|---|---|---|---|---|---|---|")
for t in SPEC["targets"]:
    v = crow(t, "all", "ridge|none|C+Dx+V", "ridge|none|C+Dx"); c = crow(t, "all", "ridge|raw|C+Dx+V+F1-4", "ridge|none|C+Dx+V")
    w(f"| {NAMES[t]} | {r3(mrow(t, 'all', 'ridge|none|C+Dx')['mean'])} | {r3(mrow(t, 'all', 'ridge|none|C+Dx+V')['mean'])} | {gain(v)} | "
      f"{r3(mrow(t, 'all', 'ridge|raw|C+Dx+V+F1-4')['mean'])} | {gain(c)} | {pf(c.perm_p)} |")
w("")
# ---------------------------------------------------------------- Extra Trees
w("## 4. Extra Trees on the same folds (ComBat features; 500 trees, min_samples_leaf 5, max_features 0.33; not tuned)")
w("")
w("Source: models.csv (mean, lo, hi = 2.5th–97.5th percentile over repeats), comparisons.csv; keys et|none|C+Dx, "
  "et|combat|C+Dx+F1-4, ridge|none|C+Dx.")
w("")
w("| Score | Ridge C+Dx R² | ET C+Dx R² | ET C+Dx+connectome R² [repeats 2.5–97.5%] | Best baseline | Gain over best baseline | Gain over ridge C+Dx | Gain over ET C+Dx |")
w("|---|---|---|---|---|---|---|---|")
ET_V = {}
for t in SPEC["targets"]:
    rr, ec, ef = mrow(t, "all", "ridge|none|C+Dx"), mrow(t, "all", "et|none|C+Dx"), mrow(t, "all", "et|combat|C+Dx+F1-4")
    g1 = crow(t, "all", "et|combat|C+Dx+F1-4", "ridge|none|C+Dx"); g2 = crow(t, "all", "et|combat|C+Dx+F1-4", "et|none|C+Dx")
    best_is_ridge = rr["mean"] >= ec["mean"]; gb = g1 if best_is_ridge else g2; ET_V[t] = (gb, best_is_ridge)
    w(f"| {NAMES[t]} | {r3(rr['mean'])} | {r3(ec['mean'])} | {r3(ef['mean'])} [{r3(ef.lo)}, {r3(ef.hi)}] | "
      f"{'ridge C+Dx' if best_is_ridge else 'ET C+Dx'} | {gain(gb)} | {gain(g1)} | {gain(g2)} |")
w("")
# ---------------------------------------------------------------- reading rules
w("## 5. Reading rules (SPEC_A5.md section 5) applied")
w("")
r1 = {t: crow(t, "all", CMB + "C+Dx+F1-4", "ridge|none|C+Dx") for t in SPEC["targets"]}
above = [NAMES[t] for t in PRIM if r1[t].diff_lo > 0]
w(f"- R1 (gain over diagnosis, ComBat): " + "; ".join(f"{NAMES[t]} {gain(r1[t])} ({verdict(r1[t])})" for t in SPEC["targets"]) + ". "
  + ("Every interval of the four primary scores includes zero or lies below it: Table 7's conclusion holds under within-fold "
     "harmonisation." if not above else f"The interval lies above zero for {', '.join(above)}: the connectome improved prediction "
     "beyond diagnosis for these scores under within-fold harmonisation."))
r2 = {t: crow(t, "all", CMB + "C+F1-4", "ridge|none|C") for t in PRIM}
ok2 = all(r2[t].diff_lo > 0 for t in PRIM)
w(f"- R2 (gain over covariates alone, ComBat, primary scores): " + "; ".join(f"{NAMES[t]} {gain(r2[t])}" for t in PRIM) + ". "
  + ("All four lower limits are above zero: the manuscript's statement holds." if ok2 else "Not every lower limit is above zero: the statement does not hold as written."))
r3_ = []
for t in SPEC["targets"]:
    for g in SPEC["within_groups"]:
        if len(Cp[(Cp.target == t) & (Cp.group == g)]):
            x = crow(t, g, CMB + "C+F1-4", "ridge|none|C")
            if verdict(x) != "includes zero": r3_.append(f"{NAMES[t]} in {g} {gain(x)} ({verdict(x)})")
ch3 = []
for t in SPEC["targets"]:
    for g in SPEC["within_groups"]:
        if len(Cp[(Cp.target == t) & (Cp.group == g)]):
            x0, x1 = crow(t, g, RAW + "C+F1-4", "ridge|none|C"), crow(t, g, CMB + "C+F1-4", "ridge|none|C")
            if verdict(x0) != verdict(x1): ch3.append(f"{NAMES[t]} in {g}: Phase 4 {gain(x0)} ({verdict(x0)}) -> ComBat {gain(x1)} ({verdict(x1)})")
mci = "; ".join(f"{NAMES[t]} {gain(crow(t, 'MCI', CMB + 'C+F1-4', 'ridge|none|C'))}" for t in SPEC["targets"])
w("- R3 (within groups, ComBat): intervals excluding zero: " + ("; ".join(r3_) if r3_ else "none") + ". Verdicts that differ "
  "from Phase 4 (Table 7's analysis): " + ("; ".join(ch3) if ch3 else "none") + f". Table 7's 'Gain within MCI' column with ComBat: {mci}.")
pc = {t: r1[t].perm_p for t in SPEC["targets"]}
ok4 = all(pc[t] <= 0.010 + 1e-12 for t in CONT)
w(f"- R4 (corrected permutation test, C+Dx+F1-4 vs C+Dx): " + "; ".join(f"{NAMES[t]} p = {pf(pc[t])}" for t in SPEC["targets"]) + ". "
  + ("Every continuous score has p <= 0.010: the manuscript's statement holds (read as information beyond diagnosis, not as better prediction)."
     if ok4 else "Not every continuous score has p <= 0.010: the manuscript's 'p <= 0.010 for every continuous score' is replaced by these values."))
r5 = {t: crow(t, "all", "ridge|raw|C+Dx+V+F1-4", "ridge|none|C+Dx+V") for t in SPEC["targets"]}
r5v = {t: crow(t, "all", "ridge|none|C+Dx+V", "ridge|none|C+Dx") for t in SPEC["targets"]}
ab5 = [NAMES[t] for t in PRIM if r5[t].diff_lo > 0]
w(f"- R5 (vendor-indicator baseline): connectome over C+Dx+V: " + "; ".join(f"{NAMES[t]} {gain(r5[t])} (p = {pf(r5[t].perm_p)})" for t in SPEC["targets"]) + ". "
  + ("No primary interval lies above zero." if not ab5 else f"Above zero for {', '.join(ab5)}.") + " Vendor indicators over C+Dx: "
  + "; ".join(f"{NAMES[t]} {gain(r5v[t])} ({verdict(r5v[t])})" for t in SPEC["targets"]) + ".")
ab6 = [NAMES[t] for t in SPEC["targets"] if ET_V[t][0].diff_lo > 0]
w(f"- R6 (Extra Trees vs the best baseline): " + "; ".join(f"{NAMES[t]} {gain(ET_V[t][0])} against {'ridge' if ET_V[t][1] else 'ET'} C+Dx ({verdict(ET_V[t][0])})" for t in SPEC["targets"]) + ". "
  + ("No interval lies above zero: Extra Trees on the same folds did not improve prediction beyond the best baseline." if not ab6
     else f"Above zero for {', '.join(ab6)}."))
w("- R7: the Phase 4 and ComBat columns are computed on the same participant resamples; their difference is not tested.")
w(f"- R8: the ComBat check (a) and (b) {'passed' if CC['pass_a'] and CC['pass_b'] else 'FAILED'}.")
w("")
OUTF.write_text("\n".join(L) + "\n")
print(f"wrote {OUTF}")
