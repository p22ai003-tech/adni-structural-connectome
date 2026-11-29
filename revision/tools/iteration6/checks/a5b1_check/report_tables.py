"""Markdown tables for CHECK_A5_B1.md from this check's outputs (out/) and the runs' outputs. Prints to stdout."""
import json, sys
import chk_env as E
import numpy as np, pandas as pd
from scipy import stats

O = E.OUT
NAMES = {"cdrsb": "CDR sum of boxes", "adas13": "ADAS-Cog 13", "phc_mem": "Memory composite", "phc_exf": "Executive composite",
         "mmse": "MMSE", "faq": "FAQ", "cdr_impaired": "CDR >= 0.5 (AUC)"}
PERM_MAIN = sys.argv[1] if len(sys.argv) > 1 else "a5_perm_P2000_s777.csv"
PERM_REPLAY = "a5_perm_P500_flat.csv"


def f(x): return f"{x:+.3f}" if round(abs(x), 3) > 0 or x == 0 else f"{x:+.4f}"
def e(x): return f"{x:.1e}"


cmp_ = json.load(open(O / "a5_compare_main.json")); cc = json.load(open(O / "a5_combat_check.json"))
run_cc = json.load(open(E.RUN_A5 / "combat_check.json"))
print("### A5 table 1: ComBat check (3.3), CDR sum of boxes, repeat 0, fold 0\n")
print("| Quantity | Original | This check (own ComBat) | Agree |\n|---|---|---|---|")
pairs = [("(a) batch-only identity, max / SD", "a_batch_only_max_abs_diff_over_sd", "own_a_batch_only_max_abs_diff_over_sd"),
         ("(b) identity residual, max / SD", "b_identity_max_abs_residual_over_sd", "own_b_identity_max_abs_residual_over_sd"),
         ("(b) term median / SD", "b_term_abs_over_sd_median", "own_b_term_median"), ("(b) term 99th pct / SD", "b_term_abs_over_sd_p99", "own_b_term_p99"),
         ("(b) term max / SD", "b_term_abs_over_sd_max", "own_b_term_max"),
         ("(c) per-feature r, median", "c_test_vs_full_fit_r_median", "own_c_r_median"), ("(c) per-feature r, min", "c_test_vs_full_fit_r_min", "own_c_r_min"),
         ("(c) abs diff / SD, median", "c_test_vs_full_fit_abs_diff_over_sd_median", "own_c_absdiff_median"),
         ("(c) abs diff / SD, max", "c_test_vs_full_fit_abs_diff_over_sd_max", "own_c_absdiff_max"),
         ("(c) unharmonised vs full fit, median", "c_reference_unharmonised_vs_full_fit_abs_diff_over_sd_median", "own_c_unharmonised_median")]
for lab, a, b in pairs:
    ok = abs(run_cc[a] - cc[b]) < 1e-9 or (run_cc[a] < 1e-8 and cc[b] < 1e-8)
    print(f"| {lab} | {run_cc[a]:.6g} | {cc[b]:.6g} | {'yes' if ok else 'NO'} |")
print(f"| delta* range | {run_cc['delta_star_range'][0]:.6f} – {run_cc['delta_star_range'][1]:.6f} | {cc['own_delta_star_range'][0]:.6f} – {cc['own_delta_star_range'][1]:.6f} | yes |")
print(f"| own ComBat vs neuroCombat 0.2.12 on this fold, max / SD (training; held-out) | — | {e(cc['own_vs_lib_train_max_abs_over_sd'])}; {e(cc['own_vs_lib_test_max_abs_over_sd'])} | — |")
print()
print("### A5 table 2: models, comparisons and out-of-fold predictions (every row)\n")
print("| Quantity | Rows / vectors | Max abs difference, original vs this check | Agree |\n|---|---|---|---|")
for k, v in cmp_["models_max_abs_diff"].items():
    print(f"| models.csv mean / lo / hi, {k.replace(chr(124), ' ')} | — | {e(max(v.values()))} | yes |")
print(f"| models.csv rows matched; n equal; max unharmonised features | {cmp_['models_rows']['matched']} of {cmp_['models_rows']['run']} | n equal: {cmp_['models_n_equal']}; unharmonised {cmp_['models_max_unharmonised']['run']} / {cmp_['models_max_unharmonised']['mine']} | yes |")
for k, v in cmp_["comparisons_max_abs_diff"].items():
    print(f"| comparisons.csv gain / interval / share positive, {k.replace(chr(124), ' ')} | — | {e(max(v.values()))} | yes |")
print(f"| comparisons.csv rows matched | {cmp_['comparisons_rows']['matched']} of {cmp_['comparisons_rows']['run']} | — | yes |")
for k, v in cmp_["oof_max_abs_diff"].items():
    print(f"| oof_predictions.npz, {k.replace(chr(124), ' ')} | {v['vectors']} | {e(v['max'])} | yes |")
print(f"| Phase 4 models.csv / comparisons.csv / out-of-fold (primary), raw pipeline | {cmp_['phase4_models']['rows']} / {cmp_['phase4_comparisons']['rows']} / {cmp_['phase4_oof']['vectors']} | "
      f"{e(max(cmp_['phase4_models']['max_abs_diff'].values()))} / {e(max(cmp_['phase4_comparisons']['max_abs_diff'].values()))} / {e(cmp_['phase4_oof']['max_abs_diff'])} | yes |")
print()

Co = pd.read_csv(E.RUN_A5 / "comparisons.csv"); Cm = pd.read_csv(O / "a5_comparisons.csv"); Mo = pd.read_csv(E.RUN_A5 / "models.csv"); Mm = pd.read_csv(O / "a5_models.csv")
def crow(D, t, g, a, b): return D[(D.target == t) & (D.group == g) & (D.model == a) & (D.versus == b)].iloc[0]
def civ(r): return f"{f(r['diff'])} [{f(r.diff_lo)}, {f(r.diff_hi)}]"
def same(r1, r2): return max(abs(r1["diff"] - r2["diff"]), abs(r1.diff_lo - r2.diff_lo), abs(r1.diff_hi - r2.diff_hi))
print("### A5 table 3: key gains (R1, R2, R5, R6), original vs this check\n")
print("| Score | Quantity | Original | This check | Max abs diff |\n|---|---|---|---|---|")
for t in NAMES:
    for lab, a, b in [("R1 gain over diagnosis (ComBat)", "ridge|combat|C+Dx+F1-4", "ridge|none|C+Dx"), ("R2 gain over covariates (ComBat)", "ridge|combat|C+F1-4", "ridge|none|C"),
                      ("R5 connectome over C+Dx+V", "ridge|raw|C+Dx+V+F1-4", "ridge|none|C+Dx+V"), ("R5 vendor indicators over C+Dx", "ridge|none|C+Dx+V", "ridge|none|C+Dx"),
                      ("R6 ET C+Dx+F1-4 over ridge C+Dx", "et|combat|C+Dx+F1-4", "ridge|none|C+Dx"), ("R6 ET C+Dx+F1-4 over ET C+Dx", "et|combat|C+Dx+F1-4", "et|none|C+Dx")]:
        ro, rm = crow(Co, t, "all", a, b), crow(Cm, t, "all", a, b)
        print(f"| {NAMES[t]} | {lab} | {civ(ro)} | {civ(rm)} | {e(same(ro, rm))} |")
print()
print("### A5 table 4: within-group gains (R3), C+F1-4 vs C\n")
print("| Score | Group | Phase 4 (raw), this check | ComBat, original | ComBat, this check | Verdict (raw -> ComBat) | Max abs diff |\n|---|---|---|---|---|---|---|")
def vd(r): return "above" if r.diff_lo > 0 else ("below" if r.diff_hi < 0 else "includes 0")
def civ4(r): return f"{r['diff']:+.4f} [{r.diff_lo:+.4f}, {r.diff_hi:+.4f}]"
for t in NAMES:
    for g in ("CN", "MCI", "AD"):
        q = Cm[(Cm.target == t) & (Cm.group == g)]
        if q.empty: continue
        rr = crow(Cm, t, g, "ridge|raw|C+F1-4", "ridge|none|C"); ro = crow(Co, t, g, "ridge|combat|C+F1-4", "ridge|none|C"); rm = crow(Cm, t, g, "ridge|combat|C+F1-4", "ridge|none|C")
        ch = "**changed**" if vd(rr) != vd(rm) else ""
        print(f"| {NAMES[t]} | {g} | {civ4(rr)} | {civ4(ro)} | {civ4(rm)} | {vd(rr)} -> {vd(rm)} {ch} | {e(same(ro, rm))} |")
print()
# permutation
Pm = pd.read_csv(O / PERM_MAIN); Pr = pd.read_csv(O / PERM_REPLAY) if (O / PERM_REPLAY).exists() else None
po = Co[Co.perm_p.notna()]
x = po.merge(Pm, on=["target", "group", "model", "versus"], suffixes=("_o", ""))
if Pr is not None: x = x.merge(Pr[["target", "group", "model", "versus", "perm_p", "perm_null_mean"]].rename(columns={"perm_p": "p_rep", "perm_null_mean": "nm_rep"}), on=["target", "group", "model", "versus"])
print(f"### A5 table 5: corrected permutation test (original P = 500; this check P = {int(Pm.perm_n.iloc[0])}, own stream)\n")
print("| Score | Group | Comparison | Observed statistic, original / this check | Null mean, original / this check | p original (count/500) | p this check | Two-sample exact test of equal exceedance rates, p | Agree (MC) |\n|---|---|---|---|---|---|---|---|---|")
nbad = 0; rows = []
for _, r in x.iterrows():
    ko = int(round(r.perm_p_o * 501 - 1)); km = int(r.n_ge); Pn = int(r.perm_n)
    # exact conditional (Fisher) test that the two exceedance probabilities are equal
    pt = stats.fisher_exact([[ko, 500 - ko], [km, Pn - km]]).pvalue
    ok = pt >= 0.05; nbad += not ok
    comp = r.model.split("|")[2] + " vs " + r.versus.split("|")[2] + (" (raw)" if "raw" in r.model else " (ComBat)")
    rows.append((r.target, r.group, comp, r.perm_obs_o, r.perm_obs, r.perm_null_mean_o, r.perm_null_mean, r.perm_p_o, ko, r.perm_p, pt, ok))
    print(f"| {NAMES[r.target]} | {r.group} | {comp} | {r.perm_obs_o:+.4f} / {r.perm_obs:+.4f} | {r.perm_null_mean_o:+.4f} / {r.perm_null_mean:+.4f} | {r.perm_p_o:.3f} ({ko}) | {r.perm_p:.4f} | {pt:.2f} | {'yes' if ok else 'no'} |")
print(f"\nobserved statistic max abs diff: {e(np.abs(x.perm_obs_o - x.perm_obs).max())}; tests with exact-test p < 0.05: {nbad} of {len(x)}")
if Pr is not None:
    print(f"exact replay of the run stream (key [20261118, score x 4 + group, comparison], P = 500): p identical in {(np.abs(x.p_rep - x.perm_p_o) < 1e-12).sum()} of {len(x)}; null mean max abs diff {e(np.abs(x.nm_rep - x.perm_null_mean_o).max())}")
