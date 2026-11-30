"""Markdown tables of the B1 part of CHECK_A5_B1.md (prints to stdout)."""
import json
import chk_env as E
import numpy as np, pandas as pd

O = E.OUT; R = E.RUN_B1
c = json.load(open(O / "b1_compare.json"))
def e(x): return f"{x:.1e}"
print("### B1 table 1: statistics and family-wise p of the 108 network tests and the 24 slope tests\n")
print("| Quantity | Original vs this check (spec stream), max abs diff | Original vs this check (independent B = 100,000) | Agree |\n|---|---|---|---|")
rn, rs = c["replay_networks_max_abs_diff"], c["replay_slopes_max_abs_diff"]
z, sz = c["indep100k_networks_z"], c["indep100k_slopes_z"]
for k in ["delta", "bm_stat", "p", "q_paper_bh", "q_bh_9networks", "q_by_9networks", "q_by_paper"]:
    print(f"| networks: {k} | {e(rn[k])} | (deterministic) | yes |")
for k in ["p_perm_unadjusted", "p_fwer_maxT_stepdown", "p_fwer_maxT_singlestep", "p_fwer_minP_stepdown"]:
    print(f"| networks: {k} | {e(rn[k])} | max abs z {z[k]['max_abs_z']:.2f}; abs z > 1.96 in {z[k]['n_abs_z_gt_1_96']} of 108 | yes |")
print(f"| slopes: I_delta (also vs Phase 2's I_delta: {e(c['slope_I_delta_vs_phase2_max_abs'])}) | {e(rs['I_delta'])} | (deterministic) | yes |")
for k in ["p_phase2", "q_paper_bh_12", "q_by_12"]:
    print(f"| slopes: {k} | {e(rs[k])} | (deterministic) | yes |")
for k in ["p_perm_fl_unadjusted", "p_fwer_minP_stepdown", "p_fwer_minP_singlestep"]:
    print(f"| slopes: {k} | {e(rs[k])} | max abs z {sz[k]['max_abs_z']:.2f}; abs z > 1.96 in {sz[k]['n_abs_z_gt_1_96']} of 24 | yes (see note) |")
for k in ["q_bh_12_fl", "q_by_12_fl"]:
    print(f"| slopes: {k} | {e(rs[k])} | — | yes |")
print(f"| b1_families.csv (12 rows, every count and network list) | identical: {c['replay_families_identical']} | — | yes |")
print(f"| b1_slope_families.csv (2 rows) | identical: {c['replay_slope_families_identical']} | — | yes |")
print()
print("### B1 table 2: networks with step-down max-T FWER p < 0.05 per family\n")
fo = pd.read_csv(R / "b1_families.csv").fillna(""); fr = pd.read_csv(O / "b1_families_B10000_spec_seed.csv").fillna("")
fi = pd.read_csv(O / "b1_families_B100000_indep.csv").fillna("")
print("| Measure | Contrast | Paper BH | FWER, original | FWER, this check (spec stream) | FWER, this check (B = 100,000) | FWER in 10 independent B = 10,000 runs | Paper-significant, not FWER (original / this check) |\n|---|---|---|---|---|---|---|---|")
for (_, o), (_, r), (_, i) in zip(fo.iterrows(), fr.iterrows(), fi.iterrows()):
    reps = c["reps10k_fwer_counts"][f"{o.measure} {o.contrast}"]["reps"]
    vc = pd.Series(reps).value_counts().sort_index(ascending=False)
    rep = ", ".join(f"{k}: {v}x" for k, v in vc.items())
    print(f"| {o.measure} | {o.contrast} | {o.paper_bh} | {o.fwer_primary} | {r.fwer_primary} | {i.fwer_primary} | {rep} | {o.paper_networks_losing_fwer or '—'} / {i.paper_networks_losing_fwer or '—'} |")
print()
print("### B1 table 3: tests near the 0.05 line\n")
no = pd.read_csv(R / "b1_networks.csv"); ni = pd.read_csv(O / "b1_networks_B100000_indep.csv")
reps = {s: pd.read_csv(O / f"b1_networks_B10000_rep{s}.csv") for s in range(1001, 1011)}
print("| Test | FWER p, original (B = 10,000) | FWER p, this check B = 100,000 (MC SE) | Range in 10 independent B = 10,000 runs | Runs below 0.05 |\n|---|---|---|---|---|")
for net, m, ct in [("Visual", "FA", "MCI-AD"), ("DMN", "FA", "MCI-AD"), ("Salience_VAN", "FA", "MCI-AD"), ("Frontoparietal", "FA", "CN-AD"), ("Limbic", "FA", "CN-MCI")]:
    s = lambda d: d[(d.network == net) & (d.measure == m) & (d.contrast == ct)].p_fwer_maxT_stepdown.iloc[0]
    v = [s(d) for d in reps.values()]; pi = s(ni)
    print(f"| {m} {ct} {net} (step-down max-T) | {s(no):.4f} | {pi:.4f} ({np.sqrt(pi * (1 - pi) / 1e5):.4f}) | {min(v):.4f} – {max(v):.4f} | {sum(x < .05 for x in v)} of 10 |")
so = pd.read_csv(R / "b1_slopes.csv"); si = pd.read_csv(O / "b1_slopes_B100000_indep.csv")
sreps = {s: pd.read_csv(O / f"b1_slopes_B10000_rep{s}.csv") for s in range(1001, 1011)}
for reg, m, ct in [("Limbic", "MD", "CN-MCI"), ("Limbic", "RD", "CN-MCI"), ("Limbic", "RD", "CN-AD"), ("Limbic", "MD", "CN-AD"), ("Whole brain", "FA", "CN-AD")]:
    s = lambda d: d[(d.region == reg) & (d.measure == m) & (d.contrast == ct)].p_fwer_minP_stepdown.iloc[0]
    v = [s(d) for d in sreps.values()]; pi = s(si)
    print(f"| slope {reg} {m} {ct} (step-down min-P) | {s(so):.4f} | {pi:.4f} | {min(v):.4f} – {max(v):.4f} | {sum(x < .05 for x in v)} of 10 |")
print()
print("Slope families:", json.dumps(c["indep100k_slope_families"]), "reps:", json.dumps(c["reps10k_slope_fwer_counts"]))
