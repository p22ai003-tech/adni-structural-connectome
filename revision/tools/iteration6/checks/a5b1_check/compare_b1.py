"""Compare the B1 check with the run: exact replay (spec seed), independent B = 100,000, ten independent B = 10,000 runs."""
import json
import chk_env as E
import numpy as np, pandas as pd

R = E.RUN_B1; O = E.OUT
KEY = ["network", "measure", "contrast"]; SK = ["region", "measure", "contrast"]
orig = pd.read_csv(R / "b1_networks.csv"); origf = pd.read_csv(R / "b1_families.csv").fillna("")
origs = pd.read_csv(R / "b1_slopes.csv"); origsf = pd.read_csv(R / "b1_slope_families.csv")
res = {}

# 1. replay of the spec's stream
mine = pd.read_csv(O / "b1_networks_B10000_spec_seed.csv")
m = mine.merge(orig, on=KEY, suffixes=("", "_o"))
NUM = ["delta", "bm_stat", "p", "q_paper_bh", "q_bh_9networks", "q_by_9networks", "q_by_paper", "p_perm_unadjusted",
       "p_fwer_maxT_stepdown", "p_fwer_maxT_singlestep", "p_fwer_minP_stepdown"]
res["replay_networks_max_abs_diff"] = {c: float(np.abs(m[c] - m[c + "_o"]).max()) for c in NUM}
res["replay_networks_rows"] = len(m)
mf = pd.read_csv(O / "b1_families_B10000_spec_seed.csv").fillna("")
FC = [c for c in origf.columns if c in mf.columns]; res["replay_families_identical"] = bool((mf[FC].astype(str).values == origf[FC].astype(str).values).all())
ms = pd.read_csv(O / "b1_slopes_B10000_spec_seed.csv").merge(origs, on=SK, suffixes=("", "_o"))
SNUM = ["I_delta", "p_phase2", "p_perm_fl_unadjusted", "p_fwer_minP_stepdown", "p_fwer_minP_singlestep", "q_paper_bh_12", "q_by_12", "q_bh_12_fl", "q_by_12_fl"]
res["replay_slopes_max_abs_diff"] = {c: float(np.abs(ms[c] - ms[c + "_o"]).max()) for c in SNUM}
res["slope_I_delta_vs_phase2_max_abs"] = float(np.abs(ms.I_delta - ms.I_delta_phase2).max())
msf = pd.read_csv(O / "b1_slope_families_B10000_spec_seed.csv")
res["replay_slope_families_identical"] = bool((msf.values == origsf[msf.columns].values).all())

# 2. independent B = 100,000: agreement within Monte Carlo error (z of the difference of two binomial estimates)
ind = pd.read_csv(O / "b1_networks_B100000_indep.csv").merge(orig, on=KEY, suffixes=("", "_o"))
def z(p1, B1, p2, B2):
    v = p1 * (1 - p1) / B1 + p2 * (1 - p2) / B2
    return np.where(v > 0, (p1 - p2) / np.sqrt(np.maximum(v, 1e-300)), 0.0)
zs = {}
for c in ["p_perm_unadjusted", "p_fwer_maxT_stepdown", "p_fwer_maxT_singlestep", "p_fwer_minP_stepdown"]:
    zz = z(ind[c].values, 100000, ind[c + "_o"].values, 10000); zs[c] = dict(max_abs_z=float(np.abs(zz).max()), n_abs_z_gt_1_96=int((np.abs(zz) > 1.96).sum()))
res["indep100k_networks_z"] = zs
# networks whose FWER p is within 0.01 of 0.05 in either
near = ind[((ind.p_fwer_maxT_stepdown - .05).abs() < .015) | ((ind.p_fwer_maxT_stepdown_o - .05).abs() < .015)]
res["borderline_networks"] = near[KEY + ["p_fwer_maxT_stepdown_o", "p_fwer_maxT_stepdown"]].round(4).to_dict("records")
fi = pd.read_csv(O / "b1_families_B100000_indep.csv").fillna("")
res["indep100k_family_counts_equal_original"] = {f"{r.measure} {r.contrast}": (int(r.fwer_primary), int(o.fwer_primary))
                                                 for (_, r), (_, o) in zip(fi.iterrows(), origf.iterrows())}
res["indep100k_losing"] = {f"{r.measure} {r.contrast}": r.paper_networks_losing_fwer for _, r in fi.iterrows() if r.paper_networks_losing_fwer}
si = pd.read_csv(O / "b1_slopes_B100000_indep.csv").merge(origs, on=SK, suffixes=("", "_o"))
sz = {}
for c in ["p_perm_fl_unadjusted", "p_fwer_minP_stepdown", "p_fwer_minP_singlestep"]:
    zz = z(si[c].values, 100000, si[c + "_o"].values, 10000); sz[c] = dict(max_abs_z=float(np.abs(zz).max()), n_abs_z_gt_1_96=int((np.abs(zz) > 1.96).sum()))
res["indep100k_slopes_z"] = sz
res["indep100k_slopes_limbic_fwer"] = si[si.region == "Limbic"][SK + ["p_fwer_minP_stepdown_o", "p_fwer_minP_stepdown"]].round(4).to_dict("records")
res["indep100k_slope_families"] = pd.read_csv(O / "b1_slope_families_B100000_indep.csv").to_dict("records")

# 3. ten independent B = 10,000 runs: how often each family count equals the run's
reps = [s for s in range(1001, 1011)]
cnt = {}
for s in reps:
    f = pd.read_csv(O / f"b1_families_B10000_rep{s}.csv")
    for (_, r), (_, o) in zip(f.iterrows(), origf.iterrows()):
        cnt.setdefault(f"{r.measure} {r.contrast}", []).append(int(r.fwer_primary))
res["reps10k_fwer_counts"] = {k: dict(original=int(origf[(origf.measure + " " + origf.contrast) == k].fwer_primary.iloc[0]), reps=v) for k, v in cnt.items()}
scnt = {}
for s in reps:
    f = pd.read_csv(O / f"b1_slope_families_B10000_rep{s}.csv")
    for _, r in f.iterrows(): scnt.setdefault(r.region, []).append(int(r.fwer_minP_stepdown))
res["reps10k_slope_fwer_counts"] = scnt
json.dump(res, open(O / "b1_compare.json", "w"), indent=1, default=str)
print(json.dumps(res, indent=1, default=str))
