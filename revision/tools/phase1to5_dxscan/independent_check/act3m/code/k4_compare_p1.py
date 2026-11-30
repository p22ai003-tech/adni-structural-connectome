"""Compare own C2 effects (k3) with the runs' effects_long.csv C2 rows; key effects, network counts, changes 3M vs 10M.
  k4_compare_p1.py <out.json>"""
import json, sys
from pathlib import Path
import numpy as np
import pandas as pd

O = Path("/data/derivatives/recipe_v4/chains/act3m/phase1to5_dxscan/independent_check/outputs")
CH = Path("/data/derivatives/recipe_v4/chains")
RUNS = {"3M_scan": CH / "act3m/phase1to5_dxscan/scan", "3M_off": CH / "act3m/phase1to5_dxscan/off",
        "10M_scan": CH / "act10m_r2/phase1to5_dxscan/scan", "3M_it4_frozen": CH / "act3m", "10M_it4_frozen": CH / "act10m_r2"}
KEY = [("WB|Limbic|AxD", "CN-MCI"), ("WB|Salience_VAN|AxD", "CN-MCI"), ("WB|Limbic|AxD", "CN-AD"), ("WB|DMN|FA", "MCI-AD"),
       ("TR|Limbic|LR-MD", "CN-MCI"), ("TR|Limbic|SR-AxD", "CN-AD"), ("TR|Limbic|SR-AxD", "MCI-AD"),
       ("EX|Limbic|LRexc-MD", "CN-MCI"), ("EX|DMN|SRexc-RD", "CN-AD"), ("EX|Frontoparietal|SRexc-AxD", "MCI-AD"),
       ("COV|core|coverage", "CN-MCI"), ("COV|core|coverage", "CN-AD"), ("COV|core|coverage", "MCI-AD")]
out = {}
own = {k: pd.read_csv(O / f"k3_effects_{k}.csv").set_index(["feature", "contrast"]) for k in ("3M_scan", "3M_off", "10M_scan")}
tab = {}
for k, r in RUNS.items():
    el = pd.read_csv(r / "phase1/effects_long.csv")
    tab[k] = el[el.condition.str.startswith("C2 ")].set_index(["feature", "contrast"])
for k in ("3M_scan", "3M_off", "10M_scan"):
    a, b = own[k], tab[k]
    j = a.join(b[["delta", "p", "q", "n_first", "n_second"]], rsuffix="_tab", how="outer")
    out[f"{k}_vs_table"] = dict(rows_own=len(a), rows_table=len(b), rows_joined=len(j),
                                max_abs_delta_diff=float((j.delta - j.delta_tab).abs().max()),
                                max_abs_p_diff=float((j.p - j.p_tab).abs().max()),
                                max_rel_p_diff=float(((j.p - j.p_tab).abs() / j.p_tab.clip(lower=1e-300)).max()),
                                max_abs_q_diff=float((j.q - j.q_tab).abs().max()),
                                n_mismatch=int(((j.n_first != j.n_first_tab) | (j.n_second != j.n_second_tab)).sum()),
                                sig_disagree=int(((j.q < 0.05) != (j.q_tab < 0.05)).sum()))
# 3M off (own) vs frozen iteration-4 table
j = own["3M_off"].join(tab["3M_it4_frozen"][["delta", "q"]], rsuffix="_tab")
out["3M_off_own_vs_frozen_it4"] = dict(max_abs_delta_diff=float((j.delta - j.delta_tab).abs().max()), max_abs_q_diff=float((j.q - j.q_tab).abs().max()))
# key effects
rows = []
for f, c in KEY:
    r = dict(feature=f, contrast=c)
    for k in ("3M_scan", "10M_scan", "3M_off"):
        x = own[k].loc[(f, c)]
        r[f"{k}_delta"] = float(x.delta); r[f"{k}_q"] = float(x.q); r[f"{k}_p"] = float(x.p)
        r[f"{k}_n"] = f"{int(x.n_first)}/{int(x.n_second)}"
    for k in ("10M_it4_frozen",):
        x = tab[k].loc[(f, c)]; r[f"{k}_delta"] = float(x.delta); r[f"{k}_q"] = float(x.q)
    r["change_scan"] = r["3M_scan_delta"] - r["10M_scan_delta"]
    r["sign_kept"] = bool(np.sign(r["3M_scan_delta"]) == np.sign(r["10M_scan_delta"]))
    r["sig_3M"] = r["3M_scan_q"] < 0.05; r["sig_10M"] = r["10M_scan_q"] < 0.05
    r["change_it4"] = r["3M_off_delta"] - r["10M_it4_frozen_delta"]
    rows.append(r)
K = pd.DataFrame(rows)
K.to_csv(O / "k4_key_effects.csv", index=False)
out["key_sign_kept"] = int(K.sign_kept.sum())
i = K.change_scan.abs().idxmax()
out["key_largest_abs_change_scan"] = dict(feature=K.feature[i], contrast=K.contrast[i], change=float(K.change_scan[i]))
net = K[K.feature.str.startswith(("WB", "TR"))]
out["key_largest_abs_change_scan_network_values"] = float(net.change_scan.abs().max())
out["key_sig_changes_scan"] = K[K.sig_3M != K.sig_10M][["feature", "contrast", "3M_scan_delta", "3M_scan_q", "10M_scan_delta", "10M_scan_q"]].to_dict("records")
out["key_largest_abs_change_it4"] = float(K.change_it4.abs().max())
# near cut-off among key effects at 3M scan
out["key_q_near_005_3M_scan"] = K[(K["3M_scan_q"] >= 0.04) & (K["3M_scan_q"] <= 0.06)][["feature", "contrast", "3M_scan_q"]].to_dict("records")
# network counts (WB, q < .05) per measure x contrast
cnt = {}
for k in ("3M_scan", "3M_off", "10M_scan"):
    E = own[k].reset_index()
    E = E[E.kind == "WB"]
    cnt[k] = {m: " / ".join(str(int(((E.measure == m) & (E.contrast == c) & (E.q < 0.05)).sum())) for c in ("CN-MCI", "CN-AD", "MCI-AD"))
              for m in ("AxD", "MD", "RD", "FA")}
    cnt[k]["n_networks"] = int(E.network.nunique())
    cnt[k]["networks"] = sorted(E.network.unique())
out["network_counts"] = cnt
# near-cut-off WB cells that decide counts at 3M scan
E = own["3M_scan"].reset_index(); E = E[E.kind == "WB"]
out["WB_q_near_005_3M_scan"] = E[(E.q >= 0.04) & (E.q <= 0.06)][["feature", "contrast", "delta", "q"]].to_dict("records")
Path(sys.argv[1]).write_text(json.dumps(out, indent=1, default=str))
print(json.dumps(out, indent=1, default=str))
pd.set_option("display.width", 250)
print(K[["feature", "contrast", "3M_scan_delta", "3M_scan_q", "3M_scan_n", "10M_scan_delta", "10M_scan_q", "change_scan", "3M_off_delta", "3M_off_q", "10M_it4_frozen_delta", "10M_it4_frozen_q"]].round(4).to_string())
