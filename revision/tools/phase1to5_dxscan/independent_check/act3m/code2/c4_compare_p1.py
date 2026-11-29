"""Independent check (code2), item 3b/3c: own C2 effects (c3 outputs) against the chain's effects_long.csv C2 rows; the 13 key
effects 3M vs 10M (labels at scan; also iteration 4: frozen act3m vs frozen act10m_r2 tables); network counts q < 0.05; S39(a)
rows; near-cut-off values. Aggregates only.   c4_compare_p1.py <out.json>
"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd

CH = Path("/data/derivatives/recipe_v4/chains"); O2 = CH / "act3m/phase1to5_dxscan/independent_check/outputs2"
KEY = [("WB|Limbic|AxD", "CN-MCI"), ("WB|Salience_VAN|AxD", "CN-MCI"), ("WB|Limbic|AxD", "CN-AD"), ("WB|DMN|FA", "MCI-AD"),
       ("TR|Limbic|LR-MD", "CN-MCI"), ("TR|Limbic|SR-AxD", "CN-AD"), ("TR|Limbic|SR-AxD", "MCI-AD"), ("EX|Limbic|LRexc-MD", "CN-MCI"),
       ("EX|DMN|SRexc-RD", "CN-AD"), ("EX|Frontoparietal|SRexc-AxD", "MCI-AD"), ("COV|core|coverage", "CN-MCI"),
       ("COV|core|coverage", "CN-AD"), ("COV|core|coverage", "MCI-AD")]
S39 = ["WB|Limbic|AxD", "WB|Subcortical|AxD", "WB|Salience_VAN|AxD", "WB|Limbic|MD", "WB|Limbic|FA", "WB|DMN|FA", "TR|Limbic|LR-MD",
       "TR|Limbic|SR-AxD", "EX|Limbic|LRexc-MD", "EX|DMN|SRexc-RD", "EX|Salience_VAN|LRexc-AxD", "EX|Frontoparietal|SRexc-AxD",
       "COV|core|coverage"]
CT = ["CN-MCI", "CN-AD", "MCI-AD"]


def table(p):
    e = pd.read_csv(p); e = e[e.condition.str.startswith("C2 ")]
    return e.set_index(["feature", "contrast"])


def own(name):
    return pd.read_csv(O2 / f"c3_eff_{name}.csv").set_index(["feature", "contrast"])


o = {}
pairs = {"3M_scan": (own("3M_scan"), table(CH / "act3m/phase1to5_dxscan/scan/phase1/effects_long.csv")),
         "10M_scan": (own("10M_scan"), table(CH / "act10m_r2/phase1to5_dxscan/scan/phase1/effects_long.csv")),
         "3M_off": (own("3M_off"), table(CH / "act3m/phase1/effects_long.csv"))}
for k, (A, T) in pairs.items():
    J = A.join(T, rsuffix="_t", how="outer")
    o[k + "_vs_table"] = dict(rows_own=len(A), rows_table=len(T), rows_both=int(J.delta.notna().sum() & J.delta_t.notna().sum()),
                             max_abs_delta=float((J.delta - J.delta_t).abs().max()), max_abs_q=float((J.q - J.q_t).abs().max()),
                             max_rel_p=float(((J.p - J.p_t).abs() / J.p_t).max()),
                             n_mismatch=int(((J.n_first != J.n_first_t) | (J.n_second != J.n_second_t)).sum()),
                             sig_disagree=int(((J.q < 0.05) != (J.q_t < 0.05)).sum()))
E3, E10, E3o = own("3M_scan"), own("10M_scan"), own("3M_off")
E10o = table(CH / "act10m_r2/phase1/effects_long.csv")       # iteration-4 10M (frozen)
rows = []
for f, ct in KEY:
    a, b = E3.loc[(f, ct)], E10.loc[(f, ct)]; ao, bo = E3o.loc[(f, ct)], E10o.loc[(f, ct)]
    rows.append(dict(feature=f, contrast=ct, d3=a.delta, q3=a.q, n3=f"{a.n_first}/{a.n_second}", d10=b.delta, q10=b.q,
                     change=a.delta - b.delta, same_sign=bool(np.sign(a.delta) == np.sign(b.delta)),
                     sig3=bool(a.q < 0.05), sig10=bool(b.q < 0.05), d3_it4=ao.delta, q3_it4=ao.q, d10_it4=bo.delta, q10_it4=bo.q,
                     change_it4=ao.delta - bo.delta))
K = pd.DataFrame(rows); K.to_csv(O2 / "c4_key_effects.csv", index=False)
net = K[K.feature.str.startswith("WB|")]
o["key"] = dict(sign_kept=int(K.same_sign.sum()), largest_abs_change=float(K.change.abs().max()),
                largest_at=list(K.loc[K.change.abs().idxmax(), ["feature", "contrast"]]),
                largest_network=float(net.change.abs().max()),
                sig_differs=K.loc[K.sig3 != K.sig10, ["feature", "contrast", "d3", "q3", "d10", "q10"]].to_dict("records"),
                it4_sign_kept=int((np.sign(K.d3_it4) == np.sign(K.d10_it4)).sum()), it4_largest=float(K.change_it4.abs().max()),
                it4_largest_network=float(net.change_it4.abs().max()),
                it4_sig_differs=K.loc[(K.q3_it4 < 0.05) != (K.q10_it4 < 0.05), ["feature", "contrast", "d3_it4", "q3_it4", "d10_it4", "q10_it4"]].to_dict("records"))
o["key_table"] = K.round(4).to_dict("records")


def netcount(E):
    wb = E.reset_index(); wb = wb[wb.feature.str.startswith("WB|")]
    wb = wb.assign(meas=wb.feature.str.split("|").str[2])
    return {m: [int(((wb.meas == m) & (wb.contrast == ct) & (wb.q < 0.05)).sum()) for ct in CT] for m in ["AxD", "MD", "RD", "FA"]}, \
        int(wb.feature.nunique() / 4)
o["netcounts_3M_scan"], o["n_networks"] = netcount(E3)
o["netcounts_10M_scan"], _ = netcount(E10)
o["netcounts_3M_off"], _ = netcount(E3o)
s39 = []
for f in S39:
    for ct in CT:
        a = E3.loc[(f, ct)]; s39.append(dict(feature=f, contrast=ct, delta=round(a.delta, 3), q=float(f"{a.q:.2g}"), n=f"{a.n_first}/{a.n_second}"))
o["S39a_3M_scan"] = s39
near = []
for (f, ct), r in E3.iterrows():
    if 0.04 <= r.q <= 0.06:
        near.append(dict(feature=f, contrast=ct, delta=round(r.delta, 3), q=round(r.q, 4)))
o["near_q_3M_scan_all_C2_rows"] = near
# m3_wide: AxD and MD separate CN from MCI in every network
o["m3_wide"] = bool(o["netcounts_3M_scan"]["AxD"][0] == o["n_networks"] and o["netcounts_3M_scan"]["MD"][0] == o["n_networks"])
Path(sys.argv[1]).write_text(json.dumps(o, indent=1, default=float))
print(json.dumps({k: v for k, v in o.items() if k not in ("key_table", "S39a_3M_scan")}, indent=1, default=float))
