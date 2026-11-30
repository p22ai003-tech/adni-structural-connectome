"""Item 4: producer's S39(a) 'Three million, labels at scan' and '10 million' columns against own C2 effects (c3 outputs),
in the documents' format: delta to 3 decimals; q to 2 significant digits (>= 0.001: 3 decimals; < 0.001 as written). Counts only."""
import re, sys
import numpy as np, pandas as pd
O2 = "/data/derivatives/recipe_v4/chains/act3m/phase1to5_dxscan/independent_check/outputs2"
S = pd.read_csv("/data/derivatives/recipe_v4/chains/act3m/phase1to5_dxscan/comparison/supp_S39a.csv")
NAME = {"Limbic AxD": "WB|Limbic|AxD", "Subcortical AxD": "WB|Subcortical|AxD", "Salience AxD": "WB|Salience_VAN|AxD", "Limbic MD": "WB|Limbic|MD",
        "Limbic FA": "WB|Limbic|FA", "DMN FA": "WB|DMN|FA", "Limbic LR-MD": "TR|Limbic|LR-MD", "Limbic SR-AxD": "TR|Limbic|SR-AxD",
        "Limbic LRexc-MD": "EX|Limbic|LRexc-MD", "DMN SRexc-RD": "EX|DMN|SRexc-RD", "Salience LRexc-AxD": "EX|Salience_VAN|LRexc-AxD",
        "Frontoparietal SRexc-AxD": "EX|Frontoparietal|SRexc-AxD", "Core coverage": "COV|core|coverage"}
def parse(cell):
    c = cell.replace("−", "-"); m = re.match(r"\s*([+-]?[0-9.]+) \((.*)\)", c); d = float(m.group(1)); qs = m.group(2).strip()
    if qs.startswith("<"): return d, ("lt", float(qs[1:]))
    return d, ("eq", float(qs.replace("e-", "e-")))
bad = []; n = 0
for col, f in (("Three million, labels at scan", "3M_scan"), ("Main analysis (10 million), labels at scan", "10M_scan"), ("Three million, iteration 4", "3M_off")):
    E = pd.read_csv(f"{O2}/c3_eff_{f}.csv").set_index(["feature", "contrast"])
    for r in S.itertuples(index=False):
        ct = r.Contrast.replace(" *", "").replace("–", "-"); d, (k, q) = parse(getattr(r, col.replace(" ", "_").replace(",", "").replace("(", "").replace(")", "")) if False else r[S.columns.get_loc(col)])
        e = E.loc[(NAME[r.Effect], ct)]; n += 1
        okd = abs(round(e.delta, 3) - d) < 1e-9
        okq = (e.q < q) if k == "lt" else (abs(e.q - q) <= 0.5 * 10 ** (np.floor(np.log10(q)) - 1) + 1e-12 or abs(e.q - q) <= 0.0005 + 1e-12)
        if not (okd and okq): bad.append((col, r.Effect, ct, d, q, round(e.delta, 4), float(f"{e.q:.3g}")))
print("cells checked", n, "mismatches", len(bad)); [print(b) for b in bad]
