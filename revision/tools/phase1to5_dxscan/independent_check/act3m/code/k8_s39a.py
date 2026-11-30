"""Every cell of the producer's comparison/supp_S39a.csv against my own C2 effects (k3 outputs), formatted as
Supplementary Table S39(a): delta with sign, 3 decimals; q < 0.001 as 1-decimal e-notation, else 3 decimals.
  k8_s39a.py <out.json>"""
import json, sys
from pathlib import Path
import pandas as pd

O = Path("/data/derivatives/recipe_v4/chains/act3m/phase1to5_dxscan/independent_check/outputs")
CMP = Path("/data/derivatives/recipe_v4/chains/act3m/phase1to5_dxscan/comparison")
FEAT = {"Limbic AxD": "WB|Limbic|AxD", "Subcortical AxD": "WB|Subcortical|AxD", "Salience AxD": "WB|Salience_VAN|AxD",
        "Limbic MD": "WB|Limbic|MD", "Limbic FA": "WB|Limbic|FA", "DMN FA": "WB|DMN|FA", "Limbic LR-MD": "TR|Limbic|LR-MD",
        "Limbic SR-AxD": "TR|Limbic|SR-AxD", "Limbic LRexc-MD": "EX|Limbic|LRexc-MD", "DMN SRexc-RD": "EX|DMN|SRexc-RD",
        "Salience LRexc-AxD": "EX|Salience_VAN|LRexc-AxD", "Frontoparietal SRexc-AxD": "EX|Frontoparietal|SRexc-AxD",
        "Core coverage": "COV|core|coverage"}
own = {k: pd.read_csv(O / f"k3_effects_{k}.csv").set_index(["feature", "contrast"]) for k in ("3M_scan", "3M_off", "10M_scan")}


def fmt(d, q):
    qs = (f"{q:.1e}".replace("e-0", "e−0").replace("e-", "e−")) if q < 0.001 else f"{q:.3f}"
    return f"{d:+.3f}".replace("-", "−") + f" ({qs})"


S = pd.read_csv(CMP / "supp_S39a.csv")
cols = {"Main analysis (10 million), labels at scan": "10M_scan", "Three million, iteration 4": "3M_off", "Three million, labels at scan": "3M_scan"}
rows, mism = 0, []
for _, r in S.iterrows():
    f = FEAT[r.Effect]; c = r.Contrast.replace(" *", "").replace("–", "-")
    for col, k in cols.items():
        x = own[k].loc[(f, c)]
        mine = fmt(float(x.delta), float(x.q)); rows += 1
        if mine != r[col]:
            mism.append(dict(effect=r.Effect, contrast=c, column=k, producer=r[col], own=mine, q=float(x.q)))
near = []
for (f, c), x in own["3M_scan"].iterrows():
    if f in FEAT.values() and 0.04 <= x.q <= 0.06:
        near.append(dict(feature=f, contrast=c, q=float(x.q)))
res = dict(cells_checked=rows, mismatches=mism, s39a_q_near_005_3M_scan=near,
           limbic_LRexc_MD_n={k: {c: f"{int(own[k].loc[('EX|Limbic|LRexc-MD', c)].n_first)}/{int(own[k].loc[('EX|Limbic|LRexc-MD', c)].n_second)}"
                                  for c in ("CN-MCI", "CN-AD", "MCI-AD")} for k in own})
Path(sys.argv[1]).write_text(json.dumps(res, indent=1, ensure_ascii=False))
print(json.dumps(res, indent=1, ensure_ascii=False))
