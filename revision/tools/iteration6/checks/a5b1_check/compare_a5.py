"""Compare the A5 check (out/a5_*.csv, out/a5_main.pkl) with the run (CH/iteration6/A5/run) and with Phase 4."""
import json, pickle, sys
import chk_env as E
import numpy as np, pandas as pd

O = E.OUT; R = E.RUN_A5
res = {}
mm = pd.read_csv(O / "a5_models.csv"); mo = pd.read_csv(R / "models.csv")
k = ["target", "group", "learner", "pipeline", "model"]
m = mm.merge(mo, on=k, suffixes=("", "_o"), how="outer", indicator=True)
res["models_rows"] = dict(mine=len(mm), run=len(mo), matched=int((m._merge == "both").sum()))
m = m[m._merge == "both"]
res["models_n_equal"] = bool((m.n == m.n_o).all())
res["models_max_unharmonised"] = dict(mine=int(m.max_unharmonised_features.max()), run=int(m.max_unharmonised_features_o.max()))
res["models_max_abs_diff"] = {f"{a}|{b}": {c: float(np.abs(d[c] - d[c + "_o"]).max()) for c in ("mean", "lo", "hi")}
                              for (a, b), d in m.groupby(["learner", "pipeline"])}

cm = pd.read_csv(O / "a5_comparisons.csv"); co = pd.read_csv(R / "comparisons.csv")
kc = ["target", "group", "model", "versus"]
c = cm.merge(co, on=kc, suffixes=("", "_o"), how="outer", indicator=True)
res["comparisons_rows"] = dict(mine=len(cm), run=len(co), matched=int((c._merge == "both").sum()))
c = c[c._merge == "both"]
c["cat"] = c.comparison + "|" + c.pipeline
res["comparisons_max_abs_diff"] = {g: {x: float(np.abs(d[x] - d[x + "_o"]).max()) for x in ("diff", "diff_lo", "diff_hi", "share_repeats_positive")}
                                   for g, d in c.groupby("cat")}
c["et"] = c.model.str.startswith("et") | c.versus.str.startswith("et")
res["comparisons_max_abs_diff_by_et"] = {str(g): {x: float(np.abs(d[x] - d[x + "_o"]).max()) for x in ("diff", "diff_lo", "diff_hi")}
                                         for g, d in c.groupby("et")}

# out-of-fold vectors (repeat-averaged)
main = pickle.load(open(O / "a5_main.pkl", "rb")); z = np.load(R / "oof_predictions.npz", allow_pickle=True)
dd = {}
for (t, g), P in main.items():
    for key, arr in P.items():
        nm = f"{t}|{g}|{'|'.join(key)}"
        if nm in z.files:
            dd.setdefault(f"{key[0]}|{key[1]}", []).append(float(np.abs(arr.mean(0) - z[nm]).max()))
res["oof_max_abs_diff"] = {k_: dict(vectors=len(v), max=max(v)) for k_, v in dd.items()}

# raw / none ridge rows against Phase 4 (independent reproduction of Table 7's numbers)
p4m = pd.read_csv(E.P4 / "results" / "models.csv"); p4m = p4m[p4m["sample"] == "primary"]
x = mm[(mm.learner == "ridge") & mm.pipeline.isin(["raw", "none"]) & (mm.model != "C+Dx+V") & (mm.model != "C+Dx+V+F1-4")]
x = x.merge(p4m, on=["target", "group", "model"], suffixes=("", "_p4"))
res["phase4_models"] = dict(rows=len(x), max_abs_diff={c_: float(np.abs(x[c_] - x[c_ + "_p4"]).max()) for c_ in ("mean", "lo", "hi")})
p4c = pd.read_csv(E.P4 / "results" / "comparisons.csv"); p4c = p4c[p4c["sample"] == "primary"]
y = cm[(cm.comparison == "phase4") & (cm.pipeline == "raw")].copy()
y["m"] = y.model.str.split("|").str[2]; y["v"] = y.versus.str.split("|").str[2]
y = y.merge(p4c, left_on=["target", "group", "m", "v"], right_on=["target", "group", "model", "versus"], suffixes=("", "_p4"))
res["phase4_comparisons"] = dict(rows=len(y), max_abs_diff={c_: float(np.abs(y[c_] - y[c_ + "_p4"]).max()) for c_ in ("diff", "diff_lo", "diff_hi", "share_repeats_positive")})
z4 = np.load(E.P4 / "results" / "oof_predictions.npz", allow_pickle=True); d4 = []
for (t, g), P in main.items():
    for key, arr in P.items():
        if key[0] == "ridge" and key[1] in ("raw", "none") and "V" not in key[2].split("+"):
            nm = f"primary|{t}|{g}|{key[2]}"
            if nm in z4.files: d4.append(float(np.abs(arr.mean(0) - z4[nm]).max()))
res["phase4_oof"] = dict(vectors=len(d4), max_abs_diff=max(d4))
json.dump(res, open(O / "a5_compare_main.json", "w"), indent=1)
print(json.dumps(res, indent=1))
