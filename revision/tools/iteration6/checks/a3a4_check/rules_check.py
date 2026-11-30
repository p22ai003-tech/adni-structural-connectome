"""A3's short-minus-long table, slopes and reading rules RR1-RR5, from this check's own Phase 1 / 2 / 3 / reclassification outputs,
compared with A3's a3_short_long.csv, a3_slopes.csv, a3_core.csv and RESULTS_A3's RR statements. Also the A4 reading rules
R1-R6 in words from this check's own sets (a4_from_draws.py). Writes out/rules_check.json and out/a3_table_own.csv.
"""
import chk_common as K
import numpy as np, pandas as pd

RUL = ["MNI", "PP", "CTRL"]


def load(f):
    d = np.load(f)
    return {str(k): d[f"k{i}"] for i, k in enumerate(d["index"])}


rep = {}
rows = []
for r in RUL:
    cut = K.rcsv(K.OUT / f"p2_{r}_P2_cutoffs.csv"); D2 = load(K.OUT / f"p2_{r}_P2.npz")
    for _, c in cut[cut.scheme.str.startswith("Quartiles")].iterrows():
        t = K.tost_row(D2[f"C|{c.scheme}|{c.contrast}|diff"])
        rows.append(dict(ruler=r, edges="all", contrast=c.contrast, n_cells=c.n_cells, sr_mean=c.sr_mean, lr_mean=c.lr_mean,
                         estimate=c["diff"], sr_gt_lr=c.sr_gt_lr, **t))
    p1 = K.rcsv(K.OUT / f"p1_{r}_C2.csv"); D1 = load(K.OUT / f"p1_{r}_C2.npz")
    for _, c in p1[p1.kind == "EX"].iterrows():
        t = K.tost_row(D1[f"EX|{c.contrast}|diff"])
        rows.append(dict(ruler=r, edges="exception", contrast=c.contrast, n_cells=c.n_cells, sr_mean=c.sr_mean, lr_mean=c.lr_mean,
                         estimate=c["diff"], sr_gt_lr=c.sr_gt_lr, **t))
T = pd.DataFrame(rows); T.to_csv(K.OUT / "a3_table_own.csv", index=False)
A = K.rcsv(K.A3T / "a3_short_long.csv")
m = T.merge(A, on=["ruler", "edges", "contrast"], suffixes=("", "_A3"))
rep["short_long_rows"] = len(m)
for a, b in (("estimate", "estimate_A3"), ("lo95", "lo95_A3"), ("hi95", "hi95_A3"), ("lo90", "lo90_A3"), ("hi90", "hi90_A3"),
             ("bound", "bound_A3"), ("sr_mean", "sr_mean_A3"), ("lr_mean", "lr_mean_A3")):
    rep[f"short_long_max_abs_diff_{a}"] = float(np.abs(m[a] - m[b]).max())
rep["short_long_category_disagree"] = int((m.category != m.category95).sum())
rep["short_long_tost_disagree"] = int((m.tost != m.tost_005).sum())
rep["short_long_cells_disagree"] = int(((m.n_cells != m.n_cells_A3) | (m.sr_gt_lr != m.sr_gt_lr_A3)).sum())
# RR1 / RR2
cat = {(r.ruler, r.edges, r.contrast): r.category for r in T.itertuples()}
for r in ("PP", "CTRL"):
    allc = [cat[(r, "all", c)] for c in K.CT]
    rep[f"RR1 {r}"] = "does not depend on the ruler" if all(x == "neither" for x in allc) else \
        "; ".join(f"{c} {cat[(r, 'all', c)]}" for c in K.CT if cat[(r, "all", c)] != "neither")
    rep[f"RR2 {r}"] = "; ".join(f"{c} {cat[(r, 'exception', c)]} ({'same as' if cat[(r, 'exception', c)] == cat[('MNI', 'exception', c)] else 'different from'} MNI)" for c in K.CT)
rep["RR1/RR2 MNI categories"] = {f"{e} {c}": cat[("MNI", e, c)] for e in ("all", "exception") for c in K.CT}

# RR3 slopes
S = []
for r in RUL:
    it = K.rcsv(K.OUT / f"p2_{r}_P2_interaction.csv")
    for reg, gdf in it.groupby("region", sort=False):
        q = K.bh(gdf.I_delta_p.values)
        for (_, x), qq in zip(gdf.iterrows(), q):
            S.append(dict(ruler=r, region=reg, measure=x.measure, contrast=x.contrast, I_delta=x.I_delta, lo95=x.I_delta_lo, hi95=x.I_delta_hi,
                          p=x.I_delta_p, q=qq, lo90=x.I_delta_lo90, hi90=x.I_delta_hi90, bound=max(abs(x.I_delta_lo90), abs(x.I_delta_hi90)),
                          I=x.I, I_lo=x.lo, I_hi=x.hi, I_p=x.p_perm))
S = pd.DataFrame(S)
AS = K.rcsv(K.A3T / "a3_slopes.csv")
ms = S.merge(AS, on=["ruler", "region", "measure", "contrast"], suffixes=("", "_A3"))
rep["slope_rows"] = len(ms)
for a, b in (("I_delta", "I_delta_A3"), ("lo95", "I_delta_lo95"), ("hi95", "I_delta_hi95"), ("p", "I_delta_p"), ("q", "I_delta_q"),
             ("lo90", "I_delta_lo90"), ("hi90", "I_delta_hi90"), ("bound", "I_delta_bound"), ("I", "I_A3"), ("I_lo", "I_lo95"),
             ("I_hi", "I_hi95"), ("I_p", "I_p")):
    rep[f"slopes_max_abs_diff_{a}"] = float(np.abs(ms[a] - ms[b]).max())


def cellset(df, col):
    return sorted(f"{x.measure} {x.contrast} ({'+' if x.I_delta > 0 else '-'})" for x in df.itertuples() if getattr(x, col) < 0.05)


for reg in ("Whole brain", "Limbic"):
    base = S[(S.ruler == "MNI") & (S.region == reg)]
    bp, bq = cellset(base, "p"), cellset(base, "q")
    rep[f"RR3 MNI {reg}"] = dict(p05=bp, q05=bq)
    for r in ("PP", "CTRL"):
        x = S[(S.ruler == r) & (S.region == reg)]
        cp, cq = cellset(x, "p"), cellset(x, "q")
        rep[f"RR3 {r} {reg}"] = dict(verdict="unchanged" if (cp == bp and cq == bq) else "changed", p05=cp, q05=cq,
                                     gained=sorted(set(cp) - set(bp)), lost=sorted(set(bp) - set(cp)),
                                     bh_gained=sorted(set(cq) - set(bq)), bh_lost=sorted(set(bq) - set(cq)))
S.to_csv(K.OUT / "a3_slopes_own.csv", index=False)

# RR4
P3 = K.rcsv(K.OUT / "p3_rows.csv")
c2 = P3[P3.what == "coverage C2 (P0 core)"]
for r in ("PP", "CTRL"):
    sig = sorted(c2[(c2.ruler == r) & (c2.q < 0.05)].contrast); sig0 = sorted(c2[(c2.ruler == "MNI") & (c2.q < 0.05)].contrast)
    rep[f"RR4 {r}"] = "unchanged" if sig == sig0 else f"changed (q < 0.05 in: {', '.join(sig)}; MNI: {', '.join(sig0) or 'none'})"
AC = K.rcsv(K.A3T / "a3_core.csv")
mc = c2.merge(AC, on=["ruler", "contrast"])
rep["coverage_C2_max_abs_diff_delta"] = float(np.abs(mc.delta - mc.C2_delta).max())
rep["coverage_C2_max_rel_diff_p"] = float((np.abs(mc.p - mc.C2_p) / mc.C2_p).max())
rep["coverage_C2_max_rel_diff_q"] = float((np.abs(mc.q - mc.C2_q) / mc.C2_q).max())
c0 = P3[P3.what == "coverage C0 (P0 core)"].merge(AC, on=["ruler", "contrast"])
rep["coverage_C0_max_abs_diff_delta"] = float(np.abs(c0.delta - c0.C0_delta).max())
rep["coverage_C0_max_rel_diff_q"] = float((np.abs(c0.q - c0.C0_q) / c0.C0_q).max())
fF = P3[P3.what == "+ density + total weight, Phase 3 F (P2 core)"].merge(AC, on=["ruler", "contrast"])
rep["density_adjusted_max_abs_diff_delta"] = float(np.abs(fF.delta - fF.adj_density_weight_delta).max())
rep["density_adjusted_max_rel_diff_p"] = float((np.abs(fF.p - fF.adj_density_weight_p) / fF.adj_density_weight_p).max())
hB = P3[P3.what == "held-out CN (P2), engine stream"].merge(AC, on=["ruler", "contrast"])
rep["heldout_max_abs_diff"] = float(max(np.abs(hB.delta - hB.heldout_cn_delta_median).max(), np.abs(hB.lo - hB.heldout_cn_lo).max(),
                                        np.abs(hB.hi - hB.heldout_cn_hi).max(), np.abs(hB.share_p05 - hB.heldout_share_p_below_005).max()))
K.dump(rep, "rules_check.json")
print(K.json.dumps(rep, indent=1, default=float))
