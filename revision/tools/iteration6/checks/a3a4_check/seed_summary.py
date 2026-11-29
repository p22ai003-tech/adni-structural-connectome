"""Seed stability of the A3 / A4 verdicts: ten independent bootstrap / permutation streams (B = 2,000 each, seeds 101-110) of
Phase 2 P2 and Phase 1 C2 per ruler, against the spec-seed run. For each short-minus-long row: the share of seeds giving the
frozen 95% category and the frozen TOST verdict, and the range of the bound. For each slope cell: the share of seeds giving
the frozen p < 0.05 call and the frozen BH q < 0.05 call (the RR3 sets). Writes out/seed_summary.json / .csv.
"""
import chk_common as K
import numpy as np, pandas as pd

SEEDS = list(range(101, 111))


def load(f):
    d = np.load(f)
    return {str(k): d[f"k{i}"] for i, k in enumerate(d["index"])}


rows, srows = [], []
for r in ("MNI", "PP", "CTRL"):
    base2 = K.rcsv(K.OUT / f"p2_{r}_P2_cutoffs.csv"); base1 = K.rcsv(K.OUT / f"p1_{r}_C2.csv")
    D2 = load(K.OUT / f"p2_{r}_P2.npz"); D1 = load(K.OUT / f"p1_{r}_C2.npz")
    items = [("all", c, D2[f"C|Quartiles (published)|{c}|diff"]) for c in K.CT] + [("exception", c, D1[f"EX|{c}|diff"]) for c in K.CT]
    for edges, c, d0 in items:
        t0 = K.tost_row(d0)
        cats, tosts, bounds = [], [], []
        for s in SEEDS:
            if edges == "all":
                d = load(K.OUT / f"p2_{r}_P2_B2000_s{s}.npz")[f"C|Quartiles (published)|{c}|diff"]
            else:
                d = load(K.OUT / f"p1_{r}_C2_B2000_s{s}.npz")[f"EX|{c}|diff"]
            t = K.tost_row(d); cats.append(t["category"]); tosts.append(t["tost"]); bounds.append(t["bound"])
        rows.append(dict(ruler=r, edges=edges, contrast=c, category=t0["category"], hi95=t0["hi95"], lo95=t0["lo95"], tost=t0["tost"],
                         bound=t0["bound"], same_category=f"{sum(x == t0['category'] for x in cats)} of {len(SEEDS)}",
                         same_tost=f"{sum(x == t0['tost'] for x in tosts)} of {len(SEEDS)}",
                         bound_min=min(bounds), bound_max=max(bounds)))
    it0 = K.rcsv(K.OUT / f"p2_{r}_P2_interaction.csv")
    calls = {}
    for s in [None] + SEEDS:
        it = it0 if s is None else K.rcsv(K.OUT / f"p2_{r}_P2_B2000_s{s}_interaction.csv")
        for reg, gdf in it.groupby("region", sort=False):
            q = K.bh(gdf.I_delta_p.values)
            for (_, x), qq in zip(gdf.iterrows(), q):
                calls.setdefault((reg, x.measure, x.contrast), []).append((x.I_delta_p, qq))
    for (reg, m, c), v in calls.items():
        p0, q0 = v[0]; ps = [a for a, _ in v[1:]]; qs = [b for _, b in v[1:]]
        srows.append(dict(ruler=r, region=reg, measure=m, contrast=c, p=p0, q=q0, p_call_same=sum((a < 0.05) == (p0 < 0.05) for a in ps),
                          q_call_same=sum((b < 0.05) == (q0 < 0.05) for b in qs), p_min=min(ps), p_max=max(ps), q_min=min(qs), q_max=max(qs)))
R = pd.DataFrame(rows); S = pd.DataFrame(srows)
R.to_csv(K.OUT / "seed_short_long.csv", index=False); S.to_csv(K.OUT / "seed_slopes.csv", index=False)
unstable = S[(S.p_call_same < 10) | (S.q_call_same < 10)]
K.dump(dict(short_long=R.to_dict("records"), unstable_slope_cells=unstable.to_dict("records")), "seed_summary.json")
pd.set_option("display.width", 250)
print(R.round(4).to_string())
print(unstable.round(4).to_string())
