"""Session-level checks: gates and tensor agreement from qc/<session>.json, share of points kept, streamlines without a kept
point and edges lost under (b) from this check's own rebuild (out/b2c_edge_check.csv), by group; R3 direction summary.
-> out/b2c_checks.json, out/b2c_r3.csv"""
import json
import b2c_env as E
import numpy as np, pandas as pd

units, cv = E.sessions(); g = cv.group.values
Q = [json.load(open(E.B2 / "qc" / f"{u}.json")) for u in units]
st = lambda q, s: q["stages"].get(s, {})
rows = []
for q in Q:
    tv = st(q, "s3_model").get("tensor_vs_recipe", {})
    rows.append(dict(noise=st(q, "s2a_denoise").get("noise_map_max_rel_diff"), eddy_equal=st(q, "s2_eddyin").get("eddy_inputs_equal_recipe"),
                     fa_r=tv.get("fa", {}).get("r"), md_r=tv.get("md", {}).get("r"), rd_r=tv.get("rd", {}).get("r"), ad_r=tv.get("ad", {}).get("r"),
                     fa_med_abs=tv.get("fa", {}).get("median_abs_diff"), fa_identical=tv.get("fa", {}).get("identical_share"),
                     mask_dice=st(q, "s3_model").get("mask_dice_vs_recipe"), dice_fast=st(q, "s4f_tissue").get("dice_wm05_vs_fa025"),
                     k=st(q, "s4f_tissue").get("supersample"), class_order_ok=bool(np.all(np.diff(st(q, "s4f_tissue").get("class_mean_t1", [0, 0, 0])) > 0)),
                     select=q.get("select"), stages=len(q["stages"])))
Qd = pd.DataFrame(rows)
C = pd.read_csv(E.OUT / "b2c_edge_check.csv").sort_values("pos").reset_index(drop=True)
out = dict(n_sessions=len(units), n_by_group={k: int((g == k).sum()) for k in ("CN", "MCI", "AD")},
           gates=dict(noise_max_rel_diff_max=float(Qd.noise.max()), eddy_inputs_equal_all=bool(Qd.eddy_equal.all()),
                      fa_r_min=float(Qd.fa_r.min()), fa_r_median=float(Qd.fa_r.median()), dice_fast_min=float(Qd.dice_fast.min()),
                      dice_fast_median=float(Qd.dice_fast.median()), class_order_ok_all=bool(Qd.class_order_ok.all()),
                      streamlines_1M_all=bool((Qd.select == 1000000).all() and (C.n_streamlines == 1000000).all())),
           tensor=dict({f"{m}_r_min": float(Qd[f"{m}_r"].min()) for m in ("fa", "md", "rd", "ad")}, fa_median_abs_diff_median=float(Qd.fa_med_abs.median()),
                       fa_identical_share_median=float(Qd.fa_identical.median()), mask_dice_min=float(Qd.mask_dice.min())),
           supersample_k=Qd.k.value_counts().to_dict(),
           rebuild_vs_matrices_max_abs=float(C[[c for c in C.columns if c.startswith("maxdiff_")]].max().max()),
           b_missing_iff_m0_all=bool(C.b_missing_iff_m0.all()))
def by(col, f=np.median): return {k: round(float(f(C.loc[g == k, col])), 4) for k in ("CN", "MCI", "AD")}
for col in ("keep_share_mean", "share_no_kept_point", "share_edges_lost_b", "edges_lost_b", "assigned_both"):
    out[col] = dict(median_by_group=by(col), p10_all=float(C[col].quantile(.1)), p90_all=float(C[col].quantile(.9)), min=float(C[col].min()), max=float(C[col].max()))
out["quartet_masked"] = {v: int(C[f"quartet_masked_{v}"].sum()) for v in E.VARIANTS}
# R3 directions
e = pd.read_csv(E.OUT / "b2c_effects.csv"); r3 = []
for v in ("d", "dnn"):
    x = e[(e.variant == v)]
    for (m, ct), d in x.groupby(["measure", "contrast"], sort=False):
        s = d[d.q < 0.05]
        r3.append(dict(variant=v, measure=m, contrast=ct, n_q05=len(s), n_delta_pos=int((s.delta > 0).sum()), n_delta_neg=int((s.delta < 0).sum()),
                       networks=";".join(s.network)))
pd.DataFrame(r3).to_csv(E.OUT / "b2c_r3.csv", index=False)
json.dump(out, open(E.OUT / "b2c_checks.json", "w"), indent=1, default=str)
print(json.dumps(out, indent=1, default=str)); print(pd.DataFrame(r3).to_string())
