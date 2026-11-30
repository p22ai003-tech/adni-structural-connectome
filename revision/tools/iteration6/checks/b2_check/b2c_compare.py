"""Compare this check's B2 numbers with the run's analysis outputs (CH/iteration6/B2/). Written after every number of this
check was in out/. Session identifiers are matched in memory only; nothing written here carries one.
-> out/b2c_compare.json, out/b2c_compare_rho.csv"""
import json
import b2c_env as E
import numpy as np, pandas as pd

RUN = __import__("pathlib").Path("/data/derivatives/recipe_v4/chains/act10m_r2/iteration6/B2")
res = {}
mine = pd.read_csv(E.OUT / "b2c_effects.csv"); run = pd.read_csv(RUN / "effects_b2.csv")
run["variant"] = run.variant.replace({"a_nn": "ann", "d_nn": "dnn"})
run.loc[run.variant == "keep", "measure"] = "keep"
m = mine.merge(run[["variant", "network", "measure", "contrast", "delta", "p", "q", "n_first", "n_second"]], on=["variant", "network", "measure", "contrast"],
               how="outer", suffixes=("", "_run"), indicator=True)
res["effects_rows"] = dict(mine=len(mine), run=len(run), matched=int((m._merge == "both").sum()), run_variants=sorted(run.variant.unique().tolist()))
mm = m[m._merge == "both"]
res["effects_max_abs_diff_by_variant"] = {v: dict(delta=float(np.abs(d.delta - d.delta_run).max()), p_rel=float((np.abs(d.p - d.p_run) / d.p_run.clip(lower=1e-300)).max()),
                                                  q=float(np.abs(d.q - d.q_run).max()), n_equal=bool(((d.n_first == d.n_first_run) & (d.n_second == d.n_second_run)).all()),
                                                  q05_calls_equal=bool(((d.q < .05) == (d.q_run < .05)).all()))
                                          for v, d in mm.groupby("variant")}
# network values: run's wide table (session x variant/feature) against this check's arrays
units, cv = E.sessions(); D = np.load(E.OUT / "b2c_sessions.npz", allow_pickle=True)
W = pd.read_csv(RUN / "network_values_wide.csv", header=[0, 1], index_col=0)
W.index = W.index.astype(str)
idx = [u.rsplit("_I", 1)[0] for u in units]          # the run keys sessions by subject (one session each)
inrun = sum(u in W.index for u in idx); res["network_values_sessions_matched"] = int(inrun)
nd = {}
for v, key in (("a", "a"), ("ann", "ann"), ("b", "b")):
    mx = 0.0; nan_mismatch = 0
    for ni, net in enumerate(E.NETS):
        for mi, meas in enumerate(E.MEAS):
            col = (key if (key, f"WB|{net}|{meas}") in W.columns else {"ann": "a_nn"}.get(key, key), f"WB|{net}|{meas}")
            r_ = W.reindex(idx)[col].values.astype(float); c_ = D[v][:, ni, mi]
            nan_mismatch += int((np.isnan(r_) != np.isnan(c_)).sum())
            ok = np.isfinite(r_) & np.isfinite(c_)
            mx = max(mx, float(np.abs(r_[ok] - c_[ok]).max()))
    nd[v] = dict(max_abs_diff=mx, nan_pattern_mismatches=nan_mismatch)
mx = 0.0
for ni, net in enumerate(E.NETS):
    cands = [c for c in W.columns if c[0] == "keep" and net in c[1]]
    if cands:
        r_ = W.reindex(idx)[cands[0]].values.astype(float); c_ = D["keep"][:, ni]; ok = np.isfinite(r_) & np.isfinite(c_)
        mx = max(mx, float(np.abs(r_[ok] - c_[ok]).max()))
nd["keep"] = dict(max_abs_diff=mx)
res["network_values"] = nd
# R1
r1m = pd.read_csv(E.OUT / "b2c_r1_cells.csv"); r1r = pd.read_csv(RUN / "r1_reproduction_cells.csv")
x = r1m.merge(r1r, on=["network", "measure", "contrast"], suffixes=("", "_run"))
res["R1_cells"] = dict(rows=len(x), delta_a=float(np.abs(x.delta_a - x.delta).max()), delta_paper=float(np.abs(x.delta_paper - x.delta_paper_run).max()))
cm = pd.read_csv(E.OUT / "b2c_r1_counts.csv"); cr = pd.read_csv(RUN / "r1_reproduction_counts.csv")
y = cm.merge(cr, on=["measure", "contrast"]); res["R1_counts_equal"] = bool(((y.a == y.n_sig_a) & (y.paper == y.n_sig_paper)).all())
# R2 / sensitivity
rm = pd.read_csv(E.OUT / "b2c_rho.csv"); rr = pd.read_csv(RUN / "r2_retained_share.csv"); rr["reference"] = rr.reference.replace({"ann": "a_nn"})
z = rm.merge(rr, on=["reference", "measure", "contrast"], suffixes=("", "_run"))
z["rho_diff"] = (z.rho - z.rho_run).abs(); z["lo_diff"] = z.lo - z.lo_run; z["hi_diff"] = z.hi - z.hi_run
z["wording_run"] = z.reading.str.split(" \\(").str[0]
z["wording_equal"] = z.wording == z.wording_run
sd = pd.read_csv(E.OUT / "b2c_rho_seeds.csv")
sd_sum = sd.groupby(["reference", "measure", "contrast"]).agg(lo_sd=("lo", "std"), hi_sd=("hi", "std"), lo_min=("lo", "min"), lo_max=("lo", "max"),
                                                              hi_min=("hi", "min"), hi_max=("hi", "max")).reset_index()
z = z.merge(sd_sum, on=["reference", "measure", "contrast"])
z["lo_z"] = z.lo_diff / (np.sqrt(2) * z.lo_sd); z["hi_z"] = z.hi_diff / (np.sqrt(2) * z.hi_sd)
# share of the 20 other seeds giving each wording
share = {}
for (ref, me, ct), d in sd.groupby(["reference", "measure", "contrast"]):
    share[(ref, me, ct)] = d.wording.value_counts().to_dict()
z["seed_wordings"] = [json.dumps(share[(r.reference, r.measure, r.contrast)]) for _, r in z.iterrows()]
z[["reference", "measure", "contrast", "S", "n_sig_ref", "rho", "rho_run", "lo", "lo_run", "hi", "hi_run", "lo_z", "hi_z", "wording", "wording_run", "wording_equal",
   "lo_min", "lo_max", "hi_min", "hi_max", "seed_wordings"]].to_csv(E.OUT / "b2c_compare_rho.csv", index=False)
res["R2"] = dict(rows=len(z), S_equal=bool((z.S == z.n_sig_ref).all()), rho_max_abs_diff=float(z.rho_diff.max()),
                 lo_max_abs_diff=float(z.lo_diff.abs().max()), hi_max_abs_diff=float(z.hi_diff.abs().max()),
                 max_abs_z=float(max(z.lo_z.abs().max(), z.hi_z.abs().max())), wording_disagreements=z.loc[~z.wording_equal, ["reference", "measure", "contrast", "hi", "hi_run", "wording", "wording_run"]].to_dict("records"))
# session QC
Q = pd.read_csv(RUN / "session_qc_b2.csv"); Q = Q.set_index(Q.columns[0]).reindex(idx)
C = pd.read_csv(E.OUT / "b2c_edge_check.csv").sort_values("pos").reset_index(drop=True)
res["session_qc"] = dict(keep_share_mean=float(np.abs(Q.keep_share_mean.values - C.keep_share_mean.values).max()),
                         no_kept_point=float(np.abs(Q.no_kept_point.values - C.share_no_kept_point.values).max()))
json.dump(res, open(E.OUT / "b2c_compare.json", "w"), indent=1, default=str)
print(json.dumps(res, indent=1, default=str))
print(z[["reference", "measure", "contrast", "rho", "rho_run", "lo", "lo_run", "hi", "hi_run", "lo_z", "hi_z", "wording_equal"]].round(4).to_string())
