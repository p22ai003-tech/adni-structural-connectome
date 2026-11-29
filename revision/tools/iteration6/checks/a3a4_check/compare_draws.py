"""Compare this check's own Phase 1 / Phase 2 draws and estimates with the saved draws and stored result files.

For each own file out/p2_<ruler>_<cond>.npz / out/p1_<ruler>_<cond>.npz: the run's draws (MNI: A4's recompute_run; PP / CTRL:
the root's scan folder) key by key (max |difference| over the 2,000 draws, number of draws differing by > 1e-12), and the
estimates / intervals / p values against the run's stored files. Writes out/compare_draws.json.
"""
import chk_common as K
import numpy as np, pandas as pd

P1LAB = {"C0": "C0 Pooled, rebuilt connectomes", "C1": "C1 ADNI-3", "C2": "C2 ADNI-3 + age, sex, education", "C5": "C5 + MTL volume + WMH",
         "C6": "C6 Consistent edges", "C7": "C7 Amyloid-defined groups", "C8": "C8 Siemens only",
         "C2site": "C2site + age, sex, education + site"}


def load(f):
    d = np.load(f)
    return {str(k): d[f"k{i}"] for i, k in enumerate(d["index"])}


def their_dir(r):
    return K.A4R if r == "MNI" else K.RUN[r]


rep = {}
for f in sorted(K.OUT.glob("p2_*_P*.npz")):
    tag = f.stem[3:]
    if "_B" in tag:
        continue
    r, cond = tag.split("_", 1)
    mine = load(f)
    tf = their_dir(r) / f"phase2/results/draws_uniform_v3_{cond}.npz"
    if not tf.is_file():
        continue
    theirs = load(tf)
    out = {"keys_mine": len(mine), "keys_run": len([k for k in theirs if not k.endswith("signed_obs")])}
    mx, ndiff, nan_mismatch = 0.0, 0, 0
    worst = None
    for k, v in mine.items():
        t = theirs[k]
        same_nan = np.isfinite(v) == np.isfinite(t); nan_mismatch += int((~same_nan).sum())
        ok = np.isfinite(v) & np.isfinite(t)
        d = np.abs(v[ok] - t[ok])
        if d.size and d.max() > mx:
            mx, worst = float(d.max()), k
        ndiff += int((d > 1e-12).sum())
    out.update(max_abs_diff_draws=mx, draws_differing_gt_1e12=ndiff, nan_pattern_mismatch=nan_mismatch, worst_key=worst)
    # estimates
    mc = K.rcsv(K.OUT / f"p2_{tag}_cutoffs.csv"); tc = K.rcsv(their_dir(r) / f"phase2/results/cutoffs_uniform_v3_{cond}.csv")
    m = mc.merge(tc, on=["scheme", "contrast"], suffixes=("", "_run"))
    out["cutoffs_rows"] = len(m)
    for c in ("diff", "lo", "hi", "sr_mean", "lr_mean", "short_max_mm", "long_min_mm"):
        out[f"cutoffs_max_abs_diff_{c}"] = float(np.abs(m[c] - m[c + "_run"]).max())
    out["cutoffs_n_cells_equal"] = bool((m.n_cells == m.n_cells_run).all()); out["cutoffs_sr_gt_lr_equal"] = bool((m.sr_gt_lr == m.sr_gt_lr_run).all())
    so = np.array([float(theirs[f"C|{s}|{c}|signed_obs"][0]) for s, c in zip(m.scheme, m.contrast)])
    out["cutoffs_max_abs_diff_signed_obs"] = float(np.abs(m.signed_obs.values - so).max())
    mi = K.rcsv(K.OUT / f"p2_{tag}_interaction.csv"); ti = K.rcsv(their_dir(r) / f"phase2/results/interaction_uniform_v3_{cond}.csv")
    m = mi.merge(ti, on=["region", "measure", "contrast"], suffixes=("", "_run"))
    out["slope_rows"] = len(m)
    for c in ("I_delta", "I_delta_lo", "I_delta_hi", "I_delta_p", "I", "lo", "hi", "p_perm"):
        out[f"slopes_max_abs_diff_{c}"] = float(np.abs(m[c] - m[c + "_run"]).max())
    out["slopes_n_equal"] = bool(((m.n_first == m.n_first_run) & (m.n_second == m.n_second_run)).all())
    rep[f"phase2 {tag}"] = out

for f in sorted(K.OUT.glob("p1_*_C*.npz")):
    tag = f.stem[3:]
    if "_B" in tag:
        continue
    r, cond = tag.split("_", 1)
    mine = load(f)
    tf = (K.A4R / f"phase1/draws_{cond}.npz") if r == "MNI" else (K.RUN[r] / f"phase1/draws_{cond}.npz")
    if not tf.is_file():
        continue
    theirs = load(tf)
    lab = [k.split("|")[0] for k in theirs][0]
    out = {"condition_label_run": lab}
    mx, ndiff = 0.0, 0
    for k, v in mine.items():
        t = theirs[f"{lab}|{k}"]
        d = np.abs(v - t); mx = max(mx, float(np.nanmax(d))); ndiff += int((d > 1e-12).sum())
    out.update(max_abs_diff_draws=mx, draws_differing_gt_1e12=ndiff, keys=len(mine))
    mc = K.rcsv(K.OUT / f"p1_{tag}.csv")
    sf = (K.RUN["MNI"] / f"phase1/runs/sr_lr_summary_{cond}.csv") if (r == "MNI" and cond != "C2site") else \
        ((K.A4R / f"phase1/sr_lr_summary_{cond}.csv") if r == "MNI" else (K.RUN[r] / f"phase1/runs/sr_lr_summary_{cond}.csv"))
    tc = K.rcsv(sf)
    m = mc.merge(tc, on=["kind", "contrast"], suffixes=("", "_run"))
    for c in ("diff", "ci_lo", "ci_hi", "sr_mean", "lr_mean"):
        out[f"max_abs_diff_{c}"] = float(np.abs(m[c] - m[c + "_run"]).max())
    out["n_cells_equal"] = bool((m.n_cells == m.n_cells_run).all()); out["sr_gt_lr_equal"] = bool((m.sr_gt_lr == m.sr_gt_lr_run).all())
    out["n_equal"] = bool(((m.n_first == m.n_first_run) & (m.n_second == m.n_second_run)).all())
    so = np.array([float(theirs[f"{lab}|{k}|{c}|signed_obs"][0]) for k, c in zip(m.kind, m.contrast)])
    out["max_abs_diff_signed_obs"] = float(np.abs(m.signed_obs.values - so).max())
    rep[f"phase1 {tag}"] = out

K.dump(rep, "compare_draws.json")
for k, v in rep.items():
    print(k, v)
