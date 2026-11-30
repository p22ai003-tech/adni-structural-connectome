"""Independent re-analysis of A1 (strongest-edges backbone), from SPEC_A1.md / .json.

Usage: nice -n 10 T/.venv/bin/python -I a1_check.py [n_mc_reps]
Writes out/a1_*.csv and out/a1_boot.npz (no identifiers).
"""
import sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import chk_common as C
import numpy as np, pandas as pd
from multiprocessing import Pool

T0 = time.time()
N_MC = int(sys.argv[1]) if len(sys.argv) > 1 else 20
D = C.load()
L, W, present = D["L"], D["W"], D["present"]
P, NE = W.shape
X, BINS, ELIG = C.exception_rule(L, W, present)
Ni = X.sum(1)
cd = D["core_def"]
eidx = np.arange(NE)

# ------------------------------------------------------------------ the three strongest-edges sets
def top_set(score, n, ok):
    """n edges with the largest score among ok edges; ties: lower edge index first."""
    s = np.zeros(NE, bool)
    cand = np.flatnonzero(ok)
    o = np.lexsort((cand, -score[cand]))           # primary: score descending, secondary: index ascending
    s[cand[o[:n]]] = True
    return s

N_fixed_raw = np.median(Ni[cd]); N_fixed = int(N_fixed_raw)
assert N_fixed == N_fixed_raw
A = np.zeros_like(X); Bf = np.zeros_like(X); Cr = np.zeros_like(X)
s17 = D["s17"]
for p in range(P):
    ok = present[p]
    if not ok.any():
        continue
    A[p] = top_set(W[p], int(Ni[p]), ok)
    Bf[p] = top_set(W[p], N_fixed, ok)
    if np.isfinite(s17["edr_slope"].values[p]):
        r = np.full(NE, -np.inf)
        r[ok] = np.log(W[p, ok]) - (s17["edr_intercept"].values[p] + s17["edr_slope"].values[p] * L[p, ok])
        Cr[p] = top_set(r, int(Ni[p]), ok)
SETS = {"EDR": X, "a_topN_weight": A, "b_fixedN_weight": Bf, "c_topN_residual": Cr}
TYPES = list(SETS)

# ------------------------------------------------------------------ cores (671)
CORES = {k: S[cd].mean(0) > 0.5 for k, S in SETS.items()}
ref = D["ref"]
key = {(int(i) + 1, int(j) + 1): e for e, (i, j) in enumerate(zip(D["ei"], D["ej"]))}
ref_core = np.zeros(NE, bool); ref_core[[key[(int(i), int(j))] for i, j in zip(ref["i"], ref["j"])]] = True
lab656 = cd & D["cov"]["group"].isin(C.GROUPS).values
checks = dict(edr_core_equals_reference=bool((CORES["EDR"] == ref_core).all()), ref_size=int(ref_core.sum()),
              edr_core_656_equals_reference=bool(((X[lab656].mean(0) > 0.5) == ref_core).all()),
              n_core_def=int(cd.sum()), n_656=int(lab656.sum()), N_fixed=N_fixed,
              Ni_671_min=int(Ni[cd].min()), Ni_671_max=int(Ni[cd].max()),
              stage17_exception_count_equal=int((Ni[cd] == s17["n_exceptions"].values[cd]).sum()),
              stage17_exception_count_maxabsdiff=int(np.abs(Ni[cd] - s17["n_exceptions"].values[cd]).max()))
print(checks, flush=True)

mni = D["mni"]; cls = np.where(mni <= C.SHORT_MAX, "short", np.where(mni > C.LONG_MIN, "long", "mid"))
within = D["net_i"] == D["net_j"]
rows = []
for k, c in CORES.items():
    e = CORES["EDR"]
    r = dict(core=k, size=int(c.sum()), jaccard_with_EDR=(c & e).sum() / (c | e).sum(), dice_with_EDR=2 * (c & e).sum() / (c.sum() + e.sum()),
             shared_with_EDR=int((c & e).sum()), within_network=int((c & within).sum()), median_length_mm=float(np.median(mni[c])))
    for cl in ("short", "mid", "long"):
        r[f"n_{cl}"] = int((c & (cls == cl)).sum()); r[f"share_{cl}"] = r[f"n_{cl}"] / r["size"]
    for k2 in TYPES[1:]:
        c2 = CORES[k2]; r[f"jaccard_with_{k2}"] = (c & c2).sum() / (c | c2).sum()
    rows.append(r)
cores_df = pd.DataFrame(rows); cores_df.to_csv(C.OUT / "a1_cores.csv", index=False)
print(cores_df.to_string(), flush=True)
edges_df = pd.DataFrame({"edge": eidx, **{f"in_core_{k}": CORES[k] for k in TYPES}, **{f"freq671_{k}": SETS[k][cd].mean(0) for k in TYPES}})
edges_df[np.any([CORES[k] for k in TYPES], 0)].to_csv(C.OUT / "a1_core_edges.csv", index=False)

# ------------------------------------------------------------------ per participant: coverage, Jaccard
def coverage(S, core):
    return S[:, core].mean(1)

COV = {k: coverage(SETS[k], CORES[k]) for k in TYPES}
JAC = {}
for k in TYPES[1:]:
    inter = (X & SETS[k]).sum(1); uni = (X | SETS[k]).sum(1)
    JAC[k] = np.where(uni > 0, inter / np.maximum(uni, 1), np.nan)

pr = D["primary"]; ip = np.flatnonzero(pr)
g = D["cov"]["group"].values[ip]
covs = D["cov"].iloc[ip][["age", "female", "education"]].values.astype(float)
conn = np.column_stack([D["density"][ip], D["log_total"][ip]])
LEVELS = {"cov": covs, "cov_conn": np.column_stack([covs, conn])}
pp = pd.DataFrame({"row": ip, "group": g, "n_exceptions": Ni[ip], "density": D["density"][ip], "log_total_sift2": D["log_total"][ip],
                   **{f"coverage_{k}": COV[k][ip] for k in TYPES}, **{f"jaccard_EDR_vs_{k}": JAC[k][ip] for k in TYPES[1:]}})
pp.to_csv(C.OUT / "a1_per_participant.csv", index=False)

jrows = []
for k in TYPES[1:]:
    tab = C.c2_table(JAC[k][ip], g, covs)
    for grp, m in [*[(x, g == x) for x in C.GROUPS], ("all_671", None)]:
        v = JAC[k][ip][m] if m is not None else JAC[k][cd]
        jrows.append(dict(comparator=k, group=grp, n=v.size, median=np.median(v), q1=np.percentile(v, 25), q3=np.percentile(v, 75), mean=v.mean()))
    for nm in C.CNAMES:
        jrows.append(dict(comparator=k, group=nm, delta=tab[nm][0], p=tab[nm][1], q=tab[nm][2]))
pd.DataFrame(jrows).to_csv(C.OUT / "a1_participant_jaccard.csv", index=False)

# ------------------------------------------------------------------ C2 point estimates
c2rows = []; POINT = {}
for k in TYPES:
    y = COV[k][ip]
    for lev, Z in LEVELS.items():
        tab = C.c2_table(y, g, Z)
        for (a, b), nm in zip(C.CONTRASTS, C.CNAMES):
            POINT[(k, lev, nm)] = tab[nm][0]
            c2rows.append(dict(core=k, level=lev, contrast=nm, n_first=int((g == a).sum()), n_second=int((g == b).sum()),
                               mean_coverage_first=y[g == a].mean(), mean_coverage_second=y[g == b].mean(),
                               delta=tab[nm][0], p=tab[nm][1], q=tab[nm][2]))

# ------------------------------------------------------------------ bootstrap (group-stratified, cores fixed)
YP = np.column_stack([COV[k][ip] for k in TYPES])
KEYS = [(k, lev, nm) for k in TYPES for lev in LEVELS for nm in C.CNAMES]

def boot_worker(args):
    ss, nb = args
    rng = np.random.default_rng(ss)
    out = np.empty((nb, len(KEYS)))
    for b in range(nb):
        idx = C.strat_indices(g, rng); gb = g[idx]
        col = 0
        for ki, k in enumerate(TYPES):
            for lev, Z in LEVELS.items():
                ya = C.c2_adjust(YP[idx, ki], gb, Z[idx])
                r = C.c2_contrasts(ya, gb, with_p=False)
                for nm in C.CNAMES:
                    out[b, col] = r[nm][0]; col += 1
    return out

def run_boot(seed, B=2000):
    ch = C.spawn(seed); sizes = [len(x) for x in np.array_split(np.arange(B), C.WORKERS)]
    with Pool(C.WORKERS) as pool:
        res = pool.map(boot_worker, list(zip(ch, sizes)))
    return np.vstack(res)

BOOT = run_boot(2026111801)
kpos = {k: i for i, k in enumerate(KEYS)}
for r in c2rows:
    v = BOOT[:, kpos[(r["core"], r["level"], r["contrast"])]]
    r["boot_lo"], r["boot_hi"] = np.percentile(v, [2.5, 97.5])
pd.DataFrame(c2rows).to_csv(C.OUT / "a1_coverage_c2.csv", index=False)

def reading(lo, hi):
    if lo > 0: return "EDR core has the larger delta"
    if hi < 0: return "strongest-edges core has the larger delta"
    return "cannot be told apart"

drows = []
for k in TYPES[1:]:
    for lev in LEVELS:
        for nm in C.CNAMES:
            dv = BOOT[:, kpos[("EDR", lev, nm)]] - BOOT[:, kpos[(k, lev, nm)]]
            lo, hi = np.percentile(dv, [2.5, 97.5])
            blo, bhi = C.mc_band(dv, 0.025), C.mc_band(dv, 0.975)
            drows.append(dict(comparator=k, level=lev, contrast=nm, delta_EDR=POINT[("EDR", lev, nm)], delta_comparator=POINT[(k, lev, nm)],
                              diff=POINT[("EDR", lev, nm)] - POINT[(k, lev, nm)], boot_lo=lo, boot_hi=hi, share_gt0=(dv > 0).mean(),
                              band_lo_lo=blo[0], band_lo_hi=blo[1], band_hi_lo=bhi[0], band_hi_hi=bhi[1],
                              role="decision" if (k == "a_topN_weight" and lev == "cov") else "secondary", reading=reading(lo, hi)))
ddf = pd.DataFrame(drows)
np.savez_compressed(C.OUT / "a1_boot.npz", boot=BOOT, keys=np.array(["|".join(k) for k in KEYS]))
print(ddf[["comparator", "level", "contrast", "diff", "boot_lo", "boot_hi", "reading"]].to_string(), flush=True)

# ------------------------------------------------------------------ Monte Carlo replicates of the paired bootstrap (other seeds)
mc = []
for rep in range(N_MC):
    Bt = run_boot(900000 + rep)
    for k in TYPES[1:]:
        for lev in LEVELS:
            for nm in C.CNAMES:
                dv = Bt[:, kpos[("EDR", lev, nm)]] - Bt[:, kpos[(k, lev, nm)]]
                lo, hi = np.percentile(dv, [2.5, 97.5])
                mc.append(dict(rep=rep, comparator=k, level=lev, contrast=nm, boot_lo=lo, boot_hi=hi, reading=reading(lo, hi)))
    for key_ in KEYS:
        lo, hi = np.percentile(Bt[:, kpos[key_]], [2.5, 97.5])
        mc.append(dict(rep=rep, comparator="delta:" + key_[0], level=key_[1], contrast=key_[2], boot_lo=lo, boot_hi=hi, reading=""))
mcdf = pd.DataFrame(mc); mcdf.to_csv(C.OUT / "a1_mc_reps.csv", index=False)
if N_MC:
    agg = mcdf[~mcdf.comparator.str.startswith("delta:")].groupby(["comparator", "level", "contrast"]).agg(
        lo_sd=("boot_lo", "std"), hi_sd=("boot_hi", "std"), lo_mean=("boot_lo", "mean"), hi_mean=("boot_hi", "mean"),
        share_reading_cannot=("reading", lambda s: (s == "cannot be told apart").mean())).reset_index()
    ddf = ddf.merge(agg, on=["comparator", "level", "contrast"], how="left")
ddf.to_csv(C.OUT / "a1_delta_difference.csv", index=False)

# ------------------------------------------------------------------ controls-only splits (500)
cn = np.flatnonzero(g == "CN"); half = cn.size // 2
SP = {k: SETS[k][ip] for k in TYPES}

def split_worker(args):
    ss, ns = args
    rng = np.random.default_rng(ss)
    res = []
    for _ in range(ns):
        perm = rng.permutation(cn); disc = perm[:half]
        test = np.setdiff1d(np.arange(ip.size), disc); gt = g[test]
        cs = {k: SP[k][disc].mean(0) > 0.5 for k in TYPES}
        rec = {}
        for k in TYPES:
            y = SP[k][test][:, cs[k]].mean(1)
            rec[(k, "size")] = cs[k].sum()
            rec[(k, "jac_full")] = (cs[k] & CORES[k]).sum() / (cs[k] | CORES[k]).sum()
            rec[(k, "jac_edr")] = (cs[k] & cs["EDR"]).sum() / (cs[k] | cs["EDR"]).sum()
            for lev, Z in LEVELS.items():
                r = C.c2_contrasts(C.c2_adjust(y, gt, Z[test]), gt)
                for nm in C.CNAMES:
                    rec[(k, lev, nm, "d")], rec[(k, lev, nm, "p")] = r[nm]
        res.append(rec)
    return res

ch = C.spawn(2026111802); sizes = [len(x) for x in np.array_split(np.arange(500), C.WORKERS)]
with Pool(C.WORKERS) as pool:
    SPL = sum(pool.map(split_worker, list(zip(ch, sizes))), [])
crow = []
for k in TYPES:
    for lev in LEVELS:
        for nm in C.CNAMES:
            d_ = np.array([s[(k, lev, nm, "d")] for s in SPL]); p_ = np.array([s[(k, lev, nm, "p")] for s in SPL])
            r = dict(core=k, level=lev, contrast=nm, delta_median=np.median(d_), delta_lo=np.percentile(d_, 2.5), delta_hi=np.percentile(d_, 97.5),
                     p_median=np.median(p_), share_p_below_05=(p_ < 0.05).mean(), supported=(p_ < 0.05).mean() > 0.5,
                     core_size_median=np.median([s[(k, "size")] for s in SPL]), jac_full_median=np.median([s[(k, "jac_full")] for s in SPL]),
                     jac_edr_median=np.median([s[(k, "jac_edr")] for s in SPL]))
            if k != "EDR":
                dd = np.array([s[("EDR", lev, nm, "d")] - s[(k, lev, nm, "d")] for s in SPL])
                r.update(diff_median=np.median(dd), diff_lo=np.percentile(dd, 2.5), diff_hi=np.percentile(dd, 97.5), share_diff_gt0=(dd > 0).mean())
            crow.append(r)
pd.DataFrame(crow).to_csv(C.OUT / "a1_controls_only.csv", index=False)
spl_keys = sorted({k for s in SPL for k in s if len(k) == 4}, key=str)
np.savez_compressed(C.OUT / "a1_splits.npz", keys=np.array(["|".join(k) for k in spl_keys]),
                    vals=np.array([[s[k] for k in spl_keys] for s in SPL], float))

# ------------------------------------------------------------------ within site
site = D["site"][ip]
wrows = []
for k in TYPES:
    for lev, ex in (("cov", None), ("cov_conn", conn)):
        for nm, v in C.within_site(100 * COV[k][ip], g, covs, site, ex).items():
            wrows.append(dict(quantity=f"coverage {k}", level=lev, contrast=nm, est=v[0], lo=v[1], hi=v[2], p=v[3]))
cnm = g == "CN"
Zs = {k: (COV[k][ip] - COV[k][ip][cnm].mean()) / COV[k][ip][cnm].std(ddof=1) for k in TYPES}
for k in TYPES[1:]:
    for lev, ex in (("cov", None), ("cov_conn", conn)):
        for nm, v in C.within_site(Zs["EDR"] - Zs[k], g, covs, site, ex).items():
            wrows.append(dict(quantity=f"SMD EDR minus SMD {k}", level=lev, contrast=nm, est=v[0], lo=v[1], hi=v[2], p=v[3]))
pd.DataFrame(wrows).to_csv(C.OUT / "a1_within_site.csv", index=False)
checks["seconds"] = round(time.time() - T0)
pd.Series(checks).to_json(C.OUT / "a1_checks.json", indent=1)
print("done", checks["seconds"], "s", flush=True)
