"""Own Phase 2 (length bins, rank-based and mean-based slopes, the short-minus-long statistic under four cut-off schemes) for one
ruler and condition, with the engine's seed (20261025) and B = 2,000, the random stream consumed in the engine's order
(SPEC_A4: 'one generator consumed in order by the slope and cut-off blocks'), so that the draws can be compared one by one.

Inputs: the root's edge cache (lengths = this check's own arrays up to one float32 ulp, diffusion and SIFT2 identical:
build_edges.py), covariates.csv / qc.csv (identical in the three roots), the class boundaries (= this check's own,
rulers_check.py). Output: out/p2_<ruler>_<cond>.npz (draws), out/p2_<ruler>_<cond>_cutoffs.csv, _interaction.csv.

  python p2_check.py <MNI|PP|CTRL> <P0|P2|P2site> [B] [seed]
"""
import sys
import chk_common as K
import numpy as np, pandas as pd

RUL, COND = sys.argv[1], sys.argv[2]
B = int(sys.argv[3]) if len(sys.argv) > 3 else 2000
SEED = int(sys.argv[4]) if len(sys.argv) > 4 else 20261025
TAG = f"{RUL}_{COND}" + ("" if SEED == 20261025 and B == 2000 else f"_B{B}_s{SEED}")
rng = np.random.default_rng(SEED)
E = np.load(K.RUN[RUL] / "phase2/edges_uniform_v3.npz", allow_pickle=True)
cov, qc = K.covariates(RUL)
cov = cov.loc[E["sid"]]; qc = qc.reindex(cov.index)
SIGN = {"FA": -1, "MD": 1, "RD": 1, "AxD": 1}
KEY = {"FA": "fa", "MD": "md", "RD": "rd", "AxD": "ad"}
L = E["len"].astype(float); ni, nj = E["net_i"], E["net_j"]; ei, ej = E["i"], E["j"]

lab = cov.group.isin(K.LABELLED).values
a34 = (cov.phase.values == "ADNI-3") & (qc.qc_fail.values == 0)
if COND == "P0":
    keep = (qc.in_cohort.values == 1) & lab; covs = None
else:
    keep = a34 & lab; covs = list(K.COVS)
cv = cov[keep].copy()
if COND == "P2site":                                  # site fixed effects: first three digits of the identifier, reference = largest
    site = pd.Series([s[:3] for s in cv.index], index=cv.index)
    big = site.value_counts().sort_index().idxmax()
    for s_ in sorted(site.unique()):
        if s_ != big:
            cv[f"site_{s_}"] = (site == s_).astype(float)
    covs = covs + [c for c in cv.columns if c.startswith("site_")]
if covs:
    cv = cv.dropna(subset=covs)
rows = np.flatnonzero(np.isin(cov.index, cv.index)); g = cov.group.values[rows]
cv = cv.loc[cov.index[rows]]
Z = cv[covs].values.astype(float) if covs else None
VAL = {m: E[k][rows].astype(float) for m, k in KEY.items()}
if COND != "P0":                                      # impossible single edge values set to missing
    for m in VAL:
        bad = ((VAL[m] > 1) | (VAL[m] < 0.05)) if m == "FA" else (VAL[m] > 3e-3)
        VAL[m][bad] = np.nan
LEN = L[rows]


def adj(X):
    return K.adjust_cols(X, g, Z) if Z is not None else X


# ---------------- bins (deciles of CN lengths)
cn_all = (cov.group.values == "CN") & (qc.in_cohort.values == 1)
pool = L[cn_all & (a34 if COND != "P0" else True)]
pool = pool[np.isfinite(pool)]
cuts = np.percentile(pool, np.linspace(0, 100, 11)); cuts[0], cuts[-1] = 0, np.inf
centres = np.array([np.median(pool[(pool > cuts[k]) & (pool <= cuts[k + 1])]) for k in range(10)])
REG = {"Whole brain": np.ones(len(ei), bool), "Limbic": (ni == "Limbic") | (nj == "Limbic")}
binvals = {}
for reg, em in REG.items():
    for m in K.MEAS:
        X = np.full((len(rows), 10), np.nan)
        for k in range(10):
            inb = (LEN > cuts[k]) & (LEN <= cuts[k + 1]) & em[None, :]
            v = np.where(inb, VAL[m], np.nan); n = np.isfinite(v).sum(1)
            X[:, k] = np.where(n >= 3, np.nansum(v, 1) / np.maximum(n, 1), np.nan)
        binvals[(reg, m)] = adj(X)
lx = np.log2(centres); lx = lx - lx.mean()


def ols_slope(x, y):
    xm = x - x.mean()
    return float((xm * (y - y.mean())).sum() / (xm ** 2).sum())


def eslope(dv, m):
    e = -SIGN[m] * dv; ok = np.isfinite(e)
    return ols_slope(lx[ok], e[ok]) if ok.sum() >= 5 else np.nan


draws, inter = {}, []
for reg in REG:
    for m in K.MEAS:
        X = binvals[(reg, m)]
        Xcn = X[g == "CN"]; mu = np.nanmean(Xcn, 0); sd = np.nanstd(Xcn, 0, ddof=1)
        Zs = (X - mu) / sd
        slope = np.full(len(rows), np.nan)
        for p in range(len(rows)):
            ok = np.isfinite(Zs[p])
            if ok.sum() >= 5:
                slope[p] = ols_slope(lx[ok], Zs[p, ok])
        for a, b in K.CONTRASTS:
            ia, ib = np.flatnonzero(g == a), np.flatnonzero(g == b)
            d = K.cliff_cols(X[ia], X[ib], 5)
            boots = np.empty((B, 10))
            for t in range(B):
                boots[t] = K.cliff_cols(X[rng.choice(ia, len(ia))], X[rng.choice(ib, len(ib))], 5)
            Id = eslope(d, m); Id_boot = np.array([eslope(bb, m) for bb in boots])
            pab = np.concatenate([ia, ib]); Id_perm = np.empty(B)
            for t in range(B):
                pp = rng.permutation(pab); Id_perm[t] = eslope(K.cliff_cols(X[pp[:len(ia)]], X[pp[len(ia):]], 5), m)
            sa, sb = slope[ia], slope[ib]; sa, sb = sa[np.isfinite(sa)], sb[np.isfinite(sb)]
            I = SIGN[m] * (sb.mean() - sa.mean())
            both = np.concatenate([sa, sb]); na = len(sa)
            perm = np.empty(B)
            for t in range(B):
                q = rng.permutation(both); perm[t] = SIGN[m] * (np.mean(q[na:]) - np.mean(q[:na]))
            boot = np.empty(B)
            for t in range(B):
                xb = rng.choice(sb, len(sb)).mean(); xa = rng.choice(sa, len(sa)).mean(); boot[t] = SIGN[m] * (xb - xa)
            fin = np.isfinite(Id_perm)
            key = f"B|{reg}|{m}|{a}-{b}"
            draws[key + "|I_delta"] = Id_boot; draws[key + "|I"] = boot
            inter.append(dict(region=reg, measure=m, contrast=f"{a}-{b}", I_delta=Id, I_delta_lo=np.nanpercentile(Id_boot, 2.5),
                              I_delta_hi=np.nanpercentile(Id_boot, 97.5), I_delta_lo90=np.nanpercentile(Id_boot, 5),
                              I_delta_hi90=np.nanpercentile(Id_boot, 95),
                              I_delta_p=(np.sum(np.abs(Id_perm[fin]) >= abs(Id)) + 1) / (fin.sum() + 1), I=I,
                              lo=np.percentile(boot, 2.5), hi=np.percentile(boot, 97.5), lo90=np.percentile(boot, 5), hi90=np.percentile(boot, 95),
                              p_perm=(np.sum(np.abs(perm) >= abs(I)) + 1) / (B + 1), n_first=len(sa), n_second=len(sb)))
        print("slopes", reg, m, flush=True)

# ---------------- cut-off schemes for the short-minus-long statistic
th = K.rcsv(K.RUN[RUL] / "scratch_tree/17_edr_exceptions/edr_exception_thresholds.csv").iloc[0]
own = K.json.load(open(K.OUT / "rulers_check.json"))[RUL]
assert own["q1"] == float(th.short_max_mm) and own["q3"] == float(th.long_min_mm)
pc = L[cn_all]; pc = pc[np.isfinite(pc)]
SCH = {"Quartiles (published)": (float(th.short_max_mm), float(th.long_min_mm)),
       "Terciles": tuple(np.percentile(pc, [100 / 3, 200 / 3])), "Quintiles": tuple(np.percentile(pc, [20, 80])), "Fixed 70 / 140 mm": (70.0, 140.0)}
NN = 166
inc = np.zeros((len(ei), NN)); inc[np.arange(len(ei)), ei] = 1; inc[np.arange(len(ei)), ej] = 1
node_net = {}
for k_, n_ in zip(ei, ni): node_net[k_] = n_
for k_, n_ in zip(ej, nj): node_net[k_] = n_
netsel = {n: np.array([node_net.get(k) == n for k in range(NN)]) for n in K.NETS}


def net_values(cls):
    cols, keys = [], []
    for m in K.MEAS:
        v = VAL[m]; ok = np.isfinite(v) & cls
        S = np.where(ok, v, 0) @ inc; C = ok.astype(float) @ inc
        for n in K.NETS:
            s_, c_ = S[:, netsel[n]].sum(1), C[:, netsel[n]].sum(1)
            cols.append(np.where(c_ > 0, s_ / np.maximum(c_, 1), np.nan)); keys.append((n, m))
    return np.column_stack(cols), keys


cut = []
for sch, (smax, lmin) in SCH.items():
    Xs, keys = net_values(LEN <= smax); Xl, _ = net_values(LEN > lmin)
    Xs, Xl = adj(Xs), adj(Xl)
    el = [c for c in range(len(keys)) if all(np.isfinite(Xs[g == k, c]).sum() >= 5 and np.isfinite(Xl[g == k, c]).sum() >= 5
                                           for k in ("CN", "MCI", "AD"))]
    Xs, Xl = Xs[:, el], Xl[:, el]; sgn = np.array([-SIGN[keys[c][1]] for c in el], float)   # e = +delta FA, -delta MD/RD/AxD
    for a, b in K.CONTRASTS:
        ia, ib = np.flatnonzero(g == a), np.flatnonzero(g == b)
        rs, rl = K.cliff_cols(Xs[ia], Xs[ib], 5), K.cliff_cols(Xl[ia], Xl[ib], 5)
        ok = np.isfinite(rs) & np.isfinite(rl)
        ds, dl = np.abs(rs), np.abs(rl)
        bs = np.empty(B); bsg = np.empty(B)
        for t in range(B):
            pa, pb = rng.choice(ia, len(ia)), rng.choice(ib, len(ib))
            s_, l_ = K.cliff_cols(Xs[pa], Xs[pb], 5), K.cliff_cols(Xl[pa], Xl[pb], 5); o = np.isfinite(s_) & np.isfinite(l_)
            bs[t] = np.abs(s_[o]).mean() - np.abs(l_[o]).mean()
            bsg[t] = (sgn[o] * s_[o]).mean() - (sgn[o] * l_[o]).mean()
        key = f"C|{sch}|{a}-{b}"
        draws[key + "|diff"] = bs; draws[key + "|signed"] = bsg
        signed_obs = (sgn[ok] * rs[ok]).mean() - (sgn[ok] * rl[ok]).mean()
        cut.append(dict(scheme=sch, short_max_mm=smax, long_min_mm=lmin, contrast=f"{a}-{b}", n_cells=int(ok.sum()), sr_mean=ds[ok].mean(),
                        lr_mean=dl[ok].mean(), diff=ds[ok].mean() - dl[ok].mean(), lo=np.percentile(bs, 2.5), hi=np.percentile(bs, 97.5),
                        lo90=np.percentile(bs, 5), hi90=np.percentile(bs, 95), sr_gt_lr=int((ds[ok] > dl[ok]).sum()), signed_obs=signed_obs,
                        n_first=len(ia), n_second=len(ib)))
    print("scheme", sch, flush=True)

pd.DataFrame(cut).to_csv(K.OUT / f"p2_{TAG}_cutoffs.csv", index=False)
pd.DataFrame(inter).to_csv(K.OUT / f"p2_{TAG}_interaction.csv", index=False)
np.savez_compressed(K.OUT / f"p2_{TAG}.npz", index=np.array(list(draws)), **{f"k{i}": v for i, v in enumerate(draws.values())})
K.dump(dict(n={k: int(v) for k, v in pd.Series(g).value_counts().items()}, bins=list(cuts[1:-1]), centres=list(centres),
            schemes={k: list(v) for k, v in SCH.items()}, covariates=covs if covs is None else len(covs)), f"p2_{TAG}_notes.json")
print("done", TAG, dict(pd.Series(g).value_counts()))
