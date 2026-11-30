"""Replay of the run's R2 bootstrap stream with this check's own resampling and rho code: one generator per reference
(seed 20261118), measures in the outer loop and contrasts in the inner loop, 2,000 fresh paired resamples per cell (one draw
within each of the two groups). Found from the FA rows, which already agreed exactly with this check's first stream (FA is
the first measure in both orders). -> out/b2c_rho_replay.csv"""
import b2c_env as E
import numpy as np, pandas as pd
import b2c_effects as F

EF, XA = {}, {}
for v in ("a", "b", "ann"):
    EF[v], XA[v], _ = F.effects(v)
jcol = {f: k for k, f in enumerate(F.FEAT)}; g = F.g; rows = []
for ref in ("a", "ann"):
    rng = np.random.default_rng(20261118)
    for m in E.MEAS:
        for a, b in E.CONTRASTS:
            ct = f"{a}-{b}"; ia, ib = np.flatnonzero(g == a), np.flatnonzero(g == b)
            r_ = EF[ref][(EF[ref].contrast == ct) & (EF[ref].measure == m)].set_index("network")
            b_ = EF["b"][(EF["b"].contrast == ct) & (EF["b"].measure == m)].set_index("network")
            S = [n for n in E.NETS if r_.loc[n, "q"] < 0.05]
            draws = [(rng.choice(ia, len(ia)), rng.choice(ib, len(ib))) for _ in range(2000)]
            if not S: rows.append(dict(reference=ref, measure=m, contrast=ct, lo=np.nan, hi=np.nan)); continue
            s = np.array([np.sign(r_.loc[n, "delta"]) for n in S]); cj = [jcol[(n, m)] for n in S]
            bs = np.array([np.sum(s * np.array([F.cliff(XA["b"][pa, c], XA["b"][pb, c]) for c in cj])) /
                           np.sum(s * np.array([F.cliff(XA[ref][pa, c], XA[ref][pb, c]) for c in cj])) for pa, pb in draws])
            lo, hi = np.nanpercentile(bs, [2.5, 97.5])
            rows.append(dict(reference="a_nn" if ref == "ann" else ref, measure=m, contrast=ct, lo=lo, hi=hi, n_inf=int(np.isinf(bs).sum())))
R = pd.DataFrame(rows)
run = pd.read_csv("/data/derivatives/recipe_v4/chains/act10m_r2/iteration6/B2/r2_retained_share.csv"); run["reference"] = run.reference.replace({"ann": "a_nn"})
x = R.merge(run[["reference", "measure", "contrast", "lo", "hi"]], on=["reference", "measure", "contrast"], suffixes=("", "_run"))
R.to_csv(E.OUT / "b2c_rho_replay.csv", index=False)
print(len(x), "lo max abs diff", np.abs(x.lo - x.lo_run).max(), "hi max abs diff", np.abs(x.hi - x.hi_run).max(), "bootstrap ratios infinite:", int(R.n_inf.sum()))
print(x[(x.measure == "RD") & (x.contrast == "CN-MCI")].to_string())
