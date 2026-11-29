"""Monte Carlo stability of the frozen R2 wordings in the two cells nearest the 0.80 thresholds (RD CN-MCI upper bound;
FA MCI-AD lower bound), reference (a): 200 seeds x 2,000 paired resamples. -> out/b2c_seed_cells.csv"""
import b2c_env as E
import numpy as np, pandas as pd
from joblib import Parallel, delayed
import b2c_effects as F

EF, XA = {}, {}
for v in ("a", "b"):
    EF[v], XA[v], _ = F.effects(v)
jcol = {f: k for k, f in enumerate(F.FEAT)}; g = F.g


def cell(m, a, b, seed):
    ct = f"{a}-{b}"; ia, ib = np.flatnonzero(g == a), np.flatnonzero(g == b)
    r_ = EF["a"][(EF["a"].contrast == ct) & (EF["a"].measure == m)].set_index("network")
    S = [n for n in E.NETS if r_.loc[n, "q"] < 0.05]; s = np.array([np.sign(r_.loc[n, "delta"]) for n in S]); cj = [jcol[(n, m)] for n in S]
    rng = np.random.default_rng(np.random.SeedSequence([777, seed])); bs = np.empty(2000)
    for t in range(2000):
        pa, pb = rng.choice(ia, len(ia)), rng.choice(ib, len(ib))
        bs[t] = np.sum(s * np.array([F.cliff(XA["b"][pa, c], XA["b"][pb, c]) for c in cj])) / np.sum(s * np.array([F.cliff(XA["a"][pa, c], XA["a"][pb, c]) for c in cj]))
    lo, hi = np.nanpercentile(bs, [2.5, 97.5]); return dict(measure=m, contrast=ct, seed=seed, lo=lo, hi=hi)


R = pd.DataFrame(Parallel(n_jobs=E.WORKERS, batch_size=1)(delayed(cell)(m, a, b, s) for m, a, b in (("RD", "CN", "MCI"), ("FA", "MCI", "AD")) for s in range(200)))
R.to_csv(E.OUT / "b2c_seed_cells.csv", index=False)
for (m, ct), d in R.groupby(["measure", "contrast"]):
    print(m, ct, "lo", d.lo.quantile([0, .5, 1]).round(4).tolist(), "hi", d.hi.quantile([0, .5, 1]).round(4).tolist(),
          "share hi < 0.80:", (d.hi < 0.80).mean(), "share lo >= 0.80:", (d.lo >= 0.80).mean())
