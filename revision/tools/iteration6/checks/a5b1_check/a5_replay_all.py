"""Exact replay of the run's shuffle stream for all 41 corrected permutation tests (P = 500), with this check's own
pipeline. The stream key is the reading of 'SeedSequence [20261118, score x group, comparison]' that a5_replay.py found
to reproduce the run's null distributions: [20261118, score index * 4 + group index, comparison id]; strata in sorted
order (vendor first). -> out/a5_perm_P500_flat.csv"""
import time
import chk_env as E
import numpy as np, pandas as pd, pickle
from joblib import Parallel, delayed
import a5_check as A

Ts = A.all_tasks(); main = pickle.load(open(E.OUT / "a5_main.pkl", "rb")); t0 = time.time()
specs, jobs = [], []
for T in Ts:
    Pall = main[(T["target"], T["group"] or "all")]
    for ka, kb, lab, cid, sname in A.perm_tests(T):
        Xb, Fi, fitted, resid = A.fl_parts(T, ka, kb)
        base = np.mean([A.score(T["kind"], T["y"], Pall[kb][r]) for r in range(A.PERM_REPEATS)])
        key = [20261118, A.TLIST.index(T["target"]) * 4 + A.GROUPS.index(T["group"]), cid]
        perms = A.shuffles(lab, 500, np.random.SeedSequence(key))
        si = len(specs); specs.append((T["target"], T["group"] or "all", A.kstr(ka), A.kstr(kb), sname))
        jobs += [(si, delayed(A.perm_chunk)(T, ka, Xb, fitted, resid, perms[c:c + 25], base)) for c in range(0, 500, 25)]
with Parallel(n_jobs=E.WORKERS, batch_size=1) as pool:
    res = pool(j[1] for j in jobs)
obs = pd.read_csv(E.OUT / "a5_perm_P2000_s777.csv").set_index(["target", "group", "model", "versus"]).perm_obs
rows = []
for si, (t, g, a, b, sname) in enumerate(specs):
    null = np.concatenate([r for j, r in zip(jobs, res) if j[0] == si]); o = obs.loc[(t, g, a, b)]
    rows.append(dict(target=t, group=g, model=a, versus=b, perm_strata=sname, perm_n=len(null), perm_obs=o, n_ge=int((null >= o).sum()),
                     perm_p=(1 + (null >= o).sum()) / 501, perm_null_mean=null.mean(), perm_null_hi=np.percentile(null, 95)))
pd.DataFrame(rows).to_csv(E.OUT / "a5_perm_P500_flat.csv", index=False)
print(f"replay done in {time.time() - t0:.0f} s")
