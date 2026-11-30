"""Diagnostic only: try other readings of the spec's shuffle-stream key 'SeedSequence [20261118, score x group, comparison]'
on a few tests (P = 500) to see whether the original null distributions are reproduced exactly.
Usage: python a5_replay.py <scheme> <target|group|cid> ...
  scheme 'flat'   SeedSequence([20261118, target_index * 4 + group_index, cid])
         'task'   SeedSequence([20261118, index of the task in the run's task list, cid])
  strata labels: vendor first ('GEx...'), as in a5_check.py."""
import sys
import chk_env as E
import numpy as np, pandas as pd, pickle
from joblib import Parallel, delayed
import a5_check as A

scheme = sys.argv[1]; want = sys.argv[2:]
Ts = A.all_tasks(); main = pickle.load(open(E.OUT / "a5_main.pkl", "rb"))
orig = pd.read_csv(E.RUN_A5 / "comparisons.csv"); orig = orig[orig.perm_p.notna()]
rows = []
with Parallel(n_jobs=E.WORKERS, batch_size=1) as pool:
    for tix, T in enumerate(Ts):
        for ka, kb, lab, cid, sname in A.perm_tests(T):
            tag = f"{T['target']}|{T['group'] or 'all'}|{cid}"
            if tag not in want: continue
            ti, gi = A.TLIST.index(T["target"]), A.GROUPS.index(T["group"])
            key = [20261118, ti * 4 + gi, cid] if scheme == "flat" else [20261118, tix, cid]
            Xb, Fi, fitted, resid = A.fl_parts(T, ka, kb)
            base = np.mean([A.score(T["kind"], T["y"], main[(T["target"], T["group"] or "all")][kb][r]) for r in range(A.PERM_REPEATS)])
            perms = A.shuffles(lab, 500, np.random.SeedSequence(key))
            null = np.concatenate(pool(delayed(A.perm_chunk)(T, ka, Xb, fitted, resid, perms[c:c + 25], base) for c in range(0, 500, 25)))
            o = orig[(orig.target == T["target"]) & (orig.group == (T["group"] or "all")) & (orig.model == A.kstr(ka))].iloc[0]
            rows.append(dict(test=tag, scheme=scheme, null_mean=null.mean(), null_mean_orig=o.perm_null_mean, null_hi=np.percentile(null, 95), null_hi_orig=o.perm_null_hi))
print(pd.DataFrame(rows).to_string())
