"""Diagnosis only: replay the ORIGINAL run's random stream (seed -> SeedSequence.spawn(16) -> int(generate_state(1)[0]) ->
default_rng; 125 resamples per worker; rng.choice per group CN, MCI, AD) through THIS check's own coverage / C2 code.
If the original intervals are reproduced exactly, the original's small offset from the Monte Carlo centre is its seed draw.
Seeding scheme read from the original code after the independent numbers were produced."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import chk_common as C
import numpy as np, pandas as pd

D = C.load(); X, _, _ = C.exception_rule(D["L"], D["W"], D["present"])
pp = pd.read_csv(C.OUT / "a1_per_participant.csv")                    # this check's own coverage values
g = pp.group.values; ip = pp.row.values
covs = D["cov"].iloc[ip][["age", "female", "education"]].values.astype(float)
conn = np.column_stack([D["density"][ip], D["log_total"][ip]])
LEV = {"cov": covs, "cov_conn": np.column_stack([covs, conn])}
TYPES = ["EDR", "a_topN_weight", "b_fixedN_weight", "c_topN_residual"]
seeds = np.random.SeedSequence(2026111801).spawn(16)
BT = {}
for s in seeds:
    rng = np.random.default_rng(int(s.generate_state(1)[0]))
    for _ in range(125):
        idx = np.concatenate([rng.choice(np.flatnonzero(g == k), int((g == k).sum())) for k in C.GROUPS])
        for k in TYPES:
            for lev, Z in LEV.items():
                r = C.c2_contrasts(C.c2_adjust(pp[f"coverage_{k}"].values[idx], g[idx], Z[idx]), g[idx], with_p=False)
                for nm in C.CNAMES:
                    BT.setdefault((k, lev, nm), []).append(r[nm][0])
od = pd.read_csv(C.ORIG / "A1/results/A1_delta_difference.csv"); oc = pd.read_csv(C.ORIG / "A1/results/A1_coverage_c2.csv")
mx = 0.0
for _, o in od.iterrows():
    dv = np.array(BT[("EDR", o.level, o.contrast)]) - np.array(BT[(o.comparator, o.level, o.contrast)])
    lo, hi = np.percentile(dv, [2.5, 97.5]); mx = max(mx, abs(lo - o.boot_lo), abs(hi - o.boot_hi))
for _, o in oc.iterrows():
    lo, hi = np.percentile(BT[(o.core, o.level, o.contrast)], [2.5, 97.5]); mx = max(mx, abs(lo - o.boot_lo), abs(hi - o.boot_hi))
print("replayed original stream: max |difference| over all 84 bootstrap interval ends =", mx)
