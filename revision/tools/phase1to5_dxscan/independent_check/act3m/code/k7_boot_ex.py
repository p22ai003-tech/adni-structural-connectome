"""Seed fragility of the exception-edge short-minus-long interval (C2): raw bootstrap replicates for EX CN-AD and MCI-AD
with a given seed, saved so that several seeds can be pooled into one large-B interval. Uses k3_phase1_v2.py's functions.
  k7_boot_ex.py <run_dir> <seed> <B> <out.npz>"""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import k3_phase1_v2 as K

run, seed, B, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
cv, Xc, g, _ = K.load(run)
Xa = K.adjust(Xc, cv, g)
M = Xa.values.astype(float); cl = K.cells(Xa, "EX")
rng = np.random.default_rng(seed)
res = {}
for a, b in (("CN", "AD"), ("MCI", "AD")):
    ia = np.flatnonzero((g == a).values); ib = np.flatnonzero((g == b).values)
    res[f"{a}-{b}"] = np.array([K.srlr_stat(M, rng.choice(ia, len(ia)), rng.choice(ib, len(ib)), cl)[0] for _ in range(B)])
np.savez(out, **res)
print({k: (round(float(np.percentile(v, 2.5)), 4), round(float(np.percentile(v, 97.5)), 4)) for k, v in res.items()})
