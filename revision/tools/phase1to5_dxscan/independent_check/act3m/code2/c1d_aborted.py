"""Item 1: the aborted Zen-3-pinned switch-off start (_aborted/off_isa_pinned_zen3) against frozen act3m: per phase, files
identical / differing; for differing CSVs the number of differing numeric cells and max |diff|, non-numeric cell changes. Counts only."""
import hashlib, os, sys
from pathlib import Path
import numpy as np, pandas as pd
R = Path("/data/derivatives/recipe_v4/chains/act3m"); A = R / "phase1to5_dxscan/_aborted/off_isa_pinned_zen3"
sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
for ph in ["phase1", "phase2", "phase3", "phase4", "phase5"]:
    if not (A / ph).exists(): continue
    same = diff = 0; det = []
    for dp, dn, fn in os.walk(A / ph):
        for f in fn:
            p = Path(dp) / f; q = R / p.relative_to(A)
            if not q.exists(): continue
            if sha(p) == sha(q): same += 1; continue
            diff += 1
            if p.suffix == ".csv":
                a, b = pd.read_csv(q), pd.read_csv(p)
                if a.shape != b.shape: det.append((str(p.relative_to(A)), "shape")); continue
                num = a.select_dtypes("number").columns; nn = 0; mx = 0.0
                for c in a.columns:
                    if c in num and c in b.select_dtypes("number").columns:
                        x, y = a[c].values.astype(float), b[c].values.astype(float); m = ~((x == y) | (np.isnan(x) & np.isnan(y)))
                        nn += int(m.sum()); mx = max(mx, float(np.nanmax(np.abs(x - y))) if m.any() else 0)
                    else:
                        nn += int((a[c].astype(str) != b[c].astype(str)).sum())
                det.append((str(p.relative_to(A)), nn, f"{mx:.2g}"))
            else:
                det.append((str(p.relative_to(A)), "non-csv"))
    print(ph, "identical", same, "differ", diff)
    for d in det: print("   ", d)
