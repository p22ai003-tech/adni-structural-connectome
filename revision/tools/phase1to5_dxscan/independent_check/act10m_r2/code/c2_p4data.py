"""Independent check 2: which p4_data.csv columns differ (counts only) between iteration 4 (frozen) and
(a) the aborted unpinned off start, (b) the pinned off run, (c) the scan run (it4 PHC rule), (d) the scan run with the PHC fix.
Also: group column of the scan run vs my own mapping from dx_at_scan.csv."""
import json
from pathlib import Path
import numpy as np, pandas as pd

CH = Path("/data/derivatives/recipe_v4/chains")
DX = pd.read_csv("/data/derivatives/recipe_v4/cohort/dx_at_scan/dx_at_scan.csv").set_index("subject_id").dx


def diffcols(a, b):
    a, b = a.align(b, join="outer", axis=0)
    out = {}
    for c in sorted(set(a.columns) | set(b.columns)):
        if c not in a or c not in b:
            out[c] = "only one side"; continue
        x, y = a[c], b[c]
        if x.dtype.kind in "fiub" and y.dtype.kind in "fiub":
            eq = (x == y) | (x.isna() & y.isna())
        else:
            eq = x.astype(str) == y.astype(str)
        n = int((~eq).sum())
        if n:
            out[c] = n
    return out


res = {}
for root in ("act10m_r2", "act10m_noflag_r2"):
    fz = pd.read_csv(CH / root / "phase4/p4_data.csv", index_col=0)
    r = {"rows_frozen": len(fz)}
    variants = {"off_pinned": CH / root / "phase1to5_dxscan/off/phase4/p4_data.csv",
                "scan_it4rule": CH / root / "phase1to5_dxscan/scan/phase4/p4_data.csv",
                "scan_phcfix": CH / root / "phase1to5_dxscan/scan/phase4_phcfix/p4_data.csv"}
    ab = CH / root / "phase1to5_dxscan/_aborted/off_run2_cpu_default/phase4/p4_data.csv"
    if ab.is_file():
        variants["aborted_unpinned_off"] = ab
    for k, p in variants.items():
        d = pd.read_csv(p, index_col=0)
        r[k] = dict(rows=len(d), same_index=bool(d.index.equals(fz.index)), differing_cells_by_column=diffcols(fz, d))
        if k.startswith("scan"):
            mine = pd.Series(d.index.map(DX), index=d.index)
            mine = mine.where(mine.isin(["CN", "MCI", "AD"]), "(no diagnosis at the scan)")
            r[k]["group_equals_my_dx_mapping"] = bool((mine.astype(str) == d.group.astype(str)).all())
            r[k]["group_counts"] = d.group.value_counts().to_dict()
    res[root] = r
print(json.dumps(res, indent=1, default=str))
