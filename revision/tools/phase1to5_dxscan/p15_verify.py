"""Reproduction check: the switch-OFF run of the label-switched copies against iteration 4's frozen outputs, file by file.

  p15_verify.py <root>      -> <root>/phase1to5_dxscan/off/verify/verify_files.csv, verify_summary.json, VERIFY.md

For every file under phase1..phase5 of the frozen root and of <run>/phase1..phase5:
  identical      byte for byte
  noise          same shape and labels, every text cell equal, every number equal up to |diff| <= 1e-9 * max(1, |value|)
  DIFFERS        anything else (details: cells differing, largest absolute / relative difference, columns involved)
  figure         a PNG that is not byte-identical (not judged; figures are drawn from the tables checked above)
  not produced   in the frozen folder only (logs, notebooks, ...); new = in this run only
Only column names and counts are written; no row labels (some tables are indexed by participant).
"""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

CHAINS = Path("/data/derivatives/recipe_v4/chains")
REL = 1e-9


def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def num_diff(x: np.ndarray, y: np.ndarray):
    x = x.astype(float); y = y.astype(float)
    both = np.isnan(x) & np.isnan(y)
    eq = (x == y) | both
    d = np.where(eq, 0.0, np.abs(x - y))
    d = np.where(np.isnan(d), np.inf, d)                       # NaN on one side only
    scale = np.maximum(1.0, np.maximum(np.abs(np.nan_to_num(x)), np.abs(np.nan_to_num(y))))
    rel = d / scale
    return int((~eq).sum()), float(d.max()) if d.size else 0.0, float(rel.max()) if rel.size else 0.0


def cmp_csv(a: Path, b: Path) -> dict:
    A = pd.read_csv(a, low_memory=False); Bf = pd.read_csv(b, low_memory=False)
    if list(A.columns) != list(Bf.columns) or A.shape != Bf.shape:
        return dict(status="DIFFERS", detail=f"shape/columns {A.shape} vs {Bf.shape}; columns equal {list(A.columns) == list(Bf.columns)}")
    n_num = n_txt = 0; mabs = mrel = 0.0; cols = []
    for c in A.columns:
        x, y = A[c], Bf[c]
        if x.dtype.kind in "fiub" and y.dtype.kind in "fiub":
            k, da, dr = num_diff(x.to_numpy(), y.to_numpy())
            if k:
                n_num += k; mabs = max(mabs, da); mrel = max(mrel, dr)
                if dr > REL: cols.append(str(c))
        else:
            k = int((x.astype(str) != y.astype(str)).sum())
            if k:
                n_txt += k; cols.append(str(c))
    st = "noise" if n_txt == 0 and mrel <= REL else "DIFFERS"
    return dict(status=st, detail=f"numeric cells differing {n_num} (max abs {mabs:.3g}, max rel {mrel:.3g}); text cells differing {n_txt}",
                columns=";".join(cols[:30]), max_rel=mrel, text_cells=n_txt, numeric_cells=n_num)


def flat(o, pre=""):
    if isinstance(o, dict):
        for k, v in o.items():
            yield from flat(v, f"{pre}/{k}")
    elif isinstance(o, list):
        for i, v in enumerate(o):
            yield from flat(v, f"{pre}[{i}]")
    else:
        yield pre, o


def cmp_json(a: Path, b: Path) -> dict:
    A, Bj = dict(flat(json.loads(a.read_text()))), dict(flat(json.loads(b.read_text())))
    if set(A) != set(Bj):
        return dict(status="DIFFERS", detail=f"keys differ: {len(set(A) ^ set(Bj))}")
    bad, mrel, keys = 0, 0.0, []
    timing = [k for k in A if k.endswith("/seconds") and A[k] != Bj[k]]      # run time of the script, not a result
    for k in A:
        x, y = A[k], Bj[k]
        if k in timing:
            continue
        if isinstance(x, (int, float)) and isinstance(y, (int, float)) and not isinstance(x, bool):
            d = abs(x - y) / max(1.0, abs(x), abs(y)) if np.isfinite(x) and np.isfinite(y) else (0.0 if str(x) == str(y) else np.inf)
            mrel = max(mrel, d)
            if d > REL: bad += 1; keys.append(k)
        elif x != y:
            bad += 1; keys.append(k)
    return dict(status=("identical except run time" if timing else "identical-content") if bad == 0 and mrel == 0 else ("noise" if bad == 0 else "DIFFERS"),
                detail=f"{bad} values differ (max rel {mrel:.3g})" + (f"; run-time field differs: {';'.join(timing)}" if timing else ""),
                columns=";".join(keys[:20]), max_rel=mrel)


def cmp_npz(a: Path, b: Path) -> dict:
    A, Bn = np.load(a, allow_pickle=True), np.load(b, allow_pickle=True)
    if set(A.files) != set(Bn.files):
        return dict(status="DIFFERS", detail="array names differ")
    bad, mrel, keys = 0, 0.0, []
    for k in A.files:
        x, y = A[k], Bn[k]
        if x.shape != y.shape:
            bad += 1; keys.append(k); continue
        if x.dtype.kind in "fiub" and y.dtype.kind in "fiub":
            n, _, r = num_diff(x.ravel(), y.ravel()); mrel = max(mrel, r)
            if r > REL: bad += 1; keys.append(k)
        elif not np.array_equal(x.astype(str), y.astype(str)):
            bad += 1; keys.append(k)
    return dict(status="noise" if bad == 0 else "DIFFERS", detail=f"{bad} arrays differ (max rel {mrel:.3g})", columns=";".join(keys[:20]), max_rel=mrel)


def main() -> int:
    root = CHAINS / sys.argv[1]
    run = root / "phase1to5_dxscan" / "off"
    out = run / "verify"; out.mkdir(exist_ok=True)
    rows = []
    for k in range(1, 6):
        fz, rn = root / f"phase{k}", run / f"phase{k}"
        A = {p.relative_to(fz) for p in fz.rglob("*") if p.is_file()}
        Bs = {p.relative_to(rn) for p in rn.rglob("*") if p.is_file()}
        for rel in sorted(A | Bs):
            r = dict(phase=k, file=str(rel))
            if rel not in Bs:
                r.update(status="not produced")
            elif rel not in A:
                r.update(status="new")
            elif sha(fz / rel) == sha(rn / rel):
                r.update(status="identical")
            else:
                suf = rel.suffix
                try:
                    if suf == ".csv":
                        r.update(cmp_csv(rn / rel, fz / rel))
                    elif suf == ".json":
                        r.update(cmp_json(rn / rel, fz / rel))
                    elif suf == ".npz":
                        r.update(cmp_npz(rn / rel, fz / rel))
                    elif suf == ".png":
                        r.update(status="figure")
                    else:
                        r.update(status="DIFFERS", detail="bytes differ")
                except Exception as e:                       # noqa: BLE001
                    r.update(status="DIFFERS", detail=f"compare failed: {type(e).__name__}")
            rows.append(r)
    V = pd.DataFrame(rows)
    V.to_csv(out / "verify_files.csv", index=False)
    summ = {f"phase{k}": V[V.phase == k].status.value_counts().to_dict() for k in range(1, 6)}
    summ["all"] = V.status.value_counts().to_dict()
    (out / "verify_summary.json").write_text(json.dumps(summ, indent=1) + "\n")
    print(json.dumps(summ, indent=1))
    d = V[V.status == "DIFFERS"]
    print(d[["phase", "file", "detail", "columns"]].to_string(index=False, max_colwidth=90) if len(d) else "no DIFFERS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
