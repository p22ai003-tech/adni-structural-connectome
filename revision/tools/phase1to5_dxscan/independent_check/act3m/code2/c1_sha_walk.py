"""Independent check (code2), item 1: own sha256 walk of the frozen act3m/phase1..phase5 against off/phase1..phase5, the tree
check (off/tree_check vs act3m/analysis_tree for the files the tree stages 17/19/20 wrote), and newest mtimes of the frozen
folders. For files that differ, JSON/CSV are parsed and the differing keys/cells named. Output: aggregates only (paths, counts).

  c1_sha_walk.py <out.json>
"""
import hashlib, json, os, sys, time
from pathlib import Path
import numpy as np, pandas as pd

R = Path("/data/derivatives/recipe_v4/chains/act3m")
OFF = R / "phase1to5_dxscan/off"


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def walk(base):
    out = {}
    for dp, dn, fn in os.walk(base):
        for f in fn:
            p = Path(dp) / f
            if p.is_file():
                out[str(p.relative_to(base))] = p
    return out


def json_diff(a, b, path=""):
    d = []
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b)):
            if k not in a or k not in b:
                d.append(f"{path}/{k} (only in {'frozen' if k in a else 'off'})")
            else:
                d += json_diff(a[k], b[k], f"{path}/{k}")
    elif isinstance(a, list) and isinstance(b, list) and len(a) == len(b):
        for i, (x, y) in enumerate(zip(a, b)):
            d += json_diff(x, y, f"{path}[{i}]")
    elif a != b:
        d.append(f"{path}: {str(a)[:60]} -> {str(b)[:60]}")
    return d


def csv_diff(a, b):
    A = pd.read_csv(a); B = pd.read_csv(b)
    if list(A.columns) != list(B.columns) or A.shape != B.shape:
        return {"shape_or_columns_differ": [A.shape, B.shape]}
    res = {}
    for c in A.columns:
        x, y = A[c], B[c]
        if x.equals(y):
            continue
        try:
            xd, yd = x.astype(float).values, y.astype(float).values
            m = ~((xd == yd) | (np.isnan(xd) & np.isnan(yd)))
            res[c] = dict(cells=int(m.sum()), max_abs=float(np.nanmax(np.abs(xd - yd))))
        except Exception:
            res[c] = dict(cells=int((x.astype(str) != y.astype(str)).sum()))
    return res


out = {"phases": {}}
for ph in ["phase1", "phase2", "phase3", "phase4", "phase5"]:
    F = walk(R / ph); O = walk(OFF / ph)
    same, differ, only_f, only_o = [], [], sorted(set(F) - set(O)), sorted(set(O) - set(F))
    diffs = {}
    for k in sorted(set(F) & set(O)):
        if sha(F[k]) == sha(O[k]):
            same.append(k)
        else:
            differ.append(k)
            if k.endswith(".json"):
                try:
                    diffs[k] = json_diff(json.load(open(F[k])), json.load(open(O[k])))
                except Exception as e:
                    diffs[k] = [f"unparsed: {e}"]
            elif k.endswith(".csv"):
                try:
                    diffs[k] = csv_diff(F[k], O[k])
                except Exception as e:
                    diffs[k] = [f"unparsed: {e}"]
            else:
                diffs[k] = ["binary/other"]
    by_kind = {}
    for k in only_f:
        kind = ("p5_act" if (k.startswith("act") or "/act" in k or k.split("/")[-1].startswith("act_")) else
                "png" if k.endswith(".png") else "log" if k.endswith(".log") else
                "features_stamp" if k.endswith(".features_stamp") else "other")
        by_kind.setdefault(kind, []).append(k)
    out["phases"][ph] = dict(n_frozen=len(F), n_off=len(O), identical=len(same), differ=differ, diffs=diffs,
                             frozen_only_counts={k: len(v) for k, v in by_kind.items()}, frozen_only=by_kind, off_only=only_o)
    print(ph, len(F), len(O), "identical", len(same), "differ", len(differ), "frozen-only", {k: len(v) for k, v in by_kind.items()},
          "off-only", only_o, flush=True)

# tree check: every file in off/tree_check against the same relative path in act3m/analysis_tree
T = walk(OFF / "tree_check"); tree = {}
for k, p in sorted(T.items()):
    q = R / "analysis_tree" / k
    if not q.exists():
        tree[k] = "not in analysis_tree"; continue
    if sha(p) == sha(q):
        tree[k] = "identical"
    elif k.endswith(".csv"):
        tree[k] = {"csv_diff": csv_diff(q, p)}
    else:
        tree[k] = "differs"
out["tree_check"] = tree
print("tree", {k: (v if isinstance(v, str) else "DIFF") for k, v in tree.items()}, flush=True)

# newest mtime per frozen folder
mt = {}
for d in ["phase1", "phase2", "phase3", "phase4", "phase5", "phase6", "phase7", "analysis_tree", "connectomes", "docs", "qc", "notebooks"]:
    p = R / d
    if not p.exists():
        continue
    newest, nf, nd = 0, 0, 0
    for dp, dn, fn in os.walk(p):
        nd += 1
        newest = max(newest, os.stat(dp).st_mtime)
        for f in fn:
            try:
                newest = max(newest, os.lstat(os.path.join(dp, f)).st_mtime); nf += 1
            except FileNotFoundError:
                pass
    mt[d] = dict(files=nf, newest_utc=time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime(newest)))
out["newest_mtime"] = mt
print("mtimes", mt, flush=True)
json.dump(out, open(sys.argv[1], "w"), indent=1, default=str)
