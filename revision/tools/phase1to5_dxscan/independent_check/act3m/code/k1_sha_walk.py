"""Independent check, item 1: own sha256 walk of act3m/phase<k> (frozen, iteration 4) against
act3m/phase1to5_dxscan/off/phase<k> (switch-off re-run), plus the tree check and the frozen-folder snapshot.

  k1_sha_walk.py phases 1,2,3 <out.json>
  k1_sha_walk.py tree <out.json>
  k1_sha_walk.py frozen <out.json>

Writes counts and file paths only when the path carries no identifier pattern (else a sha1 of the path).
"""
import hashlib, json, os, re, sys
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path("/data/derivatives/recipe_v4/chains/act3m")
RUN = ROOT / "phase1to5_dxscan"
OFF = RUN / "off"
IDPAT = re.compile(r"\d{3}_S_\d{4}|I\d{6,7}")


def safe(p):
    s = str(p)
    return s if not IDPAT.search(s) else "sha1:" + hashlib.sha1(s.encode()).hexdigest()[:12]


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for blk in iter(lambda: f.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def files(base):
    return {p.relative_to(base) for p in base.rglob("*") if p.is_file()}


def json_diff(a, b):
    """flatten both JSONs; list keys whose values differ."""
    def fl(o, pre=""):
        if isinstance(o, dict):
            for k, v in o.items():
                yield from fl(v, f"{pre}/{k}")
        elif isinstance(o, list):
            for i, v in enumerate(o):
                yield from fl(v, f"{pre}[{i}]")
        else:
            yield pre, o
    A = dict(fl(json.loads(Path(a).read_text()))); B = dict(fl(json.loads(Path(b).read_text())))
    keys = sorted(set(A) | set(B))
    diff = [k for k in keys if A.get(k, "<absent>") != B.get(k, "<absent>")]
    return dict(n_keys=len(keys), differing_keys=[re.sub(r"\[\d+\]", "[i]", k) for k in diff],
                values=[(A.get(k), B.get(k)) for k in diff][:10])


def csv_diff(a, b):
    A = pd.read_csv(a, low_memory=False); B = pd.read_csv(b, low_memory=False)
    if A.shape != B.shape or list(A.columns) != list(B.columns):
        return dict(shape=[list(A.shape), list(B.shape)], same_columns=list(A.columns) == list(B.columns))
    out = dict(cols={})
    for c in A.columns:
        x, y = A[c], B[c]
        if x.dtype.kind in "fiu" and y.dtype.kind in "fiu":
            xx, yy = x.to_numpy(float), y.to_numpy(float)
            neq = ~((xx == yy) | (np.isnan(xx) & np.isnan(yy)))
            if neq.any():
                out["cols"][c] = dict(n=int(neq.sum()), max_abs=float(np.nanmax(np.abs(xx - yy)[neq])) if np.isfinite(xx[neq]).any() else None)
        else:
            neq = (x.astype(str) != y.astype(str))
            if neq.any():
                out["cols"][c] = dict(n=int(neq.sum()), text=True)
    return out


def phases(ks, out):
    res = {}
    for k in ks:
        fz, rn = ROOT / f"phase{k}", OFF / f"phase{k}"
        A, B = files(fz), files(rn)
        rows = []
        for rel in sorted(A | B):
            r = dict(file=safe(rel), ext=rel.suffix)
            if rel not in B:
                r["status"] = "not produced"
                st = (fz / rel).stat(); r["frozen_mtime_utc"] = pd.Timestamp(st.st_mtime_ns, unit="ns").strftime("%Y-%m-%d %H:%M")
            elif rel not in A:
                r["status"] = "new"
            else:
                ha, hb = sha256(fz / rel), sha256(rn / rel)
                if ha == hb:
                    r["status"] = "identical"
                else:
                    r["status"] = "bytes differ"
                    if rel.suffix == ".json":
                        r["json"] = json_diff(fz / rel, rn / rel)
                    elif rel.suffix == ".csv":
                        r["csv"] = csv_diff(fz / rel, rn / rel)
            rows.append(r)
        cnt = pd.Series([r["status"] for r in rows]).value_counts().to_dict()
        np_by = {}
        for r in rows:
            if r["status"] == "not produced":
                top = r["file"].split("/")[0] if "/" in r["file"] else "(top)"
                np_by.setdefault(top + " " + r["ext"], 0); np_by[top + " " + r["ext"]] += 1
        res[f"phase{k}"] = dict(counts=cnt, not_produced_by_folder_ext=np_by,
                                differing=[r for r in rows if r["status"] == "bytes differ"],
                                new=[r["file"] for r in rows if r["status"] == "new"],
                                not_produced=[r["file"] for r in rows if r["status"] == "not produced"])
    Path(out).write_text(json.dumps(res, indent=1, default=str))
    for k, v in res.items():
        print(k, v["counts"], v["not_produced_by_folder_ext"])
        for d in v["differing"]:
            print("   DIFF", d["file"], json.dumps(d.get("json", d.get("csv")), default=str)[:400])
        if v["new"]:
            print("   NEW", v["new"])


def tree(out):
    tc = OFF / "tree_check"; at = ROOT / "analysis_tree"
    rows = []
    for rel in sorted(files(tc)):
        r = dict(file=safe(rel))
        if not (at / rel).exists():
            r["status"] = "not in analysis_tree"
        else:
            r["status"] = "identical" if sha256(tc / rel) == sha256(at / rel) else "bytes differ"
            if r["status"] != "identical" and rel.suffix == ".csv":
                r["csv"] = csv_diff(at / rel, tc / rel)
        rows.append(r)
    Path(out).write_text(json.dumps(rows, indent=1, default=str))
    for r in rows:
        print(r["status"], r["file"], json.dumps(r.get("csv", ""))[:300])


def frozen(out):
    """own snapshot in before_off.json's format (sha1(path) -> [size, mtime_ns]) + newest mtime per frozen folder."""
    before = json.loads((RUN / "frozen_manifest" / "before_off.json").read_text())
    now, newest = {}, {}
    labels = [(f"act3m/{p.name}", p) for p in sorted(ROOT.iterdir()) if not p.name.startswith("phase1to5_dxscan")]
    labels.append(("inputs/act3m", ROOT.parent / "inputs" / "act3m"))
    for lab, p in labels:
        rows, mx = {}, 0
        if p.is_file():
            st = p.stat(); rows[hashlib.sha1(str(p).encode()).hexdigest()] = [st.st_size, st.st_mtime_ns]; mx = st.st_mtime_ns
        else:
            for dp, dn, fn in os.walk(p):
                for f in fn:
                    q = os.path.join(dp, f)
                    st = os.lstat(q)
                    rows[hashlib.sha1(q.encode()).hexdigest()] = [st.st_size, st.st_mtime_ns]
                    mx = max(mx, st.st_mtime_ns)
        now[lab] = rows
        newest[lab] = pd.Timestamp(mx, unit="ns").strftime("%Y-%m-%d %H:%M UTC") if mx else None
    rep = {}
    for lab in sorted(set(before) | set(now)):
        x, y = before.get(lab, {}), now.get(lab, {})
        rep[lab] = dict(files_before=len(x), files_now=len(y), added=len(set(y) - set(x)), removed=len(set(x) - set(y)),
                        changed=sum(1 for h in set(x) & set(y) if list(x[h]) != list(y[h])), newest_mtime=newest.get(lab))
    tot = sum(v["added"] + v["removed"] + v["changed"] for v in rep.values())
    # writable bits of the frozen folders (read-only on purpose)
    perms = {lab: oct(p.stat().st_mode & 0o777) for lab, p in labels if p.exists()}
    Path(out).write_text(json.dumps(dict(total_differences=tot, folders=rep, dir_modes=perms), indent=1))
    print("total differences vs before_off.json:", tot)
    for k, v in rep.items():
        print(f"  {k:28s} {v}")
    print(perms)


if __name__ == "__main__":
    if sys.argv[1] == "phases":
        phases([int(x) for x in sys.argv[2].split(",")], sys.argv[3])
    elif sys.argv[1] == "tree":
        tree(sys.argv[2])
    else:
        frozen(sys.argv[2])
