"""Proof that the act3m re-run writes nothing into frozen folders: size + mtime of every file under act3m's frozen folders
(phase1..phase7, analysis_tree, connectomes, docs, logs, notebooks, qc, chain_settings.json, exclusions.yaml) and
chains/inputs/act3m. File paths are stored as sha1 digests only (some file names carry identifiers). A copy of
p15_frozen_manifest.py (not edited) with ROOTS = ("act3m",); the logic is unchanged.

  p15_act3m_manifest.py snapshot <out.json>
  p15_act3m_manifest.py compare <before.json> <after.json>     -> counts of added / removed / changed files, per folder
"""
from __future__ import annotations

import hashlib
import json
import os
import sys
from pathlib import Path

CHAINS = Path("/data/derivatives/recipe_v4/chains")
ROOTS = ("act3m",)


def folders():
    for r in ROOTS:
        base = CHAINS / r
        for p in sorted(base.iterdir()):
            if p.name.startswith("phase1to5_dxscan"):
                continue
            yield f"{r}/{p.name}", p
        yield f"inputs/{r}", CHAINS / "inputs" / r


def snapshot() -> dict:
    out = {}
    for label, p in folders():
        rows = {}
        if p.is_file():
            st = p.stat(); rows[hashlib.sha1(str(p).encode()).hexdigest()] = [st.st_size, st.st_mtime_ns]
        else:
            for dp, dn, fn in os.walk(p):
                for f in fn:
                    q = os.path.join(dp, f)
                    try:
                        st = os.lstat(q)
                    except FileNotFoundError:
                        continue
                    rows[hashlib.sha1(q.encode()).hexdigest()] = [st.st_size, st.st_mtime_ns]
        out[label] = rows
    return out


def main() -> int:
    if sys.argv[1] == "snapshot":
        s = snapshot()
        Path(sys.argv[2]).write_text(json.dumps(s))
        print(json.dumps({k: len(v) for k, v in s.items()}))
        return 0
    a, b = (json.loads(Path(x).read_text()) for x in sys.argv[2:4])
    rep, total = {}, 0
    for k in sorted(set(a) | set(b)):
        x, y = a.get(k, {}), b.get(k, {})
        d = dict(files=len(y), added=len(set(y) - set(x)), removed=len(set(x) - set(y)),
                 changed=sum(1 for h in set(x) & set(y) if x[h] != y[h]))
        rep[k] = d; total += d["added"] + d["removed"] + d["changed"]
    print(json.dumps(dict(total_differences=total, folders=rep), indent=1))
    return 0 if total == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
