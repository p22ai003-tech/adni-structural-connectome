"""Independent check 1a: sha256 of every file under frozen <root>/phaseK vs <root>/phase1to5_dxscan/off/phaseK (K=1..5).
Aggregate output only (counts by phase/status/extension); for JSONs that differ, compare parsed content minus keys named 'seconds'."""
import hashlib, json, sys, re
from collections import Counter
from pathlib import Path

CH = Path("/data/derivatives/recipe_v4/chains")


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def strip(o):
    if isinstance(o, dict):
        return {k: strip(v) for k, v in o.items() if k != "seconds"}
    if isinstance(o, list):
        return [strip(v) for v in o]
    return o


out = {}
for root in ("act10m_r2", "act10m_noflag_r2"):
    R = CH / root
    tally = Counter(); ext_np = Counter(); jsond = []
    for k in range(1, 6):
        fz, rn = R / f"phase{k}", R / "phase1to5_dxscan/off" / f"phase{k}"
        A = {p.relative_to(fz) for p in fz.rglob("*") if p.is_file()}
        B = {p.relative_to(rn) for p in rn.rglob("*") if p.is_file()}
        for rel in A | B:
            if rel not in B:
                tally[(k, "frozen only")] += 1; ext_np[(rel.suffix, re.sub(r"\d{3}_S_\d{4}|I\d{5,}", "<id>", rel.parts[0]) if len(rel.parts) > 1 else "")] += 1; continue
            if rel not in A:
                tally[(k, "off only")] += 1; continue
            if sha(fz / rel) == sha(rn / rel):
                tally[(k, "sha256 equal")] += 1; continue
            if rel.suffix == ".json":
                a, b = json.loads((fz / rel).read_text()), json.loads((rn / rel).read_text())
                same = strip(a) == strip(b)
                tally[(k, "json equal minus 'seconds'" if same else "DIFFERS")] += 1
                jsond.append(dict(phase=k, ext=".json", equal_without_seconds=same))
            else:
                tally[(k, "DIFFERS")] += 1
    out[root] = dict(tally={f"phase{k}|{s}": v for (k, s), v in sorted(tally.items())},
                     frozen_only_by_ext_and_topdir={f"{e}|{d}": v for (e, d), v in sorted(ext_np.items())}, json=jsond)
print(json.dumps(out, indent=1))
