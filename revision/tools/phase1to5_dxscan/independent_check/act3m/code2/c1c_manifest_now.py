"""Item 1: own snapshot (size + mtime_ns per file, path keys as sha1 of the absolute path, as p15_act3m_manifest.py) of act3m's
frozen folders and chains/inputs/act3m NOW, compared with frozen_manifest/before_off.json. Counts only."""
import hashlib, json, os
from pathlib import Path
CH = Path("/data/derivatives/recipe_v4/chains"); B = json.load(open(CH / "act3m/phase1to5_dxscan/frozen_manifest/before_off.json"))
now = {}
for p in sorted((CH / "act3m").iterdir()):
    if p.name.startswith("phase1to5_dxscan"): continue
    now[f"act3m/{p.name}"] = p
now["inputs/act3m"] = CH / "inputs/act3m"
rep = {}
for lab, p in now.items():
    rows = {}
    if p.is_file():
        st = p.stat(); rows[hashlib.sha1(str(p).encode()).hexdigest()] = [st.st_size, st.st_mtime_ns]
    else:
        for dp, dn, fn in os.walk(p):
            for f in fn:
                q = os.path.join(dp, f); st = os.lstat(q); rows[hashlib.sha1(q.encode()).hexdigest()] = [st.st_size, st.st_mtime_ns]
    b = B.get(lab, {})
    rep[lab] = dict(files=len(rows), added=len(set(rows) - set(b)), removed=len(set(b) - set(rows)),
                    changed=sum(1 for k in set(rows) & set(b) if rows[k] != b[k]))
print("folders in before_off not seen now:", sorted(set(B) - set(now)))
print("total differences:", sum(v["added"] + v["removed"] + v["changed"] for v in rep.values()))
for k, v in rep.items(): print(k, v)
