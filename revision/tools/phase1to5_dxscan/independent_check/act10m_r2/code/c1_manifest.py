"""Independent check 1b: a fresh snapshot of the frozen folders (same path hashing as frozen_manifest/before_off.json:
sha1 of the path string -> [size, mtime_ns]) compared with before_off.json. Differences inside
act10m_r2/phase_bayes_v5 are split into 'inside specificity/' (the concurrent Phase 7b job) and 'elsewhere'.
Also: newest mtime per frozen folder (dates only). Aggregate output only."""
import hashlib, json, os, time
from pathlib import Path

CH = Path("/data/derivatives/recipe_v4/chains")
MAN = CH / "act10m_r2/phase1to5_dxscan/frozen_manifest/before_off.json"
before = json.loads(MAN.read_text())

now, newest = {}, {}
spec_hashes = set()
for r in ("act10m_r2", "act10m_noflag_r2"):
    base = CH / r
    items = [(f"{r}/{p.name}", p) for p in sorted(base.iterdir()) if not p.name.startswith("phase1to5_dxscan")]
    items.append((f"inputs/{r}", CH / "inputs" / r))
    for label, p in items:
        rows = {}; nm = 0
        if p.is_file():
            st = p.stat(); rows[hashlib.sha1(str(p).encode()).hexdigest()] = [st.st_size, st.st_mtime_ns]; nm = st.st_mtime_ns
        else:
            for dp, dn, fn in os.walk(p):
                for f in fn:
                    q = os.path.join(dp, f)
                    try:
                        st = os.lstat(q)
                    except FileNotFoundError:
                        continue
                    h = hashlib.sha1(q.encode()).hexdigest()
                    rows[h] = [st.st_size, st.st_mtime_ns]; nm = max(nm, st.st_mtime_ns)
                    if "/phase_bayes_v5/specificity" in q:
                        spec_hashes.add(h)
        now[label] = rows; newest[label] = time.strftime("%Y-%m-%d %H:%M", time.gmtime(nm / 1e9)) if nm else ""

rep = {}
for k in sorted(set(before) | set(now)):
    x, y = before.get(k, {}), now.get(k, {})
    added = set(y) - set(x); removed = set(x) - set(y); changed = {h for h in set(x) & set(y) if x[h] != y[h]}
    d = dict(files_before=len(x), files_now=len(y), added=len(added), removed=len(removed), changed=len(changed), newest_utc=newest.get(k, ""))
    if k.endswith("phase_bayes_v5"):
        d.update(added_in_specificity=len(added & spec_hashes), changed_in_specificity=len(changed & spec_hashes),
                 added_elsewhere=len(added - spec_hashes), changed_elsewhere=len(changed - spec_hashes))
    rep[k] = d
tot = sum(v["added"] + v["removed"] + v["changed"] for k, v in rep.items() if not k.endswith("phase_bayes_v5"))
tot_b = rep.get("act10m_r2/phase_bayes_v5", {})
print(json.dumps(dict(differences_outside_phase_bayes_v5=tot,
                      phase_bayes_v5=tot_b,
                      folders_with_any_difference={k: v for k, v in rep.items() if v["added"] or v["removed"] or v["changed"]},
                      newest_mtime_by_folder={k: v["newest_utc"] for k, v in rep.items()}), indent=1))
