"""Independent check (code2), item 3d: the bootstrap-seed summary, outputs2/c3_seed_summary.txt, from the per-seed results
outputs2/c3_srlr_<run>_s<seed>.json that c3_phase1.py srlr writes (c3_seeds_all.sh runs them all).

Added to the release afterwards: the summary was written during the check by a command that was not kept. This script
writes the same file; from the check's own per-seed results it reproduces that file byte for byte.

  c3_seed_summary.py <outputs2 folder>

One line per run (10M_scan, 3M_off, 3M_scan), kind (EX, TR) and contrast: the SR - LR difference; over the run's own seeds
(every seed but the chain's, 20261024) the range of the interval's upper and lower bounds, how many intervals reach zero
and the range of the bootstrap share >= 0; then the interval with the chain's seed. Counts and aggregates only.
"""
import json
import re
import sys
from pathlib import Path

CHAIN_SEED = 20261024
OUT = Path(sys.argv[1])
rows = {}
for f in sorted(OUT.glob("c3_srlr_*_s*.json")):
    m = re.fullmatch(r"c3_srlr_(.+)_s(\d+)\.json", f.name)
    run, seed = m.group(1), int(m.group(2))
    for key, r in json.loads(f.read_text()).items():
        kind, ct = key.split()
        rows.setdefault((run, kind, ct), {})[seed] = r

lines = []
for (run, kind, ct), by_seed in sorted(rows.items()):
    chain = by_seed[CHAIN_SEED]
    own = [r for s, r in sorted(by_seed.items()) if s != CHAIN_SEED]
    line = f"{run:<9} {kind} {ct:<8} diff {chain['diff']:+.5f}"
    if own:
        hi = [r["ci_hi"] for r in own]; lo = [r["ci_lo"] for r in own]; sh = [r["share_boot_ge0"] for r in own]
        line += (f"  own seeds n={len(own)}: upper {min(hi):+.4f}..{max(hi):+.4f}, lower {min(lo):+.4f}..{max(lo):+.4f}; "
                 f"upper>=0 in {sum(h >= 0 for h in hi)}/{len(own)}; share boot>=0 {min(sh):.4f}..{max(sh):.4f}")
    line += f"; chain seed {CHAIN_SEED}: [{chain['ci_lo']:+.5f}, {chain['ci_hi']:+.5f}]"
    lines.append(line)
(OUT / "c3_seed_summary.txt").write_text("\n".join(lines) + "\n")
print(f"c3_seed_summary.txt: {len(lines)} lines from {sum(len(v) for v in rows.values())} results")
