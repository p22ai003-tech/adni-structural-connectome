"""Rehearsal of A4's engine set on a rehearsal root (permuted labels): Phase 2 P0, P2, P2site and Phase 1 C0-C8, C2site with the
draws saved, into <run>/a4_rehearsal/phase1 and phase2 (inputs copied / linked from the root's own Phase 1-2), so that the
within-site conditions and a4_tost.py are exercised before the freeze.
  it6_a4_rehearsal.py <rehearsal root>
"""
from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import it6_run as R  # noqa: E402


def main() -> int:
    root = sys.argv[1]
    if not root.endswith("_reh"):
        raise SystemExit("rehearsal roots only")
    S, run, _, _ = R.stages_a3(root, 13)
    env = dict(S[0]["env"]); env["IIT6_DRAWS"] = "1"
    base = run / "a4_rehearsal"; p1, p2 = base / "phase1", base / "phase2"
    (p2 / "results").mkdir(parents=True, exist_ok=True); p1.mkdir(exist_ok=True)
    for f in R.A4_INPUTS["phase1"]:
        shutil.copy2(run / "phase1" / f, p1 / f)
    if not (p2 / "edges_uniform_v3.npz").exists():
        os.symlink(run / "phase2/edges_uniform_v3.npz", p2 / "edges_uniform_v3.npz")
    env.update(IIT_P1=str(p1), IIT_P2=str(p2))
    jobs = [[R.PY, "-I", HERE / "p2_engine.py", "uniform_v3", c, R.B] for c in ("P0", "P2", "P2site")]
    jobs += [[R.PY, "-I", "-W", "ignore", HERE / "p1_engine.py", R.B, c] for c in R.A4_P1 + ["C2site"]]
    logs = base / "logs"; logs.mkdir(exist_ok=True)
    procs = [subprocess.Popen(["nice", "-n", "10"] + [str(c) for c in j], env=env, cwd=str(HERE), stdout=open(logs / f"{j[-2] if 'p2' in str(j[2]) else j[-1]}.log", "w"),
                              stderr=subprocess.STDOUT) for j in jobs]
    rc = [p.wait() for p in procs]
    print(f"{root}: A4 engine set on permuted labels, exit codes {rc}")
    return 0 if not any(rc) else 1


if __name__ == "__main__":
    sys.exit(main())
