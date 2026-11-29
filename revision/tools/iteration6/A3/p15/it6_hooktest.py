"""Rehearsal test: the draws hook leaves every result file unchanged. On a rehearsal root (permuted labels) whose Phases 1-3 ran
with IIT6_DRAWS=1, re-run Phase 1 C2 and Phase 2 P2 with the hook off into <run>/phase1_hooktest and <run>/phase2_hooktest
(inputs copied / linked) and compare the result files byte for byte.
  it6_hooktest.py <rehearsal root>
"""
from __future__ import annotations

import filecmp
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
    S, run, _, _ = R.stages_a3(root, 2)
    env = dict(S[0]["env"]); env.pop("IIT6_DRAWS", None)
    p1, p2 = run / "phase1_hooktest", run / "phase2_hooktest"
    (p2 / "results").mkdir(parents=True, exist_ok=True); p1.mkdir(exist_ok=True)
    for f in R.A4_INPUTS["phase1"]:
        shutil.copy2(run / "phase1" / f, p1 / f)
    if not (p2 / "edges_uniform_v3.npz").exists():
        os.symlink(run / "phase2/edges_uniform_v3.npz", p2 / "edges_uniform_v3.npz")
    env.update(IIT_P1=str(p1), IIT_P2=str(p2))
    jobs = [[R.PY, "-I", HERE / "p2_engine.py", "uniform_v3", "P2", R.B], [R.PY, "-I", "-W", "ignore", HERE / "p1_engine.py", R.B, "C2"]]
    procs = [subprocess.Popen(["nice", "-n", "10"] + [str(c) for c in j], env=env, cwd=str(HERE), stdout=subprocess.DEVNULL, stderr=subprocess.STDOUT) for j in jobs]
    rc = [p.wait() for p in procs]
    pairs = [(p2 / "results" / f"{s}_uniform_v3_P2.csv", run / "phase2/results" / f"{s}_uniform_v3_P2.csv") for s in ("cutoffs", "interaction", "curves")]
    pairs += [(p1 / f"{s}_C2.csv", run / "phase1/runs" / f"{s}_C2.csv") for s in ("sr_lr_summary", "effects_long")]
    same = [a.is_file() and filecmp.cmp(a, b, shallow=False) for a, b in pairs]
    print(f"{root}: exit codes {rc}; {sum(same)} of {len(same)} result files identical with the hook off; "
          f"draws files absent there: {not list(p1.glob('draws*')) and not list((p2 / 'results').glob('draws*'))}")
    return 0 if all(same) and rc == [0, 0] else 1


if __name__ == "__main__":
    sys.exit(main())
