"""Driver of iteration 6's W2 runs (A3 roots, A4 recomputation) through the copies in this folder, under one cap on processes.

  it6_run.py [--jobs 30] a3:<root> [a3:<root> ...]      scratch tree on labels at the scan (p15_tree.py), then Phases 1-3
                                                        (refresh_all.sh steps 2-4 as tools/phase1to5_dxscan/p15_run.py runs them:
                                                        13 Phase 1 conditions, Phase 2 P0/P2/P10/P11, Phase 3), draws saved
  it6_run.py [--jobs 30] a4:check95                     Phase 2 P0, P2 and Phase 1 C0-C8 recomputed on the labels-at-scan run's
                                                        inputs (copied, sha256-checked) without saving draws; every output must
                                                        equal the existing file byte for byte (the reproduction check)
  it6_run.py [--jobs 30] a4:run                         the same with the draws saved, plus P2site / C2site (frozen spec only)

Same commands, seeds, B = 2,000, R = 500, BLAS threads 1 and CPU-kernel pinning as p15_run.py. Every process under nice 10 with
oom_score_adj 900. Logs, ledger.tsv and done/ markers in <run>/logs (a restart skips finished stages).
"""
from __future__ import annotations

import filecmp
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import it6_common as C  # noqa: E402

T = C.T
PY = str(T / ".venv/bin/python")
APY = "/home/ec2-user/exp/.venv_connectome_app/bin/python"
B, R = "2000", "500"
CPU_ENV = dict(NPY_DISABLE_CPU_FEATURES="AVX512F AVX512CD AVX512_KNL AVX512_KNM AVX512_SKX AVX512_CLX AVX512_CNL AVX512_ICL",
               OPENBLAS_CORETYPE="ZEN")
CONDS = "C0 C0q C1 C2 C3 C4 C5 C6 C7 C8 C9 C10 C11".split()
A4_P1 = "C0 C1 C2 C3 C4 C5 C6 C7 C8".split()           # the rows of Supplementary Table S29
A4_P2 = ["P0", "P2"]                                    # Table 3 (P2) and the C0 all-edge row (P0)
A4_INPUTS = {"phase1": ["covariates.csv", "qc.csv", "features_published.csv", "features_qc.csv", "features_consistent_edges_qc.csv"],
             "phase2": ["edges_uniform_v3.npz"]}


def sha(p: Path) -> str:
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def chain_env(root: Path) -> dict:
    env = {k: v for k, v in os.environ.items() if not k.startswith(("IIT_", "SC_"))}
    env["IIT_ROOT"] = str(root)
    out = subprocess.run([APY, "-I", str(T / "iit_chain.py"), "shell-env"], env=env, capture_output=True, text=True, check=True).stdout
    for line in out.splitlines():
        k, v = line[len("export "):].split("=", 1)
        env[k] = v.strip('"')
    return env


def common_env(env: dict, run: Path, jobs: int) -> dict:
    P = {k: run / f"phase{k}" for k in range(1, 8)}
    env.update({f"IIT_P{k}": str(v) for k, v in P.items()})
    env.update(IIT_DOCS=str(run / "docs_not_used"), IIT_LOGS=str(run / "logs"), IIT_NOTEBOOKS=str(run / "notebooks_not_used"),
               IIT_DX_LABELS="scan", IIT_DX_RUN=str(run), IIT_B=B, IIT_R=R, IIT_JOBS=str(jobs), OMP_NUM_THREADS="1",
               OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1", LOKY_MAX_CPU_COUNT="1", MPLBACKEND="Agg",
               IIT_FASTSURFER=C.FASTSURFER, **CPU_ENV)
    env.pop("IIT_LEDGER", None)
    return env


def stages_a3(root_name: str, jobs: int):
    if root_name not in C.ROOTS:
        raise SystemExit(f"a3: unknown root {root_name}")
    root = C.CHAINS / root_name
    run = root / "phase1to5_dxscan" / "scan"
    if C.FASTSURFER not in (root / "FASTSURFER_SOURCE.txt").read_text():
        raise SystemExit(f"{root_name}: FASTSURFER_SOURCE.txt does not name {C.FASTSURFER}")
    if not (root / "logs/done/build_tree").exists():
        # a rehearsal may start once the stages the phases read are written (the tree's later stages are machine learning):
        # stage 20's architecture file exists and the next stage (build_simple_ml) has written its first file
        s20 = root / "analysis_tree/20_exception_specificity"
        early = root_name.endswith("_reh") and (s20 / "exception_architecture_subject.csv").is_file() and (s20 / "ml_feature_matrix.csv").is_file()
        if not early:
            raise SystemExit(f"{root_name}: the tree is not built (a3_root.sh first)")
    env = common_env(chain_env(root), run, jobs)
    env.update(IIT_AROOT=str(run / "scratch_tree"), IIT6_ID="A3", IIT6_DRAWS="1")
    tag = f"a3:{root_name}"
    S = []

    def add(name, cmd, deps=(), **extra):
        S.append(dict(name=f"{tag}:{name}", cmd=[str(c) for c in cmd], deps=[f"{tag}:{d}" for d in deps],
                      env={**env, **{k: str(v) for k, v in extra.items()}}, run=run, short=name))

    add("tree", [APY, "-I", HERE / "p15_tree.py", root_name, "scan"])
    add("p1_covariates", [PY, "-I", HERE / "p1_covariates.py"], ["tree"])
    add("p1_features", [PY, "-I", HERE / "p1_features.py"], ["p1_covariates"])
    add("p1_audit", [PY, "-I", "-W", "ignore", HERE / "p1_audit.py"], ["p1_features"])
    for c in CONDS:
        add(f"p1_engine_{c}", [PY, "-I", "-W", "ignore", HERE / "p1_engine.py", B, c], ["p1_audit"])
    add("p1_merge", [PY, "-I", HERE / "p1_merge.py"], [f"p1_engine_{c}" for c in CONDS])
    add("p1_tables", [PY, "-I", "-W", "ignore", HERE / "p1_tables_figs.py"], ["p1_merge"])
    add("p2_edges", [PY, "-I", HERE / "p2_edges.py", "uniform_v3"], ["p1_covariates"])
    for c in ("P0", "P2", "P10", "P11"):
        add(f"p2_engine_{c}", [PY, "-I", HERE / "p2_engine.py", "uniform_v3", c, B], ["p2_edges", "p1_audit"])
    add("p2_tables", [PY, "-I", HERE / "p2_tables_figs.py", "uniform_v3"], [f"p2_engine_{c}" for c in ("P0", "P2", "P10", "P11")])
    add("p3_engine", [PY, "-I", HERE / "p3_engine.py", "uniform_v3", R], ["p2_edges", "p1_audit"])
    add("p3_tables", [PY, "-I", HERE / "p3_tables_figs.py", "uniform_v3"], ["p3_engine"])
    dirs = [run / "logs/done"] + [run / f"phase{k}" for k in (1, 2, 3)]
    return S, run, dirs, None


def stages_a4(kind: str, jobs: int):
    if kind not in ("check95", "run"):
        raise SystemExit(f"a4: {kind}")
    run = C.OUT["A4"] / ("recompute_check95" if kind == "check95" else "recompute_run")
    env = common_env(chain_env(C.CH), run, jobs)
    env.update(IIT_AROOT=str(C.SCAN / "scratch_tree"), IIT6_ID="A4")
    if kind == "run":
        C.gate("A4")
        env["IIT6_DRAWS"] = "1"
    else:
        env.pop("IIT6_DRAWS", None)
    tag = f"a4:{kind}"
    S = []

    def add(name, cmd, deps=()):
        S.append(dict(name=f"{tag}:{name}", cmd=[str(c) for c in cmd], deps=[f"{tag}:{d}" for d in deps], env=dict(env), run=run, short=name))

    p2c = A4_P2 + (["P2site"] if kind == "run" else [])
    p1c = A4_P1 + (["C2site"] if kind == "run" else [])
    for c in p2c:
        add(f"p2_engine_{c}", [PY, "-I", HERE / "p2_engine.py", "uniform_v3", c, B])
    for c in p1c:
        add(f"p1_engine_{c}", [PY, "-I", "-W", "ignore", HERE / "p1_engine.py", B, c])
    dirs = [run / "logs/done", run / "phase1", run / "phase2"]

    def setup():
        rec = {}
        for ph, files in A4_INPUTS.items():
            for f in files:
                src, dst = C.SCAN / ph / f, run / ph / f
                if not dst.exists():
                    shutil.copy2(src, dst); os.chmod(dst, 0o444)
                if sha(src) != sha(dst):
                    raise SystemExit(f"a4 input {dst} differs from {src}")
                rec[f"{ph}/{f}"] = sha(dst)
        (run / "inputs_sha256.json").write_text(json.dumps(rec, indent=1) + "\n")
    return S, run, dirs, setup


def check95(run: Path) -> int:
    """Every recomputed result file equals the labels-at-scan run's file byte for byte; nothing else is printed."""
    pairs = []
    for c in A4_P2:
        for stem in ("cutoffs", "interaction", "curves"):
            pairs.append((run / "phase2/results" / f"{stem}_uniform_v3_{c}.csv", C.SCAN / "phase2/results" / f"{stem}_uniform_v3_{c}.csv"))
    for c in A4_P1:
        for stem in ("sr_lr_summary", "effects_long"):
            pairs.append((run / "phase1" / f"{stem}_{c}.csv", C.SCAN / "phase1/runs" / f"{stem}_{c}.csv"))
    res = [dict(new=str(a.relative_to(run)), existing=str(b), identical=bool(a.is_file() and filecmp.cmp(a, b, shallow=False))) for a, b in pairs]
    n_ok = sum(r["identical"] for r in res)
    (run / "check95.json").write_text(json.dumps(dict(files=len(res), identical=n_ok, rows=res), indent=1) + "\n")
    print(f"check95: {n_ok} of {len(res)} result files byte-identical to the existing ones")
    return 0 if n_ok == len(res) else 1


def main() -> int:
    try:
        Path("/proc/self/oom_score_adj").write_text("900")
    except OSError:
        pass
    args = sys.argv[1:]
    jobs = 30
    if args[:1] == ["--jobs"]:
        jobs, args = int(args[1]), args[2:]
    allS, setups, runs = [], [], []
    for spec in args:
        kind, what = spec.split(":", 1)
        S, run, dirs, setup = stages_a3(what, jobs) if kind == "a3" else stages_a4(what, jobs)
        for d in dirs:
            d.mkdir(parents=True, exist_ok=True)
        if setup:
            setup()
        allS += S; runs.append((spec, run))
    by = {s["name"]: s for s in allS}
    state = {s["name"]: ("done" if (s["run"] / "logs/done" / s["short"]).exists() else "wait") for s in allS}
    running = {}
    t_start = time.time()
    print(f"{time.strftime('%H:%M:%S')} {len(allS)} stages, {sum(v == 'done' for v in state.values())} already done, cap {jobs}", flush=True)

    def prio(short):
        return 0 if short == "tree" else 1 if short.startswith("p2_engine") else 2 if short.startswith("p1_engine") else 1

    while True:
        for n, (p, t0, fh) in list(running.items()):
            rc = p.poll()
            if rc is None:
                continue
            fh.close(); s = by[n]; dt = time.time() - t0; del running[n]
            state[n] = "done" if rc == 0 else "failed"
            led = s["run"] / "logs/ledger.tsv"; new = not led.exists()
            with open(led, "a") as L:
                if new:
                    L.write("stage\texit\tseconds\tstarted_utc\n")
                L.write(f"{s['short']}\t{rc}\t{dt:.0f}\t{time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime(t0))}\n")
            if rc == 0:
                (s["run"] / "logs/done" / s["short"]).touch()
            print(f"{time.strftime('%H:%M:%S')} [{'ok ' if rc == 0 else 'FAIL'}] {n} {dt:.0f} s", flush=True)
        for n, st in state.items():
            if st == "wait" and any(state[d] in ("failed", "blocked") for d in by[n]["deps"]):
                state[n] = "blocked"; print(f"{time.strftime('%H:%M:%S')} [blocked] {n}", flush=True)
        ready = sorted([n for n, st in state.items() if st == "wait" and all(state[d] == "done" for d in by[n]["deps"])],
                       key=lambda n: prio(by[n]["short"]))
        for n in ready:
            if len(running) >= jobs:
                break
            s = by[n]
            log = open(s["run"] / "logs" / f"{s['short']}.log", "w")
            p = subprocess.Popen(["nice", "-n", "10"] + s["cmd"], env=s["env"], cwd=str(HERE), stdout=log, stderr=subprocess.STDOUT)
            running[n] = (p, time.time(), log); state[n] = "running"
        if not running and not any(st == "wait" for st in state.values()):
            break
        time.sleep(2)
    bad = [n for n, st in state.items() if st != "done"]
    print(f"{time.strftime('%H:%M:%S')} finished in {time.time() - t_start:.0f} s; not done: {len(bad)} {bad[:20]}", flush=True)
    rc = 1 if bad else 0
    for spec, run in runs:
        if spec in ("a4:check95", "a4:run") and not bad:          # a4:run: the draws hook must leave every result file unchanged
            rc = max(rc, check95(run))
    return rc


if __name__ == "__main__":
    sys.exit(main())
