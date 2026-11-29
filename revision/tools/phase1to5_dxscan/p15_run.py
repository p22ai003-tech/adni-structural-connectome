"""Driver: iteration 4's Phases 1-5 (the chain's stages of run_chain.sh / refresh_all.sh / run_phase5.sh / run_cap245.sh,
same commands, arguments, seeds, B = 2,000, R = 500, P = 500, 20 repeats, BLAS threads 1) through the label-switched copies
in this folder, for one or more (root, mode) runs at once, under ONE cap on concurrent processes.

  p15_run.py [--jobs 24] <root>:<off|scan> [<root>:<mode> ...]

  off   switch off, the root's frozen analysis tree: must reproduce iteration 4 (checked by p15_verify.py)
  scan  labels = diagnosis at the scan, scratch tree <run>/scratch_tree (p15_tree.py, run first); Phase 4 also a second
        time with the named PHC fix (IIT_P4_PHC=prognosis) into <run>/phase4_phcfix
Outputs: /data/derivatives/recipe_v4/chains/<root>/phase1to5_dxscan/<mode>/phase1..phase5 (+ phase4_phcfix), logs/ (one log per
stage, ledger.tsv, done/ markers: a restart skips finished stages). Not run (as in the brief: no documents): notebooks,
document builders, Phase 6. Every process runs under nice 15.
"""
from __future__ import annotations

import os
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
T = HERE.parent
U = T.parent
CHAINS = Path("/data/derivatives/recipe_v4/chains")
PY = str(T / ".venv/bin/python")
APY = "/home/ec2-user/exp/.venv_connectome_app/bin/python"
B, R, P4_PERM, P4_REPEATS, P4_JOBS = "2000", "500", "500", "20", 14     # IIT_JOBS=14: the r2 chains' launch (rv4_chains.sh log)
# the r2 roots read the recipe's same-visit FastSurfer (<root>/FASTSURFER_SOURCE.txt; FREEZE.md 6 Nov 08:10 IST)
FASTSURFER = "/data/derivatives/recipe_v4/derived/fastsurfer_same_visit"
# iteration 4 ran on a c6a (AMD Zen 3, no AVX-512). On this machine (Zen 4) numpy would dispatch AVX-512 kernels and OpenBLAS
# its SkylakeX kernels; the AVX-512 sort breaks ties differently (8 tied PHC visits in p4_data, iteration 4 report B1/B2).
# Both are pinned to iteration 4's instruction set for every stage, off and scan alike.
CPU_ENV = dict(NPY_DISABLE_CPU_FEATURES="AVX512F AVX512CD AVX512_KNL AVX512_KNM AVX512_SKX AVX512_CLX AVX512_CNL AVX512_ICL",
               OPENBLAS_CORETYPE="ZEN")
CONDS = "C0 C0q C1 C2 C3 C4 C5 C6 C7 C8 C9 C10 C11".split()
CAP_CONDS = "C0 C1 C2 C3 C5 C8".split()


def chain_env(root: Path) -> dict:
    """The chain's own environment (iit_chain.py shell-env), every write target moved into the run folder."""
    env = {k: v for k, v in os.environ.items() if not k.startswith(("IIT_", "SC_"))}
    env["IIT_ROOT"] = str(root)
    out = subprocess.run([APY, "-I", str(T / "iit_chain.py"), "shell-env"], env=env, capture_output=True, text=True, check=True).stdout
    for line in out.splitlines():
        k, v = line[len("export "):].split("=", 1)
        env[k] = v.strip('"')
    return env


def stages(root_name: str, mode: str) -> tuple[list[dict], dict, Path]:
    root = CHAINS / root_name
    run = root / "phase1to5_dxscan" / mode
    P = {k: run / f"phase{k}" for k in range(1, 8)}
    P5 = P[5]; CAP = P5 / "cap245"
    env = chain_env(root)
    if FASTSURFER not in (root / "FASTSURFER_SOURCE.txt").read_text():
        raise SystemExit(f"{root_name}: FASTSURFER_SOURCE.txt does not name {FASTSURFER}")
    env.update({f"IIT_P{k}": str(v) for k, v in P.items()})
    env.update(IIT_DOCS=str(run / "docs_not_used"), IIT_LOGS=str(run / "logs"), IIT_NOTEBOOKS=str(run / "notebooks_not_used"),
               IIT_AROOT=str(root / "analysis_tree") if mode == "off" else str(run / "scratch_tree"),
               IIT_DX_LABELS=mode, IIT_DX_RUN=str(run), IIT_B=B, IIT_R=R, IIT_JOBS=str(P4_JOBS), IIT_P4_PHC="it4",
               OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1",
               LOKY_MAX_CPU_COUNT=str(P4_JOBS), MPLBACKEND="Agg", IIT_FASTSURFER=FASTSURFER, **CPU_ENV)
    env.pop("IIT_LEDGER", None)
    dktmap = subprocess.run([APY, "-I", str(T / "iit_chain.py"), "dkt-map"], env=env, capture_output=True, text=True, check=True).stdout.strip()
    tag = f"{root_name}:{mode}"
    S: list[dict] = []

    def add(name, cmd, deps=(), slots=1, **extra):
        S.append(dict(name=f"{tag}:{name}", cmd=[str(c) for c in cmd], deps=[f"{tag}:{d}" for d in deps], slots=slots,
                      env={k: str(v) for k, v in extra.items()}, run=run, short=name))

    pre = []
    if mode == "scan":
        if not (run / "scratch_tree/tree_record.json").is_file():
            raise SystemExit(f"{tag}: no scratch tree (run p15_tree.py {root_name} scan first)")
    # ---------------- Phase 1 (refresh_all.sh step 2)
    add("p1_covariates", [PY, "-I", HERE / "p1_covariates.py"], pre)
    add("p1_features", [PY, "-I", HERE / "p1_features.py"], ["p1_covariates"])
    add("p1_audit", [PY, "-I", "-W", "ignore", HERE / "p1_audit.py"], ["p1_features"])
    for c in CONDS:
        add(f"p1_engine_{c}", [PY, "-I", "-W", "ignore", HERE / "p1_engine.py", B, c], ["p1_audit"])
    add("p1_merge", [PY, "-I", HERE / "p1_merge.py"], [f"p1_engine_{c}" for c in CONDS])
    add("p1_tables", [PY, "-I", "-W", "ignore", HERE / "p1_tables_figs.py"], ["p1_merge"])
    add("p1_number_changes", [PY, "-I", HERE / "p1_number_changes.py"], ["p1_tables"])
    # ---------------- Phase 2 (step 3)
    add("p2_edges", [PY, "-I", HERE / "p2_edges.py", "uniform_v3"], ["p1_covariates"])
    for c in ("P0", "P2", "P10", "P11"):
        add(f"p2_engine_{c}", [PY, "-I", HERE / "p2_engine.py", "uniform_v3", c, B], ["p2_edges", "p1_audit"])
    add("p2_tables", [PY, "-I", HERE / "p2_tables_figs.py", "uniform_v3"], [f"p2_engine_{c}" for c in ("P0", "P2", "P10", "P11")])
    # ---------------- Phase 3 (step 4)
    add("p3_engine", [PY, "-I", HERE / "p3_engine.py", "uniform_v3", R], ["p2_edges", "p1_audit"])
    add("p3_tables", [PY, "-I", HERE / "p3_tables_figs.py", "uniform_v3"], ["p3_engine"])
    # ---------------- Phase 4 (run_chain.sh)
    phase4 = [("", P[4], "it4")] + ([("fix_", run / "phase4_phcfix", "prognosis")] if mode == "scan" else [])
    for pre4, p4, rule in phase4:
        add(f"p4{pre4}data", [PY, "-I", HERE / "p4_data.py"], ["p1_audit"], IIT_P4=p4, IIT_P4_PHC=rule)
        add(f"p4{pre4}engine", [PY, "-I", HERE / "p4_engine.py", P4_PERM, P4_REPEATS], [f"p4{pre4}data"], slots=P4_JOBS, IIT_P4=p4, IIT_P4_PHC=rule)
        add(f"p4{pre4}tables", [PY, "-I", HERE / "p4_tables_figs.py"], [f"p4{pre4}engine"], IIT_P4=p4, IIT_P4_PHC=rule)
    # ---------------- Phase 5 (run_phase5.sh, run_cap245.sh)
    add("p5_map", [APY, "-I", HERE / "p5_aal3_map.py", env["IIT_AROOT"], P5 / "aal3_network_mapping.csv"])
    add("p5_dkt_edges", [PY, "-I", HERE / "p2_edges.py", "uniform_v3_dkt"], ["p1_covariates"], IIT_P1=P[1], IIT_P2=P5 / "dkt/phase2")
    feats = {"aal3_fd": (P[2] / "edges_uniform_v3.npz", P5 / "aal3_network_mapping.csv", "fd", ["p2_edges", "p5_map"]),
             "aal3_count": (P[2] / "edges_uniform_v3.npz", P5 / "aal3_network_mapping.csv", "count", ["p2_edges", "p5_map"]),
             "aal3_fa": (P[2] / "edges_uniform_v3.npz", P5 / "aal3_network_mapping.csv", "fa", ["p2_edges", "p5_map"]),
             "dkt": (P5 / "dkt/phase2/edges_uniform_v3_dkt.npz", dktmap, "fd", ["p5_dkt_edges"])}
    for name, (edges, mp, w, dep) in feats.items():
        add(f"p5_features_{name}", [PY, "-I", HERE / "p5_features.py", edges, mp, P5 / name / "phase1", w], dep + ["p1_audit"], IIT_P1=P[1])
    for name in ("dkt", "aal3_fd", "aal3_count", "aal3_fa"):
        v = dict(IIT_P1=P5 / name / "phase1", IIT_SRC=f"uniform_v3_{name}")
        for c in CONDS:
            add(f"p5_engine_{name}_{c}", [PY, "-I", "-W", "ignore", HERE / "p1_engine.py", B, c], [f"p5_features_{name}"], **v)
        add(f"p5_merge_{name}", [PY, "-I", HERE / "p1_merge.py"], [f"p5_engine_{name}_{c}" for c in CONDS], **v)
        add(f"p5_mtables_{name}", [PY, "-I", "-W", "ignore", HERE / "p1_tables_figs.py"], [f"p5_merge_{name}"], **v)
    for c in ("P0", "P2"):
        add(f"p5_dkt_p2_{c}", [PY, "-I", HERE / "p2_engine.py", "uniform_v3_dkt", c, B], ["p5_features_dkt"],
            IIT_P1=P5 / "dkt/phase1", IIT_P2=P5 / "dkt/phase2")
    add("p5_dkt_p3", [PY, "-I", HERE / "p3_engine.py", "uniform_v3_dkt", R], ["p5_features_dkt"],
        IIT_P1=P5 / "dkt/phase1", IIT_P2=P5 / "dkt/phase2", IIT_P3=P5 / "dkt/phase3")
    for w in ("count", "fa"):
        add(f"p5_{w}_p3", [PY, "-I", HERE / "p3_engine.py", "uniform_v3", R], ["p2_edges", "p1_audit"],
            IIT_P1=P[1], IIT_P2=P[2], IIT_P3=P5 / f"aal3_{w}/phase3", IIT_P3_WEIGHT=w)
    add("p5_cap_edges", [PY, "-I", HERE / "p5_cap245_edges.py", P[2] / "edges_uniform_v3.npz", CAP / "phase2/edges_uniform_v3.npz"], ["p2_edges"])
    add("p5_cap_features", [PY, "-I", HERE / "p5_features.py", CAP / "phase2/edges_uniform_v3.npz", P5 / "aal3_network_mapping.csv",
                            CAP / "phase1", "fd"], ["p5_cap_edges", "p5_map", "p1_audit"], IIT_P1=P[1])
    cv = dict(IIT_P1=CAP / "phase1", IIT_SRC="uniform_v3_cap")
    for c in CAP_CONDS:
        add(f"p5_cap_engine_{c}", [PY, "-I", "-W", "ignore", HERE / "p1_engine.py", B, c], ["p5_cap_features"], **cv)
    add("p5_cap_merge", [PY, "-I", HERE / "p1_merge.py"], [f"p5_cap_engine_{c}" for c in CAP_CONDS], **cv)
    add("p5_cap_mtables", [PY, "-I", "-W", "ignore", HERE / "p1_tables_figs.py"], ["p5_cap_merge"], **cv)
    for c in ("P0", "P2"):
        add(f"p5_cap_p2_{c}", [PY, "-I", HERE / "p2_engine.py", "uniform_v3", c, B], ["p5_cap_features"], IIT_P1=CAP / "phase1", IIT_P2=CAP / "phase2")
    add("p5_tables", [PY, "-I", HERE / "p5_tables_figs.py"],
        ["p1_merge", "p2_tables", "p3_engine", "p5_dkt_p2_P0", "p5_dkt_p2_P2", "p5_dkt_p3", "p5_count_p3", "p5_fa_p3"]
        + [f"p5_mtables_{n}" for n in ("dkt", "aal3_fd", "aal3_count", "aal3_fa")])
    dirs = [run / "logs/done", P[1], P[2], P[3], P[4], P5 / "dkt/phase2", P5 / "dkt/phase3", P5 / "aal3_count/phase3",
            P5 / "aal3_fa/phase3", CAP / "phase1", CAP / "phase2"] + ([run / "phase4_phcfix"] if mode == "scan" else [])
    return S, env, run, dirs


def prio(short: str) -> int:
    if "engine" in short and short.startswith("p4"): return 0
    if short.startswith(("p2_engine", "p5_dkt_p2", "p5_cap_p2")): return 1
    if short.startswith("p1_engine"): return 2
    if short.startswith(("p5_engine", "p5_cap_engine")): return 3
    return 1                                             # cheap stages that unblock others


def main() -> int:
    args = sys.argv[1:]
    jobs, only = 24, None
    while args and args[0].startswith("--"):
        if args[0] == "--jobs":
            jobs, args = int(args[1]), args[2:]
        elif args[0] == "--only":                         # a regular expression on stage names (their dependencies must be done)
            only, args = __import__("re").compile(args[1]), args[2:]
        else:
            raise SystemExit(f"unknown option {args[0]}")
    allS, envs = [], {}
    for spec in args:
        root_name, mode = spec.split(":")
        assert mode in ("off", "scan"), spec
        S, env, run, dirs = stages(root_name, mode)
        if not str(run).startswith(str(CHAINS / root_name / "phase1to5_dxscan") + "/"):
            raise SystemExit(f"REFUSED: {run}")
        for d in dirs:
            d.mkdir(parents=True, exist_ok=True)
        envs[spec] = env
        for s in S:
            s["env_full"] = {**env, **s["env"]}
        allS += S
    if only is not None:
        allS = [s for s in allS if only.search(s["short"])]
        names = {s["name"] for s in allS}
        for s in allS:                                    # dependencies outside the subset must already be done
            s["deps"] = [d for d in s["deps"] if d in names]
    by = {s["name"]: s for s in allS}
    state = {}
    for s in allS:
        state[s["name"]] = "done" if (s["run"] / "logs/done" / s["short"]).exists() else "wait"
    running: dict[str, tuple] = {}
    used = 0
    t_start = time.time()
    print(f"{time.strftime('%H:%M:%S')} {len(allS)} stages, {sum(v == 'done' for v in state.values())} already done, cap {jobs}", flush=True)
    while True:
        for n, (p, t0, fh) in list(running.items()):
            rc = p.poll()
            if rc is None:
                continue
            fh.close(); s = by[n]; dt = time.time() - t0; used -= s["slots"]; del running[n]
            state[n] = "done" if rc == 0 else "failed"
            led = s["run"] / "logs/ledger.tsv"
            new = not led.exists()
            with open(led, "a") as L:
                if new:
                    L.write("stage\texit\tseconds\tstarted_utc\n")
                L.write(f"{s['short']}\t{rc}\t{dt:.0f}\t{time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime(t0))}\n")
            if rc == 0:
                (s["run"] / "logs/done" / s["short"]).touch()
            print(f"{time.strftime('%H:%M:%S')} [{'ok ' if rc == 0 else 'FAIL'}] {n} {dt:.0f} s", flush=True)
        for n, st in state.items():                      # a failed dependency blocks its dependents
            if st == "wait" and any(state[d] in ("failed", "blocked") for d in by[n]["deps"]):
                state[n] = "blocked"; print(f"{time.strftime('%H:%M:%S')} [blocked] {n}", flush=True)
        ready = [n for n, st in state.items() if st == "wait" and all(state[d] == "done" for d in by[n]["deps"])]
        ready.sort(key=lambda n: prio(by[n]["short"]))   # longest stages first (scheduling only; results do not depend on it)
        wide_running = sum(by[m]["slots"] for m in running if by[m]["slots"] > 1)
        for n in ready:
            s = by[n]
            if used + s["slots"] > jobs and used > 0:
                if s["slots"] > 1 and jobs - wide_running >= s["slots"]:
                    break                                 # reserve: no narrow stage starts until this wide one fits
                continue
            log = open(s["run"] / "logs" / f"{s['short']}.log", "w")
            p = subprocess.Popen(["nice", "-n", "15"] + s["cmd"], env=s["env_full"], cwd=str(HERE), stdout=log, stderr=subprocess.STDOUT)
            running[n] = (p, time.time(), log); used += s["slots"]; state[n] = "running"
        if not running and not any(st == "wait" for st in state.values()):
            break
        time.sleep(2)
    bad = [n for n, st in state.items() if st != "done"]
    print(f"{time.strftime('%H:%M:%S')} finished in {time.time() - t_start:.0f} s; not done: {len(bad)} {bad[:20]}", flush=True)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
