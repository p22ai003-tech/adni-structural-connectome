"""[Iteration 6 copy, W2 / A3: labels from p15_guard.dx_file() (the permuted diagnosis at the scan for the rehearsal roots,
the real one only after the A3 freeze); the run folder is required (IIT_DX_RUN, checked by the guard); the shuffled roots' donor map
is copied with the master cohort. Otherwise unchanged.]

Scratch analysis tree for the re-run of iteration 4's Phases 1-5 on labels = ADNI diagnosis at the diffusion scan.

Phases 1-5 read seven files of the root's analysis tree. Three of them depend on WHICH participants are CN, through the
short/long length thresholds (CN Q1 / Q3 of the pooled upper-triangle edge lengths, stage 17 edr_exceptions,
connectome_analysis/analysis_edr_exceptions.py::_derive_q13_thresholds):
  17_edr_exceptions/                                   thresholds + subject level (SR/MR/LR edge classes)
  19_network_analysis/functional/network_range_restricted_subject.csv, network_exception_measures_subject.csv  (TR, EX)
  20_exception_specificity/exception_architecture_subject.csv   (the SR/MR/LR columns + log ratios; F4 of Phase 4)
The others do not (master cohort apart from its 'group'; network_mapping_used.csv; network_microstructure_subject.csv) and
are copied byte for byte. The exception FLAGS are within-participant and label-free.

This is tools/bayes/validation_dxscan/dxscan_tree.py (Phase 7's rebuild, independently checked) with the output folder of
this re-run and the architecture file added:
  A  stage 17 = run_edr_exception_analysis() itself, on the scratch tree, master 'group' = the mode's labels;
  B  hcp_analysis/build_range_restricted_networks.py, unchanged, as a subprocess (as run_analysis.py launches it);
  C  architecture: iteration 4's file with its label-dependent columns (hcp_analysis/build_exception_specificity.py
     a2_architecture: sr/lr/mr exception pct, sr/lr exception strength, sr/lr w mean, sr/lr exc log ratio = log strength -
     log w mean) taken from A, and 'group' from the mode's master. The label-free columns (edge-level counts and fractions,
     edr_lambda / edr_r fits) stay iteration 4's.

  mode off   labels = master 'group' (ADNI enrolment): every file must reproduce the frozen tree (the check of this copy);
             written to <root>/phase1to5_dxscan/off/tree_check/ (the 'off' phase run reads the frozen tree itself).
  mode scan  labels = diagnosis at the scan; participants without a CN/MCI/AD label stay in the tree as 'none' (never CN).
             Written to <root>/phase1to5_dxscan/scan/scratch_tree/.
New folders only (refuses an existing one). Identifiers stay inside these server folders; nothing is printed with them.
  nice -n 15 /home/ec2-user/exp/.venv_connectome_app/bin/python -I p15_tree.py <root> <off|scan>
"""
from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

PROJECT = Path("/home/ec2-user/exp")
sys.path.insert(0, str(PROJECT))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from connectome_analysis.analysis_config import AnalysisPaths            # noqa: E402
from connectome_analysis.analysis_edr_exceptions import run_edr_exception_analysis   # noqa: E402
import p15_guard as G                                                      # noqa: E402

PY = "/home/ec2-user/exp/.venv_connectome_app/bin/python"
S17 = ["edr_exception_thresholds.csv", "edr_exception_subject_level_fd_sum_len_mean.csv",
       "edr_exception_edge_level_fd_sum_len_mean.csv", "edr_exception_node_level_fd_sum_len_mean.csv"]
NET_OUT = ["network_range_restricted_subject.csv", "network_exception_measures_subject.csv"]
COPY = ["00_master/label_mode.json", "00_master/label_donor_map.csv", "00_master/cohort_settings.json", "19_network_analysis/network_mapping_used.csv",
        "19_network_analysis/functional/network_microstructure_subject.csv"]
ARCH = "20_exception_specificity/exception_architecture_subject.csv"
ARCH_RANGE = ["sr_exception_pct", "lr_exception_pct", "mr_exception_pct", "sr_exception_strength", "lr_exception_strength",
              "sr_w_mean", "lr_w_mean"]


def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def frame_diff(a: pd.DataFrame, b: pd.DataFrame) -> dict:
    a, b = a.sort_index(axis=1), b.sort_index(axis=1)
    if a.shape != b.shape or list(a.columns) != list(b.columns) or not a.index.equals(b.index):
        return dict(equal=False, reason=f"shape/labels differ {a.shape} vs {b.shape}")
    num = [c for c in a.columns if a[c].dtype.kind in "fiub" and b[c].dtype.kind in "fiub"]
    oth = [c for c in a.columns if c not in num]
    x, y = a[num].to_numpy(float), b[num].to_numpy(float)
    eq = (x == y) | (np.isnan(x) & np.isnan(y))
    d = np.where(eq, 0.0, np.abs(x - y))
    neq = int(sum((a[c].astype(str) != b[c].astype(str)).sum() for c in oth))
    return dict(equal=bool(eq.all()) and neq == 0, numeric_cells=int(eq.size), numeric_cells_differing=int((~eq).sum()),
                max_abs_diff=float(np.nanmax(d)) if d.size else 0.0, text_cells_differing=neq)


def main() -> int:
    root_name, mode = sys.argv[1], sys.argv[2]
    assert mode in G.MODES, mode
    t0 = time.time()
    root = G.CHAINS / root_name
    tree = root / "analysis_tree"
    run = root / "phase1to5_dxscan" / mode
    out = run / ("tree_check" if mode == "off" else "scratch_tree")
    G.check_out(out); G.check_out(run)
    if not str(out.resolve()).startswith(str((root / "phase1to5_dxscan").resolve()) + "/"):
        raise SystemExit(f"REFUSED: {out} is outside phase1to5_dxscan")
    if out.exists():
        raise SystemExit(f"REFUSED: {out} exists (new folders only)")
    (out / "00_master").mkdir(parents=True)
    (out / "19_network_analysis/functional").mkdir(parents=True)
    (out / "20_exception_specificity").mkdir(parents=True)
    rec = {"root": root_name, "mode": mode, "started_utc": time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime()),
           "code": "tools/iteration6/A3/p15/p15_tree.py (copy of tools/phase1to5_dxscan/p15_tree.py)"}

    master = pd.read_csv(tree / "00_master/master_cohort.csv", low_memory=False)
    if mode == "scan":
        dx = pd.read_csv(G.dx_file()).set_index("subject_id").dx
        lab = master.subject_id.map(dx)
        master["group"] = lab.where(lab.isin(G.LABELLED), G.NO_LABEL_TREE).values
    rec["tree_groups"] = master.group.value_counts().to_dict()
    master.to_csv(out / "00_master/master_cohort.csv", index=False)
    for f in COPY:
        if (tree / f).is_file():
            shutil.copy2(tree / f, out / f)
    rec["copied_unchanged"] = {f: sha(out / f) == sha(tree / f) for f in COPY if (out / f).is_file()}

    # ---- A: stage 17, the original function
    paths = AnalysisPaths(notebook_dir=PROJECT, connectomes_root=root / "connectomes/matrices_qc", analysis_root=out)
    run_edr_exception_analysis(paths, master)
    s17 = out / "17_edr_exceptions"
    th = pd.read_csv(s17 / "edr_exception_thresholds.csv").iloc[0]
    th0 = pd.read_csv(tree / "17_edr_exceptions/edr_exception_thresholds.csv").iloc[0]
    rec["thresholds"] = dict(short_max_mm=float(th.short_max_mm), long_min_mm=float(th.long_min_mm), source_group=str(th.source_group),
                             n_subjects=int(th.n_subjects))
    rec["thresholds_iteration4"] = dict(short_max_mm=float(th0.short_max_mm), long_min_mm=float(th0.long_min_mm))
    print(f"[A] stage 17 {time.time() - t0:.0f} s; thresholds {th.short_max_mm:.8f} / {th.long_min_mm:.8f} "
          f"(iteration 4 {th0.short_max_mm:.8f} / {th0.long_min_mm:.8f})", flush=True)

    # ---- B: build_range_restricted_networks.py, unchanged, as run_analysis.py launches it
    func = out / "19_network_analysis/functional"
    env = {k: v for k, v in os.environ.items() if not k.startswith(("SC_", "IIT_"))}
    env["SC_CONNECTOMES_DIR"] = str(root / "connectomes/matrices_qc")
    env["PYTHONPATH"] = os.pathsep.join([str(PROJECT), str(PROJECT / "hcp_analysis")])
    cmd = [PY, str(PROJECT / "hcp_analysis/build_range_restricted_networks.py"), "--analysis-root", str(out),
           "--out", str(func), "--figs", str(out / "figs")]
    p = subprocess.run(cmd, env=env, cwd=str(PROJECT), capture_output=True, text=True)
    (out / "build_range_restricted_networks.log").write_text(p.stdout + "\n--- stderr ---\n" + p.stderr)
    if p.returncode != 0:
        raise SystemExit(f"build_range_restricted_networks.py exited {p.returncode}; see its log in the tree folder")
    print(f"[B] network tables {time.time() - t0:.0f} s", flush=True)

    # ---- C: architecture file
    arch0 = pd.read_csv(tree / ARCH, index_col=0)
    subj = pd.read_csv(s17 / "edr_exception_subject_level_fd_sum_len_mean.csv").set_index("subject_id")
    arch = arch0.copy()
    for c in ARCH_RANGE:
        arch[c] = subj[c].reindex(arch.index).values
    for r in ("sr", "lr"):
        s, w = f"{r}_exception_strength", f"{r}_w_mean"
        with np.errstate(divide="ignore", invalid="ignore"):
            arch[f"{r}_exc_log_ratio"] = (np.log(subj[s]) - np.log(subj[w])).reindex(arch.index).values
    arch["group"] = master.set_index("subject_id").group.reindex(arch.index).values
    arch.to_csv(out / ARCH)
    print(f"[C] architecture file {time.time() - t0:.0f} s", flush=True)

    # ---- comparison with iteration 4's tree (off: must be identical; scan: what changed)
    chk = {}
    for f in S17:
        chk[f"17/{f}"] = "byte-identical" if sha(s17 / f) == sha(tree / "17_edr_exceptions" / f) else \
            frame_diff(pd.read_csv(s17 / f), pd.read_csv(tree / "17_edr_exceptions" / f))
    for f in NET_OUT:
        chk[f"19/{f}"] = "byte-identical" if sha(func / f) == sha(tree / "19_network_analysis/functional" / f) else \
            frame_diff(pd.read_csv(func / f), pd.read_csv(tree / "19_network_analysis/functional" / f))
    chk[ARCH] = "byte-identical" if sha(out / ARCH) == sha(tree / ARCH) else frame_diff(pd.read_csv(out / ARCH, index_col=0), arch0)
    rec["comparison_with_iteration4_tree"] = chk
    rec["seconds"] = round(time.time() - t0, 1)
    (out / "tree_record.json").write_text(json.dumps(rec, indent=1, default=str) + "\n")
    print(json.dumps(rec, indent=1, default=str))
    return 0


if __name__ == "__main__":
    sys.exit(main())
