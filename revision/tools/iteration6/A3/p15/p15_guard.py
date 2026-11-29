"""Switch and write guard of iteration 6's copies of the labels-at-scan phase scripts (W2: A3 and A4).

These copies are tools/phase1to5_dxscan/ (the iteration-5 re-run on the ADNI diagnosis at the scan) with this guard in place
of p15_guard.py and, in p1_engine.py / p2_engine.py, a hook that saves the bootstrap draws (IIT6_DRAWS=1) and one extra
within-site condition each (C2site, P2site; appended last, so every other condition's random stream is unchanged).
Same API as p15_guard.py; the rules:

  IIT_DX_LABELS = scan only.
  IIT6_ID = A3   IIT_DX_RUN = /data/derivatives/recipe_v4/chains/<root>/phase1to5_dxscan/scan, <root> one of the four
                 iteration-6 roots (it6_common.ROOTS), IIT_ROOT = that root, analysis tree = <run>/scratch_tree.
                 Labels: the permuted diagnosis at the scan for the rehearsal roots (their chain must say labels shuffled,
                 seed 20261118); the real diagnosis at the scan for the two others, only when SPEC_A3 is frozen.
  IIT6_ID = A4   IIT_DX_RUN inside <act10m_r2>/iteration6/A4/, IIT_ROOT = act10m_r2, analysis tree = the labels-at-scan
                 run's scratch tree (read only). Real labels: with IIT6_DRAWS=1 only when SPEC_A4 is frozen; without draws only
                 in the folder recompute_check95 (the reproduction check of the existing 95% intervals).
  Every write target (IIT_P1..IIT_P7, IIT_DOCS, IIT_LOGS, IIT_NOTEBOOKS, IIT_LEDGER, explicit out folders) inside IIT_DX_RUN.
Participants without a CN / MCI / AD label at the scan keep their rows and carry NO_LABEL, as in the original.
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import it6_common as C  # noqa: E402

CHAINS = C.CHAINS
LABELLED = ("CN", "MCI", "AD")
NO_LABEL = "(no diagnosis at the scan)"
NO_LABEL_TREE = "none"
WRITE_VARS = [f"IIT_P{k}" for k in range(1, 8)] + ["IIT_DOCS", "IIT_LOGS", "IIT_NOTEBOOKS", "IIT_LEDGER"]
MODES = ("scan",)
CHECK95 = "recompute_check95"


def mode() -> str:
    m = os.environ.get("IIT_DX_LABELS", "")
    if m not in MODES:
        raise SystemExit(f"REFUSED: IIT_DX_LABELS={m!r}; these copies run on the diagnosis at the scan only (scan)")
    return m


def ident() -> str:
    i = os.environ.get("IIT6_ID", "")
    if i not in ("A3", "A4"):
        raise SystemExit(f"REFUSED: IIT6_ID={i!r}; expected A3 or A4")
    return i


def inside(path, base: Path) -> bool:
    p = Path(path).resolve()
    b = Path(base).resolve()
    return p == b or b in p.parents


def run_dir() -> Path:
    raw = os.environ.get("IIT_DX_RUN", "")
    if not raw:
        raise SystemExit("REFUSED: IIT_DX_RUN is not set")
    r = Path(raw).resolve()
    root = Path(os.environ.get("IIT_ROOT", "")).resolve() if os.environ.get("IIT_ROOT") else None
    if ident() == "A3":
        if r.name != "scan" or r.parent.name != "phase1to5_dxscan" or r.parent.parent.name not in C.ROOTS or r.parent.parent.parent != CHAINS:
            raise SystemExit(f"REFUSED: IIT_DX_RUN={raw} is not chains/<iteration-6 root>/phase1to5_dxscan/scan")
        if root != r.parent.parent:
            raise SystemExit(f"REFUSED: IIT_ROOT={root} is not the root of IIT_DX_RUN={raw}")
    else:
        if not inside(r, C.OUT["A4"]) or r == C.OUT["A4"].resolve():
            raise SystemExit(f"REFUSED: IIT_DX_RUN={raw} is not a folder inside {C.OUT['A4']}")
        if root != C.CH.resolve():
            raise SystemExit(f"REFUSED: A4 reads act10m_r2's chain settings; IIT_ROOT={root}")
    return r


def root_name() -> str:
    return run_dir().parent.parent.name


def dx_file() -> Path:
    """The labels file of this run, after the label rules (and the freeze gate for real labels)."""
    r = run_dir()
    if ident() == "A3":
        name = r.parent.parent.name
        measure, labels = C.ROOTS[name]
        settings = json.loads((r.parent.parent / "chain_settings.json").read_text())["settings"]
        if settings["labels"] != labels or settings["length_measure"] != measure:
            raise SystemExit(f"REFUSED: {name} was started with labels {settings['labels']}, length {settings['length_measure']}")
        if labels == "shuffled":
            if str(settings["label_seed"]) != str(C.SEED_REHEARSAL):
                raise SystemExit(f"REFUSED: {name} seed {settings['label_seed']} is not the rehearsal seed {C.SEED_REHEARSAL}")
            return C.DX_SHUFFLED
        C.gate("A3")
        return C.DX_FILE
    if os.environ.get("IIT6_DRAWS") == "1":
        C.gate("A4")
    elif r.name != CHECK95:
        raise SystemExit(f"REFUSED: A4 on real labels without the freeze runs only in {CHECK95} (the reproduction check)")
    return C.DX_FILE


def check_out(path) -> Path:
    r = run_dir()
    if not inside(path, r):
        raise SystemExit(f"REFUSED (write guard): {path} is outside {r}")
    return Path(path)


def tree_dir() -> Path:
    return (run_dir() / "scratch_tree") if ident() == "A3" else (C.SCAN / "scratch_tree")


def check() -> str:
    m = mode()
    r = run_dir()
    for k in WRITE_VARS:
        v = os.environ.get(k)
        if v and not inside(v, r):
            raise SystemExit(f"REFUSED (write guard): {k}={v} is outside {r}")
    a = Path(os.environ.get("IIT_AROOT", "")).resolve()
    if a != tree_dir().resolve():
        raise SystemExit(f"REFUSED: the analysis tree must be {tree_dir()}, not {a}")
    dx_file()
    return m


def labelled(groups):
    return groups.isin(LABELLED) if hasattr(groups, "isin") else __import__("numpy").isin(groups, LABELLED)


def scan_labels(subject_ids):
    import pandas as pd
    dx = pd.read_csv(dx_file(), usecols=["subject_id", "dx"]).set_index("subject_id").dx
    lab = pd.Series(list(subject_ids)).map(dx)
    return lab.where(lab.isin(LABELLED), NO_LABEL).values


def draws_on() -> bool:
    return os.environ.get("IIT6_DRAWS") == "1"


if __name__ == "__main__":
    print(check(), run_dir(), dx_file(), file=sys.stderr)
