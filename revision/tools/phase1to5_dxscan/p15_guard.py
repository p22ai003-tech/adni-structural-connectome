"""Switch and write guard for the re-run of iteration 4's Phases 1-5 on labels = ADNI diagnosis at the diffusion scan
(user's decision 'A', 9 Nov 2026). Imported by every label-switched copy in this folder, right after chain.boot().

  IIT_DX_LABELS = off    the iteration-4 labels (ADNI enrolment group). Every copy must then reproduce iteration 4's
                         outputs: IIT_AROOT must be the root's own (frozen, read-only) analysis tree.
  IIT_DX_LABELS = scan   diagnosis at the scan (cohort/dx_at_scan/dx_at_scan.csv, tools/phase1/p1_dx_at_scan.py).
                         IIT_AROOT must be this run's scratch tree (<run>/scratch_tree), whose master cohort carries the
                         same labels (checked by p1_covariates).
  IIT_DX_RUN             the run folder: /data/derivatives/recipe_v4/chains/<root>/phase1to5_dxscan/<mode>[_<tag>].
                         Every write target (IIT_P1..IIT_P7, IIT_DOCS, IIT_LOGS, IIT_NOTEBOOKS, IIT_LEDGER, explicit out
                         folders) must lie inside it; anything else is refused before the script reads its inputs.
  IIT_P4_PHC = it4 (default) | prognosis   Phase 4's PHC baseline rule (p4_data.py); 'prognosis' = the named fix.

Participants without a CN / MCI / AD label at the scan (unresolved, or non-AD dementia) keep their rows (so every
label-free definition - QC, consistent edges, the robust-z reference set, the cohort-wide exception core - is computed on
iteration 4's participants) but carry the group NO_LABEL and leave every computation that reads the label (the engines
filter on LABELLED). With the switch off that filter is a no-op (all analysed rows are CN / MCI / AD).
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

CHAINS = Path("/data/derivatives/recipe_v4/chains")
DX_FILE = Path("/data/derivatives/recipe_v4/cohort/dx_at_scan/dx_at_scan.csv")
LABELLED = ("CN", "MCI", "AD")
NO_LABEL = "(no diagnosis at the scan)"       # covariates.csv group of a participant without a label at the scan
NO_LABEL_TREE = "none"                       # the same participants in the scratch tree's master cohort (never CN)
WRITE_VARS = [f"IIT_P{k}" for k in range(1, 8)] + ["IIT_DOCS", "IIT_LOGS", "IIT_NOTEBOOKS", "IIT_LEDGER"]
MODES = ("off", "scan")


def mode() -> str:
    m = os.environ.get("IIT_DX_LABELS", "")
    if m not in MODES:
        raise SystemExit(f"REFUSED: IIT_DX_LABELS={m!r}; set it to 'off' (iteration-4 labels) or 'scan' (diagnosis at the scan)")
    return m


def run_dir() -> Path:
    raw = os.environ.get("IIT_DX_RUN", "")
    if not raw:
        raise SystemExit("REFUSED: IIT_DX_RUN is not set")
    r = Path(raw).resolve()
    if r.parent.name != "phase1to5_dxscan" or r.parent.parent.parent != CHAINS or r.name.split("_")[0] != mode():
        raise SystemExit(f"REFUSED: IIT_DX_RUN={raw} is not chains/<root>/phase1to5_dxscan/{mode()}[_tag]")
    root = os.environ.get("IIT_ROOT", "")
    if not root or Path(root).resolve() != r.parent.parent:
        raise SystemExit(f"REFUSED: IIT_ROOT={root!r} is not the root of IIT_DX_RUN={raw}")
    return r


def inside(path, base: Path) -> bool:
    p = Path(path).resolve()
    return p == base or base in p.parents


def check_out(path) -> Path:
    """An explicit output folder or file of a script: refused unless inside the run folder."""
    r = run_dir()
    if not inside(path, r):
        raise SystemExit(f"REFUSED (frozen-folder guard): {path} is outside {r}")
    return Path(path)


def check() -> str:
    """Call right after chain.boot(): the switch is stated, every write target is inside the run folder, and the analysis
    tree matches the switch. Returns the mode."""
    m = mode()
    r = run_dir()
    for k in WRITE_VARS:
        v = os.environ.get(k)
        if v and not inside(v, r):
            raise SystemExit(f"REFUSED (frozen-folder guard): {k}={v} is outside {r}")
    a = Path(os.environ.get("IIT_AROOT", "")).resolve()
    want = (r.parent.parent / "analysis_tree").resolve() if m == "off" else (r / "scratch_tree").resolve()
    if a != want:
        raise SystemExit(f"REFUSED: with IIT_DX_LABELS={m} the analysis tree must be {want}, not {a}")
    return m


def labelled(groups):
    """Boolean mask (numpy or pandas, as given) of rows that carry a CN / MCI / AD label."""
    return groups.isin(LABELLED) if hasattr(groups, "isin") else __import__("numpy").isin(groups, LABELLED)


def scan_labels(subject_ids):
    """subject id -> diagnosis at the scan (CN / MCI / AD), NO_LABEL otherwise (unresolved, non-AD dementia, absent)."""
    import pandas as pd
    dx = pd.read_csv(DX_FILE, usecols=["subject_id", "dx"]).set_index("subject_id").dx
    lab = pd.Series(list(subject_ids)).map(dx)
    return lab.where(lab.isin(LABELLED), NO_LABEL).values


if __name__ == "__main__":
    print(check(), run_dir(), file=sys.stderr)
