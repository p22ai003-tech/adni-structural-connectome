"""Iteration 6, workstream W2 (A3 ruler-consistent re-analysis, A4 equivalence): fixed locations, the freeze gate, labels.

The gate: a run on real labels starts only when T/iteration6/FREEZE_it6.md holds the line
    <ID> <UTC time> <sha256(SPEC_<ID>.md)> <sha256(SPEC_<ID>.json)>
and both spec files still hash to those values. A4's reproduction check (the existing 95% intervals, draws not saved) is the
one real-label run allowed before the freeze: its outputs must equal files that already exist.
"""
from __future__ import annotations

import hashlib
import os
import re
from pathlib import Path

T = Path("/home/ec2-user/exp/docs/iit_dipanjan/tools")
IT6 = T / "iteration6"
FREEZE = IT6 / "FREEZE_it6.md"
CHAINS = Path("/data/derivatives/recipe_v4/chains")
CH = CHAINS / "act10m_r2"
SCAN = CH / "phase1to5_dxscan/scan"
INPUTS = CHAINS / "inputs/act10m_r2"
OUT = {"A3": CH / "iteration6/A3", "A4": CH / "iteration6/A4"}
DX_FILE = Path("/data/derivatives/recipe_v4/cohort/dx_at_scan/dx_at_scan.csv")
SEED_REHEARSAL = 20261118
DX_SHUFFLED = OUT["A3"] / "rehearsal" / f"dx_at_scan_shuffled_{SEED_REHEARSAL}.csv"
FASTSURFER = "/data/derivatives/recipe_v4/derived/fastsurfer_same_visit"
# the four new roots: name -> (length measure, labels)
ROOTS = {
    "act10m_r2_it6_pp_reh": ("per_person", "shuffled"),
    "act10m_r2_it6_ctrl_reh": ("control_median_act", "shuffled"),
    "act10m_r2_it6_pp": ("per_person", "real"),
    "act10m_r2_it6_ctrl": ("control_median_act", "real"),
}
RULER_FILE = {"act10m_r2_it6_ctrl_reh": OUT["A3"] / "rulers/ruler_cnscan_rehearsal.npz",
              "act10m_r2_it6_ctrl": OUT["A3"] / "rulers/ruler_cnscan_real.npz"}


def sha256(p: Path) -> str:
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def spec_files(ident: str) -> tuple[Path, Path]:
    return IT6 / ident / f"SPEC_{ident}.md", IT6 / ident / f"SPEC_{ident}.json"


def gate(ident: str) -> str:
    """Exit unless the spec of `ident` is frozen and unchanged. Returns the freeze line."""
    md, js = spec_files(ident)
    if not FREEZE.is_file():
        raise SystemExit(f"FREEZE GATE ({ident}): {FREEZE} does not exist")
    lines = [ln.split() for ln in FREEZE.read_text().splitlines() if ln.strip().startswith(ident + " ")]
    if not lines:
        raise SystemExit(f"FREEZE GATE ({ident}): no freeze line for {ident} in {FREEZE}; the spec is not frozen")
    ln = lines[-1]
    if len(ln) < 4 or not all(re.fullmatch(r"[0-9a-f]{64}", h) for h in ln[2:4]):
        raise SystemExit(f"FREEZE GATE ({ident}): malformed freeze line {' '.join(ln)}")
    if not (md.is_file() and js.is_file()):
        raise SystemExit(f"FREEZE GATE ({ident}): spec files missing")
    have = (sha256(md), sha256(js))
    if have != (ln[2], ln[3]):
        raise SystemExit(f"FREEZE GATE ({ident}): the spec changed after the freeze (sha256 {have[0][:12]} {have[1][:12]} vs "
                         f"{ln[2][:12]} {ln[3][:12]}); nothing runs")
    import json
    code = (json.loads(js.read_text()) or {}).get("code_sha256", {})       # the frozen code, file by file (paths relative to T)
    changed = [f for f, h in code.items() if not (T / f).is_file() or sha256(T / f) != h]
    if changed:
        raise SystemExit(f"FREEZE GATE ({ident}): code changed after the freeze: {', '.join(changed)}; nothing runs")
    return " ".join(ln)


def frozen(ident: str) -> bool:
    try:
        gate(ident)
        return True
    except SystemExit:
        return False


if __name__ == "__main__":       # it6_common.py gate A3  -> exit 0 only when frozen
    import sys
    if len(sys.argv) == 3 and sys.argv[1] == "gate":
        print(gate(sys.argv[2]))
    else:
        raise SystemExit("usage: it6_common.py gate <ID>")
