"""A3: the fixed per-edge streamline ruler from the controls at the scan (IIT_LENGTH_MEASURE=control_median_act via IIT_LENGTH_REF).

Reference controls: participants with the diagnosis CN at the scan, in the primary sample (ADNI-3) and passing Phase 1 quality
control (act10m_r2 labels-at-scan run, phase1/qc.csv: qc_fail = 0, in_cohort = 1) - the CN group of the primary analysis.
Rehearsal: the same rule with the permuted diagnosis at the scan (a3_labels.py).
Per edge: the chain's own function iit_chain.control_median_edges (median over those controls of their ACT mean streamline
length, among the controls who have the edge; no length when fewer than half of them have it, IIT_LENGTH_MIN_SHARE = 0.5),
on the raw act10m_r2 matrices. Saved as {value: 13695 upper-triangle values of the 166 x 166 matrix}, the format the chain
copies (build_ruler with IIT_LENGTH_REF).
Sensitivity ruler (not used by any chain root): the same median taken only over controls with at least MIN_COUNT streamlines
on the edge (and no length when fewer than half the controls reach that count).

  a3_ruler.py rehearsal | real        (real refuses unless SPEC_A3 is frozen)
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import it6_common as C  # noqa: E402

MIN_SHARE = 0.5
MIN_COUNT = 5
N166, N154 = 166, 154


def reference_controls(kind: str) -> list[str]:
    cov = pd.read_csv(C.SCAN / "phase1/covariates.csv")[["subject_id", "phase"]]
    qc = pd.read_csv(C.SCAN / "phase1/qc.csv", index_col=0)
    dxf = C.DX_SHUFFLED if kind == "rehearsal" else C.DX_FILE
    dx = pd.read_csv(dxf, usecols=["subject_id", "dx"]).set_index("subject_id").dx
    cov["dx"] = cov.subject_id.map(dx)
    ok = (cov.phase == "ADNI-3") & cov.subject_id.map(qc.qc_fail).eq(0) & cov.subject_id.map(qc.in_cohort).eq(1) & cov.dx.eq("CN")
    return sorted(cov.subject_id[ok].astype(str))


def main() -> int:
    kind = sys.argv[1] if len(sys.argv) > 1 else ""
    if kind not in ("rehearsal", "real"):
        raise SystemExit(__doc__)
    if kind == "real":
        C.gate("A3")
    os.environ.pop("IIT_ROOT", None)
    os.environ["IIT_PRIMARY_SAMPLE"] = "adni3"
    sys.path.insert(0, str(C.T))
    import iit_chain as chain                       # noqa: E402

    out = C.RULER_FILE["act10m_r2_it6_ctrl_reh" if kind == "rehearsal" else "act10m_r2_it6_ctrl"]
    if out.exists():
        raise SystemExit(f"{out} exists (new files only)")
    out.parent.mkdir(parents=True, exist_ok=True)
    ids = reference_controls(kind)
    work = out.parent / f"reference_controls_{kind}.csv"            # identifiers: stays on the server
    pd.DataFrame({"subject_id": ids, "phase": "ADNI-3", "group": "CN"}).to_csv(work, index=False)
    med, n = chain.control_median_edges(C.INPUTS / "aal", work, MIN_SHARE)
    if med.size != N166 * (N166 - 1) // 2:
        raise SystemExit(f"ruler has {med.size} values, expected {N166 * (N166 - 1) // 2}")
    np.savez_compressed(out, value=med)

    # sensitivity: only controls with >= MIN_COUNT streamlines on the edge
    iu = np.triu_indices(N166, 1)
    Ls, Cs = [], []
    for sid in ids:
        f = sorted((C.INPUTS / "aal").glob(f"SC_AAL166_{sid}_I*_len_mean.csv"))[0]
        Ls.append(np.loadtxt(f, delimiter=",")[iu]); Cs.append(np.loadtxt(str(f).replace("_len_mean.csv", "_count.csv"), delimiter=",")[iu])
    L, K = np.array(Ls, float), np.array(Cs, float)
    Lk = np.where((L > 0) & (K >= MIN_COUNT), L, np.nan)
    with np.errstate(all="ignore"):
        med_k = np.nanmedian(Lk, 0)
    med_k[np.isfinite(Lk).mean(0) < MIN_SHARE] = np.nan
    sens = out.with_name(out.stem + f"_mincount{MIN_COUNT}.npz")
    np.savez_compressed(sens, value=med_k)

    in154 = (iu[0] < N154) & (iu[1] < N154)
    rec = dict(kind=kind, n_controls=int(n), n_ids=len(ids), rule="CN at the scan, ADNI-3, Phase 1 QC pass", min_share=MIN_SHARE,
               labels_file=str(C.DX_SHUFFLED if kind == "rehearsal" else C.DX_FILE),
               edges_166=int(med.size), edges_154=int(in154.sum()),
               defined_154=int(np.isfinite(med[in154]).sum()), undefined_154=int((~np.isfinite(med[in154])).sum()),
               present_in_any_control_154=int(((L > 0).any(0) & in154).sum()),
               sensitivity=dict(min_count=MIN_COUNT, defined_154=int(np.isfinite(med_k[in154]).sum()), file=str(sens)),
               sha256=C.sha256(out), sha256_sensitivity=C.sha256(sens))
    out.with_suffix(".json").write_text(json.dumps(rec, indent=1) + "\n")
    print(json.dumps(rec))
    return 0


if __name__ == "__main__":
    sys.exit(main())
