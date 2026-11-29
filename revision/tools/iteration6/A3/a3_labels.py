"""A3 rehearsal labels: the diagnosis at the scan, permuted between participants with the chain's own shuffle.

The chain (sc_cohort_settings.apply_labels) permutes the clinical block of the 671-participant master cohort with
shuffled_donors(sorted ids, seed): participant s carries donor(s)'s labels. The rehearsal roots are built with
SC_LABELS=shuffled SC_LABEL_SEED=20261118, so here the diagnosis at the scan moves with the same donor map: s gets donor(s)'s
diagnosis at the scan. The ids come from act10m_r2's master cohort; after a rehearsal tree is built, `verify <root>` checks that
the root's own donor map is the same.

  a3_labels.py write            -> <A3 out>/rehearsal/dx_at_scan_shuffled_20261118.csv (+ .json: counts, no identifiers)
  a3_labels.py verify <root>    -> exit 1 unless <root>/analysis_tree/00_master/label_donor_map.csv equals this map
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import it6_common as C  # noqa: E402

sys.path.insert(0, "/home/ec2-user/exp")
import sc_cohort_settings as S  # noqa: E402


def donor_map() -> dict[str, str]:
    ids = pd.read_csv(C.CH / "analysis_tree/00_master/master_cohort.csv", usecols=["subject_id"]).subject_id.astype(str)
    return S.shuffled_donors(ids.tolist(), C.SEED_REHEARSAL)


def write() -> None:
    donors = donor_map()
    dx = pd.read_csv(C.DX_FILE, usecols=["subject_id", "dx"]).set_index("subject_id").dx
    out = pd.DataFrame({"subject_id": sorted(donors)})
    out["dx"] = [dx.get(donors[s]) for s in out.subject_id]
    C.DX_SHUFFLED.parent.mkdir(parents=True, exist_ok=True)
    if C.DX_SHUFFLED.exists():
        raise SystemExit(f"{C.DX_SHUFFLED} exists (new files only)")
    out.to_csv(C.DX_SHUFFLED, index=False)
    real = dx.reindex(out.subject_id)
    rec = dict(seed=C.SEED_REHEARSAL, n=len(out), counts=out.dx.fillna("none").value_counts().to_dict(),
               share_with_a_different_label=round(float((real.fillna("none").values != out.dx.fillna("none").values).mean()), 3),
               sha256=C.sha256(C.DX_SHUFFLED))
    C.DX_SHUFFLED.with_suffix(".json").write_text(json.dumps(rec, indent=1) + "\n")
    print(json.dumps(rec))


def verify(root: str) -> int:
    f = C.CHAINS / root / "analysis_tree/00_master/label_donor_map.csv"
    got = pd.read_csv(f, dtype=str)
    mine = donor_map()
    same = len(got) == len(mine) and all(mine.get(s) == d for s, d in zip(got.subject_id, got.donor_id))
    print(f"{root}: donor map {'equals' if same else 'DIFFERS FROM'} the rehearsal labels' map ({len(got)} rows)")
    return 0 if same else 1


if __name__ == "__main__":
    if sys.argv[1:] == ["write"]:
        write()
    elif len(sys.argv) == 3 and sys.argv[1] == "verify":
        sys.exit(verify(sys.argv[2]))
    else:
        raise SystemExit(__doc__)
