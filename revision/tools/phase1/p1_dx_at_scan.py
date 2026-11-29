"""Diagnosis AT THE DIFFUSION SCAN (user's decision 'A', 9 Nov 2026) instead of the ADNI enrolment group.

Background (recipe_v4/FREEZE.md, 9 Nov 13:14 IST; verified by two independent analyses): the study's 'group' was IDA's
subject-level 'Research Group' = the ADNI enrolment group, fixed for life; 386 of 603 primary scans are follow-up visits
and 95 of 603 participants had a different ADNI diagnosis at the scan.

Rule (fixed here, before any analysis uses it):
  1. ADNI's per-visit diagnosis (ADNIMERGE2 DXSUM: DIAGNOSIS = CN / MCI / Dementia; date = EXAMDATE, else USERDATE).
  2. The visit nearest the diffusion scan date (ties: the earlier visit). If it is within 180 days of the scan (the window
     Phase 4 uses for cognitive scores), its diagnosis is the label ('nearest within 180 d').
  3. Otherwise, if the last diagnosis before the scan and the first after it agree, that diagnosis ('bracketed'); else the
     participant has no label ('unresolved') and is left out.
  4. Dementia: DXDDUE 'Dementia due to other etiology' -> 'non-AD dementia' (left out); otherwise AD (missing DXDDUE, as in
     ADNI-1/GO/2 visits, counts as AD: those protocols enrolled AD dementia only). MCI is kept whatever its stated
     etiology (DXMDUE), and the count of 'MCI due to other etiology' is reported.
Participants and their scans are unchanged (same sample definition); only the label changes.

Writes /data/derivatives/recipe_v4/cohort/dx_at_scan/dx_at_scan.csv (identifiers: stays on this server),
dx_at_scan_counts.json (counts only), and relabelled analysis frames for the three Phase 7 samples under
<root>/phase7_dxscan/inputs[/pooled]/ (analysis_frame.csv with the new 'group', the enrolment group kept as
'group_enrolment', feature_families.csv copied, label_mode.json with the new counts).

  /home/ec2-user/exp/.envs/bayes/bin/python -I p1_dx_at_scan.py
"""
from __future__ import annotations

import json
import shutil
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

DX_DIR = Path("/home/ec2-user/exp/cohort/adnimerge/extracted/ADNIMERGE2/data")
SESS = Path("/data/adni_downloads/rsfmri_same_visit/dwi_sessions.csv")
OUT = Path("/data/derivatives/recipe_v4/cohort/dx_at_scan")
CHAINS = Path("/data/derivatives/recipe_v4/chains")
SAMPLES = {"act10m_r2/primary": CHAINS / "act10m_r2/phase_bayes_v5/inputs",
           "act10m_noflag_r2/primary": CHAINS / "act10m_noflag_r2/phase_bayes_v5/inputs",
           "act10m_r2/pooled": CHAINS / "act10m_r2/phase_bayes_v5/pooled/inputs"}
WINDOW = 180


def rda(name: str) -> pd.DataFrame:
    import pyreadr
    r = pyreadr.read_r(str(DX_DIR / f"{name}.rda"))
    return r[list(r)[0]]


def label_table() -> pd.DataFrame:
    s = pd.read_csv(SESS)[["subject_id", "dwi_scan_date", "group"]].rename(columns={"group": "group_enrolment"})
    s["scan"] = pd.to_datetime(s.dwi_scan_date)
    dx = rda("DXSUM")
    dx["PTID"] = dx.PTID.astype(str)
    dx["date"] = pd.to_datetime(dx.EXAMDATE, errors="coerce").fillna(pd.to_datetime(dx.USERDATE, errors="coerce"))
    dx = dx[dx.PTID.isin(s.subject_id) & dx.date.notna() & dx.DIAGNOSIS.isin(["CN", "MCI", "Dementia"])].copy()
    rows = []
    for r in s.itertuples():
        v = dx[dx.PTID == r.subject_id].copy()
        out = dict(subject_id=r.subject_id, dwi_scan_date=r.dwi_scan_date, group_enrolment=r.group_enrolment)
        if v.empty:
            rows.append(dict(out, rule="unresolved (no ADNI diagnosis)", dx=None))
            continue
        v["gap"] = (v.date - r.scan).dt.days
        v["agap"] = v.gap.abs()
        v = v.sort_values(["agap", "gap"])
        near = v.iloc[0]
        out.update(nearest_gap_days=int(near.gap), nearest_dx=near.DIAGNOSIS)
        if near.agap <= WINDOW:
            pick, rule = near, f"nearest within {WINDOW} d"
        else:
            before, after = v[v.gap < 0].sort_values("gap").tail(1), v[v.gap > 0].sort_values("gap").head(1)
            if len(before) and len(after) and before.DIAGNOSIS.iloc[0] == after.DIAGNOSIS.iloc[0]:
                pick, rule = (before.iloc[0] if before.agap.iloc[0] <= after.agap.iloc[0] else after.iloc[0]), "bracketed"
            else:
                rows.append(dict(out, rule="unresolved (no visit within 180 d, before and after disagree or missing)", dx=None))
                continue
        d = pick.DIAGNOSIS
        if d == "Dementia":
            d = "non-AD dementia" if str(pick.DXDDUE) == "Dementia due to other etiology" else "AD"
        rows.append(dict(out, rule=rule, dx=d, dx_gap_days=int(pick.gap), dxddue=pick.DXDDUE, dxmdue=pick.DXMDUE))
    return pd.DataFrame(rows)


def main() -> int:
    T = label_table()
    OUT.mkdir(parents=True, exist_ok=True)
    T.to_csv(OUT / "dx_at_scan.csv", index=False)
    counts = {"written": time.strftime("%Y-%m-%d %H:%M:%S UTC", time.gmtime()), "rule_window_days": WINDOW,
              "participants": int(len(T)), "by_rule": T.rule.value_counts().to_dict(),
              "label_counts_all700": T.dx.fillna("none").value_counts().to_dict(),
              "mci_due_to_other_etiology": int((T.dx.eq("MCI") & T.dxmdue.eq("MCI due to other etiology")).sum()),
              "dementia_with_missing_dxddue": int((T.dx.eq("AD") & T.dxddue.isna()).sum()), "samples": {}}
    for name, inp in SAMPLES.items():
        af = pd.read_csv(inp / "analysis_frame.csv", index_col=0)
        lab = T.set_index("subject_id").reindex(af.index)
        cross = pd.crosstab(af.group, lab.dx.fillna("none"))
        af2 = af.copy()
        af2.insert(af2.columns.get_loc("group") + 1, "group_enrolment", af2.group)
        af2["group"] = lab.dx.values
        keep = af2.group.isin(["CN", "MCI", "AD"])
        af2 = af2[keep]
        root, sample = name.split("/")
        dst = CHAINS / root / "phase7_dxscan" / "inputs"
        if sample == "pooled":
            dst = CHAINS / root / "phase7_dxscan" / "pooled" / "inputs"
        dst.mkdir(parents=True, exist_ok=True)
        if (dst / "analysis_frame.csv").exists():
            raise SystemExit(f"REFUSED: {dst / 'analysis_frame.csv'} exists")
        af2.to_csv(dst / "analysis_frame.csv")
        for f in ("feature_families.csv",):
            shutil.copy2(inp / f, dst / f)
        rec = json.loads((inp / "label_mode.json").read_text())
        rec.update(labels="diagnosis at the diffusion scan (p1_dx_at_scan.py)", n=int(len(af2)),
                   counts={g: int((af2.group == g).sum()) for g in ("CN", "MCI", "AD")},
                   left_out={k: int(v) for k, v in lab.dx.fillna("unresolved")[~keep.values].value_counts().items()},
                   created=time.strftime("%Y-%m-%d %H:%M:%S UTC", time.gmtime()))
        rec.pop("analysis_frame_sha256", None)
        (dst / "label_mode.json").write_text(json.dumps(rec, indent=1) + "\n")
        counts["samples"][name] = dict(n_before=int(len(af)), n_after=int(len(af2)), counts=rec["counts"], left_out=rec["left_out"],
                                       enrolment_x_scan={str(k): {str(c): int(x) for c, x in v.items()} for k, v in cross.to_dict("index").items()})
    (OUT / "dx_at_scan_counts.json").write_text(json.dumps(counts, indent=1) + "\n")
    print(json.dumps(counts, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
