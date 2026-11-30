"""Independent check 5: the PHC baseline row, own code. For each participant of p4_data (after QC): rows of ADSP_PHC_COGN
with a finite value, a date <= 2025-06-03, precision flag == 1, VISCODE2 != 'sc', |date - scan| <= 180 d; nearest; ties by
earliest date. Compared with the fixed p4_data (scan/phase4_phcfix). Also: what iteration 4's rule picked (screening rows,
failing flags), primary labelled. Counts only."""
import json
from pathlib import Path
import numpy as np, pandas as pd, pyreadr

CH = Path("/data/derivatives/recipe_v4/chains")
T = pyreadr.read_r("/home/ec2-user/exp/cohort/adnimerge/extracted/ADNIMERGE2/data/ADSP_PHC_COGN.rda"); T = T[list(T)[0]]
T["EXAMDATE"] = pd.to_datetime(T.EXAMDATE, errors="coerce")
res = {}
for root in ("act10m_r2", "act10m_noflag_r2"):
    cov = pd.read_csv(CH / root / "phase1/covariates.csv").set_index("subject_id")
    fix = pd.read_csv(CH / root / "phase1to5_dxscan/scan/phase4_phcfix/p4_data.csv", index_col=0)
    it4 = pd.read_csv(CH / root / "phase1to5_dxscan/scan/phase4/p4_data.csv", index_col=0)
    fr = pd.DataFrame({"RID": cov.RID.reindex(fix.index).astype(int), "scan": pd.to_datetime(cov.scan_date.reindex(fix.index))})
    r = {}
    for comp, flag in (("PHC_MEM", "PHC_MEM_PreciseFilter"), ("PHC_EXF", "PHC_EXF_PreciseFilter")):
        col = comp.lower()
        t = T[["RID", comp, "EXAMDATE", "VISCODE2", flag]].copy(); t[comp] = pd.to_numeric(t[comp], errors="coerce")
        x = fr.reset_index().rename(columns={"index": "subject_id"}).merge(t, on="RID", how="left")
        x["agap"] = (x.EXAMDATE - x.scan).dt.days.abs()
        valid = x[comp].notna() & np.isfinite(x[comp]) & x.EXAMDATE.notna() & (x.EXAMDATE <= pd.Timestamp("2025-06-03")) \
            & (pd.to_numeric(x[flag], errors="coerce") == 1) & (x.VISCODE2.astype(str) != "sc") & (x.agap <= 180)
        v = x[valid].sort_values(["subject_id", "agap", "EXAMDATE"], kind="mergesort").groupby("subject_id").head(1).set_index("subject_id")
        mine = v[comp].reindex(fix.index)
        same = (mine == fix[f"phc_{col[4:]}"]) | (mine.isna() & fix[f"phc_{col[4:]}"].isna())
        prim = (it4.phase == "ADNI-3") & it4.group.isin(["CN", "MCI", "AD"])
        r[col] = dict(fixed_values_mine=int(mine.notna().sum()), fixed_values_engine=int(fix[f"phc_{col[4:]}"].notna().sum()),
                      cells_disagreeing=int((~same).sum()),
                      primary_labelled_n_it4=int((prim & it4[f"phc_{col[4:]}"].notna()).sum()),
                      primary_labelled_n_fix=int((prim & fix[f"phc_{col[4:]}"].notna()).sum()))
    res[root] = r
print(json.dumps(res, indent=1))
