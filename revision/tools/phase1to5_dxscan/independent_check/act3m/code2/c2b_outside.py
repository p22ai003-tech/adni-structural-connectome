"""Item 2 addendum: the 29 covariates rows outside the master cohort: their enrolment group and dx at scan (counts only)."""
import pandas as pd
S = pd.read_csv("/data/derivatives/recipe_v4/chains/act3m/phase1to5_dxscan/scan/phase1/covariates.csv")
D = pd.read_csv("/data/derivatives/recipe_v4/cohort/dx_at_scan/dx_at_scan.csv").set_index("subject_id")
o = S[S.group == "(outside the master cohort)"].subject_id
print("n", len(o), "enrolment", D.group_enrolment.reindex(o).value_counts().to_dict(), "dx at scan", D.dx.reindex(o).fillna("<missing>").value_counts().to_dict())
m = S[S.group != "(outside the master cohort)"].subject_id
print("master rows enrolment SMC:", int((D.group_enrolment.reindex(m) == "SMC").sum()), "; master enrolment counts", D.group_enrolment.reindex(m).value_counts().to_dict())
