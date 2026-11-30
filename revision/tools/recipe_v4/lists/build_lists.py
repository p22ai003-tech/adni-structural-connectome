"""Lists for the from-raw rebuild (no diagnosis used for any selection).
t1_choice.csv: for each session with eddy-capable DWI, the T1-weighted series nearest in age to the DWI scan, by the
ranked sequence list in cohort/Ranked_OK_T1.csv, within 0.5 y. t1_download_ids.txt: chosen series not yet on disk."""
import os, re, glob
import numpy as np, pandas as pd
EXP = "/home/ec2-user/exp"; RAW = "/data/Images/mri"
H = "/tmp/claude-1000/-home-ec2-user/5df0a005-30c3-4be1-ba30-9fa17d34956a/scratchpad/act_plan/history"
u = pd.read_csv(f"{H}/funnel_subject_level.csv", low_memory=False); s = u[u.eddy == True].copy()
dm = pd.read_csv(f"{EXP}/cohort/dti_master.csv", low_memory=False)
dm["iid"] = dm["Image ID"].astype(str).str.replace(r"\D", "", regex=True); dm = dm.drop_duplicates("iid").set_index("iid")
s["iid"] = s["unit"].str.extract(r"_I(\d+)$")[0]
s["dwi_age"] = s["iid"].map(dm["Age"]).astype(float)
s["vendor"] = s["iid"].map(dm["Imaging Protocol"]).astype(str).str.extract(r"Manufacturer=([^;]+)")[0].str.upper().str.split().str[0]
am = pd.read_csv(f"{EXP}/cohort/all_mri.csv", low_memory=False)
rk = pd.read_csv(f"{EXP}/cohort/Ranked_OK_T1.csv"); rank = dict(zip(rk["description"], rk["rank"]))
am = am[am["Description"].isin(rank)].copy(); am["rank"] = am["Description"].map(rank)
am["iid"] = am["Image ID"].astype(str).str.replace(r"\D", "", regex=True); am["Age"] = am["Age"].astype(float)
ondisk = {}
for p in glob.glob(f"{RAW}/*/*/*/I*"):
    a = p.split("/"); ondisk.setdefault(a[4], set()).add(a[-1][1:])
g = {k: v for k, v in am.groupby("Subject ID")}
rows = []
for _, r in s.iterrows():
    c = g.get(r["subj"]); stored = ondisk.get(r["subj"], set())
    row = dict(unit=r["unit"], subj=r["subj"], phase=r["phase"], vendor=r["vendor"], dwi_age=r["dwi_age"], n_stored=len(stored))
    if c is not None and pd.notna(r["dwi_age"]):
        c = c.assign(gap=(c["Age"] - r["dwi_age"]).abs()); c = c[c.gap <= 0.5]
        if len(c):
            c = c.assign(b=c.gap.round(1), proc=(c["Type"] != "Original").astype(int), have=(~c["iid"].isin(stored)).astype(int)).sort_values(["b", "proc", "have", "rank"]); t = c.iloc[0]
            row.update(t1_iid=t["iid"], t1_desc=t["Description"], t1_type=t["Type"], t1_age=t["Age"], t1_gap_y=round(t["gap"], 2), on_disk=t["iid"] in stored)
    rows.append(row)
d = pd.DataFrame(rows); d.to_csv("t1_choice.csv", index=False)
print("sessions", len(d), "| dwi age known", d.dwi_age.notna().sum(), "| T1 within 0.5 y", d.t1_iid.notna().sum(), "| no T1 within 0.5 y", d.t1_iid.isna().sum())
print("gap <=0.1 y:", (d.t1_gap_y <= 0.1).sum(), " <=0.25 y:", (d.t1_gap_y <= 0.25).sum())
print("chosen already on disk", int((d.on_disk == True).sum()), "| to download", int((d.on_disk == False).sum()))
print(d.t1_desc.value_counts().head(12).to_string()); print(d.t1_type.value_counts().to_string())
print(pd.crosstab(d.phase, d.vendor).to_string())
need = sorted(set(d.loc[d.on_disk == False, "t1_iid"]), key=int); open("t1_download_ids.txt", "w").write(",".join(need) + "\n"); print("unique ids to download", len(need))
print("no-T1 sessions by phase/vendor"); print(pd.crosstab(d[d.t1_iid.isna()].phase, d[d.t1_iid.isna()].vendor).to_string())

# Bench sample: seeded draw, no diagnosis read. Same-visit T1 already on disk, not one of the 45 ACT participants.
act45 = {os.path.basename(p) for p in glob.glob("/data/derivatives/connectomes_uniform_v3_act/work/*")}
d["t1_in_hand"] = (d.on_disk == True) & (d.t1_type == "Original")
pool = d[d.t1_in_hand & ~d.unit.isin(act45)].copy()
print("bench pool", len(pool)); print(pd.crosstab(pool.phase, pool.vendor).to_string())
pool = pd.concat([pool, d[(d.phase == "ADNI 2") & (d.on_disk == True) & ~d.unit.isin(act45)]]).drop_duplicates("unit")  # ADNI-2 same-visit T1s on disk are all processed series
quota = [("ADNI 3", "SIEMENS", 8), ("ADNI 3", "PHILIPS", 6), ("ADNI 3", "GE", 6), ("ADNI 2", "GE", 4)]
rng = np.random.default_rng(20261102); picked = []
for ph, v, n in quota:
    q = pool[(pool.phase == ph) & (pool.vendor == v)].sort_values("unit")
    idx = rng.choice(len(q), size=min(n, len(q)), replace=False); picked.append(q.iloc[sorted(idx)])
    print(ph, v, "pool", len(q), "picked", min(n, len(q)))
b = pd.concat(picked)[["unit", "subj", "phase", "vendor", "t1_iid", "t1_desc", "dwi_age"]]; b.to_csv("bench_units.csv", index=False)
fm = pd.read_csv(f"{EXP}/cohort/all_mri.csv", low_memory=False)
fm = fm[fm["Description"].astype(str).str.contains(r"field[_ ]?map", case=False, regex=True)].copy(); fm["Age"] = fm["Age"].astype(float)
fm["iid"] = fm["Image ID"].astype(str).str.replace(r"\D", "", regex=True)
fg = {k: v for k, v in fm.groupby("Subject ID")}
def same_visit(r):
    c = fg.get(r["subj"]);
    if c is None: return []
    return c.loc[(c["Age"] - r["dwi_age"]).abs() <= 0.1, "iid"].tolist()
d["fm_ids"] = d.apply(same_visit, axis=1); d["has_fm"] = d.fm_ids.str.len() > 0
print("same-visit field map in the catalogue, by vendor"); print(d.groupby("vendor").has_fm.agg(["sum", "count"]).to_string())
print("by phase"); print(d.groupby("phase").has_fm.agg(["sum", "count"]).to_string())
bf = d[d.unit.isin(b.unit)]; ids = sorted({i for x in bf.fm_ids for i in x}, key=int)
open("fieldmap_bench_ids.txt", "w").write(",".join(ids) + "\n"); print("bench sessions with a field map", int(bf.has_fm.sum()), "of", len(bf), "| series ids", len(ids))
