"""Reclassification of present edges between the three rulers (SPEC_A3 output 4), from this check's own arrays.

Present edge = count > 0 and SIFT2 > 0 (154 nodes). Classes: SR <= Q1, LR > Q3 of each ruler's own boundaries (rulers_check.py);
MNI class from the MNI distance, PP class from the participant's own mean streamline length, CTRL class from the control
median (edges without a CTRL length have no CTRL class). Per participant shares (denominators stated per quantity), per-group
mean / SD / median (primary sample and pooled), group tests (C2 adjustment, Cliff's delta, Brunner-Munzel, BH over the three
contrasts), cross-tables and the weak-edge sensitivity. Compared with A3's a3_reclass_* files and a3_ruler_coverage.json.
"""
import sys
import chk_common as K
import numpy as np, pandas as pd

PREC = sys.argv[1] if len(sys.argv) > 1 else "cache"     # cache: lengths as Phase 2's edge cache holds them (float32); own: float64

E = np.load(K.OUT / "edges_own.npz")
TH = K.json.load(open(K.OUT / "rulers_check.json"))
cov, qc = K.covariates("MNI")
sids = np.array(cov.index)
LPP, W, CNT = E["len_pp"], E["fd"], E["count"]
mni, ruler, ruler5 = E["mni"], E["ruler"], E["ruler5"]
pres = np.isfinite(LPP) & np.isfinite(W) & np.isfinite(CNT)
q = {r: (TH[r]["q1"], TH[r]["q3"]) for r in TH}
MNI_LONG = q["MNI"][1]; MNI_SHORT = q["MNI"][0]


def cls(lengths, r):
    c = np.full(lengths.shape, 0, np.int8)              # 0 = no class, 1 SR, 2 MR, 3 LR
    ok = np.isfinite(lengths)
    c[ok & (lengths <= q[r][0])] = 1; c[ok & (lengths > q[r][0]) & (lengths <= q[r][1])] = 2; c[ok & (lengths > q[r][1])] = 3
    return c


if PREC == "cache":
    C3 = {r: np.load(K.RUN[r] / "phase2/edges_uniform_v3.npz", allow_pickle=True)["len"].astype(float) for r in ("MNI", "PP", "CTRL")}
    assert (np.isfinite(C3["PP"]) == pres).all() and (np.isfinite(C3["MNI"]) == pres).all()
    LM, LP, LC = C3["MNI"], C3["PP"], C3["CTRL"]
else:
    LM = np.where(pres, mni[None, :], np.nan); LC = np.where(pres, ruler[None, :], np.nan); LP = np.where(pres, LPP, np.nan)
cM, cP, cC = cls(LM, "MNI"), cls(LP, "PP"), cls(LC, "CTRL")


def share(num, den):
    n = (num & den).sum(1).astype(float); d = den.sum(1).astype(float)
    return np.where(d > 0, n / np.maximum(d, 1), np.nan)


def jac(a, b):
    i = (a & b).sum(1).astype(float); u = (a | b).sum(1).astype(float)
    return np.where(u > 0, i / np.maximum(u, 1), np.nan)


mS, mL = cM == 1, cM == 3
hasC = cC > 0
Q = {
    "n_present": pres.sum(1).astype(float),
    "pp_length_missing": (pres & ~np.isfinite(LPP)).sum(1).astype(float),
    "ctrl_no_length_share": share(pres & ~hasC, pres),
    "mni_short_pp_over_mni_long_boundary": share(LP > MNI_LONG, mS),
    "mni_short_pp_long": share(cP == 3, mS),
    "mni_short_ctrl_over_mni_long_boundary": share(LC > MNI_LONG, mS),      # denominator: all MNI-short present edges
    "mni_short_ctrl_long": share(cC == 3, mS),
    "mni_long_pp_short": share(cP == 1, mL),
    "mni_long_pp_under_mni_short_boundary": share(LP <= MNI_SHORT, mL),
    "mni_long_ctrl_short": share(cC == 1, mL & hasC),
    "same_class_mni_pp": share(cM == cP, pres),
    "same_class_mni_ctrl": share(cM == cC, pres & hasC),
    "same_class_pp_ctrl": share(cP == cC, pres & hasC),
    "mincount_mni_short_pp_long": share(cP == 3, mS & (CNT >= 5)),
    "mincount_mni_short_pp_over_mni_long_boundary": share(LP > MNI_LONG, mS & (CNT >= 5)),
    "jaccard_sr_mni_pp": jac(cM == 1, cP == 1), "jaccard_lr_mni_pp": jac(cM == 3, cP == 3),
    # Jaccard with CTRL: edges without a CTRL length stay in the MNI / PP sets (A3's reading; the alternative is in ALT)
    "jaccard_sr_mni_ctrl": jac(cM == 1, cC == 1), "jaccard_lr_mni_ctrl": jac(cM == 3, cC == 3),
    "jaccard_sr_pp_ctrl": jac(cP == 1, cC == 1), "jaccard_lr_pp_ctrl": jac(cP == 3, cC == 3),
}
# alternative denominators (to diagnose a disagreement): CTRL shares over all MNI-short / all present edges
ALT = {"mni_short_ctrl_over_mni_long_boundary": share(LC > MNI_LONG, mS & hasC), "mni_short_ctrl_long": share(cC == 3, mS & hasC),
       "same_class_mni_ctrl": share(cM == cC, pres), "same_class_pp_ctrl": share(cP == cC, pres),
       "jaccard_sr_mni_ctrl": jac((cM == 1) & hasC, cC == 1), "jaccard_lr_mni_ctrl": jac((cM == 3) & hasC, cC == 3),
       "jaccard_sr_pp_ctrl": jac((cP == 1) & hasC, cC == 1), "jaccard_lr_pp_ctrl": jac((cP == 3) & hasC, cC == 3)}
lab = cov.group.isin(K.LABELLED).values
prim = K.primary_mask(cov, qc)
pooled = lab & (qc.in_cohort.values == 1)
P = pd.DataFrame(Q, index=sids)
theirs = K.rcsv(K.A3T / "a3_reclass_participant.csv", index_col=0).reindex(sids)
rep = {"rows_compared": int(pooled.sum())}
cmp = {}
for k in Q:
    a, b = P[k].values[pooled], theirs[k].values[pooled]
    ok = np.isfinite(a) & np.isfinite(b)
    d = float(np.abs(a[ok] - b[ok]).max()) if ok.any() else None
    entry = dict(max_abs_diff=d, nan_pattern_equal=bool((np.isfinite(a) == np.isfinite(b)).all()))
    if k in ALT and (d is None or d > 1e-12):
        aa = ALT[k][pooled]; ok2 = np.isfinite(aa) & np.isfinite(b)
        entry["alt_denominator_max_abs_diff"] = float(np.abs(aa[ok2] - b[ok2]).max())
    cmp[k] = entry
rep["per_participant"] = cmp
rep["flags_equal"] = dict(primary=bool((theirs.primary.values.astype(bool) == prim).all()), pooled=bool((theirs.pooled.values.astype(bool) == pooled).all()))

# summaries
summ = []
for sname, sel in (("primary", prim), ("pooled", pooled)):
    for gname in ("all", "CN", "MCI", "AD"):
        m = sel & ((cov.group.values == gname) | (gname == "all"))
        row = dict(sample=sname, group=gname, n=int(m.sum()), present_edges_median=float(np.median(Q["n_present"][m])),
                   participant_edges=int(pres[m].sum()))
        for k in Q:
            if k in ("n_present",):
                continue
            v = Q[k][m]
            row[k + "_mean"] = np.nanmean(v); row[k + "_sd"] = np.nanstd(v, ddof=1); row[k + "_median"] = np.nanmedian(v)
        summ.append(row)
S = pd.DataFrame(summ); S.to_csv(K.OUT / f"reclass_summary_{PREC}.csv", index=False)
TS = K.rcsv(K.A3T / "a3_reclass_participant_summary.csv")
mm = S.merge(TS, on=["sample", "group"], suffixes=("", "_A3"))
num = [c for c in S.columns if c not in ("sample", "group") and c + "_A3" in mm]
diffs = {c: float(np.nanmax(np.abs(mm[c] - mm[c + "_A3"]))) for c in num}
rep["summary_max_abs_diff"] = max(diffs.values()); rep["summary_worst"] = max(diffs, key=diffs.get)
rep["summary_sd_ddof_check"] = {c: diffs[c] for c in diffs if c.endswith("_sd") and diffs[c] > 1e-9}

# group tests on the primary sample
g = cov.group.values[prim]; Z = cov.loc[prim, K.COVS].values.astype(float)
tests = []
for k in Q:
    if k in ("pp_length_missing",):
        continue
    y = K.adjust_cols(Q[k][prim][:, None], g, Z)[:, 0]
    res = [(f"{a}-{b}", K.cliff(y[g == a], y[g == b]), K.brunner_munzel_p(y[g == a], y[g == b])) for a, b in K.CONTRASTS]
    qv = K.bh([r_[2] for r_ in res])
    for (c, d, p), qq in zip(res, qv):
        tests.append(dict(quantity=k, contrast=c, delta=d, p=p, q=qq))
for k in ALT:
    y = K.adjust_cols(ALT[k][prim][:, None], g, Z)[:, 0]
    res = [(f"{a}-{b}", K.cliff(y[g == a], y[g == b]), K.brunner_munzel_p(y[g == a], y[g == b])) for a, b in K.CONTRASTS]
    qv = K.bh([r_[2] for r_ in res])
    for (c, d, p), qq in zip(res, qv):
        tests.append(dict(quantity=k + " [defined-only variant]", contrast=c, delta=d, p=p, q=qq))
    for gname in ("all", "CN", "MCI", "AD"):
        mm_ = prim & ((cov.group.values == gname) | (gname == "all"))
        rep.setdefault("alt_variant_means", {})[f"{k} {gname}"] = float(np.nanmean(ALT[k][mm_]))
T = pd.DataFrame(tests); T.to_csv(K.OUT / f"reclass_group_tests_{PREC}.csv", index=False)
TG = K.rcsv(K.A3T / "a3_reclass_group_tests.csv")
mt = T[~T.quantity.str.contains("variant")].merge(TG, on=["quantity", "contrast"], suffixes=("", "_A3"), how="outer", indicator=True)
b = mt[mt._merge == "both"]
rep["group_tests"] = dict(rows_matched=int(len(b)), only_one_side=int((mt._merge != "both").sum()),
                          max_abs_diff_delta=float(np.nanmax(np.abs(b.delta - b.delta_A3))),
                          max_rel_diff_p=float(np.nanmax(np.abs(b.p - b.p_A3) / b.p_A3)),
                          max_rel_diff_q=float(np.nanmax(np.abs(b.q - b.q_A3) / b.q_A3)),
                          q_below_005_disagree=int(((b.q < 0.05) != (b.q_A3 < 0.05)).sum()))
# RR5 outcomes
read_pp = ["mni_short_pp_long", "mni_long_pp_short", "jaccard_sr_mni_pp", "jaccard_lr_mni_pp"]
rep["RR5_PP"] = [f"{r.quantity} {r.contrast} delta {r.delta:+.3f} q {r.q:.2g}" for r in T.itertuples() if r.quantity in read_pp and r.q < 0.05]
rep["RR5_CTRL"] = [f"{r.quantity} {r.contrast} delta {r.delta:+.3f} q {r.q:.2g}" for r in T.itertuples() if r.quantity == "ctrl_no_length_share" and r.q < 0.05]

# cross-tables (participant x present edge), primary sample
ct = []
names = {1: "SR", 2: "MR", 3: "LR", 0: "no length"}
for gname in ("all", "CN", "MCI", "AD"):
    m = prim & ((cov.group.values == gname) | (gname == "all"))
    for rn, cn_, A_, B_ in (("MNI", "PP", cM, cP), ("MNI", "CTRL", cM, cC), ("PP", "CTRL", cP, cC)):
        a, bb = A_[m][pres[m]], B_[m][pres[m]]
        for i in (1, 2, 3):
            for j in (0, 1, 2, 3):
                n = int(((a == i) & (bb == j)).sum())
                if n:
                    ct.append(dict(group=gname, rows=rn, columns=cn_, row_class=names[i], column_class=names[j], participant_edges=n))
CTb = pd.DataFrame(ct)
TC = K.rcsv(K.A3T / "a3_reclass_crosstab.csv")
mc = CTb.merge(TC, on=["group", "rows", "columns", "row_class", "column_class"], how="outer", suffixes=("", "_A3"), indicator=True)
rep["crosstab"] = dict(cells_matched=int((mc._merge == "both").sum()), only_mine=int((mc._merge == "left_only").sum()),
                       only_A3=int((mc._merge == "right_only").sum()),
                       counts_equal=bool((mc[mc._merge == "both"].participant_edges == mc[mc._merge == "both"].participant_edges_A3).all()))
if rep["crosstab"]["only_A3"]:
    rep["crosstab"]["A3_only_cells"] = mc[mc._merge == "right_only"][["group", "rows", "columns", "row_class", "column_class"]].astype(str).agg(" ".join, axis=1).tolist()[:12]

# share of present participant-edges of the primary sample without a CTRL length
rep["ctrl_no_length_share_of_participant_edges_primary"] = float((pres[prim] & ~hasC[prim]).sum() / pres[prim].sum())

# weak-edge sensitivity of the fixed ruler (controls with >= 5 streamlines)
tree_master = pd.read_csv(K.RUN["CTRL"] / "scratch_tree/00_master/master_cohort.csv", usecols=["subject_id", "group"]).set_index("subject_id")
cnt = np.isin(sids, tree_master.index) & (tree_master.group.reindex(sids).values == "CN")
v = np.where(pres[cnt] & np.isfinite(ruler5)[None, :], ruler5[None, :], np.nan).ravel(); v = v[np.isfinite(v)]
q5 = np.percentile(v, [25, 75])
both = np.isfinite(ruler) & np.isfinite(ruler5) & E["keep154"]
c1 = np.where(ruler <= q["CTRL"][0], 1, np.where(ruler > q["CTRL"][1], 3, 2)); c5 = np.where(ruler5 <= q5[0], 1, np.where(ruler5 > q5[1], 3, 2))
d1 = np.isfinite(ruler) & E["keep154"]; d5 = np.isfinite(ruler5) & E["keep154"]
def jset(a, b):
    return float((a & b).sum() / (a | b).sum())
rep["mincount5"] = dict(defined=int(d5.sum()), defined_in_both=int(both.sum()), q1q3=list(q5),
                        class_changes=int((c1[both] != c5[both]).sum()),
                        jaccard_sr_on_edges_defined_in_both=jset((c1 == 1) & both, (c5 == 1) & both),
                        jaccard_lr_on_edges_defined_in_both=jset((c1 == 3) & both, (c5 == 3) & both),
                        jaccard_sr_all_defined=jset((c1 == 1) & d1, (c5 == 1) & d5),
                        jaccard_lr_all_defined=jset((c1 == 3) & d1, (c5 == 3) & d5),
                        median_abs_length_change=float(np.median(np.abs(ruler[both] - ruler5[both]))))
rep["A3_ruler_coverage"] = K.json.load(open(K.A3T / "a3_ruler_coverage.json"))
K.dump(rep, f"reclass_check_{PREC}.json")
print(K.json.dumps(rep, indent=1, default=float))
