"""A3: ruler-consistent AAL3 re-analysis - result tables for the MNI ruler (the paper's) and the two streamline rulers.

  a3_analysis.py rehearsal | real          -> <act10m_r2>/iteration6/A3/tables_<mode>/ (new folder)

Rulers (SPEC_A3): MNI = the labels-at-scan run of act10m_r2 (centre distance, the paper); PP = each participant's own mean
streamline length (root act10m_r2_it6_pp[_reh]); CTRL = the per-edge median streamline length of the controls at the scan
(root act10m_r2_it6_ctrl[_reh]). Rehearsal: the two streamline roots on permuted labels, compared with the MNI run (real labels),
for the plumbing only. Real: refuses unless SPEC_A3 is frozen.

Tables:
  a3_short_long.csv     Table 3's statistic (Phase 2 P2, quartiles of each ruler) and the exception-edge rows (Phase 1 C2), 95%
                        interval and its category, 90% interval and equivalence bound (A4's rules)
  a3_slopes.csv         rank-based slope per doubling (I_delta) and mixed-model interaction, P2, whole brain and limbic; BH q
                        over the 12 tests of a region; 90% interval and bound
  a3_slopes_compare.csv per region: cells with permutation p < 0.05 (sign), surviving BH, against MNI
  a3_core.csv           core size, overlap with MNI's core (Jaccard, Dice), length mix; coverage (Phase 1 C2: delta, p, q;
                        held-out CN core; + density and total weight)
  a3_core_overlap.csv   pairwise Jaccard / Dice of the three cores
  a3_reclass_participant_summary.csv, a3_reclass_group_tests.csv, a3_reclass_crosstab.csv, a3_ruler_coverage.json
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from scipy.stats import rankdata

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parent / "A4"))
import it6_common as C  # noqa: E402
import tost_lib as TL  # noqa: E402

CONTRASTS = [("CN", "MCI"), ("CN", "AD"), ("MCI", "AD")]
CT = [f"{a}-{b}" for a, b in CONTRASTS]
COVS = ["age", "female", "education"]
N154 = 154
QUART = "Quartiles (published)"
MIN_COUNT = 5


def bh(p):
    p = np.asarray(p, float); q = np.full_like(p, np.nan); ok = np.isfinite(p)
    if ok.sum():
        pv = p[ok]; o = np.argsort(pv); n = len(pv)
        r = pv[o] * n / np.arange(1, n + 1); r = np.minimum.accumulate(r[::-1])[::-1]
        out = np.empty(n); out[o] = np.minimum(r, 1); q[ok] = out
    return q


def cliff(a, b):
    a = a[np.isfinite(a)]; b = b[np.isfinite(b)]
    if len(a) < 3 or len(b) < 3:
        return np.nan
    r = rankdata(np.concatenate([a, b])); u = r[:len(a)].sum() - len(a) * (len(a) + 1) / 2
    return 2 * u / (len(a) * len(b)) - 1


def bm(a, b):
    a = a[np.isfinite(a)]; b = b[np.isfinite(b)]
    if len(a) < 3 or len(b) < 3:
        return np.nan
    with np.errstate(all="ignore"):
        p = stats.brunnermunzel(a, b).pvalue
    return float(p) if np.isfinite(p) else np.nan


def adjust(y, g, Z):
    """Phase 1's adjustment: value ~ group + covariates, the covariate part subtracted."""
    ok = np.isfinite(y) & np.isfinite(Z).all(1); out = np.full_like(y, np.nan)
    Zc = Z - np.nanmean(Z[ok], 0); G = pd.get_dummies(pd.Series(g), drop_first=True).values.astype(float)
    D = np.column_stack([np.ones(ok.sum()), G[ok], Zc[ok]]); beta = np.linalg.lstsq(D, y[ok], rcond=None)[0]
    out[ok] = y[ok] - Zc[ok] @ beta[1 + G.shape[1]:]
    return out


# ------------------------------------------------------------------------------------------------ runs
def runs(mode: str) -> dict:
    sfx = "_reh" if mode == "rehearsal" else ""
    R = {"MNI": dict(run=C.SCAN, draws_p2=C.OUT["A4"] / "recompute_run/phase2/results/draws_uniform_v3_P2.npz",
                     draws_p1=C.OUT["A4"] / "recompute_run/phase1/draws_C2.npz")}
    for k, name in (("PP", f"act10m_r2_it6_pp{sfx}"), ("CTRL", f"act10m_r2_it6_ctrl{sfx}")):
        run = C.CHAINS / name / "phase1to5_dxscan/scan"
        R[k] = dict(run=run, root=name, draws_p2=run / "phase2/results/draws_uniform_v3_P2.npz", draws_p1=run / "phase1/draws_C2.npz")
    for k, v in R.items():
        th = pd.read_csv(v["run"] / "scratch_tree/17_edr_exceptions/edr_exception_thresholds.csv").iloc[0]
        v["short_max"], v["long_min"] = float(th.short_max_mm), float(th.long_min_mm)
        v["n_cn_thresholds"] = str(th.source_group)
    return R


def short_long(R) -> pd.DataFrame:
    rows = []
    for k, v in R.items():
        Q = pd.read_csv(v["run"] / "phase2/results/cutoffs_uniform_v3_P2.csv", float_precision="round_trip")
        Q = Q[Q.scheme == QUART]
        D2 = TL.load_draws(v["draws_p2"]) if v["draws_p2"].is_file() else None
        for r in Q.itertuples():
            base = TL.row(D2[f"C|{QUART}|{r.contrast}|diff"], r.diff, r.lo, r.hi) if D2 else dict(estimate=r.diff, lo95=r.lo, hi95=r.hi)
            rows.append(dict(ruler=k, edges="all", source="Phase 2 P2", contrast=r.contrast, short_max_mm=r.short_max_mm, long_min_mm=r.long_min_mm,
                             n_cells=r.n_cells, sr_mean=r.sr_mean, lr_mean=r.lr_mean, sr_gt_lr=r.sr_gt_lr, **base, category95=TL.category(r.lo, r.hi)))
        S = pd.read_csv(v["run"] / "phase1/runs/sr_lr_summary_C2.csv", float_precision="round_trip")   # the engine's own file (exact)
        S = S[S.condition.str.startswith("C2 ") & (S.kind == "EX")]
        D1 = TL.load_draws(v["draws_p1"]) if v["draws_p1"].is_file() else None
        for r in S.itertuples():
            kk = f"{r.condition}|EX|{r.contrast}|diff"
            base = TL.row(D1[kk], r.diff, r.ci_lo, r.ci_hi) if D1 else dict(estimate=r.diff, lo95=r.ci_lo, hi95=r.ci_hi)
            rows.append(dict(ruler=k, edges="exception", source="Phase 1 C2", contrast=r.contrast, short_max_mm=v["short_max"], long_min_mm=v["long_min"],
                             n_cells=r.n_cells, sr_mean=r.sr_mean, lr_mean=r.lr_mean, sr_gt_lr=r.sr_gt_lr, n_first=r.n_first, n_second=r.n_second,
                             **base, category95=TL.category(r.ci_lo, r.ci_hi)))
    df = pd.DataFrame(rows)
    mni = df[df.ruler == "MNI"].set_index(["edges", "contrast"]).category95
    df["same_category_as_MNI"] = [c == mni.get((e, ct)) for e, ct, c in zip(df.edges, df.contrast, df.category95)]
    return df


def slopes(R):
    rows = []
    for k, v in R.items():
        I = pd.read_csv(v["run"] / "phase2/results/interaction_uniform_v3_P2.csv", float_precision="round_trip")
        D2 = TL.load_draws(v["draws_p2"]) if v["draws_p2"].is_file() else None
        notes = json.loads((v["run"] / "phase2/results/notes_uniform_v3_P2.json").read_text())
        for reg, g in I.groupby("region", sort=False):
            qd, ql = bh(g.I_delta_p.values), bh(g.lmm_p.values)
            for r, q1, q2 in zip(g.itertuples(), qd, ql):
                key = f"B|{r.region}|{r.measure}|{r.contrast}|I_delta"
                ex = TL.row(D2[key], r.I_delta, r.I_delta_lo, r.I_delta_hi, nan_aware=True) if D2 else {}
                rows.append(dict(ruler=k, region=reg, measure=r.measure, contrast=r.contrast, I_delta=r.I_delta, I_delta_lo95=r.I_delta_lo,
                                 I_delta_hi95=r.I_delta_hi, I_delta_p=r.I_delta_p, I_delta_q=q1, I=r.I, I_lo95=r.lo, I_hi95=r.hi, I_p=r.p_perm,
                                 lmm_coef=r.lmm_coef, lmm_p=r.lmm_p, lmm_q=q2, n_first=r.n_first, n_second=r.n_second,
                                 I_delta_lo90=ex.get("lo90"), I_delta_hi90=ex.get("hi90"), I_delta_bound=ex.get("bound"),
                                 I_delta_reproduced_95=ex.get("reproduced_95"),
                                 bin_edges_mm=" ".join(f"{x:.1f}" for x in notes["bins_mm"][1:-1])))
    df = pd.DataFrame(rows)
    comp = []
    for reg in df.region.unique():
        def cells(k, col_p, col_q, col_e):
            d = df[(df.ruler == k) & (df.region == reg)]
            sig = {f"{r.measure} {r.contrast} ({'+' if getattr(r, col_e) > 0 else '-'})" for r in d.itertuples() if getattr(r, col_p) < 0.05}
            bhs = {f"{r.measure} {r.contrast} ({'+' if getattr(r, col_e) > 0 else '-'})" for r in d.itertuples() if getattr(r, col_q) < 0.05}
            return sig, bhs
        for test, cp, cq, ce in (("slope I_delta (permutation)", "I_delta_p", "I_delta_q", "I_delta"), ("mixed model (reference)", "lmm_p", "lmm_q", "lmm_coef")):
            m_sig, m_bh = cells("MNI", cp, cq, ce)
            for k in df.ruler.unique():
                s, b = cells(k, cp, cq, ce)
                comp.append(dict(region=reg, test=test, ruler=k, cells_p_below_005=len(s), cells_q_below_005=len(b),
                                 cells=", ".join(sorted(s)), survive_bh=", ".join(sorted(b)),
                                 same_cells_as_MNI=s == m_sig, same_bh_cells_as_MNI=b == m_bh,
                                 gained=", ".join(sorted(s - m_sig)), lost=", ".join(sorted(m_sig - s))))
    return df, pd.DataFrame(comp)


def edge_set(f: Path) -> set:
    c = pd.read_csv(f)
    return {(min(a, b), max(a, b)) for a, b in zip(c.i, c.j)}


def core(R):
    rows, sets = [], {}
    for k, v in R.items():
        f = v["run"] / "phase3/results/core_edges_uniform_v3.csv"
        sets[k] = edge_set(f)
        ce = pd.read_csv(f)
        eff = pd.read_csv(v["run"] / "phase1/effects_long.csv")
        B = pd.read_csv(v["run"] / "phase3/results/B_controls_only_split_uniform_v3.csv")
        F = pd.read_csv(v["run"] / "phase3/results/F_connectivity_adjusted_uniform_v3.csv")
        med = ce.median_length_mm.values
        for ct in CT:
            e2 = eff[(eff.feature == "COV|core|coverage") & eff.condition.str.startswith("C2 ") & (eff.contrast == ct)].iloc[0]
            e0 = eff[(eff.feature == "COV|core|coverage") & eff.condition.str.startswith("C0 ") & (eff.contrast == ct)].iloc[0]
            b = B[(B.condition == "P2") & (B.contrast == ct)].iloc[0]
            fa = F[(F.condition == "P2") & (F.adjustment == "+ edge density + total weight") & (F.contrast == ct)].iloc[0]
            rows.append(dict(ruler=k, contrast=ct, core_size=len(sets[k]),
                             core_sr=int((med <= v["short_max"]).sum()), core_mr=int(((med > v["short_max"]) & (med <= v["long_min"])).sum()),
                             core_lr=int((med > v["long_min"]).sum()),
                             C2_delta=e2.delta, C2_p=e2.p, C2_q=e2.q, C2_n=f"{int(e2.n_first)}/{int(e2.n_second)}",
                             C0_delta=e0.delta, C0_q=e0.q, heldout_cn_delta_median=b.delta_median, heldout_cn_lo=b.delta_lo,
                             heldout_cn_hi=b.delta_hi, heldout_share_p_below_005=b.share_p_below_05,
                             adj_density_weight_delta=fa.delta, adj_density_weight_p=fa.p))
    df = pd.DataFrame(rows)
    m = df[df.ruler == "MNI"].set_index("contrast")
    df["C2_q_below_005"] = df.C2_q < 0.05
    # RR4: the same contrasts at q < 0.05 as MNI, and for those the same sign of delta (a non-significant sign is not read)
    df["same_as_MNI_rr4"] = [((q < 0.05) == (m.loc[ct, "C2_q"] < 0.05)) and (q >= 0.05 or np.sign(d) == np.sign(m.loc[ct, "C2_delta"]))
                             for ct, q, d in zip(df.contrast, df.C2_q, df.C2_delta)]
    ov = []
    keys = list(sets)
    for i, a in enumerate(keys):
        for b in keys[i + 1:]:
            inter = len(sets[a] & sets[b])
            ov.append(dict(core_a=a, core_b=b, size_a=len(sets[a]), size_b=len(sets[b]), shared=inter,
                           jaccard=inter / len(sets[a] | sets[b]), dice=2 * inter / (len(sets[a]) + len(sets[b]))))
    # core edges by the MNI classes, for every core (one yardstick)
    mni_len = mni_edge_lengths()
    mix = []
    for k, s in sets.items():
        L = np.array([mni_len[(i, j)] for i, j in s])
        mix.append(dict(core=k, size=len(s), mni_sr=int((L <= R["MNI"]["short_max"]).sum()),
                        mni_mr=int(((L > R["MNI"]["short_max"]) & (L <= R["MNI"]["long_min"])).sum()), mni_lr=int((L > R["MNI"]["long_min"]).sum())))
    return df, pd.DataFrame(ov), pd.DataFrame(mix)


_MNI = {}


def mni_edge_lengths() -> dict:
    if not _MNI:
        v = np.load(C.CH / "connectomes/ruler_mni_distance.npz")["value"]
        iu = np.triu_indices(166, 1)
        for e, (i, j) in enumerate(zip(iu[0] + 1, iu[1] + 1)):
            _MNI[(int(i), int(j))] = float(v[e])
    return _MNI


# ------------------------------------------------------------------------------------------------ reclassification
def load_edges(run: Path):
    z = np.load(run / "phase2/edges_uniform_v3.npz", allow_pickle=True)
    return dict(sid=z["sid"].astype(str), i=z["i"], j=z["j"], len=z["len"].astype(float), fd=z["fd"].astype(float), count=z["count"].astype(float))


def classes(L, smax, lmin):
    out = np.zeros(L.shape, np.int8)                        # 0 = no length, 1 SR, 2 MR, 3 LR
    ok = np.isfinite(L) & (L > 0)
    out[ok & (L <= smax)] = 1; out[ok & (L > smax) & (L <= lmin)] = 2; out[ok & (L > lmin)] = 3
    return out


def jaccard_rows(A, B):
    inter = (A & B).sum(1); uni = (A | B).sum(1)
    return np.where(uni > 0, inter / np.maximum(uni, 1), np.nan)


def reclassification(R, outdir: Path):
    E = {k: load_edges(v["run"]) for k, v in R.items()}
    sid = E["MNI"]["sid"]
    for k in E:
        if not (E[k]["sid"] == sid).all() or not (E[k]["i"] == E["MNI"]["i"]).all():
            raise SystemExit(f"{k}: participants or edges differ in order from the MNI run")
    in154 = (E["MNI"]["i"] < N154) & (E["MNI"]["j"] < N154)
    cov = pd.read_csv(R["PP"]["run"] / "phase1/covariates.csv").set_index("subject_id").reindex(sid)
    qc = pd.read_csv(R["PP"]["run"] / "phase1/qc.csv", index_col=0).reindex(sid)
    lab = cov.group.isin(["CN", "MCI", "AD"]).values
    prim = (cov.phase == "ADNI-3").values & (qc.qc_fail == 0).values & lab
    pooled = (qc.in_cohort == 1).values & lab
    fd = E["MNI"]["fd"][:, in154]; cnt = E["MNI"]["count"][:, in154]
    present = np.isfinite(fd) & np.isfinite(E["MNI"]["len"][:, in154])
    Lm, Lp, Lc = (E[k]["len"][:, in154] for k in ("MNI", "PP", "CTRL"))
    cm = classes(np.where(present, Lm, np.nan), R["MNI"]["short_max"], R["MNI"]["long_min"])
    cp = classes(np.where(present, Lp, np.nan), R["PP"]["short_max"], R["PP"]["long_min"])
    cc = classes(np.where(present, Lc, np.nan), R["CTRL"]["short_max"], R["CTRL"]["long_min"])
    mni_long = R["MNI"]["long_min"]; mni_short = R["MNI"]["short_max"]
    per = pd.DataFrame(index=sid)
    per["n_present"] = present.sum(1)
    per["pp_length_missing"] = (present & ~(np.isfinite(Lp) & (Lp > 0))).sum(1)
    per["ctrl_no_length_share"] = (present & (cc == 0)).sum(1) / np.maximum(present.sum(1), 1)
    sr = cm == 1; lr = cm == 3
    with np.errstate(all="ignore"):
        per["mni_short_pp_over_mni_long_boundary"] = (sr & (Lp > mni_long)).sum(1) / sr.sum(1)
        per["mni_short_pp_long"] = (sr & (cp == 3)).sum(1) / sr.sum(1)
        per["mni_short_ctrl_over_mni_long_boundary"] = (sr & (Lc > mni_long)).sum(1) / sr.sum(1)
        per["mni_short_ctrl_long"] = (sr & (cc == 3)).sum(1) / sr.sum(1)
        per["mni_long_pp_short"] = (lr & (cp == 1)).sum(1) / lr.sum(1)
        per["mni_long_pp_under_mni_short_boundary"] = (lr & (Lp <= mni_short) & (Lp > 0)).sum(1) / lr.sum(1)
        per["mni_long_ctrl_short"] = (lr & (cc == 1)).sum(1) / lr.sum(1)
        per["same_class_mni_pp"] = ((cm == cp) & (cm > 0)).sum(1) / present.sum(1)
        per["same_class_mni_ctrl"] = ((cm == cc) & (cc > 0)).sum(1) / (present & (cc > 0)).sum(1)
        per["same_class_pp_ctrl"] = ((cp == cc) & (cc > 0)).sum(1) / (present & (cc > 0)).sum(1)
        # sensitivity: only edges carrying >= MIN_COUNT streamlines in this participant
        k5 = present & (cnt >= MIN_COUNT); sr5 = sr & k5
        per["mincount_mni_short_pp_long"] = (sr5 & (cp == 3)).sum(1) / sr5.sum(1)
        per["mincount_mni_short_pp_over_mni_long_boundary"] = (sr5 & (Lp > mni_long)).sum(1) / sr5.sum(1)
    for a, b in (("mni", "pp"), ("mni", "ctrl"), ("pp", "ctrl")):
        A_, B_ = {"mni": cm, "pp": cp, "ctrl": cc}[a], {"mni": cm, "pp": cp, "ctrl": cc}[b]
        per[f"jaccard_sr_{a}_{b}"] = jaccard_rows(A_ == 1, B_ == 1)
        per[f"jaccard_lr_{a}_{b}"] = jaccard_rows(A_ == 3, B_ == 3)
    per["group"] = cov.group.values; per["primary"] = prim; per["pooled"] = pooled
    per.to_csv(outdir / "a3_reclass_participant.csv")                   # participant identifiers: stays on the server
    qty = [c for c in per.columns if c not in ("group", "primary", "pooled", "n_present", "pp_length_missing")]
    summ = []
    for sample, mask in (("primary", prim), ("pooled", pooled)):
        for grp in ["all", "CN", "MCI", "AD"]:
            m = mask & ((per.group == grp).values if grp != "all" else True)
            d = per[m]
            rec = dict(sample=sample, group=grp, n=int(m.sum()), present_edges_median=float(d.n_present.median()),
                       participant_edges=int(d.n_present.sum()))
            for c in qty + ["n_present"]:
                rec[f"{c}_mean"] = float(d[c].mean()); rec[f"{c}_sd"] = float(d[c].std()); rec[f"{c}_median"] = float(d[c].median())
            summ.append(rec)
    summ = pd.DataFrame(summ)
    # group tests, primary sample, C2 adjustment; BH over the three contrasts of each quantity
    tests = []
    d = per[prim]; cv = cov[prim]; g = d.group.values; Z = cv[COVS].values.astype(float)
    for c in qty + ["n_present"]:
        ya = adjust(d[c].values.astype(float), g, Z)
        res = [(f"{a}-{b}", cliff(ya[g == a], ya[g == b]), bm(ya[g == a], ya[g == b])) for a, b in CONTRASTS]
        q = bh([r[2] for r in res])
        for (ct, dl, p), qq in zip(res, q):
            tests.append(dict(quantity=c, contrast=ct, delta=dl, p=p, q=qq))
    tests = pd.DataFrame(tests)
    # participant x present-edge cross-tables by group (primary sample): MNI x PP, MNI x CTRL, PP x CTRL
    names = {0: "no length", 1: "SR", 2: "MR", 3: "LR"}
    xt = []
    for grp in ["all", "CN", "MCI", "AD"]:
        m = prim & ((per.group == grp).values if grp != "all" else True)
        for a, b, A_, B_ in (("MNI", "PP", cm, cp), ("MNI", "CTRL", cm, cc), ("PP", "CTRL", cp, cc)):
            P = present[m]; x = A_[m][P]; y = B_[m][P]
            tab = pd.crosstab(pd.Series(x).map(names), pd.Series(y).map(names))
            for ra in tab.index:
                for cb in tab.columns:
                    xt.append(dict(group=grp, rows=a, columns=b, row_class=ra, column_class=cb, participant_edges=int(tab.loc[ra, cb])))
    xt = pd.DataFrame(xt)
    # the streamline ruler of the controls: edges without a length; the sensitivity ruler (>= MIN_COUNT streamlines)
    rc = {}
    if "act10m_r2_it6_ctrl" in R["CTRL"]["root"]:
        main_f = C.RULER_FILE[R["CTRL"]["root"]]
        sens_f = main_f.with_name(main_f.stem + f"_mincount{MIN_COUNT}.npz")
        iu = np.triu_indices(166, 1); s154 = (iu[0] < N154) & (iu[1] < N154)
        v0 = np.load(main_f)["value"][s154]; v1 = np.load(sens_f)["value"][s154]
        both = np.isfinite(v0) & np.isfinite(v1)
        cnmask = (cov.group == "CN").values & (qc.in_cohort == 1).values            # stage 17's pooled controls
        def q13(v):
            vals = np.where(present[cnmask], v[None, :], np.nan); vals = vals[np.isfinite(vals) & (vals > 0)]
            return np.percentile(vals, [25, 75])
        t0, t1 = q13(v0), q13(v1)
        c0 = classes(v0, *t0); c1 = classes(v1, *t1)
        rc = dict(ruler=str(main_f), n_reference_controls=int(json.loads(main_f.with_suffix(".json").read_text())["n_controls"]),
                  edges_154=int(s154.sum()), defined=int(np.isfinite(v0).sum()), without_length=int((~np.isfinite(v0)).sum()),
                  thresholds_recomputed_here=[float(x) for x in t0], thresholds_chain=[R["CTRL"]["short_max"], R["CTRL"]["long_min"]],
                  share_of_present_participant_edges_without_length_primary=float((present[prim] & (cc[prim] == 0)).sum() / present[prim].sum()),
                  sensitivity=dict(min_count=MIN_COUNT, defined=int(np.isfinite(v1).sum()), defined_in_both=int(both.sum()),
                                   thresholds=[float(x) for x in t1], class_changes_among_both=int((c0[both] != c1[both]).sum()),
                                   jaccard_sr_edges=float(((c0 == 1) & (c1 == 1)).sum() / max(((c0 == 1) | (c1 == 1)).sum(), 1)),
                                   jaccard_lr_edges=float(((c0 == 3) & (c1 == 3)).sum() / max(((c0 == 3) | (c1 == 3)).sum(), 1)),
                                   median_abs_length_change_mm=float(np.median(np.abs(v0[both] - v1[both])))))
    return summ, tests, xt, rc


def main() -> int:
    mode = sys.argv[1] if len(sys.argv) > 1 else ""
    if mode not in ("rehearsal", "real"):
        raise SystemExit(__doc__)
    if mode == "real":
        C.gate("A3")
    out = C.OUT["A3"] / f"tables_{mode}"
    if out.exists():
        raise SystemExit(f"{out} exists (new folders only)")
    R = runs(mode)
    out.mkdir(parents=True)
    sl = short_long(R); sl.to_csv(out / "a3_short_long.csv", index=False)
    sp, spc = slopes(R); sp.to_csv(out / "a3_slopes.csv", index=False); spc.to_csv(out / "a3_slopes_compare.csv", index=False)
    co, ov, mix = core(R); co.to_csv(out / "a3_core.csv", index=False); ov.to_csv(out / "a3_core_overlap.csv", index=False)
    mix.to_csv(out / "a3_core_mni_classes.csv", index=False)
    summ, tests, xt, rc = reclassification(R, out)
    summ.to_csv(out / "a3_reclass_participant_summary.csv", index=False); tests.to_csv(out / "a3_reclass_group_tests.csv", index=False)
    xt.to_csv(out / "a3_reclass_crosstab.csv", index=False)
    (out / "a3_ruler_coverage.json").write_text(json.dumps(rc, indent=1) + "\n")
    q0 = pd.read_csv(C.SCAN / "phase1/qc.csv", index_col=0)[["qc_fail", "in_cohort"]]
    qc_same = {k: bool(pd.read_csv(v["run"] / "phase1/qc.csv", index_col=0)[["qc_fail", "in_cohort"]].reindex(q0.index).equals(q0)) for k, v in R.items()}
    nprim = {k: json.loads((v["run"] / "phase2/results/notes_uniform_v3_P2.json").read_text())["n"] for k, v in R.items()}
    meta = dict(mode=mode, qc_flags_equal_labels_at_scan_run=qc_same, n_primary_phase2=nprim,
                rulers={k: dict(run=str(v["run"]), short_max_mm=v["short_max"], long_min_mm=v["long_min"]) for k, v in R.items()},
                draws_available={k: [v["draws_p2"].is_file(), v["draws_p1"].is_file()] for k, v in R.items()},
                reproduced_95=dict(short_long=f"{int(sl.reproduced_95.eq(True).sum()) if 'reproduced_95' in sl else 0} of {len(sl)}",
                                   slopes=f"{int(sp.I_delta_reproduced_95.eq(True).sum())} of {len(sp)}"))
    (out / "a3_meta.json").write_text(json.dumps(meta, indent=1, default=str) + "\n")
    print(json.dumps(dict(out=str(out), tables=len(list(out.glob('*.csv'))), reproduced_95=meta["reproduced_95"])))
    return 0


if __name__ == "__main__":
    sys.exit(main())
