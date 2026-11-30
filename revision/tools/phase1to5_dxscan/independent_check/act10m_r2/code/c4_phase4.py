"""Independent check 4, Phase 4: out-of-sample R^2 gain of a model over another, own numpy ridge:
median imputation and standardisation inside each training fold, ridge with unpenalised intercept, penalty from 33
log-spaced values by exact leave-one-out error (hat matrix incl. the intercept), 5-fold CV repeated 20 times; gain =
mean paired R^2 difference over repeats; 95% interval from my own bootstrap (2,000, stratified) of the repeat-averaged
out-of-fold predictions. Folds: (a) sklearn StratifiedKFold(5, shuffle, random_state=r) = the engine's folds (pairing
check), (b) my own stratified random folds (seeded differently). Labels: group column of the run's p4_data.csv checked
against dx_at_scan.csv (scan runs). Aggregate output only."""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
from sklearn.model_selection import StratifiedKFold

CH = Path("/data/derivatives/recipe_v4/chains")
DXF = pd.read_csv("/data/derivatives/recipe_v4/cohort/dx_at_scan/dx_at_scan.csv").set_index("subject_id")
ALPHAS = np.logspace(-3, 5, 33)


def ridge_fit_predict(Xtr, ytr, Xte):
    med = np.nanmedian(Xtr, 0); keepc = np.isfinite(med)
    Xtr, Xte, med = Xtr[:, keepc], Xte[:, keepc], med[keepc]
    Xtr = np.where(np.isfinite(Xtr), Xtr, med); Xte = np.where(np.isfinite(Xte), Xte, med)
    mu, sd = Xtr.mean(0), Xtr.std(0); sd[sd == 0] = 1.0
    Xtr = (Xtr - mu) / sd; Xte = (Xte - mu) / sd
    ym = ytr.mean(); yc = ytr - ym; n = len(ytr)
    U, s, Vt = np.linalg.svd(Xtr, full_matrices=False)
    Uy = U.T @ yc; best = (np.inf, None)
    for a in ALPHAS:
        f = s ** 2 / (s ** 2 + a)
        fitted = U @ (f * Uy) + ym
        h = (U ** 2) @ f + 1.0 / n
        e = ((ytr - fitted) / (1 - h)) ** 2
        if e.mean() < best[0]:
            best = (e.mean(), a)
    a = best[1]
    coef = Vt.T @ ((s / (s ** 2 + a)) * Uy)
    return Xte @ coef + ym


def r2(y, p):
    return 1 - np.sum((y - p) ** 2) / np.sum((y - y.mean()) ** 2)


def my_folds(strata, seed):
    rng = np.random.default_rng(seed); fold = np.empty(len(strata), int)
    for g in np.unique(strata):
        idx = np.flatnonzero(strata == g); rng.shuffle(idx)
        fold[idx] = np.arange(len(idx)) % 5
    return [(np.flatnonzero(fold != k), np.flatnonzero(fold == k)) for k in range(5)]


def oof(X, y, splits_list):
    P = np.zeros((len(splits_list), len(y)))
    for r, splits in enumerate(splits_list):
        for tr, te in splits:
            P[r, te] = ridge_fit_predict(X[tr], y[tr], X[te])
    return P


def gain(run, sample, target, big, small, group=None, phc="it4", repeats=20):
    p4 = CH / run / ("phase4_phcfix" if phc == "fix" else "phase4")
    D = pd.read_csv(p4 / "p4_data.csv", index_col=0)
    chk = None
    if "dxscan" in run:
        mine = D.index.to_series().map(DXF.dx); mine = mine.where(mine.isin(["CN", "MCI", "AD"]), "(no diagnosis at the scan)")
        chk = bool((mine == D.group).all())
    D = D[D.group.isin(["CN", "MCI", "AD"])].copy()
    fam = pd.read_csv(p4 / "feature_families.csv", index_col=0).family
    F = list(fam.index[fam.isin(["F1", "F2", "F3", "F4"])])
    D["female"] = D.female.astype(float); D["dx_mci"] = (D.group == "MCI").astype(float); D["dx_ad"] = (D.group == "AD").astype(float)
    C, DX = ["age", "female", "education"], ["dx_mci", "dx_ad"]
    M = {"C": C, "C+F1-4": C + F, "C+Dx": C + DX, "C+Dx+F1-4": C + DX + F}
    d = D[D.phase == "ADNI-3"] if sample == "primary" else D
    if group:
        d = d[d.group == group]
    d = d[d[target].notna()]; y = d[target].values.astype(float)
    strata = d.group.values if group is None else (y > np.median(y)).astype(int).astype(str)
    out = dict(n=len(y), counts=d.group.value_counts().to_dict() if group is None else {group: len(y)}, labels_match_dx_file=chk)
    for tag, fl in (("engine_folds", [list(StratifiedKFold(5, shuffle=True, random_state=r).split(np.zeros(len(y)), strata)) for r in range(repeats)]),
                    ("own_folds", [my_folds(strata, 1000 + r) for r in range(repeats)])):
        Pa = oof(d[M[big]].values.astype(float), y, fl); Pb = oof(d[M[small]].values.astype(float), y, fl)
        diff = np.mean([r2(y, Pa[r]) - r2(y, Pb[r]) for r in range(repeats)])
        pa, pb = Pa.mean(0), Pb.mean(0); rng = np.random.default_rng(99)
        grp = [np.flatnonzero(strata == g) for g in np.unique(strata)]; bs = np.empty(2000)
        for b in range(2000):
            i = np.concatenate([rng.choice(gg, len(gg)) for gg in grp]); bs[b] = r2(y[i], pa[i]) - r2(y[i], pb[i])
        lo, hi = np.percentile(bs, [2.5, 97.5])
        out[tag] = dict(gain=round(float(diff), 4), ci=[round(float(lo), 4), round(float(hi), 4)],
                        decision="above zero" if lo > 0 else ("below zero" if hi < 0 else "includes zero"))
        if tag == "engine_folds":
            Z = np.load(p4 / "results/oof_predictions.npz", allow_pickle=True)
            key = f"{sample}|{target}|{group or 'all'}"
            out["max_abs_diff_vs_engine_oof"] = float(max(np.abs(Z[f"{key}|{big}"] - pa).max(), np.abs(Z[f"{key}|{small}"] - pb).max()))
    cmp = pd.read_csv(p4 / "results/comparisons.csv")
    row = cmp[(cmp["sample"] == sample) & (cmp.target == target) & (cmp.group == (group or "all")) & (cmp.model == big) & (cmp.versus == small)].iloc[0]
    out["engine"] = dict(gain=round(float(row["diff"]), 4), ci=[round(float(row.diff_lo), 4), round(float(row.diff_hi), 4)], n=int(row.n))
    return out


JOBS = [("act10m_r2", "primary", "adas13", "C+Dx+F1-4", "C+Dx", None, "it4"),               # iteration 4 (frozen)
        ("act10m_r2/phase1to5_dxscan/scan", "primary", "adas13", "C+Dx+F1-4", "C+Dx", None, "it4"),
        ("act10m_r2", "primary", "phc_mem", "C+Dx+F1-4", "C+Dx", None, "it4"),
        ("act10m_r2/phase1to5_dxscan/scan", "primary", "phc_mem", "C+Dx+F1-4", "C+Dx", None, "it4"),
        ("act10m_r2/phase1to5_dxscan/scan", "primary", "phc_mem", "C+Dx+F1-4", "C+Dx", None, "fix"),
        ("act10m_r2/phase1to5_dxscan/scan", "primary", "adas13", "C+F1-4", "C", None, "it4"),
        ("act10m_r2/phase1to5_dxscan/scan", "pooled", "cdrsb", "C+F1-4", "C", "AD", "it4")]
sel = [int(x) for x in sys.argv[1].split(",")] if len(sys.argv) > 1 else range(len(JOBS))
res = {}
for k in sel:
    j = JOBS[k]
    res[f"{k}: {j[0].replace('act10m_r2/phase1to5_dxscan/', '')} {j[1]} {j[2]} {j[3]} vs {j[4]} group={j[5]} phc={j[6]}"] = gain(*j)
print(json.dumps(res, indent=1))
