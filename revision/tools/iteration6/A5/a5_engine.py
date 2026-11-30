"""Iteration 6, analysis A5 - prediction fixes (rules: SPEC_A5.md and SPEC_A5.json in this folder).

    python -I a5_engine.py reproduce        Phase 4's engine as it ran (no ComBat, its permutation scheme), labels at the scan,
                                            primary sample: must reproduce <phase4>/results (models, comparisons, out-of-fold
                                            predictions) - the sanity check required before the run.
    python -I a5_engine.py check dev|run    neuroCombatFromTraining against neuroCombat fits on one fold (dev = shuffled labels).
    python -I a5_engine.py dev [P]          the whole A5 pipeline on shuffled labels (diagnosis and scores moved together as one
                                            block between participants), P permutations (default the spec's).
    python -I a5_engine.py run              the run on the real labels; refuses to start unless sha256(SPEC_A5.md) and
                                            sha256(SPEC_A5.json) equal the A5 line of ../FREEZE_it6.md.

What is computed (every rule, seed and count is read from SPEC_A5.json):
  - Phase 4's 13 ridge models and 15 comparisons (primary sample, 7 scores) and its within-diagnosis comparison, twice: as
    Phase 4 ran them ('raw': impute -> scale -> ridge, which must reproduce Phase 4) and with ComBat inside every training fold
    ('combat': training-median imputation of the connectome features -> neuroCombat on the training fold, batch = vendor,
    protected diagnosis (when it varies), sex, age, education -> neuroCombatFromTraining on the held-out fold -> scale -> ridge);
  - the vendor-indicator baseline (covariates + diagnosis + vendor dummies, with and without the connectome; raw features);
  - Extra Trees on the same folds (ComBat features; fixed hyperparameters);
  - paired bootstrap intervals on Phase 4's own resamples (its generator replayed, including the draws its permutation test
    took), and the corrected Freedman-Lane permutation test (vendor in the reduced model, residuals shuffled within vendor x
    diagnosis, the whole pipeline re-run in every fold of every permutation).
No participant identifiers are written to logs or summaries (the out-of-fold file keeps the row ids, as Phase 4's does).
"""
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
import json as _json
SPEC = _json.load(open(HERE / "SPEC_A5.json"))
for _k, _v in SPEC["environment"].items():          # numeric kernels and threads as in the scan run (set before numpy loads)
    os.environ[_k] = str(_v)

import hashlib, io, json, time, warnings, contextlib
import numpy as np, pandas as pd
from joblib import Parallel, delayed
from sklearn.ensemble import ExtraTreesClassifier, ExtraTreesRegressor
from sklearn.impute import SimpleImputer
from sklearn.linear_model import RidgeCV, RidgeClassifierCV
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from neuroCombat import neuroCombat, neuroCombatFromTraining

warnings.filterwarnings("ignore")                   # as Phase 4 (sklearn convergence / neuroCombat deprecation chatter)
MODE = sys.argv[1] if len(sys.argv) > 1 else ""
if MODE not in ("reproduce", "check", "dev", "run"):
    raise SystemExit(__doc__)
SPEC_MD, SPEC_JS, FREEZE = HERE / "SPEC_A5.md", HERE / "SPEC_A5.json", HERE.parent / "FREEZE_it6.md"


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest() if Path(p).is_file() else "(missing)"


def gate():
    rows = [l.split() for l in FREEZE.read_text().splitlines() if l.startswith("A5 ")]
    if len(rows) != 1 or len(rows[0]) < 4:
        raise SystemExit(f"REFUSED: {FREEZE} has no single 'A5 <UTC> <sha md> <sha json>' line")
    _, t, h_md, h_js = rows[0][:4]
    if (sha(SPEC_MD), sha(SPEC_JS)) != (h_md, h_js):
        raise SystemExit("REFUSED: SPEC_A5.md / SPEC_A5.json differ from the frozen sha256 in FREEZE_it6.md")
    return t


FROZEN_AT = gate() if MODE == "run" else None
IN, OUT = SPEC["inputs"], Path(SPEC["outputs"]["root"])
P4 = Path(IN["phase4_dir"])
CV, BT, PM, CB, ET = SPEC["cv"], SPEC["bootstrap"], SPEC["permutation"], SPEC["combat"], SPEC["extra_trees"]
K, REPEATS, BOOT = CV["folds"], CV["repeats"], BT["resamples"]
ALPHAS = np.logspace(*SPEC["ridge"]["alphas_logspace"])
NJOBS = int(SPEC["cpu"]["workers"])
TARGETS = SPEC["targets"]                           # name -> 'reg' | 'clf'
GROUPS = [None] + SPEC["within_groups"]

# ------------------------------------------------------------------------------------------------ data
D = pd.read_csv(P4 / "p4_data.csv", index_col=0)
D = D[D.group.isin(["CN", "MCI", "AD"])].copy()     # labelled rows (Phase 4: _G.labelled)
fam = pd.read_csv(P4 / "feature_families.csv", index_col=0).family
FAM = {k: list(fam.index[fam == k]) for k in ["F1", "F2", "F3", "F4"]}
PRIM = D.phase.isin(SPEC["sample"]["primary_phases"]).values
CLIN = ["group"] + [c for t in ["cdrsb", "cdr_global", "adas13", "phc_mem", "phc_exf", "mmse", "faq"] for c in (t, f"{t}_lag")] + ["cdr_impaired"]
LABELS = "real" if MODE in ("reproduce", "run") or (MODE == "check" and sys.argv[2:3] == ["run"]) else "shuffled"
if LABELS == "shuffled":                            # development: diagnosis and every score move together between participants
    idx = np.flatnonzero(PRIM)
    donor = np.random.default_rng(SPEC["dev"]["shuffle_seed"]).permutation(idx)
    cols = [D.columns.get_loc(c) for c in CLIN]
    D.iloc[idx, cols] = D.iloc[donor, cols].values
D["female"] = D.female.astype(float)
D["dx_mci"], D["dx_ad"] = (D.group == "MCI").astype(float), (D.group == "AD").astype(float)
VLEV, VREF = SPEC["vendor"]["levels"], SPEC["vendor"]["reference"]
if not set(D.vendor[PRIM]) <= set(VLEV):
    raise SystemExit(f"unexpected vendor levels {set(D.vendor[PRIM])}")
VD = [f"v_{v}" for v in VLEV if v != VREF]
for v in VLEV:
    if v != VREF:
        D[f"v_{v}"] = (D.vendor == v).astype(float)
C, DX = ["age", "female", "education"], ["dx_mci", "dx_ad"]
FF = lambda ks: [c for k in ks for c in FAM[k]]
FEAT = set(fam.index)
MODELS = {"C": C, "C+F1": C + FF(["F1"]), "C+F1-2": C + FF(["F1", "F2"]), "C+F1-3": C + FF(["F1", "F2", "F3"]),
          "C+F1-4": C + FF(["F1", "F2", "F3", "F4"]),
          "C+Dx": C + DX, "C+Dx+F1": C + DX + FF(["F1"]), "C+Dx+F1-2": C + DX + FF(["F1", "F2"]),
          "C+Dx+F1-3": C + DX + FF(["F1", "F2", "F3"]), "C+Dx+F1-4": C + DX + FF(["F1", "F2", "F3", "F4"]),
          "C+Dx+F2": C + DX + FF(["F2"]), "C+Dx+F3": C + DX + FF(["F3"]), "C+Dx+F4": C + DX + FF(["F4"]),
          "C+Dx+V": C + DX + VD, "C+Dx+V+F1-4": C + DX + VD + FF(["F1", "F2", "F3", "F4"])}
P4MODELS = list(MODELS)[:13]
COMPARE = [tuple(x) for x in SPEC["phase4"]["compare"]]
P4PERM = {tuple(k.split("|")): v for k, v in SPEC["phase4"]["permute_within_dx"].items()}   # Phase 4's permuted pairs
NEWCOMP = [tuple(x) for x in SPEC["new_comparisons"]]          # [model key, versus key]


def split(model):
    cols = MODELS[model]
    return [c for c in cols if c not in FEAT], [c for c in cols if c in FEAT]


def key(learn, model):
    """model key 'learner|pipeline|model': pipeline 'none' when the model has no connectome feature (raw = ComBat then)."""
    nonf, f = split(model)
    return f"{learn}|{'none' if not f else ('combat' if learn == 'et' else 'raw')}|{model}"


# ------------------------------------------------------------------------------------------------ learners
def learner(kind):
    est = RidgeCV(alphas=ALPHAS, gcv_mode="svd") if kind == "reg" else RidgeClassifierCV(alphas=ALPHAS, class_weight="balanced")
    return make_pipeline(SimpleImputer(strategy="median"), StandardScaler(), est)


def trees(kind, seed):
    kw = dict(n_estimators=ET["n_estimators"], min_samples_leaf=ET["min_samples_leaf"], max_features=ET["max_features"],
              bootstrap=ET["bootstrap"], n_jobs=1, random_state=seed)
    return ExtraTreesRegressor(**kw) if kind == "reg" else ExtraTreesClassifier(class_weight=ET["class_weight_clf"], **kw)


def score(kind, y, p):
    if kind == "clf": return roc_auc_score(y, p)
    return 1 - np.sum((y - p) ** 2) / np.sum((y - y.mean()) ** 2)


def harmonise(F_tr, F_te, m_tr, m_te):
    """training-median imputation, then ComBat fitted on the training fold and applied to the held-out fold.
    Returns harmonised (train, test) and the number of features left unharmonised (C3's usability rule fails in a batch)."""
    med = np.nanmedian(F_tr, 0)
    Ftr = np.where(np.isfinite(F_tr), F_tr, med); Fte = np.where(np.isfinite(F_te), F_te, med)
    b_tr, b_te = m_tr["vendor"], m_te["vendor"]
    usable = np.array([all(np.isfinite(F_tr[b_tr == b, j]).sum() >= CB["min_per_batch"] and
                           pd.Series(F_tr[b_tr == b, j]).std() > 0 for b in np.unique(b_tr)) for j in range(F_tr.shape[1])])
    cov = pd.DataFrame({"vendor": b_tr})
    cat = []
    if len(np.unique(m_tr["group"])) > 1:
        cov["group"] = m_tr["group"]; cat.append("group")
    for c in CB["protected_categorical_other"]:
        cov[c] = m_tr[c]; cat.append(c)
    for c in CB["protected_continuous"]:
        cov[c] = m_tr[c]
    with contextlib.redirect_stdout(io.StringIO()):
        fit = neuroCombat(dat=Ftr[:, usable].T, covars=cov, batch_col="vendor", categorical_cols=cat,
                          continuous_cols=list(CB["protected_continuous"]), eb=CB["eb"], parametric=CB["parametric"])
        te = neuroCombatFromTraining(dat=Fte[:, usable].T, batch=b_te, estimates=fit["estimates"])
    H_tr, H_te = Ftr.copy(), Fte.copy()
    H_tr[:, usable] = fit["data"].T; H_te[:, usable] = np.asarray(te["data"]).T
    if not (np.isfinite(H_tr).all() and np.isfinite(H_te).all()):
        raise RuntimeError("ComBat returned non-finite values")
    return H_tr, H_te, int((~usable).sum())


def fit_predict(kind, learn, pipe, Xn_tr, F_tr, y_tr, m_tr, Xn_te, F_te, m_te, seed):
    nh = 0
    if pipe == "combat" and F_tr.shape[1]:
        F_tr, F_te, nh = harmonise(F_tr, F_te, m_tr, m_te)
    X_tr, X_te = np.c_[Xn_tr, F_tr], np.c_[Xn_te, F_te]
    if learn == "ridge":
        m = learner(kind).fit(X_tr, y_tr)
        return (m.decision_function(X_te) if kind == "clf" else m.predict(X_te)), nh
    if pipe == "none":                               # Extra Trees without connectome features: same training-median imputation
        med = np.nanmedian(X_tr, 0); X_tr = np.where(np.isfinite(X_tr), X_tr, med); X_te = np.where(np.isfinite(X_te), X_te, med)
    m = trees(kind, seed).fit(X_tr, y_tr)
    return (m.predict_proba(X_te)[:, 1] if kind == "clf" else m.predict(X_te)), nh


# ------------------------------------------------------------------------------------------------ tasks
def folds(strata, repeats, seed0):
    return [list(StratifiedKFold(K, shuffle=True, random_state=seed0 + r).split(np.zeros(len(strata)), strata)) for r in range(repeats)]


def make_task(target, group):
    kind = TARGETS[target]
    d = D[PRIM]
    if group: d = d[d.group == group]
    d = d[d[target].notna()]
    y = d[target].values.astype(float)
    strata = (d.group.values if group is None else (y > np.median(y)).astype(int).astype(str)) if kind == "reg" else \
             (d.group.values + "|" + y.astype(int).astype(str) if group is None else y.astype(int).astype(str))
    cls, cnt = np.unique(strata, return_counts=True)
    if group and (len(d) < 30 or len(cls) < 2 or cnt.min() < K):
        return None
    meta = {"vendor": d.vendor.values.astype(str), "group": d.group.values.astype(str), **{c: d[c].values.astype(float) for c in C}}
    return dict(target=target, group=group or "all", kind=kind, y=y, strata=strata, meta=meta, ids=d.index.values,
                X={m: d[MODELS[m]].values.astype(float) for m in MODELS}, cols={m: MODELS[m] for m in MODELS},
                dx=d.group.values.astype(str), fl=folds(strata, REPEATS, CV["seed0"]))


def model_cols(T, model):
    nonf, f = split(model)
    cols = T["cols"][model]; X = T["X"][model]
    return X[:, [cols.index(c) for c in nonf]], X[:, [cols.index(c) for c in f]]


def sub(meta, idx):
    return {k: v[idx] for k, v in meta.items()}


def oof_job(T, mkey, repeats, F_override=None):
    """out-of-fold predictions of one model over the given repeats; F_override replaces the connectome block."""
    learn, pipe, model = mkey.split("|")
    Xn, F = model_cols(T, model)
    if F_override is not None: F = F_override
    P = np.full((len(repeats), len(T["y"])), np.nan); nh = 0
    for i, r in enumerate(repeats):
        for k, (tr, te) in enumerate(T["fl"][r]):
            seed = ET["seed_base"] + 100 * r + k
            P[i, te], h = fit_predict(T["kind"], learn, pipe, Xn[tr], F[tr], T["y"][tr], sub(T["meta"], tr),
                                      Xn[te], F[te], sub(T["meta"], te), seed)
            nh = max(nh, h)
    return P, nh


def perm_job(T, mkey, F_list, repeats):
    """mean score over the repeats for each connectome block in F_list (observed or permuted)."""
    out = []
    for Fp in F_list:
        P, _ = oof_job(T, mkey, repeats, F_override=Fp)
        out.append(np.mean([score(T["kind"], T["y"], p) for p in P]))
    return np.array(out)


def worker(job):
    """one unit of parallel work; the job carries only the data it needs."""
    if job[0] == "oof":
        _, T, mk, bl = job
        return oof_job(T, mk, bl)
    _, T, mk, Fi, Ffit, Fres, perms = job
    return perm_job(T, mk, [Fi] if perms is None else [Ffit + Fres[pp] for pp in perms], list(range(PM["repeats"])))


def slim(T, models):
    return dict(kind=T["kind"], y=T["y"], meta=T["meta"], fl=T["fl"], X={m: T["X"][m] for m in models}, cols={m: T["cols"][m] for m in models})


def decomposition(T, a, b, scheme):
    """Freedman-Lane split of the connectome block of `a` on the predictors of `b` (+ vendor dummies under the new scheme)."""
    Xb = T["X"][b]; Fb = model_cols(T, a)[1]
    Fi = np.where(np.isfinite(Fb), Fb, np.nanmedian(Fb, 0)); Xi = np.where(np.isfinite(Xb), Xb, np.nanmedian(Xb, 0))
    Z = np.c_[np.ones(len(T["y"])), Xi]
    if scheme == "new" and not any(v in T["cols"][b] for v in VD):
        Z = np.c_[Z, np.column_stack([(T["meta"]["vendor"] == v[2:]).astype(float) for v in VD])]
    fitted = Z @ np.linalg.lstsq(Z, Fi, rcond=None)[0]
    return Fi, fitted, Fi - fitted


# ------------------------------------------------------------------------------------------------ Phase 4's generator, replayed
def replay(T, on_boot=None, on_perm=None):
    """walk Phase 4's generator (seed 7 per task) in its order: bootstrap of each comparison, then - for the comparisons it
    permuted - the permutation draws (NPERM x one shuffle per stratum). Then the new comparisons, each a fresh draw."""
    rng = np.random.default_rng(BT["seed"]); y, strata = T["y"], T["strata"]
    groups = [np.flatnonzero(strata == g) for g in np.unique(strata)]
    comps = COMPARE if T["group"] == "all" else [("C+F1-4", "C")]
    for ci, (a, b) in enumerate(comps):
        I = [np.concatenate([rng.choice(g, len(g)) for g in groups]) for _ in range(BOOT)]
        if on_boot: on_boot(("p4", a, b), I)
        if (a, b) in P4PERM or T["group"] != "all":
            within = P4PERM.get((a, b), False)
            gidx = [np.flatnonzero(T["dx"] == g) for g in np.unique(T["dx"])] if within else [np.arange(len(y))]
            perms = []
            for _ in range(SPEC["phase4"]["nperm"]):
                perm = np.arange(len(y))
                for g in gidx: perm[g] = rng.permutation(g)
                perms.append(perm)
            if on_perm: on_perm((a, b), perms)
    if T["group"] == "all" and MODE != "reproduce":
        for mk, vk in NEWCOMP:
            I = [np.concatenate([rng.choice(g, len(g)) for g in groups]) for _ in range(BOOT)]
            if on_boot: on_boot(("new", mk, vk), I)


def boot_ci(kind, y, pa, pb, I):
    Iarr = np.asarray(I)
    if kind == "reg":
        Y, A, B_ = y[Iarr], pa[Iarr], pb[Iarr]
        sst = np.sum((Y - Y.mean(1, keepdims=True)) ** 2, 1)
        out = (1 - np.sum((Y - A) ** 2, 1) / sst) - (1 - np.sum((Y - B_) ** 2, 1) / sst)
    else:
        out = np.array([np.nan if len(np.unique(y[i])) < 2 else score(kind, y[i], pa[i]) - score(kind, y[i], pb[i]) for i in I])
    return np.nanpercentile(out, [2.5, 97.5])


def new_perms(T, tag, strat):
    """the corrected scheme's shuffles: within strata (vendor, or vendor x diagnosis), own generator per task and comparison."""
    ti = list(TARGETS).index(T["target"]) * 4 + ["all", "CN", "MCI", "AD"].index(T["group"])
    ss = np.random.SeedSequence([PM["seed"], ti, PM["comparison_ids"][tag]])
    rng = np.random.default_rng(ss)
    gidx = [np.flatnonzero(strat == s) for s in np.unique(strat)]
    perms = []
    for _ in range(PM["nperm"]):
        perm = np.arange(len(T["y"]))
        for g in gidx: perm[g] = rng.permutation(g)
        perms.append(perm)
    return perms


# ------------------------------------------------------------------------------------------------ ComBat check (one fold)
def combat_check(outdir):
    T = make_task(*SPEC["combat_check"]["task"])
    r, k = SPEC["combat_check"]["repeat"], SPEC["combat_check"]["fold"]
    tr, te = T["fl"][r][k]
    _, F = model_cols(T, SPEC["combat_check"]["model"])
    m = T["meta"]; med = np.nanmedian(F[tr], 0); Fi = np.where(np.isfinite(F), F, med)
    b = m["vendor"]; sd = Fi[tr].std(0, ddof=1)
    q = lambda c, idx: pd.DataFrame({"vendor": b[idx], "group": m["group"][idx], "female": m["female"][idx], "age": m["age"][idx],
                                     "education": m["education"][idx]})[c]
    res = {"task": SPEC["combat_check"]["task"], "repeat": r, "fold": k, "n_train": int(len(tr)), "n_test": int(len(te)),
           "n_features": int(F.shape[1]), "labels": LABELS}
    with contextlib.redirect_stdout(io.StringIO()):
        # (a) batch only: the test transform applied to the training rows must return neuroCombat's own output
        fa = neuroCombat(dat=Fi[tr].T, covars=q(["vendor"], tr), batch_col="vendor")
        ta = np.asarray(neuroCombatFromTraining(dat=Fi[tr].T, batch=b[tr], estimates=fa["estimates"])["data"])
        res["a_batch_only_max_abs_diff_over_sd"] = float(np.max(np.abs(ta - fa["data"]).T / sd))
        # (b) protected covariates: the difference must equal (covariate part - its training mean) x (1/sqrt(delta*) - 1)
        cc = ["vendor", "group", "female", "age", "education"]
        fb = neuroCombat(dat=Fi[tr].T, covars=q(cc, tr), batch_col="vendor", categorical_cols=["group", "female"], continuous_cols=["age", "education"])
        tb = np.asarray(neuroCombatFromTraining(dat=Fi[tr].T, batch=b[tr], estimates=fb["estimates"])["data"])
        e = fb["estimates"]; lev = np.array(e["batches"], dtype=str); wh = np.array([np.flatnonzero(lev == x)[0] for x in b[tr].astype(str)])
        mm = e["mod.mean"]; term = (mm - mm.mean(1, keepdims=True)) * (1 / np.sqrt(e["delta.star"][wh, :].T) - 1)
        res["b_identity_max_abs_residual_over_sd"] = float(np.max(np.abs(tb - fb["data"] - term).T / sd))
        rel = (np.abs(term).T / sd)
        res["b_term_abs_over_sd_median"], res["b_term_abs_over_sd_p99"], res["b_term_abs_over_sd_max"] = \
            float(np.median(rel)), float(np.percentile(rel, 99)), float(rel.max())
        res["delta_star_range"] = [float(e["delta.star"].min()), float(e["delta.star"].max())]
        # (c) held-out fold: transform from the training fit vs a neuroCombat fit on training + held-out rows together
        tc = np.asarray(neuroCombatFromTraining(dat=Fi[te].T, batch=b[te], estimates=fb["estimates"])["data"]).T
        allx = np.r_[tr, te]
        fc = neuroCombat(dat=Fi[allx].T, covars=q(cc, allx), batch_col="vendor", categorical_cols=["group", "female"],
                         continuous_cols=["age", "education"])["data"].T[len(tr):]
        rr = np.array([np.corrcoef(tc[:, j], fc[:, j])[0, 1] for j in range(F.shape[1])])
        dd = np.abs(tc - fc) / sd
        res["c_test_vs_full_fit_r_min"], res["c_test_vs_full_fit_r_median"] = float(np.nanmin(rr)), float(np.nanmedian(rr))
        res["c_test_vs_full_fit_abs_diff_over_sd_median"], res["c_test_vs_full_fit_abs_diff_over_sd_max"] = float(np.median(dd)), float(dd.max())
        raw = np.abs(Fi[te] - fc) / sd
        res["c_reference_unharmonised_vs_full_fit_abs_diff_over_sd_median"] = float(np.median(raw))
    tol = SPEC["combat_check"]["identity_tolerance_over_sd"]
    res["pass_a"] = res["a_batch_only_max_abs_diff_over_sd"] <= tol
    res["pass_b"] = res["b_identity_max_abs_residual_over_sd"] <= tol
    outdir.mkdir(parents=True, exist_ok=True)
    json.dump(res, open(outdir / "combat_check.json", "w"), indent=1)
    print(json.dumps(res, indent=1))
    if not (res["pass_a"] and res["pass_b"]):
        raise SystemExit("ComBat check FAILED: neuroCombatFromTraining is not the transform documented in the spec")
    return res


# ------------------------------------------------------------------------------------------------ main
def main():
    t0 = time.time()
    sub_ = {"reproduce": "reproduce", "dev": "dev_shuffled", "run": "run", "check": f"check_{(sys.argv[2:3] or ['dev'])[0]}"}[MODE]
    out = OUT / sub_
    if MODE == "check":
        combat_check(out); return
    if MODE == "run" and (out / "DONE.json").exists():
        raise SystemExit(f"REFUSED: {out} already holds a finished run (run once)")
    out.mkdir(parents=True, exist_ok=True)
    nperm = int(sys.argv[2]) if (MODE == "dev" and len(sys.argv) > 2) else PM["nperm"]
    if MODE in ("run", "dev"):
        combat_check(out)                            # the verification is part of the run (and of its rehearsal on shuffled labels)
    tasks = [x for x in (make_task(t, g) for t in TARGETS for g in GROUPS) if x is not None]
    TK = {f"{T['target']}|{T['group']}": T for T in tasks}
    print(f"[{MODE}] labels={LABELS} tasks={len(tasks)} workers={NJOBS} nperm={nperm}", flush=True)

    # ---- jobs: out-of-fold predictions
    jobs = []
    for tk, T in TK.items():
        models = P4MODELS if T["group"] == "all" else ["C", "C+F1-4"]
        keys = {key("ridge", m) for m in models}
        if MODE != "reproduce":
            keys |= {k.replace("|raw|", "|combat|") for k in keys}
            if T["group"] == "all":
                keys |= {key("ridge", "C+Dx+V"), key("ridge", "C+Dx+V+F1-4"), key("et", "C+Dx"), key("et", "C+Dx+F1-4")}
        for mk in sorted(keys):
            blocks = [[r] for r in range(REPEATS)] if mk.startswith("et|") else [list(range(REPEATS))]
            jobs += [("oof", tk, mk, bl) for bl in blocks]

    # ---- jobs: permutations
    perm_specs = {}
    for tk, T in TK.items():
        comps = [("C+F1-4", "C"), ("C+Dx+F1-4", "C+Dx")] if T["group"] == "all" else [("C+F1-4", "C")]
        if MODE == "reproduce":
            store = {}
            replay(T, on_perm=lambda ab, perms: store.__setitem__(ab, perms))
            for a, b in comps:
                Fi, Ffit, Fres = decomposition(T, a, b, "phase4")
                perm_specs[(tk, a, b, "phase4")] = dict(mkey=key("ridge", a), base=key("ridge", b), Fi=Fi, Ffit=Ffit, Fres=Fres, perms=store[(a, b)])
        else:
            for a, b in comps + ([("C+Dx+V+F1-4", "C+Dx+V")] if T["group"] == "all" else []):
                Fi, Ffit, Fres = decomposition(T, a, b, "new")
                dx_in = "dx_mci" in T["cols"][b]
                strat = T["meta"]["vendor"] + ("|" + T["dx"] if dx_in else "")
                mk = key("ridge", a) if a.startswith("C+Dx+V") else key("ridge", a).replace("|raw|", "|combat|")
                perm_specs[(tk, a, b, "new")] = dict(mkey=mk, base=key("ridge", b), Fi=Fi, Ffit=Ffit, Fres=Fres,
                                                     perms=new_perms(T, f"{a}|{b}", strat)[:nperm], strata="vendor x diagnosis" if dx_in else "vendor")
    CH = PM["chunk"]
    for pk, ps in perm_specs.items():
        jobs.append(("perm", pk, None, None))        # observed
        for c0 in range(0, len(ps["perms"]), CH):
            jobs.append(("perm", pk, c0, ps["perms"][c0:c0 + CH]))
    print(f"jobs: {sum(j[0] == 'oof' for j in jobs)} prediction, {sum(j[0] == 'perm' for j in jobs)} permutation", flush=True)

    def payload(j):
        if j[0] == "oof":
            _, tk, mk, bl = j
            return ("oof", slim(TK[tk], [mk.split("|")[2]]), mk, bl)
        _, pk, c0, perms = j; ps = perm_specs[pk]
        return ("perm", slim(TK[pk[0]], [ps["mkey"].split("|")[2]]), ps["mkey"], ps["Fi"], ps["Ffit"], ps["Fres"], perms)

    heavy = lambda j: (j[0] == "perm" and j[2] is not None and "|combat|" in perm_specs[j[1]]["mkey"]) or j[2:3] and str(j[2]).startswith("et|")
    order = sorted(range(len(jobs)), key=lambda i: not heavy(jobs[i]))
    out_ = Parallel(n_jobs=NJOBS, backend="loky", batch_size=1, verbose=2)(delayed(worker)(payload(jobs[i])) for i in order)
    res = [(jobs[i], v) for i, v in zip(order, out_)]
    t1 = time.time()
    preds, unh, nulls, obs = {}, {}, {}, {}
    for j, v in res:
        if j[0] == "oof":
            _, tk, mk, bl = j
            preds.setdefault((tk, mk), {}).update({r: v[0][i] for i, r in enumerate(bl)}); unh[(tk, mk)] = max(unh.get((tk, mk), 0), v[1])
        elif j[2] is None:
            obs[j[1]] = float(v[0])
        else:
            nulls.setdefault(j[1], {})[j[2]] = v
    preds = {k: np.vstack([v[r] for r in range(REPEATS)]) for k, v in preds.items()}

    # ---- assemble: models, comparisons (bootstrap on Phase 4's replayed resamples), permutation p
    mrows, crows, npz = [], [], {}
    for tk, T in TK.items():
        y, kind = T["y"], T["kind"]
        for (tk2, mk), P in preds.items():
            if tk2 != tk: continue
            s = np.array([score(kind, y, P[r]) for r in range(REPEATS)])
            learn, pipe, model = mk.split("|")
            mrows.append(dict(sample="primary", target=T["target"], group=T["group"], learner=learn, pipeline=pipe, model=model, n=len(y),
                              n_features=len(MODELS[model]), metric="AUC" if kind == "clf" else "R2", mean=s.mean(),
                              lo=np.percentile(s, 2.5), hi=np.percentile(s, 97.5), max_unharmonised_features=unh[(tk, mk)]))
            npz[f"{tk}|{mk}"] = P.mean(0)
        npz[f"{tk}|y"] = y; npz[f"{tk}|ids"] = T["ids"]
        sc = {mk: np.array([score(kind, y, P[r]) for r in range(REPEATS)]) for (tk2, mk), P in preds.items() if tk2 == tk}

        def emit(a_key, b_key, I, extra):
            diff = sc[a_key] - sc[b_key]
            lo, hi = boot_ci(kind, y, preds[(tk, a_key)].mean(0), preds[(tk, b_key)].mean(0), I)
            crows.append(dict(sample="primary", target=T["target"], group=T["group"], model=a_key, versus=b_key, n=len(y),
                              diff=diff.mean(), diff_lo=lo, diff_hi=hi, share_repeats_positive=float((diff > 0).mean()), **extra))

        def on_boot(tag, I):
            if tag[0] == "p4":
                _, a, b = tag
                emit(key("ridge", a), key("ridge", b), I, dict(comparison="phase4", pipeline="raw"))
                if MODE != "reproduce" and split(a)[1]:
                    emit(key("ridge", a).replace("|raw|", "|combat|"), key("ridge", b).replace("|raw|", "|combat|"), I,
                         dict(comparison="phase4", pipeline="combat"))
            else:
                emit(tag[1], tag[2], I, dict(comparison="new", pipeline="see keys"))
        replay(T, on_boot=on_boot)
        for pk, ps in perm_specs.items():
            if pk[0] != tk: continue
            nul = np.concatenate([nulls[pk][c] for c in sorted(nulls[pk])])
            base = np.mean(sc[ps["base"]][:PM["repeats"]])
            o, nl = obs[pk] - base, nul - base
            hit = [r for r in crows if r["target"] == T["target"] and r["group"] == T["group"] and r["model"] == ps["mkey"] and r["versus"] == ps["base"]]
            assert len(hit) == 1, (pk, len(hit))
            hit[0].update(perm_scheme=pk[3], perm_strata=ps.get("strata", "diagnosis" if P4PERM.get(pk[1:3]) else "none"),
                          perm_n=len(nl), perm_p=(1 + np.sum(nl >= o)) / (1 + len(nl)), perm_obs=o, perm_null_mean=nl.mean(),
                          perm_null_hi=np.percentile(nl, 95))
    M, Cp = pd.DataFrame(mrows), pd.DataFrame(crows)
    M.to_csv(out / "models.csv", index=False); Cp.to_csv(out / "comparisons.csv", index=False)
    np.savez_compressed(out / "oof_predictions.npz", **npz)
    notes = dict(mode=MODE, labels=LABELS, frozen_at=FROZEN_AT, spec_md_sha256=sha(SPEC_MD), spec_json_sha256=sha(SPEC_JS),
                 engine_sha256=sha(__file__), n={tk: {g: int((T["dx"] == g).sum()) for g in ("CN", "MCI", "AD")} for tk, T in TK.items()},
                 nperm=nperm, seconds_fit=round(t1 - t0), seconds_total=round(time.time() - t0), workers=NJOBS,
                 versions={m: __import__(m).__version__ for m in ("numpy", "sklearn", "scipy", "pandas")} | {"neuroCombat": "0.2.12"})
    json.dump(notes, open(out / "notes.json", "w"), indent=1, default=str)
    if MODE == "reproduce":
        verify_reproduction(M, Cp, npz, out)
    if MODE == "run":                                # the raw pipeline must again equal Phase 4 (its old-scheme permutation is not re-run)
        if not verify_reproduction(M, Cp, npz, out, perm=False)["pass"]:
            raise SystemExit("REFUSED to finish: the raw pipeline no longer reproduces Phase 4")
    if MODE == "run":
        json.dump({"finished_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}, open(out / "DONE.json", "w"))
    print(f"done in {time.time() - t0:.0f} s -> {out}", flush=True)


def verify_reproduction(M, Cp, npz, out, perm=True):
    """every primary row of Phase 4's models.csv / comparisons.csv and every primary out-of-fold vector must be reproduced."""
    R4 = P4 / "results"
    m4 = pd.read_csv(R4 / "models.csv"); m4 = m4[m4["sample"] == "primary"]
    c4 = pd.read_csv(R4 / "comparisons.csv"); c4 = c4[c4["sample"] == "primary"]
    o4 = np.load(R4 / "oof_predictions.npz", allow_pickle=True)
    M = M[(M.learner == "ridge") & M.pipeline.isin(["raw", "none"]) & M.model.isin(P4MODELS)]
    Cp = Cp[(Cp.comparison == "phase4") & (Cp.pipeline == "raw")]
    M2 = M.assign(mkey=M.model).set_index(["target", "group", "mkey"])
    rep = {"models": [], "comparisons": [], "oof_max_abs_diff": 0.0, "oof_vectors": 0}
    for _, r in m4.iterrows():
        x = M2.loc[(r.target, r.group, r.model)]
        rep["models"].append(max(abs(x["mean"] - r["mean"]), abs(x.lo - r.lo), abs(x.hi - r.hi)))
    Cp2 = Cp.assign(a=Cp.model.str.split("|").str[2], b=Cp.versus.str.split("|").str[2]).set_index(["target", "group", "a", "b"])
    pm = []
    for _, r in c4.iterrows():
        x = Cp2.loc[(r.target, r.group, r.model, r.versus)]
        rep["comparisons"].append(max(abs(x["diff"] - r["diff"]), abs(x.diff_lo - r.diff_lo), abs(x.diff_hi - r.diff_hi),
                                      abs(x.share_repeats_positive - r.share_repeats_positive)))
        if perm and np.isfinite(r.perm_p):
            pm.append(dict(target=r.target, group=r.group, model=r.model, phase4=r.perm_p, here=x.perm_p,
                           obs_diff=abs(x.perm_obs - r.perm_obs), null_mean_diff=abs(x.perm_null_mean - r.perm_null_mean)))
    for k in o4.files:
        s, t, g, nm = k.split("|")
        if s != "primary" or nm in ("y", "ids"): continue
        v = npz[f"{t}|{g}|{key('ridge', nm)}"]
        rep["oof_max_abs_diff"] = max(rep["oof_max_abs_diff"], float(np.max(np.abs(v - o4[k])))); rep["oof_vectors"] += 1
    pmd = pd.DataFrame(pm, columns=["target", "group", "model", "phase4", "here", "obs_diff", "null_mean_diff"])
    summ = dict(models_rows=len(rep["models"]), models_max_abs_diff=float(max(rep["models"])),
                comparisons_rows=len(rep["comparisons"]), comparisons_max_abs_diff=float(max(rep["comparisons"])),
                oof_vectors=rep["oof_vectors"], oof_max_abs_diff=rep["oof_max_abs_diff"],
                perm_rows=len(pmd), perm_p_equal=int((pmd.phase4 == pmd.here).sum()),
                perm_obs_max_abs_diff=float(pmd.obs_diff.max()) if len(pmd) else None,
                perm_null_mean_max_abs_diff=float(pmd.null_mean_diff.max()) if len(pmd) else None, permutation_checked=perm)
    summ["pass"] = bool(summ["models_max_abs_diff"] < 1e-9 and summ["comparisons_max_abs_diff"] < 1e-9 and summ["oof_max_abs_diff"] < 1e-9
                        and summ["perm_p_equal"] == summ["perm_rows"])
    if perm: pmd.to_csv(out / "reproduce_perm_p.csv", index=False)
    json.dump(summ, open(out / ("reproduce_check.json" if perm else "raw_pipeline_vs_phase4.json"), "w"), indent=1)
    print(json.dumps(summ, indent=1), flush=True)
    return summ


if __name__ == "__main__":
    main()
