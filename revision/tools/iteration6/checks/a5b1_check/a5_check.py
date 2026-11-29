"""A5 independent re-analysis: within-fold ComBat, corrected Freedman-Lane permutation, vendor-indicator baseline,
Extra Trees. Written from SPEC_A5.md/.json and the Phase 4 engine's definitions (folds, learner, bootstrap); the A5 run
code was not read while this was written. ComBat is this check's own implementation (my_combat.py).

Usage: python a5_check.py main            -> out/a5_main.pkl, out/a5_models.csv, out/a5_comparisons.csv
       python a5_check.py perm P SEED     -> out/a5_perm_P{P}_s{SEED}.csv  (own shuffle stream, P permutations)
       python a5_check.py check           -> out/a5_combat_check.json  (one-fold check of 3.3, own ComBat + library)
"""
import sys, json, time, pickle, warnings
import chk_env as E
import numpy as np, pandas as pd
from joblib import Parallel, delayed
from sklearn.impute import SimpleImputer
from sklearn.linear_model import RidgeCV, RidgeClassifierCV
from sklearn.ensemble import ExtraTreesRegressor, ExtraTreesClassifier
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
import my_combat as MC

warnings.filterwarnings("ignore")
SPEC = json.load(open("/home/ec2-user/exp/docs/iit_dipanjan/tools/iteration6/A5/SPEC_A5.json"))
ALPHAS = np.logspace(*SPEC["ridge"]["alphas_logspace"])
TARGETS = SPEC["targets"]; TLIST = list(TARGETS)
GROUPS = [None, "CN", "MCI", "AD"]
K, REPEATS, BOOT, PERM_REPEATS = 5, 20, 2000, 5
C, DX, V = ["age", "female", "education"], ["dx_mci", "dx_ad"], ["v_ge", "v_philips"]
FAMS = ["F1", "F2", "F3", "F4"]
# model name -> (non-connectome predictors, connectome families)
MODELS = {"C": (C, []), "C+F1": (C, ["F1"]), "C+F1-2": (C, ["F1", "F2"]), "C+F1-3": (C, ["F1", "F2", "F3"]), "C+F1-4": (C, FAMS),
          "C+Dx": (C + DX, []), "C+Dx+F1": (C + DX, ["F1"]), "C+Dx+F1-2": (C + DX, ["F1", "F2"]), "C+Dx+F1-3": (C + DX, ["F1", "F2", "F3"]),
          "C+Dx+F1-4": (C + DX, FAMS), "C+Dx+F2": (C + DX, ["F2"]), "C+Dx+F3": (C + DX, ["F3"]), "C+Dx+F4": (C + DX, ["F4"]),
          "C+Dx+V": (C + DX + V, []), "C+Dx+V+F1-4": (C + DX + V, FAMS)}
P4_COMPARE = [tuple(x) for x in SPEC["phase4"]["compare"]]
P4_PERMUTE = {("C+F1-4", "C"): False, ("C+Dx+F1-4", "C+Dx"): True}
NEW_COMPARE = [tuple(x) for x in SPEC["new_comparisons"]]
ET = SPEC["extra_trees"]


def model_keys(group):
    if group:
        return [("ridge", "none", "C"), ("ridge", "raw", "C+F1-4"), ("ridge", "combat", "C+F1-4")]
    ks = [("ridge", "none", m) for m in ("C", "C+Dx", "C+Dx+V")]
    conn = ["C+F1", "C+F1-2", "C+F1-3", "C+F1-4", "C+Dx+F1", "C+Dx+F1-2", "C+Dx+F1-3", "C+Dx+F1-4", "C+Dx+F2", "C+Dx+F3", "C+Dx+F4"]
    ks += [("ridge", "raw", m) for m in conn + ["C+Dx+V+F1-4"]] + [("ridge", "combat", m) for m in conn]
    ks += [("et", "none", "C+Dx"), ("et", "combat", "C+Dx+F1-4")]
    return ks


def kstr(k): return "|".join(k)


# ------------------------------------------------------------------ data
def load():
    D = pd.read_csv(E.P4 / "p4_data.csv", index_col=0)
    D = D[D.group.isin(["CN", "MCI", "AD"]) & (D.phase == "ADNI-3")].copy()
    fam = pd.read_csv(E.P4 / "feature_families.csv", index_col=0).family
    FAM = {k: list(fam.index[fam == k]) for k in FAMS}
    D["female"] = D.female.astype(float)
    D["dx_mci"], D["dx_ad"] = (D.group == "MCI").astype(float), (D.group == "AD").astype(float)
    D["v_ge"], D["v_philips"] = (D.vendor == "GE").astype(float), (D.vendor == "Philips").astype(float)
    return D, FAM


def task_data(D, FAM, target, group):
    kind = TARGETS[target]
    d = D if group is None else D[D.group == group]
    d = d[d[target].notna()]
    y = d[target].values.astype(float)
    if kind == "reg":
        strata = d.group.values if group is None else (y > np.median(y)).astype(int).astype(str)
    else:
        strata = d.group.values + "|" + y.astype(int).astype(str) if group is None else y.astype(int).astype(str)
    cls, cnt = np.unique(strata, return_counts=True)
    if group and (len(d) < 30 or len(cls) < 2 or cnt.min() < K):
        return None
    allF = [c for f in FAMS for c in FAM[f]]
    return dict(target=target, group=group, kind=kind, y=y, strata=strata, n=len(y),
                cov={c: d[c].values.astype(float) for c in C + DX + V},
                F=d[allF].values.astype(float), fcols={f: np.array([allF.index(c) for c in FAM[f]]) for f in FAMS},
                vendor=d.vendor.values.astype(str), grp=d.group.values.astype(str),
                female=d.female.values.astype(float), age=d.age.values.astype(float), edu=d.education.values.astype(float))


def folds(strata, r):
    return list(StratifiedKFold(K, shuffle=True, random_state=r).split(np.zeros(len(strata)), strata))


def ridge(kind):
    est = RidgeCV(alphas=ALPHAS, gcv_mode="svd") if kind == "reg" else RidgeClassifierCV(alphas=ALPHAS, class_weight="balanced")
    return make_pipeline(SimpleImputer(strategy="median"), StandardScaler(), est)


def score(kind, y, p):
    if kind == "clf": return roc_auc_score(y, p)
    return 1 - np.sum((y - p) ** 2) / np.sum((y - y.mean()) ** 2)


def combat_block(T, Fraw, tr, te):
    """training-median imputation -> ComBat fitted on the training rows (batch vendor; protected diagnosis, sex, age,
    education; diagnosis dropped inside one group) -> held-out transform. Returns (block, number unharmonised)."""
    med = np.nanmedian(Fraw[tr], 0)
    Xi = np.where(np.isfinite(Fraw), Fraw, med)
    use = MC.usable(Fraw[tr], T["vendor"][tr])
    H = Xi.copy()
    if use.any():
        cats = [T["female"]] if T["group"] else [T["grp"], T["female"]]
        cats_tr = [c[tr] for c in cats]
        Htr, est = MC.fit(Xi[np.ix_(tr, np.flatnonzero(use))], T["vendor"][tr], cats_tr, [T["age"][tr], T["edu"][tr]])
        Hte = MC.apply_from_training(Xi[np.ix_(te, np.flatnonzero(use))], T["vendor"][te], est)
        H[np.ix_(tr, np.flatnonzero(use))] = Htr; H[np.ix_(te, np.flatnonzero(use))] = Hte
    return H, int((~use).sum())


def predict(learner, kind, X, y, tr, te, seed=None):
    if learner == "ridge":
        m = ridge(kind).fit(X[tr], y[tr])
        return m.decision_function(X[te]) if kind == "clf" else m.predict(X[te])
    if kind == "clf":
        est = ExtraTreesClassifier(n_estimators=ET["n_estimators"], min_samples_leaf=ET["min_samples_leaf"], max_features=ET["max_features"],
                                   bootstrap=ET["bootstrap"], class_weight="balanced", random_state=seed, n_jobs=1)
    else:
        est = ExtraTreesRegressor(n_estimators=ET["n_estimators"], min_samples_leaf=ET["min_samples_leaf"], max_features=ET["max_features"],
                                  bootstrap=ET["bootstrap"], random_state=seed, n_jobs=1)
    m = make_pipeline(SimpleImputer(strategy="median"), est).fit(X[tr], y[tr])
    return m.predict_proba(X[te])[:, 1] if kind == "clf" else m.predict(X[te])


def run_repeat(T, r):
    n, kind, y = T["n"], T["kind"], T["y"]
    keys = model_keys(T["group"]); P = {k: np.zeros(n) for k in keys}; unh = {k: 0 for k in keys}
    for f, (tr, te) in enumerate(folds(T["strata"], r)):
        cache = {}
        for k in keys:
            learner, pipe, nm = k; pred, fams = MODELS[nm]
            Xc = np.column_stack([T["cov"][c] for c in pred])
            if fams:
                cols = np.concatenate([T["fcols"][x] for x in fams])
                if pipe == "combat":
                    key = tuple(fams)
                    if key not in cache: cache[key] = combat_block(T, T["F"][:, cols], tr, te)
                    Fb, nu = cache[key]; unh[k] = max(unh[k], nu)
                else:
                    Fb = T["F"][:, cols]
                X = np.column_stack([Xc, Fb])
            else:
                X = Xc
            seed = ET["seed_base"] + 100 * r + f
            P[k][te] = predict(learner, kind, X, y, tr, te, seed)
    return P, unh


# ------------------------------------------------------------------ bootstrap (Phase 4's stream replayed)
def boot_from(rng, T):
    groups = [np.flatnonzero(T["strata"] == g) for g in np.unique(T["strata"])]
    return [np.concatenate([rng.choice(g, len(g)) for g in groups]) for _ in range(BOOT)]


def consume_p4_perm(rng, T, within):
    gidx = [np.flatnonzero(T["grp"] == g) for g in np.unique(T["grp"])] if within else [np.arange(T["n"])]
    for _ in range(SPEC["phase4"]["nperm"]):
        for g in gidx: rng.permutation(g)


def boot_ci(kind, y, pa, pb, draws):
    out = np.empty(len(draws))
    for b, i in enumerate(draws):
        if kind == "clf" and len(np.unique(y[i])) < 2: out[b] = np.nan; continue
        out[b] = score(kind, y[i], pa[i]) - score(kind, y[i], pb[i])
    return np.nanpercentile(out, [2.5, 97.5])


def has_conn(nm): return bool(MODELS[nm][1])


def comparisons(T, Pall):
    """Phase 4 comparisons on the raw and the ComBat pipeline (same resamples), then the new comparisons."""
    kind, y = T["kind"], T["y"]; rng = np.random.default_rng(SPEC["bootstrap"]["seed"])
    rows = []
    comps = [("C+F1-4", "C")] if T["group"] else P4_COMPARE

    def row(ka, kb, lo, hi, comp, pipe):
        d = np.array([score(kind, y, Pall[ka][r]) - score(kind, y, Pall[kb][r]) for r in range(REPEATS)])
        return dict(target=T["target"], group=T["group"] or "all", model=kstr(ka), versus=kstr(kb), n=T["n"], diff=d.mean(),
                    diff_lo=lo, diff_hi=hi, share_repeats_positive=float((d > 0).mean()), comparison=comp, pipeline=pipe)

    for a, b in comps:
        draws = boot_from(rng, T)
        for pipe in ("raw", "combat"):
            if pipe == "combat" and not (has_conn(a) or has_conn(b)): continue
            ka = ("ridge", pipe if has_conn(a) else "none", a); kb = ("ridge", pipe if has_conn(b) else "none", b)
            lo, hi = boot_ci(kind, y, Pall[ka].mean(0), Pall[kb].mean(0), draws)
            rows.append(row(ka, kb, lo, hi, "phase4", pipe))
        if (a, b) in P4_PERMUTE or T["group"]:
            consume_p4_perm(rng, T, P4_PERMUTE.get((a, b), False))
    if not T["group"]:
        for a, b in NEW_COMPARE:
            ka, kb = tuple(a.split("|")), tuple(b.split("|")); draws = boot_from(rng, T)
            lo, hi = boot_ci(kind, y, Pall[ka].mean(0), Pall[kb].mean(0), draws)
            rows.append(row(ka, kb, lo, hi, "new", ka[1]))
    return rows


# ------------------------------------------------------------------ corrected permutation test (own stream)
def perm_tests(T):
    """(larger key, smaller key, strata labels, comparison id)"""
    vx = T["vendor"]; out = []
    if T["group"]:
        out.append((("ridge", "combat", "C+F1-4"), ("ridge", "none", "C"), vx, 0, "vendor"))
    else:
        out.append((("ridge", "combat", "C+F1-4"), ("ridge", "none", "C"), vx, 0, "vendor"))
        out.append((("ridge", "combat", "C+Dx+F1-4"), ("ridge", "none", "C+Dx"), np.char.add(np.char.add(vx, "x"), T["grp"]), 1, "vendor x diagnosis"))
        out.append((("ridge", "raw", "C+Dx+V+F1-4"), ("ridge", "none", "C+Dx+V"), np.char.add(np.char.add(vx, "x"), T["grp"]), 2, "vendor x diagnosis"))
    return out


def fl_parts(T, ka, kb):
    pred_b = MODELS[kb[2]][0]
    Xb = np.column_stack([T["cov"][c] for c in pred_b])
    Fb = T["F"]; Fi = np.where(np.isfinite(Fb), Fb, np.nanmedian(Fb, 0))
    vd = np.column_stack([T["cov"][c] for c in V])
    Zr = np.column_stack([np.ones(T["n"]), Xb] + ([] if "v_ge" in pred_b else [vd]))
    fitted = Zr @ np.linalg.lstsq(Zr, Fi, rcond=None)[0]
    return Xb, Fi, fitted, Fi - fitted


def perm_stat(T, ka, Xb, Fblock, fl5, base):
    kind, y = T["kind"], T["y"]; sc = []
    for splits in fl5:
        P = np.zeros(T["n"])
        for tr, te in splits:
            if ka[1] == "combat":
                H, _ = combat_block(T, Fblock, tr, te)
            else:
                H = Fblock
            P[te] = predict("ridge", kind, np.column_stack([Xb, H]), y, tr, te)
        sc.append(score(kind, y, P))
    return np.mean(sc) - base


def perm_chunk(T, ka, Xb, fitted, resid, perms, base):
    fl5 = [folds(T["strata"], r) for r in range(PERM_REPEATS)]
    return np.array([perm_stat(T, ka, Xb, fitted + resid[pm], fl5, base) for pm in perms])


def obs_stat(T, ka, Xb, Fi, base):
    fl5 = [folds(T["strata"], r) for r in range(PERM_REPEATS)]
    return perm_stat(T, ka, Xb, Fi, fl5, base)


def shuffles(labels, P, ss):
    rng = np.random.default_rng(ss); n = len(labels); idx = [np.flatnonzero(labels == s) for s in np.unique(labels)]
    out = np.empty((P, n), int)
    for k in range(P):
        pm = np.arange(n)
        for g in idx: pm[g] = rng.permutation(g)
        out[k] = pm
    return out


# ------------------------------------------------------------------ stages
def all_tasks():
    D, FAM = load(); Ts = []
    for t in TLIST:
        for g in GROUPS:
            T = task_data(D, FAM, t, g)
            if T is not None: Ts.append(T)
    return Ts


def stage_main(pool):
    Ts = all_tasks(); t0 = time.time()
    jobs = [(ti, r) for ti in range(len(Ts)) for r in range(REPEATS)]
    jobs.sort(key=lambda x: Ts[x[0]]["group"] is not None)          # the heavy (Extra Trees) tasks first
    res = pool(delayed(run_repeat)(Ts[ti], r) for ti, r in jobs)
    out = {}; mrows, crows = [], []
    for ti, T in enumerate(Ts):
        keys = model_keys(T["group"])
        Pall = {k: np.zeros((REPEATS, T["n"])) for k in keys}; unh = {k: 0 for k in keys}
        for (tj, r), (P, u) in zip(jobs, res):
            if tj != ti: continue
            for k in keys: Pall[k][r] = P[k]; unh[k] = max(unh[k], u[k])
        for k in keys:
            s = np.array([score(T["kind"], T["y"], Pall[k][r]) for r in range(REPEATS)])
            mrows.append(dict(target=T["target"], group=T["group"] or "all", learner=k[0], pipeline=k[1], model=k[2], n=T["n"],
                              mean=s.mean(), lo=np.percentile(s, 2.5), hi=np.percentile(s, 97.5), max_unharmonised_features=unh[k]))
        crows += comparisons(T, Pall)
        out[(T["target"], T["group"] or "all")] = Pall
    pickle.dump(out, open(E.OUT / "a5_main.pkl", "wb"))
    pd.DataFrame(mrows).to_csv(E.OUT / "a5_models.csv", index=False); pd.DataFrame(crows).to_csv(E.OUT / "a5_comparisons.csv", index=False)
    print(f"main done in {time.time() - t0:.0f} s", flush=True)


def stage_perm(pool, P, seed):
    Ts = all_tasks(); main = pickle.load(open(E.OUT / "a5_main.pkl", "rb")); t0 = time.time()
    specs, jobs = [], []
    for ti, T in enumerate(Ts):
        Pall = main[(T["target"], T["group"] or "all")]
        for ka, kb, lab, cid, sname in perm_tests(T):
            Xb, Fi, fitted, resid = fl_parts(T, ka, kb)
            base = np.mean([score(T["kind"], T["y"], Pall[kb][r]) for r in range(PERM_REPEATS)])
            gi = GROUPS.index(T["group"])
            perms = shuffles(lab, P, np.random.SeedSequence([seed, TLIST.index(T["target"]), gi, cid]))
            si = len(specs); specs.append(dict(T=T, ka=ka, kb=kb, sname=sname, base=base, Xb=Xb, Fi=Fi))
            jobs.append((si, "obs", delayed(obs_stat)(T, ka, Xb, Fi, base)))
            for c in range(0, P, 25):
                jobs.append((si, "null", delayed(perm_chunk)(T, ka, Xb, fitted, resid, perms[c:c + 25], base)))
    res = pool(j[2] for j in jobs)
    rows = []
    for si, S in enumerate(specs):
        obs = [r for j, r in zip(jobs, res) if j[0] == si and j[1] == "obs"][0]
        null = np.concatenate([r for j, r in zip(jobs, res) if j[0] == si and j[1] == "null"])
        rows.append(dict(target=S["T"]["target"], group=S["T"]["group"] or "all", model=kstr(S["ka"]), versus=kstr(S["kb"]),
                         perm_strata=S["sname"], perm_n=len(null), perm_obs=obs, n_ge=int((null >= obs).sum()),
                         perm_p=(1 + (null >= obs).sum()) / (1 + len(null)), perm_null_mean=null.mean(), perm_null_hi=np.percentile(null, 95)))
        np.save(E.OUT / f"a5_null_P{P}_s{seed}_{si}.npy", null)
    pd.DataFrame(rows).to_csv(E.OUT / f"a5_perm_P{P}_s{seed}.csv", index=False)
    print(f"perm done in {time.time() - t0:.0f} s", flush=True)


def stage_check():
    """3.3 on CDR sum of boxes, repeat 0, fold 0, the 108 features of C+Dx+F1-4: own ComBat and the installed library."""
    import io, contextlib
    from neuroCombat import neuroCombat, neuroCombatFromTraining
    D, FAM = load(); T = task_data(D, FAM, "cdrsb", None)
    tr, te = folds(T["strata"], 0)[0]
    Fr = T["F"]; med = np.nanmedian(Fr[tr], 0); Xi = np.where(np.isfinite(Fr), Fr, med)
    sd = Xi[tr].std(0, ddof=1)
    vtr, vte = T["vendor"][tr], T["vendor"][te]
    cats_tr, conts_tr = [T["grp"][tr], T["female"][tr]], [T["age"][tr], T["edu"][tr]]
    out = dict(n_train=len(tr), n_test=len(te), n_features=Fr.shape[1], usable=int(MC.usable(Fr[tr], vtr).sum()))
    # own implementation
    Hb, eb = MC.fit(Xi[tr], vtr)
    out["own_a_batch_only_max_abs_diff_over_sd"] = float((np.abs(MC.apply_from_training(Xi[tr], vtr, eb) - Hb) / sd).max())
    H, e = MC.fit(Xi[tr], vtr, cats_tr, conts_tr)
    w = np.array([list(e["levels"]).index(v) for v in vtr])
    term = (e["covpart"] - e["covmean"]) * (1 / np.sqrt(e["d_star"][w]) - 1)
    resid = MC.apply_from_training(Xi[tr], vtr, e) - H - term
    out["own_b_identity_max_abs_residual_over_sd"] = float((np.abs(resid) / sd).max())
    ta = np.abs(term) / sd
    out.update(own_b_term_median=float(np.median(ta)), own_b_term_p99=float(np.percentile(ta, 99)), own_b_term_max=float(ta.max()),
               own_delta_star_range=[float(e["d_star"].min()), float(e["d_star"].max())])
    Hte = MC.apply_from_training(Xi[te], vte, e)
    allr = np.concatenate([tr, te])
    Hall, _ = MC.fit(Xi[allr], T["vendor"][allr], [T["grp"][allr], T["female"][allr]], [T["age"][allr], T["edu"][allr]])
    Hfull_te = Hall[len(tr):]
    r = np.array([np.corrcoef(Hte[:, j], Hfull_te[:, j])[0, 1] for j in range(Hte.shape[1])])
    dd = np.abs(Hte - Hfull_te) / sd; du = np.abs(Xi[te] - Hfull_te) / sd
    out.update(own_c_r_min=float(r.min()), own_c_r_median=float(np.median(r)), own_c_absdiff_median=float(np.median(dd)),
               own_c_absdiff_max=float(dd.max()), own_c_unharmonised_median=float(np.median(du)),
               own_c_share_above_025=float((dd > 0.25).mean()))
    # the installed library on the same fold (cross-check of the own implementation and of the run's numbers)
    cv = pd.DataFrame(dict(vendor=vtr, group=T["grp"][tr], female=T["female"][tr], age=T["age"][tr], education=T["edu"][tr]))
    with contextlib.redirect_stdout(io.StringIO()):
        rb = neuroCombat(dat=Xi[tr].T.copy(), covars=cv[["vendor"]], batch_col="vendor")
        ab = neuroCombatFromTraining(dat=Xi[tr].T.copy(), batch=vtr, estimates=rb["estimates"])["data"].T
        rf = neuroCombat(dat=Xi[tr].T.copy(), covars=cv, batch_col="vendor", categorical_cols=["group", "female"], continuous_cols=["age", "education"])
        lt = neuroCombatFromTraining(dat=Xi[tr].T.copy(), batch=vtr, estimates=rf["estimates"])["data"].T
        lte = neuroCombatFromTraining(dat=Xi[te].T.copy(), batch=vte, estimates=rf["estimates"])["data"].T
    out["lib_a_batch_only_max_abs_diff_over_sd"] = float((np.abs(ab - rb["data"].T) / sd).max())
    out["lib_b_identity_max_abs_residual_over_sd"] = float((np.abs(lt - rf["data"].T - term) / sd).max())
    out["own_vs_lib_train_max_abs_over_sd"] = float((np.abs(H - rf["data"].T) / sd).max())
    out["own_vs_lib_test_max_abs_over_sd"] = float((np.abs(Hte - lte) / sd).max())
    out["own_vs_lib_delta_star_max_abs"] = float(np.abs(e["d_star"] - rf["estimates"]["delta.star"]).max())
    json.dump(out, open(E.OUT / "a5_combat_check.json", "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    st = sys.argv[1]
    if st == "check":
        stage_check()
    else:
        with Parallel(n_jobs=E.WORKERS, batch_size=1) as pool:
            if st == "main": stage_main(pool)
            elif st == "perm": stage_perm(pool, int(sys.argv[2]), int(sys.argv[3]))
