"""Independent re-analysis of A2 (core-coverage modelling), from SPEC_A2.md / .json.

Usage: nice -n 10 T/.venv/bin/python -I a2_check.py [parts]    parts: comma list of ame,ctrl,med,null,site (default all)
Writes out/a2_*.csv / .npz (no identifiers).
"""
import sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import chk_common as C
import chk_models as Mo
import numpy as np, pandas as pd
from scipy.special import expit
from scipy import stats
from multiprocessing import Pool

T0 = time.time()
PARTS = set((sys.argv[1] if len(sys.argv) > 1 else "ame,ctrl,med,null,site").split(","))
MED_B = int(sys.argv[2]) if len(sys.argv) > 2 else 5000
D = C.load()
L, W, present = D["L"], D["W"], D["present"]
P, NE = W.shape
X, BINS, ELIG = C.exception_rule(L, W, present)
cd = D["core_def"]
CORE = X[cd].mean(0) > 0.5
assert CORE.sum() == 193
ip = np.flatnonzero(D["primary"]); n = ip.size
cov = D["cov"].iloc[ip]; qc = D["qc"].iloc[ip]
g = cov["group"].values
Xp = X[ip]
y = Xp[:, CORE].mean(1)
age, fem, edu = cov["age"].values.astype(float), cov["female"].values.astype(float), cov["education"].values.astype(float)
ge, ph = (cov["vendor"] == "GE").values.astype(float), (cov["vendor"] == "Philips").values.astype(float)
dens, logS = D["density"][ip], D["log_total"][ip]
mu_all = C.load_mu(D["sid"], D["cov"]["image_id"].values)
logmuS = np.log(mu_all[ip]) + logS
etiv, mtl, wmd = cov["etiv"].values.astype(float), cov["mtl_ratio"].values.astype(float), qc["reg_fa_corr_rebuild"].values.astype(float)
VAR = dict(age=age, education=edu, density=dens, logS=logS, logmuS=logmuS, etiv=etiv, mtl=mtl, wmd=wmd)


def zs(v):
    return (v - v.mean()) / v.std()


def design(idx, gx, conn, extra=()):
    """intercept, MCI, AD (CN ref), age_z, female, edu_z, GE, Philips [, conn_z ...] [, extra_z ...]; standardised within idx."""
    cols = [np.ones(idx.size), (gx == "MCI").astype(float), (gx == "AD").astype(float), zs(age[idx]), fem[idx], zs(edu[idx]), ge[idx], ph[idx]]
    cols += [zs(VAR[c][idx]) for c in conn] + [zs(VAR[c][idx]) for c in extra]
    return np.column_stack(cols)


def set_dx(Xd, grp):
    Z = Xd.copy(); Z[:, 1] = float(grp == "MCI"); Z[:, 2] = float(grp == "AD"); return Z


def squeeze(v):
    m = v.size; return (v * (m - 1) + 0.5) / m


def ames_for(yv, idx, gx, conn, with_se=False):
    """Beta and fractional-logit AMEs (pp) for the three contrasts; returns dict and convergence flags."""
    m = idx.size
    Xd = design(idx, gx, conn)
    out = {}
    tb, cb, okb = Mo.beta_fit(Xd, squeeze(yv))
    tf, cf, okf = Mo.fraclogit_fit(Xd, yv)
    for (a, b), nm in zip(C.CONTRASTS, C.CNAMES):
        Xa, Xb = set_dx(Xd, a), set_dx(Xd, b)
        out[("beta", nm)] = Mo.ame(tb, cb if with_se else None, Xa, Xb, 100 * m / (m - 1))
        out[("fractional_logit", nm)] = Mo.ame(tf, cf if with_se else None, Xa, Xb, 100.0)
    return out, okb, okf


TERMS = {"M0": (), "M1": ("density", "logS")}
res = {}

# ================================================================== 1. AMEs + bootstrap
if "ame" in PARTS:
    allidx = np.arange(n)
    point = {}
    for t, conn in TERMS.items():
        o, okb, okf = ames_for(y, allidx, g, conn, with_se=True)
        assert okb and okf
        for k, v in o.items():
            point[(k[0], t, k[1])] = v
    # statsmodels cross-check of the main beta fit (library, not the original code)
    try:
        from statsmodels.othermod.betareg import BetaModel
        for t, conn in TERMS.items():
            Xd = design(allidx, g, conn)
            r = BetaModel(squeeze(y), Xd).fit(method="bfgs", maxiter=2000, disp=0)
            tb, _, _ = Mo.beta_fit(Xd, squeeze(y))
            print("statsmodels vs own beta params, max abs diff", t, np.abs(r.params - tb).max(), flush=True)
    except Exception as ex:
        print("statsmodels cross-check skipped:", ex)
    KEYS = [(mdl, t, nm) for mdl in ("beta", "fractional_logit") for t in TERMS for nm in C.CNAMES]

    def ame_boot(args):
        ss, nb = args
        rng = np.random.default_rng(ss); out = np.full((nb, len(KEYS)), np.nan); fails = np.zeros(4, int)
        for b in range(nb):
            idx = C.strat_indices(g, rng)
            for ti, (t, conn) in enumerate(TERMS.items()):
                o, okb, okf = ames_for(y[idx], idx, g[idx], conn)
                for mi, mdl in enumerate(("beta", "fractional_logit")):
                    ok = okb if mdl == "beta" else okf
                    if not ok:
                        fails[mi * 2 + ti] += 1; continue
                    for nm in C.CNAMES:
                        out[b, KEYS.index((mdl, t, nm))] = o[(mdl, nm)][0]
        return out, fails

    ch = C.spawn(2026111811); sizes = [len(x) for x in np.array_split(np.arange(2000), C.WORKERS)]
    with Pool(C.WORKERS) as pool:
        rr = pool.map(ame_boot, list(zip(ch, sizes)))
    BOOT = np.vstack([r[0] for r in rr]); FAILS = sum(r[1] for r in rr)
    np.savez_compressed(C.OUT / "a2_ame_boot.npz", boot=BOOT, keys=np.array(["|".join(k) for k in KEYS]))
    rows = []
    for k in KEYS:
        v = BOOT[:, KEYS.index(k)]; v = v[np.isfinite(v)]
        lo, hi = np.percentile(v, [2.5, 97.5])
        bl, bh_ = C.mc_band(v, 0.025), C.mc_band(v, 0.975)
        rows.append(dict(model=k[0], terms=k[1], contrast=k[2], ame_pp=point[k][0], se_pp=point[k][1], boot_lo_pp=lo, boot_hi_pp=hi,
                         band_lo=f"{bl[0]:.4f}|{bl[1]:.4f}", band_hi=f"{bh_[0]:.4f}|{bh_[1]:.4f}", n_boot=v.size))
    adf = pd.DataFrame(rows)

    def call(lo, hi):
        return "below" if hi < 0 else ("above" if lo > 0 else "includes")

    def reading(c0, c1):
        if c0 == "below":
            return {"includes": "lower coverage in the later group, accounted for by edge density and total SIFT2 in this model",
                    "below": "lower coverage in the later group, not accounted for by the connectivity terms",
                    "above": "lower coverage in the later group; higher after the connectivity terms"}[c1]
        base = "no coverage difference shown" if c0 == "includes" else "higher coverage in the later group"
        return base + ("" if c1 == "includes" else f" (M1 {c1} 0)")

    for mdl in ("beta", "fractional_logit"):
        for nm in C.CNAMES:
            r0 = adf[(adf.model == mdl) & (adf.terms == "M0") & (adf.contrast == nm)].iloc[0]
            r1 = adf[(adf.model == mdl) & (adf.terms == "M1") & (adf.contrast == nm)].iloc[0]
            rd = reading(call(r0.boot_lo_pp, r0.boot_hi_pp), call(r1.boot_lo_pp, r1.boot_hi_pp))
            adf.loc[(adf.model == mdl) & (adf.contrast == nm), "reading"] = rd
    adf["fails_beta_M0_M1_frac_M0_M1"] = str(FAILS.tolist())
    adf.to_csv(C.OUT / "a2_beta_ame.csv", index=False)
    print(adf[["model", "terms", "contrast", "ame_pp", "se_pp", "boot_lo_pp", "boot_hi_pp", "reading"]].round(4).to_string(), flush=True)
    print("fails", FAILS, round(time.time() - T0), "s", flush=True)

# ================================================================== controls-only AMEs (500 splits)
cn = np.flatnonzero(g == "CN"); half = cn.size // 2
if "ctrl" in PARTS:
    def ctrl_worker(args):
        ss, ns = args
        rng = np.random.default_rng(ss); recs = []
        for _ in range(ns):
            perm = rng.permutation(cn); disc = perm[:half]
            test = np.setdiff1d(np.arange(n), disc)
            core = Xp[disc].mean(0) > 0.5
            yt = Xp[test][:, core].mean(1)
            rec = {"size": int(core.sum())}
            for t, conn in TERMS.items():
                o, okb, okf = ames_for(yt, test, g[test], conn, with_se=True)
                for (mdl, nm), (est, se) in o.items():
                    ok = okb if mdl == "beta" else okf
                    rec[(mdl, t, nm)] = (est, 2 * stats.norm.sf(abs(est / se))) if ok else (np.nan, np.nan)
            recs.append(rec)
        return recs

    ch = C.spawn(2026111812); sizes = [len(x) for x in np.array_split(np.arange(500), C.WORKERS)]
    with Pool(C.WORKERS) as pool:
        SPL = sum(pool.map(ctrl_worker, list(zip(ch, sizes))), [])
    rows = []
    for mdl in ("beta", "fractional_logit"):
        for t in TERMS:
            for nm in C.CNAMES:
                e = np.array([s[(mdl, t, nm)][0] for s in SPL]); p = np.array([s[(mdl, t, nm)][1] for s in SPL])
                ok = np.isfinite(e)
                rows.append(dict(model=mdl, terms=t, contrast=nm, ame_median_pp=np.median(e[ok]), ame_lo_pp=np.percentile(e[ok], 2.5),
                                 ame_hi_pp=np.percentile(e[ok], 97.5), share_p_below_05=(p[ok] < 0.05).mean(),
                                 share_p_below_05_and_negative=((p[ok] < 0.05) & (e[ok] < 0)).mean(),
                                 supported=(p[ok] < 0.05).mean() > 0.5, core_size_median=np.median([s["size"] for s in SPL]), failed=int((~ok).sum())))
                res[("ctrl", mdl, t, nm)] = (e, p)
    cdf = pd.DataFrame(rows); cdf.to_csv(C.OUT / "a2_beta_ame_controls_only.csv", index=False)
    np.savez_compressed(C.OUT / "a2_ctrl_splits.npz", **{"|".join(k[1:]) + "|e": v[0] for k, v in res.items() if k[0] == "ctrl"},
                        **{"|".join(k[1:]) + "|p": v[1] for k, v in res.items() if k[0] == "ctrl"})
    print(cdf.round(4).to_string(), round(time.time() - T0), "s", flush=True)

# ================================================================== 2. mediation
VARIANTS = {"main": (("density", "logS"), ()),
            "confounders_eTIV_MTLratio_WMDice": (("density", "logS"), ("etiv", "mtl", "wmd")),
            "mediator_mu_x_total_SIFT2": (("density", "logmuS"), ())}
QN = ["TE", "NDE", "NIE_joint", "IE_density", "IE_sift2", "TE_lin", "NDE_lin", "NIE_lin", "IE_density_lin", "IE_sift2_lin",
      "proportion_mediated_beta", "proportion_mediated_linear", "a_density", "a_sift2", "b_density_lin", "b_sift2_lin",
      "b_density_beta_logit", "b_sift2_beta_logit"]
MKEYS = [(v, nm, q) for v in VARIANTS for nm in C.CNAMES for q in QN]


def mediation_once(idx, variant):
    """All mediation quantities for one sample (indices into the primary sample). Effects as coverage share (not pp)."""
    meds, conf = VARIANTS[variant]
    m = idx.size; gx = g[idx]
    base = [np.ones(m), (gx == "MCI").astype(float), (gx == "AD").astype(float), age[idx], fem[idx], edu[idx], ge[idx], ph[idx]] + [VAR[c][idx] for c in conf]
    Xm = np.column_stack(base)                             # mediator model design (raw units; OLS is invariant)
    M = np.column_stack([VAR[c][idx] for c in meds])
    A = np.linalg.lstsq(Xm, M, rcond=None)[0]              # columns = mediators
    Rm = M - Xm @ A
    # outcome beta model: standardised continuous terms
    Xo = design(idx, gx, meds, conf)
    th, _, ok = Mo.beta_fit(Xo, squeeze(y[idx]))
    if not ok:
        return None
    k = Xo.shape[1]; bb = th[:k]
    sds = np.array([VAR[c][idx].std() for c in meds]); mus = np.array([VAR[c][idx].mean() for c in meds])
    bm = bb[8:8 + len(meds)] / sds                         # per mediator unit (logit)
    # non-mediator part of the outcome linear predictor, with diagnosis set to x
    Xc = Xo.copy(); Xc[:, 8:8 + len(meds)] = 0.0
    const = -bm @ mus
    v = Rm @ bm                                            # residual part, per j

    def mhat(grp):
        Z = Xm.copy(); Z[:, 1] = float(grp == "MCI"); Z[:, 2] = float(grp == "AD"); return Z @ A

    MH = {grp: mhat(grp) for grp in C.GROUPS}
    U0 = {grp: set_dx(Xc, grp) @ bb + const for grp in C.GROUPS}
    cache = {}

    def Q(x, x1, x2):
        if (x, x1, x2) not in cache:
            u = U0[x] + bm[0] * MH[x1][:, 0] + bm[1] * MH[x2][:, 1]
            cache[(x, x1, x2)] = expit(u[:, None] + v[None, :]).mean()
        return cache[(x, x1, x2)]

    f = m / (m - 1)
    # linear outcome model (raw coverage share, raw mediator units)
    Xl = np.column_stack([Xm, M]); cl = np.linalg.lstsq(Xl, y[idx], rcond=None)[0]
    bl = cl[-len(meds):]
    out = {}
    coef = lambda vec, grp: 0.0 if grp == "CN" else vec[1 if grp == "MCI" else 2]
    for (a, b), nm in zip(C.CONTRASTS, C.CNAMES):
        TE = f * (Q(b, b, b) - Q(a, a, a)); NDE = f * (Q(b, a, a) - Q(a, a, a)); NIE = f * (Q(b, b, b) - Q(b, a, a))
        IEd = f * (Q(b, b, a) - Q(b, a, a)); IEs = f * (Q(b, a, b) - Q(b, a, a))
        ad = coef(A[:, 0], b) - coef(A[:, 0], a); as_ = coef(A[:, 1], b) - coef(A[:, 1], a)
        cp = coef(cl, b) - coef(cl, a)
        IEdl, IEsl = ad * bl[0], as_ * bl[1]
        NIEl = IEdl + IEsl; TEl = cp + NIEl
        vals = dict(TE=TE, NDE=NDE, NIE_joint=NIE, IE_density=IEd, IE_sift2=IEs, TE_lin=TEl, NDE_lin=cp, NIE_lin=NIEl,
                    IE_density_lin=IEdl, IE_sift2_lin=IEsl, proportion_mediated_beta=NIE / TE, proportion_mediated_linear=NIEl / TEl,
                    a_density=ad, a_sift2=as_, b_density_lin=bl[0], b_sift2_lin=bl[1], b_density_beta_logit=bm[0], b_sift2_beta_logit=bm[1])
        for q in QN:
            out[(variant, nm, q)] = vals[q]
    return out


if "med" in PARTS:
    allidx = np.arange(n)
    MPOINT = {}
    for vname in VARIANTS:
        MPOINT.update(mediation_once(allidx, vname))

    def med_worker(args):
        ss, nb = args
        rng = np.random.default_rng(ss); out = np.full((nb, len(MKEYS)), np.nan); fails = {v: 0 for v in VARIANTS}
        for b in range(nb):
            idx = C.strat_indices(g, rng)
            for vname in VARIANTS:
                o = mediation_once(idx, vname)
                if o is None:
                    fails[vname] += 1; continue
                for kk, val in o.items():
                    out[b, MKEYS.index(kk)] = val
        return out, fails

    ch = C.spawn(2026111813); sizes = [len(x) for x in np.array_split(np.arange(MED_B), C.WORKERS)]
    with Pool(C.WORKERS) as pool:
        rr = pool.map(med_worker, list(zip(ch, sizes)))
    MB = np.vstack([r[0] for r in rr]); MF = {v: sum(r[1][v] for r in rr) for v in VARIANTS}
    np.savez_compressed(C.OUT / "a2_med_boot.npz", boot=MB, keys=np.array(["|".join(k) for k in MKEYS]))
    rows = []
    for kk in MKEYS:
        vv = MB[:, MKEYS.index(kk)]; vv = vv[np.isfinite(vv)]
        lo, hi = np.percentile(vv, [2.5, 97.5])
        rows.append(dict(variant=kk[0], contrast=kk[1], quantity=kk[2], estimate=MPOINT[kk], boot_lo=lo, boot_hi=hi,
                         call="below 0" if hi < 0 else ("above 0" if lo > 0 else "includes 0"), n_boot=vv.size, failed=MF[kk[0]]))
    mdf = pd.DataFrame(rows)
    mdf.to_csv(C.OUT / "a2_mediation.csv", index=False)
    rd = []
    for vname in VARIANTS:
        for nm in C.CNAMES:
            s = mdf[(mdf.variant == vname) & (mdf.contrast == nm)].set_index("quantity")
            r = dict(variant=vname, contrast=nm, **{f"{q}_call": s.loc[q, "call"] for q in ("TE", "NDE", "NIE_joint", "IE_density", "IE_sift2")})
            for q, ql in (("TE", "TE_lin"), ("NDE", "NDE_lin"), ("NIE_joint", "NIE_lin")):
                r[f"agree_beta_linear_{q}"] = bool(np.sign(s.loc[q, "estimate"]) == np.sign(s.loc[ql, "estimate"]) and s.loc[q, "call"] == s.loc[ql, "call"])
            r["proportion_mediated_reported"] = s.loc["TE", "call"] != "includes 0"
            rd.append(r)
    pd.DataFrame(rd).to_csv(C.OUT / "a2_mediation_reading.csv", index=False)
    print(mdf[mdf.quantity.isin(["TE", "NDE", "NIE_joint", "IE_density", "IE_sift2", "proportion_mediated_beta"])].round(5).to_string(), flush=True)
    print("med fails", MF, round(time.time() - T0), "s", flush=True)

# ================================================================== 3. expected-coverage null
if "null" in PARTS:
    PB = np.zeros((n, NE)); PD = np.zeros((n, NE))       # per participant, per edge: k_s/n_s (bins) and k/n (bins x decile)
    for r, p in enumerate(ip):
        bins = BINS[p]
        for s in np.unique(bins[bins >= 0]):
            m = np.flatnonzero(bins == s); ns = m.size
            ks = Xp[r, m].sum()
            PB[r, m] = ks / ns
            o = np.lexsort((m, W[p, m]))                  # ascending weight, ties: lower edge index first
            rank = np.empty(ns, int); rank[o] = np.arange(ns)
            dec = (10 * rank) // ns
            for d_ in range(10):
                mm = m[dec == d_]
                if mm.size:
                    PD[r, mm] = Xp[r, mm].sum() / mm.size
    covs = np.column_stack([age, fem, edu])

    def oed(core, rows_):
        O_ = Xp[rows_][:, core].mean(1); Eb = PB[rows_][:, core].mean(1); Ed = PD[rows_][:, core].mean(1)
        return {"observed": O_, "expected_bins": Eb, "observed_minus_expected_bins": O_ - Eb,
                "expected_bins_x_decile": Ed, "observed_minus_expected_bins_x_decile": O_ - Ed}

    nrows = []
    vals = oed(CORE, np.arange(n))
    pd.DataFrame({"row": ip, "group": g, "coverage": y, "density": dens, "log_total_sift2": logS, "log_mu_total_sift2": logmuS,
                  "expected_bins": vals["expected_bins"], "expected_bins_x_decile": vals["expected_bins_x_decile"]}).to_csv(C.OUT / "a2_per_participant.csv", index=False)
    for qn, v in vals.items():
        tab = C.c2_table(v, g, covs)
        for (a, b), nm in zip(C.CONTRASTS, C.CNAMES):
            nrows.append(dict(core="pooled 193", quantity=qn, contrast=nm, mean_first=v[g == a].mean(), mean_second=v[g == b].mean(),
                              delta=tab[nm][0], p=tab[nm][1], q=tab[nm][2]))

    def null_worker(args):
        ss, ns = args
        rng = np.random.default_rng(ss); recs = []
        for _ in range(ns):
            perm = rng.permutation(cn); disc = perm[:half]
            test = np.setdiff1d(np.arange(n), disc); gt = g[test]
            core = Xp[disc].mean(0) > 0.5
            rec = {}
            for qn, v in oed(core, test).items():
                rr_ = C.c2_contrasts(C.c2_adjust(v, gt, covs[test]), gt)
                for (a, b), nm in zip(C.CONTRASTS, C.CNAMES):
                    rec[(qn, nm)] = (rr_[nm][0], rr_[nm][1], v[gt == a].mean(), v[gt == b].mean())
            recs.append(rec)
        return recs

    ch = C.spawn(2026111814); sizes = [len(x) for x in np.array_split(np.arange(500), C.WORKERS)]
    with Pool(C.WORKERS) as pool:
        NS = sum(pool.map(null_worker, list(zip(ch, sizes))), [])
    SUP = {}
    for qn in vals:
        for nm in C.CNAMES:
            a_ = np.array([s[(qn, nm)] for s in NS])
            sup = (a_[:, 1] < 0.05).mean() > 0.5; SUP[(qn, nm)] = sup
            nrows.append(dict(core="controls-only", quantity=qn, contrast=nm, mean_first=a_[:, 2].mean(), mean_second=a_[:, 3].mean(),
                              delta=np.median(a_[:, 0]), delta_lo=np.percentile(a_[:, 0], 2.5), delta_hi=np.percentile(a_[:, 0], 97.5),
                              share_p_below_05=(a_[:, 1] < 0.05).mean(), supported=sup))
            res[("null", qn, nm)] = a_
    ndf = pd.DataFrame(nrows); ndf.to_csv(C.OUT / "a2_expected_coverage_null.csv", index=False)
    np.savez_compressed(C.OUT / "a2_null_splits.npz", **{f"{k[1]}|{k[2]}": v for k, v in res.items() if k[0] == "null"})

    def nread(o, e, d):
        if not o: return "no coverage difference supported in this contrast; nothing to decompose"
        if d and not e: return "the difference lies in which edges carry the exceptions, not in how many exceptions the length bins hold"
        if e and not d: return "the difference follows how many exceptions the length bins hold (and which core edges are present)"
        if e and d: return "both"
        return "neither part alone is supported"
    rrows = []
    for nm in C.CNAMES:
        for lab, suf in (("bins (primary)", "bins"), ("bins x weight decile (alternative)", "bins_x_decile")):
            rrows.append(dict(contrast=nm, null=lab, reading=nread(SUP[("observed", nm)], SUP[(f"expected_{suf}", nm)], SUP[(f"observed_minus_expected_{suf}", nm)])))
    pd.DataFrame(rrows).to_csv(C.OUT / "a2_expected_coverage_reading.csv", index=False)
    print(ndf.round(4).to_string(), flush=True); print(pd.DataFrame(rrows).to_string(), round(time.time() - T0), "s", flush=True)

# ================================================================== 4. within site
if "site" in PARTS:
    covs = np.column_stack([age, fem, edu]); site = D["site"][ip]
    wr = []
    for lev, ex in (("cov", None), ("cov_conn", np.column_stack([dens, logS]))):
        for nm, v in C.within_site(100 * y, g, covs, site, ex).items():
            wr.append(dict(level=lev, contrast=nm, est=v[0], lo=v[1], hi=v[2], p=v[3]))
    pd.DataFrame(wr).to_csv(C.OUT / "a2_within_site.csv", index=False)
print("done", round(time.time() - T0), "s", flush=True)
