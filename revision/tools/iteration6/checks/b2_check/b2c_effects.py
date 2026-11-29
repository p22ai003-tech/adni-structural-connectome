"""C2 group effects for (a), (b), (a_nn), d = b - a, d_nn = b - a_nn and the network keep share; R1, R2 (retained share rho
with the paired participant bootstrap), R3 and the interpolation-matched sensitivity, from this check's own network values
(out/b2c_sessions.npz). Usage: python b2c_effects.py [n_extra_seeds]   -> out/b2c_*.csv, out/b2c_rho_seeds.csv"""
import sys, json, time
import b2c_env as E
import numpy as np, pandas as pd
from scipy import stats
from joblib import Parallel, delayed

D = np.load(E.OUT / "b2c_sessions.npz", allow_pickle=True)
g = D["group"]; Z = D["Z"]
FEAT = [(n, m) for n in E.NETS for m in E.MEAS]


def block(v):
    if v == "d": return (D["b"] - D["a"]).reshape(589, -1)
    if v == "dnn": return (D["b"] - D["ann"]).reshape(589, -1)
    if v == "keep": return D["keep"]
    return D[v].reshape(589, -1)


def cols(v): return [(n, "keep") for n in E.NETS] if v == "keep" else FEAT


def adjust(X):
    """Phase 1's C2 adjustment: per column, complete cases (>= 20), value ~ 1 + MCI + AD + centred covariates; the covariate
    part is subtracted (CN-reference dummies; Phase 1 uses AD-reference, same column space)."""
    Zc = Z - Z.mean(0); Dm = np.column_stack([np.ones(len(g)), g == "MCI", g == "AD", Zc]).astype(float)
    out = np.full_like(X, np.nan)
    for c in range(X.shape[1]):
        ok = np.isfinite(X[:, c])
        if ok.sum() < 20: continue
        bz = np.linalg.lstsq(Dm[ok], X[ok, c], rcond=None)[0][3:]
        out[ok, c] = X[ok, c] - Zc[ok] @ bz
    return out


def cliff(a, b):
    a = a[np.isfinite(a)]; b = np.sort(b[np.isfinite(b)])
    if len(a) < 3 or len(b) < 3: return np.nan
    lt = np.searchsorted(b, a, "left"); gt = len(b) - np.searchsorted(b, a, "right")
    return (lt.sum() - gt.sum()) / (len(a) * len(b))


def bmp(a, b):
    a = a[np.isfinite(a)]; b = b[np.isfinite(b)]
    if len(a) < 3 or len(b) < 3: return np.nan
    with np.errstate(all="ignore"):
        p = stats.brunnermunzel(a, b).pvalue
    return float(p) if np.isfinite(p) else np.nan


def bh(p):
    p = np.asarray(p, float); q = np.full_like(p, np.nan); ok = np.isfinite(p)
    if ok.sum():
        pv = p[ok]; o = np.argsort(pv); n = len(pv)
        r = pv[o] * n / np.arange(1, n + 1); r = np.minimum.accumulate(r[::-1])[::-1]
        out = np.empty(n); out[o] = np.minimum(r, 1); q[ok] = out
    return q


def effects(v):
    X = block(v)
    elig = [c for c in range(X.shape[1]) if min(np.isfinite(X[g == k, c]).sum() for k in ("CN", "MCI", "AD")) >= 5]
    Xa = adjust(X); rows = []
    for c in elig:
        net, meas = cols(v)[c]
        for a, b in E.CONTRASTS:
            xa, xb = Xa[g == a, c], Xa[g == b, c]
            rows.append(dict(variant=v, network=net, measure=meas, contrast=f"{a}-{b}", delta=cliff(xa, xb), p=bmp(xa, xb),
                             n_first=int(np.isfinite(xa).sum()), n_second=int(np.isfinite(xb).sum())))
    R = pd.DataFrame(rows); R["q"] = np.nan
    for _, idx in R.groupby(["network", "measure"]).groups.items():
        R.loc[idx, "q"] = bh(R.loc[idx, "p"].values)
    return R, Xa, len(elig)


def rho_table(E_ref, E_b, Xref, Xb, ref, seed, B=2000, boot=True):
    """R2: per measure x contrast, S = networks with q_ref < 0.05, s = sign(delta_ref); rho = sum s delta_b / sum s delta_ref.
    Paired bootstrap: one generator per call (seed), contrasts in order, per resample one draw within each of the two groups,
    shared by the four measures and by ref and b (same participants)."""
    rng = np.random.default_rng(seed); rows = []
    jcol = {f: k for k, f in enumerate(FEAT)}
    for a, b in E.CONTRASTS:
        ct = f"{a}-{b}"; ia, ib = np.flatnonzero(g == a), np.flatnonzero(g == b)
        draws = [(rng.choice(ia, len(ia)), rng.choice(ib, len(ib))) for _ in range(B)] if boot else []
        for m in E.MEAS:
            r_ = E_ref[(E_ref.contrast == ct) & (E_ref.measure == m)].set_index("network")
            b_ = E_b[(E_b.contrast == ct) & (E_b.measure == m)].set_index("network")
            S = [n for n in E.NETS if n in r_.index and r_.loc[n, "q"] < 0.05]
            rec = dict(reference=ref, measure=m, contrast=ct, S=len(S), networks_S=";".join(S))
            if S:
                s = np.array([np.sign(r_.loc[n, "delta"]) for n in S]); dr = np.array([r_.loc[n, "delta"] for n in S])
                db = np.array([b_.loc[n, "delta"] if n in b_.index else np.nan for n in S])
                rho = np.sum(s * db) / np.sum(s * dr)
                cj = [jcol[(n, m)] for n in S]
                if boot:
                    bs = np.empty(B)
                    for t, (pa, pb) in enumerate(draws):
                        dr_ = np.array([cliff(Xref[pa, c], Xref[pb, c]) for c in cj]); db_ = np.array([cliff(Xb[pa, c], Xb[pb, c]) for c in cj])
                        bs[t] = np.sum(s * db_) / np.sum(s * dr_)
                    lo, hi = np.nanpercentile(bs, [2.5, 97.5])
                else:
                    lo = hi = np.nan
                lost = [n for n in S if not (n in b_.index and b_.loc[n, "q"] < 0.05 and np.sign(b_.loc[n, "delta"]) == np.sign(r_.loc[n, "delta"]))]
                if lo >= 0.80 and not lost: w = "holds under white-matter-restricted sampling"
                elif lo >= 0.80: w = f"holds in size; {len(lost)} of {len(S)} networks fall below q < 0.05"
                elif hi < 0.80: w = "smaller under white-matter-restricted sampling"
                else: w = "not settled"
                rec.update(rho=rho, lo=lo, hi=hi, wording=w, lost=";".join(lost), sum_sdelta_ref=float(np.sum(s * dr)), sum_sdelta_b=float(np.sum(s * db)))
            else:
                rec.update(rho=np.nan, lo=np.nan, hi=np.nan, wording="S empty", lost="")
            outside = [n for n in E.NETS if n in b_.index and b_.loc[n, "q"] < 0.05 and n not in S]
            rec["b_significant_outside_S"] = ";".join(outside)
            rec["count_q_ref"] = len(S); rec["count_q_b"] = int((b_.q < 0.05).sum())
            rows.append(rec)
    return pd.DataFrame(rows)


if __name__ == "__main__":
    t0 = time.time(); nseeds = int(sys.argv[1]) if len(sys.argv) > 1 else 0
    EF, XA, nel = {}, {}, {}
    for v in ("a", "b", "ann", "d", "dnn", "keep"):
        EF[v], XA[v], nel[v] = effects(v)
    pd.concat(EF.values()).to_csv(E.OUT / "b2c_effects.csv", index=False)
    # R1
    pap = pd.read_csv(E.P1 / "effects_long.csv"); pap = pap[pap.condition.str.startswith("C2") & (pap.kind == "WB")]
    pap = pap[pap.network.isin(E.NETS)]
    m = EF["a"].merge(pap[["network", "measure", "contrast", "delta", "q"]], on=["network", "measure", "contrast"], suffixes=("_a", "_paper"))
    sig = m[m.q_paper < 0.05]
    cnt = m.groupby(["measure", "contrast"]).apply(lambda d: pd.Series(dict(paper=int((d.q_paper < .05).sum()), a=int((d.q_a < .05).sum()))), include_groups=False)
    cnt["diff"] = cnt.a - cnt.paper
    r1 = dict(cells=len(m), paper_sig_cells=len(sig), sign_disagreements=int((np.sign(sig.delta_a) != np.sign(sig.delta_paper)).sum()),
              max_count_diff=int(cnt["diff"].abs().max()), median_abs_delta_diff=float((m.delta_a - m.delta_paper).abs().median()),
              pearson_r=float(np.corrcoef(m.delta_a, m.delta_paper)[0, 1]))
    r1["reproduces"] = bool(r1["sign_disagreements"] == 0 and r1["max_count_diff"] <= 2)
    m.to_csv(E.OUT / "b2c_r1_cells.csv", index=False); cnt.to_csv(E.OUT / "b2c_r1_counts.csv")
    # R2 and sensitivity, spec seed
    r2 = rho_table(EF["a"], EF["b"], XA["a"], XA["b"], "a", 20261118)
    sens = rho_table(EF["ann"], EF["b"], XA["ann"], XA["b"], "a_nn", 20261118)
    pd.concat([r2, sens]).to_csv(E.OUT / "b2c_rho.csv", index=False)
    json.dump(dict(R1=r1, eligible=nel, seconds=round(time.time() - t0)), open(E.OUT / "b2c_summary.json", "w"), indent=1)
    print(json.dumps(r1, indent=1)); print(cnt.to_string())
    print(pd.concat([r2, sens])[["reference", "measure", "contrast", "S", "rho", "lo", "hi", "wording", "lost", "b_significant_outside_S"]].round(3).to_string())
    if nseeds:
        seeds = [1000 + k for k in range(nseeds)]
        res = Parallel(n_jobs=min(E.WORKERS, nseeds), batch_size=1)(
            delayed(rho_table)(EF[ref], EF["b"], XA[ref], XA["b"], lab, s) for s in seeds for ref, lab in (("a", "a"), ("ann", "a_nn")))
        k = 0; allr = []
        for s in seeds:
            for _ in range(2): res[k]["seed"] = s; allr.append(res[k]); k += 1
        pd.concat(allr).to_csv(E.OUT / "b2c_rho_seeds.csv", index=False)
    print(f"{time.time() - t0:.0f} s")
