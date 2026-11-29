"""Follow-up: pooled-sample coverage adjusted for edge density and total SIFT2 weight (Phase 3 F, condition P0), per ruler.

Own code, from this check's own exception flags (rulers_check.py, float32 edge-cache lengths as Phase 3 reads them).
Pooled sample = in the analysis cohort, with matrices, CN / MCI / AD at the scan (656). Core = edges exceptional in > 50% of
that sample (the P0 core). Coverage = share of core edges a participant has as exceptions. Phase 3 F for P0 adjusts for
edge density and log total SIFT2 weight only (P0 has no age / sex / education adjustment). Sensitivities (not in the run):
+ age, sex, education; + ADNI phase; the primary-defined core applied to the pooled sample; the pooled adjustment within the
primary sample's participants only. Everything is deterministic (no random stream). Writes out/pooled_F.csv / .json.
"""
import chk_common as K
import numpy as np, pandas as pd

cov, qc = K.covariates("MNI")
lab = cov.group.isin(K.LABELLED).values
rows, rep = [], {}


def adjust1(y, g, Z):
    return K.adjust_cols(y[:, None], g, Z, min_ok=1)[:, 0] if Z is not None else y


def res(y, g):
    out = []
    for a, b in K.CONTRASTS:
        out.append((f"{a}-{b}", K.cliff(y[g == a], y[g == b]), K.brunner_munzel_p(y[g == a], y[g == b])))
    return out


for r in ("MNI", "PP", "CTRL"):
    E = np.load(K.RUN[r] / "phase2/edges_uniform_v3.npz", allow_pickle=True)
    L, W = E["len"].astype(float), E["fd"].astype(float)
    X = np.load(K.OUT / f"exc_{r}.npz")["v32"]
    has = np.isfinite(L).any(1) & (qc.in_cohort.values == 1)
    P0 = has & lab
    P2 = P0 & (cov.phase.values == "ADNI-3") & (qc.qc_fail.values == 0)
    core0 = X[P0].mean(0) > 0.5; core2 = X[P2].mean(0) > 0.5
    density = (np.isfinite(L) & np.isfinite(W)).mean(1) if r == "PP" else np.isfinite(W).mean(1)
    total_w = np.log(np.nansum(W, 1))
    g0 = cov.group.values[P0]
    phase = cov.phase.values[P0]
    ph = np.column_stack([(phase == p_).astype(float) for p_ in ("ADNI-2", "ADNI-4")])
    Zc = cov.loc[P0, K.COVS].values.astype(float)
    M0 = np.column_stack([density[P0], total_w[P0]])
    rep[r] = dict(n_pooled={k: int((g0 == k).sum()) for k in ("CN", "MCI", "AD")}, core_pooled=int(core0.sum()), core_primary=int(core2.sum()),
                  shared=int((core0 & core2).sum()), covariates_complete_pooled=int(np.isfinite(Zc).all(1).sum()),
                  density_mean_by_group={k: float(density[P0][g0 == k].mean()) for k in ("CN", "MCI", "AD")})
    variants = [
        ("unadjusted (C0)", core0, None, None),
        ("+ density + total weight (Phase 3 F, P0)", core0, M0, None),
        ("+ age, sex, education + density + total weight", core0, np.column_stack([Zc, M0]), None),
        ("+ ADNI phase + density + total weight", core0, np.column_stack([ph, M0]), None),
        ("+ age, sex, education + ADNI phase + density + total weight", core0, np.column_stack([Zc, ph, M0]), None),
        ("primary-defined core, + density + total weight", core2, M0, None),
    ]
    for name, core, Z, _ in variants:
        y = X[P0][:, core].mean(1)
        ok = np.isfinite(Z).all(1) if Z is not None else np.ones(len(y), bool)
        for c, d, p in res(adjust1(y[ok], g0[ok], Z[ok] if Z is not None else None), g0[ok]):
            rows.append(dict(ruler=r, sample="pooled", core=f"{'pooled' if core is core0 else 'primary'}-defined ({int(core.sum())})",
                             adjustment=name, contrast=c, delta=d, p=p, n=int(ok.sum())))
    # the same pooled adjustment within the primary sample's participants (P0 core), for the contrast with the primary result
    sel = P2
    g2 = cov.group.values[sel]; y = X[sel][:, core0].mean(1)
    for c, d, p in res(adjust1(y, g2, np.column_stack([density[sel], total_w[sel]])), g2):
        rows.append(dict(ruler=r, sample="primary", core=f"pooled-defined ({int(core0.sum())})", adjustment="+ density + total weight (no age, sex, education)",
                         contrast=c, delta=d, p=p, n=int(sel.sum())))
    # the run's file
    F = K.rcsv(K.RUN[r] / "phase3/results/F_connectivity_adjusted_uniform_v3.csv")
    F = F[(F.condition == "P0") & (F.adjustment == "+ edge density + total weight")].set_index("contrast")
    mine = pd.DataFrame([x for x in rows if x["ruler"] == r and x["adjustment"].startswith("+ density + total weight (Phase 3 F")]).set_index("contrast")
    rep[r]["run_P0_F"] = {c: dict(delta=float(F.loc[c, "delta"]), p=float(F.loc[c, "p"])) for c in K.CT}
    rep[r]["max_abs_diff_delta_vs_run"] = float(np.abs(mine.delta - F.delta.reindex(mine.index)).max())
    rep[r]["max_rel_diff_p_vs_run"] = float((np.abs(mine.p - F.p.reindex(mine.index)) / F.p.reindex(mine.index)).max())
D = pd.DataFrame(rows); D.to_csv(K.OUT / "pooled_F.csv", index=False)
K.dump(rep, "pooled_F.json")
pd.set_option("display.width", 250)
print(D.round(4).to_string())
print(K.json.dumps(rep, indent=1))

# ---- where the pooled-vs-primary difference comes from: subsets of the pooled sample (same P0 core, + density + total weight)
sub_rows = []
for r in ("MNI", "PP", "CTRL"):
    E = np.load(K.RUN[r] / "phase2/edges_uniform_v3.npz", allow_pickle=True)
    L, W = E["len"].astype(float), E["fd"].astype(float)
    X = np.load(K.OUT / f"exc_{r}.npz")["v32"]
    P0 = np.isfinite(L).any(1) & (qc.in_cohort.values == 1) & lab
    core0 = X[P0].mean(0) > 0.5
    density = (np.isfinite(L) & np.isfinite(W)).mean(1) if r == "PP" else np.isfinite(W).mean(1)
    total_w = np.log(np.nansum(W, 1))
    covg = X[:, core0].mean(1)
    ph = cov.phase.values; qf = qc.qc_fail.values
    for name, sel in (("pooled without ADNI-2", P0 & (ph != "ADNI-2")), ("pooled without QC failures", P0 & (qf == 0)),
                      ("ADNI-3 only, QC failures kept", P0 & (ph == "ADNI-3"))):
        g = cov.group.values[sel]
        for c, d, p in res(adjust1(covg[sel], g, np.column_stack([density[sel], total_w[sel]])), g):
            sub_rows.append(dict(ruler=r, subset=name, n=int(sel.sum()), contrast=c, delta=d, p=p))
    # AD participants only: ADNI-2 vs ADNI-3 (adjusted for density and total weight; positive = lower coverage in ADNI-3)
    ad = P0 & (cov.group.values == "AD") & np.isin(ph, ["ADNI-2", "ADNI-3"])
    y = covg[ad]; Z = np.column_stack([density[ad], total_w[ad]]); gp = ph[ad]
    D_ = np.column_stack([np.ones(ad.sum()), (gp == "ADNI-3").astype(float), Z - Z.mean(0)])
    beta = np.linalg.lstsq(D_, y, rcond=None)[0]; ya = y - (Z - Z.mean(0)) @ beta[2:]
    sub_rows.append(dict(ruler=r, subset="AD only: ADNI-2 vs ADNI-3", n=int(ad.sum()), contrast="ADNI-2 vs ADNI-3",
                         delta=K.cliff(ya[gp == "ADNI-2"], ya[gp == "ADNI-3"]), p=K.brunner_munzel_p(ya[gp == "ADNI-2"], ya[gp == "ADNI-3"])))
SB = pd.DataFrame(sub_rows); SB.to_csv(K.OUT / "pooled_F_subsets.csv", index=False)
print(SB.round(4).to_string())
