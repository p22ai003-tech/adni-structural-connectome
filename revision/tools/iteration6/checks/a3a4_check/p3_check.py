"""Exception core and its coverage under each ruler, from this check's own exception flags (rulers_check.py).

- Core (SPEC_A3 3): edges exceptional in more than half of the pooled labelled cohort (Phase 3 P0: in the analysis cohort, with
  matrices, CN/MCI/AD at the scan), flags from the float32 edge cache as Phase 3 reads it. Compared with the root's
  core_edges file; sizes, Jaccard and Dice between the three cores; length mix by the MNI classes and by each ruler's own
  classes (edge median length over participants, as the core file reports it).
- The Phase 1 version of the core (stage 17's flags, frequency over the whole analysis-tree cohort including unlabelled
  participants), which feeds Phase 1's coverage feature.
- Coverage = share of core edges a participant has as exceptions. Primary sample, adjusted for age, sex, education (Table 6's
  statistic): Cliff's delta, Brunner-Munzel p, BH over the three contrasts; pooled unadjusted (C0) too.
- Held-out-CN version (Phase 3 B, 500 splits): the engine's stream replayed (its consumption depends only on array lengths)
  and an independent stream.
- + density + total SIFT2 weight (Phase 3 F): note that Phase 3 computes it on the core defined in the primary sample.
Writes out/p3_check.json and out/p3_rows.csv.
"""
import sys
import chk_common as K
import numpy as np, pandas as pd

cov, qc = K.covariates("MNI")
sids = np.array(cov.index)
Eown = np.load(K.OUT / "edges_own.npz")
mni = Eown["mni"]; th_mni = K.json.load(open(K.OUT / "rulers_check.json"))
CT = K.CONTRASTS


def adjust1(y, g, Z):
    if Z is None:
        return y
    return K.adjust_cols(y[:, None], g, Z, min_ok=1)[:, 0]


def contrasts(y, g):
    return {f"{a}-{b}": (K.cliff(y[g == a], y[g == b]), K.brunner_munzel_p(y[g == a], y[g == b])) for a, b in CT}


def jd(a, b):
    i = (a & b).sum(); u = (a | b).sum()
    return int(i), i / u, 2 * i / (a.sum() + b.sum())


rep, rows, cores, cores_p1 = {}, [], {}, {}
for r in ("MNI", "PP", "CTRL"):
    X = np.load(K.OUT / f"exc_{r}.npz")
    X32, X64 = X["v32"], X["v64"]
    E = np.load(K.RUN[r] / "phase2/edges_uniform_v3.npz", allow_pickle=True)
    L, W = E["len"].astype(float), E["fd"].astype(float)
    lab = cov.group.isin(K.LABELLED).values
    has = np.isfinite(L).any(1) & (qc.in_cohort.values == 1)
    P0 = has & lab
    P2 = has & lab & (cov.phase.values == "ADNI-3") & (qc.qc_fail.values == 0)
    out = {"n_P0": int(P0.sum()), "n_P2": int(P2.sum())}
    core = X32[P0].mean(0) > 0.5
    cores[r] = core
    cf = K.rcsv(K.RUN[r] / "phase3/results/core_edges_uniform_v3.csv")
    key = {(int(a) + 1, int(b) + 1): e for e, (a, b) in enumerate(zip(E["i"], E["j"]))}
    run_core = np.zeros(len(core), bool); run_core[[key[(i, j)] for i, j in zip(cf.i, cf.j)]] = True
    out["core_size"] = int(core.sum()); out["core_size_run"] = int(run_core.sum()); out["core_identical_to_run"] = bool((core == run_core).all())
    # Phase 1's core: stage 17 flags, frequency over the analysis-tree cohort (incl. participants without a label)
    tree = X["in_tree"]
    core_p1 = X64[tree].sum(0) / tree.sum() > 0.5
    cores_p1[r] = core_p1
    out["phase1_core_size"] = int(core_p1.sum()); out["phase1_core_equals_phase3_core"] = bool((core_p1 == core).all())
    # length mix
    e_idx = np.flatnonzero(core)
    q = th_mni["MNI"]
    out["mni_class_mix"] = [int((mni[e_idx] <= q["q1"]).sum()), int(((mni[e_idx] > q["q1"]) & (mni[e_idx] <= q["q3"])).sum()),
                            int((mni[e_idx] > q["q3"]).sum())]
    med = np.nanmedian(L[:, e_idx], 0); qq = th_mni[r]
    out["own_class_mix_by_median_length"] = [int((med <= qq["q1"]).sum()), int(((med > qq["q1"]) & (med <= qq["q3"])).sum()),
                                             int((med > qq["q3"]).sum())]
    out["median_length_equal_core_file"] = bool(np.allclose(np.sort(med), np.sort(cf.median_length_mm.values), rtol=0, atol=1e-4))
    # coverage: Table 6 statistic (primary, C2 adjustment) on the P0 core; pooled unadjusted (C0)
    covg = X32[:, core].mean(1)
    for cname, sel, adj in (("C2", P2, True), ("C0", P0, False)):
        g = cov.group.values[sel]; Z = cov.loc[sel, K.COVS].values.astype(float) if adj else None
        okz = np.isfinite(Z).all(1) if adj else np.ones(sel.sum(), bool)
        y = adjust1(covg[sel][okz], g[okz], Z[okz] if adj else None)
        res = contrasts(y, g[okz]); qv = K.bh([v[1] for v in res.values()])
        for (c, (d, p)), qq_ in zip(res.items(), qv):
            rows.append(dict(ruler=r, what=f"coverage {cname} (P0 core)", contrast=c, delta=d, p=p, q=qq_, n=f"{(g[okz] == c.split('-')[0]).sum()}/{(g[okz] == c.split('-')[1]).sum()}"))
    # Phase 1's coverage feature (stage 17 flags, Phase 1 core) vs the root's features_qc column
    covg1 = np.where(tree, X64[:, core_p1].sum(1) / max(core_p1.sum(), 1), np.nan)
    f1 = K.rcsv(K.RUN[r] / "phase1/features_qc.csv", index_col=0).reindex(sids)["COV|core|coverage"].values
    okc = np.isfinite(f1) & np.isfinite(covg1)
    out["phase1_coverage_feature_max_abs_diff"] = float(np.abs(f1[okc] - covg1[okc]).max()); out["phase1_coverage_nan_pattern_equal"] = bool((np.isfinite(f1) == np.isfinite(covg1)).all())
    g = cov.group.values[P2]; Z = cov.loc[P2, K.COVS].values.astype(float)
    y = adjust1(covg1[P2], g, Z); res = contrasts(y, g); qv = K.bh([v[1] for v in res.values()])
    for (c, (d, p)), qq_ in zip(res.items(), qv):
        rows.append(dict(ruler=r, what="coverage C2 (Phase 1 feature, Phase 1 core)", contrast=c, delta=d, p=p, q=qq_))
    # Phase 3 F: + edge density + total weight, on Phase 3's P2 core (defined in the primary sample) and on the P0 core
    density = (np.isfinite(L) & np.isfinite(W)).mean(1) if r == "PP" else np.isfinite(W).mean(1)
    total_w = np.log(np.nansum(W, 1))
    core2 = X32[P2].mean(0) > 0.5
    out["P2_core_size"] = int(core2.sum())
    for lab_, cset in (("Phase 3 F (P2 core)", core2), ("P0 core", core)):
        cg = X32[:, cset].mean(1)
        Zf = np.column_stack([Z, density[P2], total_w[P2]])
        res = contrasts(adjust1(cg[P2], g, Zf), g)
        for c, (d, p) in res.items():
            rows.append(dict(ruler=r, what=f"+ density + total weight, {lab_}", contrast=c, delta=d, p=p))
    # Phase 3 A, P2 own core (for the record)
    res = contrasts(adjust1(X32[:, core2].mean(1)[P2], g, Z), g)
    for c, (d, p) in res.items():
        rows.append(dict(ruler=r, what="coverage C2, P2 core (Phase 3 A)", contrast=c, delta=d, p=p))

    # ---- held-out CN (Phase 3 B, P2), the engine's stream replayed
    R = 500

    def run_B(rng, idx, g, Z, pub_core):
        cn = np.flatnonzero(g == "CN"); st = {c: [] for c in K.CT}
        for _ in range(R):
            perm = rng.permutation(cn); disc = perm[: len(cn) // 2]
            cc = X32[idx[disc]].mean(0) > 0.5
            test = np.setdiff1d(np.arange(len(idx)), disc)
            y_ = adjust1(X32[idx[test]][:, cc].mean(1), g[test], Z[test] if Z is not None else None)
            for c, (d, p) in contrasts(y_, g[test]).items():
                st[c].append((d, p))
        return st

    def skip_P0(rng, idx0, g0, core0):
        """Advance the stream over Phase 3 P0's B, C and E blocks (their consumption depends only on array lengths)."""
        cn0 = np.flatnonzero(g0 == "CN")
        for _ in range(R):
            rng.permutation(cn0)
        for label in ("whole sample", "CN only"):
            for _ in range(R):
                if label == "whole sample":
                    for k in ("CN", "MCI", "AD"):
                        rng.permutation(np.flatnonzero(g0 == k))
                else:
                    rng.permutation(cn0)
        dummy = np.arange(20)
        for _ in CT:
            for t in range(1000):
                for e in range(int(core0.sum())):
                    rng.choice(dummy)

    idx0 = np.flatnonzero(P0); idx2 = np.flatnonzero(P2)
    rng = np.random.default_rng(20261025)
    skip_P0(rng, idx0, cov.group.values[idx0], core)
    stB = run_B(rng, idx2, g, Z, core)
    Brun = K.rcsv(K.RUN[r] / "phase3/results/B_controls_only_split_uniform_v3.csv")
    Brun = Brun[Brun.condition == "P2"].set_index("contrast")
    rngi = np.random.default_rng(99)
    stI = run_B(rngi, idx2, g, Z, core)
    for c in K.CT:
        d = np.array([x[0] for x in stB[c]]); p = np.array([x[1] for x in stB[c]])
        di = np.array([x[0] for x in stI[c]]); pi = np.array([x[1] for x in stI[c]])
        rows.append(dict(ruler=r, what="held-out CN (P2), engine stream", contrast=c, delta=np.median(d), lo=np.percentile(d, 2.5),
                         hi=np.percentile(d, 97.5), share_p05=float((p < 0.05).mean()),
                         run_delta=Brun.loc[c, "delta_median"], run_lo=Brun.loc[c, "delta_lo"], run_hi=Brun.loc[c, "delta_hi"],
                         run_share=Brun.loc[c, "share_p_below_05"]))
        rows.append(dict(ruler=r, what="held-out CN (P2), independent stream", contrast=c, delta=np.median(di), lo=np.percentile(di, 2.5),
                         hi=np.percentile(di, 97.5), share_p05=float((pi < 0.05).mean())))
    rep[r] = out
    print(r, out, flush=True)

for a, b in (("MNI", "PP"), ("MNI", "CTRL"), ("PP", "CTRL")):
    s, j, d = jd(cores[a], cores[b])
    rep[f"overlap {a}-{b}"] = dict(shared=s, jaccard=j, dice=d)
    s, j, d = jd(cores_p1[a], cores_p1[b])
    rep[f"overlap {a}-{b} (Phase 1 cores)"] = dict(shared=s, jaccard=j, dice=d)
pd.DataFrame(rows).to_csv(K.OUT / "p3_rows.csv", index=False)
K.dump(rep, "p3_check.json")
print(K.json.dumps(rep, indent=1, default=float))
