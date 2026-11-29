"""Per session, from the per-streamline arrays and the assignments (not from matrices_b2.npz):
edge means for (a), (a_nn), (b) of FA, MD, RD, AxD and of the kept share m; network values (whole-brain recipe on the first
154 nodes, quartet rule) for each variant; session-level descriptive checks; and the comparison of the rebuilt edge means
with the run's matrices_b2.npz (every session). -> out/b2c_sessions.npz, out/b2c_edge_check.csv (rows = session positions)."""
import sys, time
import b2c_env as E
import numpy as np, pandas as pd
from joblib import Parallel, delayed

NET = E.net_of_nodes()
NN = 166


def edge_means(i, j, v, positive=True):
    """plain mean over assigned streamlines of the values that are finite and > 0 (positive=True, the recipe's rule for
    (a), (a_nn), (b)) or finite (positive=False: the kept share m and the CSF fraction, zeros included); symmetric."""
    g = np.isfinite(v) & (v > 0) if positive else np.isfinite(v)
    lin = np.concatenate([i[g] * NN + j[g], j[g] * NN + i[g]])
    w = np.concatenate([v[g], v[g]]).astype(np.float64)
    S = np.bincount(lin, weights=w, minlength=NN * NN).reshape(NN, NN)
    C = np.bincount(lin, minlength=NN * NN).reshape(NN, NN).astype(float)
    return np.divide(S, C, out=np.zeros_like(S), where=C > 0), C


def network_values(M):
    """whole-brain recipe on the first 154 nodes: node mean over off-diagonal edges with a finite value > 0, network mean of
    node means weighted by the node's edge count."""
    A = M[:E.N_NODES, :E.N_NODES]
    v = np.isfinite(A) & (A > 0); np.fill_diagonal(v, False)
    cnt = v.sum(1).astype(float); s = np.where(v, A, 0.0).sum(1)
    node = np.where(cnt > 0, s / np.maximum(cnt, 1), np.nan)
    out = np.full(len(E.NETS), np.nan)
    for k, net in enumerate(E.NETS):
        sel = (NET[:E.N_NODES] == net) & np.isfinite(node)
        if cnt[sel].sum() > 0: out[k] = (node[sel] * cnt[sel]).sum() / cnt[sel].sum()
    return out


def quartet(V):
    """V: 9 x 4 (FA, MD, RD, AxD). The quartet is set missing when FA > 1 or < 0.05, AxD < RD, or any diffusivity > 3e-3."""
    FA, MD, RD, AD = V[:, 0], V[:, 1], V[:, 2], V[:, 3]
    with np.errstate(invalid="ignore"):
        bad = (FA > 1) | (FA < 0.05) | (AD < RD) | (MD > E.FREE_WATER) | (AD > E.FREE_WATER) | (RD > E.FREE_WATER)
    V = V.copy(); V[bad] = np.nan
    return V, int(bad.sum())


def one(pos, unit):
    W = E.WORK / unit
    ass = np.load(W / "assignments_u8.npy").astype(np.int64)
    i, j = ass[:, 0], ass[:, 1]; ok = (i > 0) & (j > 0) & (i != j); i0, j0 = i[ok] - 1, j[ok] - 1
    Z = np.load(W / "matrices_b2.npz")
    res = dict(pos=pos, n_streamlines=len(ass), assigned_both=float(ok.mean()))
    nets = {}; diffs = {}
    for var in E.VARIANTS:
        V = np.full((len(E.NETS), 4), np.nan)
        for mi, m in enumerate(E.MEAS):
            x = np.load(W / f"{E.MKEY[m]}_{var}_f32.npy")[ok]
            M, C = edge_means(i0, j0, x)
            V[:, mi] = network_values(M)
            diffs[f"{E.MKEY[m]}_mean_{var}"] = float(np.abs(M - Z[f"{E.MKEY[m]}_mean_{var}"]).max())
            if var == "b" and m == "FA":
                diffs["n_b"] = float(np.abs(C - Z["n_b"]).max())
                Cb = C
            if var == "a" and m == "FA":
                Ca = C
        Vq, nbad = quartet(V); nets[var] = Vq; res[f"quartet_masked_{var}"] = nbad
    m_all = np.load(W / "keep_share_f32.npy")
    Mk, _ = edge_means(i0, j0, m_all[ok], positive=False); diffs["keep_share_mean"] = float(np.abs(Mk - Z["keep_share_mean"]).max())
    # count / len_mean
    _, Cc = edge_means(i0, j0, np.ones(ok.sum(), np.float32)); diffs["count"] = float(np.abs(Cc - Z["count"]).max())
    L = np.load(W / "lengths_f32.npy"); Ml, _ = edge_means(i0, j0, L[ok]); diffs["len_mean"] = float(np.abs(Ml - Z["len_mean"]).max())
    cs = np.load(W / "csf_mean_f32.npy"); Mc, _ = edge_means(i0, j0, cs[ok], positive=False); diffs["csf_mean"] = float(np.abs(Mc - Z["csf_mean"]).max())
    keepnet = network_values(Mk)
    # descriptive checks
    fb = np.load(W / "fa_b_f32.npy")
    res.update(keep_share_mean=float(np.nanmean(m_all)), share_no_kept_point=float((m_all == 0).mean()),
               b_missing_iff_m0=bool(np.array_equal(~np.isfinite(fb), m_all == 0)),
               share_b_nan=float((~np.isfinite(fb)).mean()))
    iu = np.triu_indices(E.N_NODES, 1)
    ea = Ca[:E.N_NODES, :E.N_NODES][iu] > 0; eb = Cb[:E.N_NODES, :E.N_NODES][iu] > 0
    res.update(edges_a=int(ea.sum()), edges_b=int(eb.sum()), edges_lost_b=int((ea & ~eb).sum()), share_edges_lost_b=float((ea & ~eb).sum() / max(ea.sum(), 1)))
    res.update({f"maxdiff_{k}": v for k, v in diffs.items()})
    return res, nets, keepnet


if __name__ == "__main__":
    t0 = time.time(); units, cv = E.sessions()
    out = Parallel(n_jobs=E.WORKERS, batch_size=1)(delayed(one)(p, u) for p, u in enumerate(units))
    R = pd.DataFrame([o[0] for o in out]).sort_values("pos")
    arr = {v: np.stack([o[1][v] for o in sorted(out, key=lambda o: o[0]["pos"])]) for v in E.VARIANTS}   # 589 x 9 x 4
    keep = np.stack([o[2] for o in sorted(out, key=lambda o: o[0]["pos"])])
    np.savez(E.OUT / "b2c_sessions.npz", a=arr["a"], ann=arr["ann"], b=arr["b"], keep=keep,
             group=cv.group.values.astype(str), vendor=cv.vendor.values.astype(str), Z=cv[E.COVS].values.astype(float))
    R.to_csv(E.OUT / "b2c_edge_check.csv", index=False)
    md = [c for c in R.columns if c.startswith("maxdiff_")]
    print(R[md].max().to_string()); print(f"{time.time() - t0:.0f} s")
