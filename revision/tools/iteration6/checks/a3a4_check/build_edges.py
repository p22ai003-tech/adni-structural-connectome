"""Own edge arrays from the raw act10m_r2 matrices, own rulers, and the check of the three roots' edge caches and rulers.

1. Raw matrices (len_mean, fd_sum, count, fa/md/rd/ad) of the 700 participants of covariates.csv, upper triangle of the
   166-node matrix, nodes beyond 154 dropped (NaN), absent = NaN (value <= 0), diffusion only where len > 0 and fd > 0.
2. Own MNI centre distance per edge (AAL3v1 1 mm atlas, voxel-mean centroids in world coordinates).
3. Own control ruler: reference controls = CN at the scan (dx_at_scan.csv), ADNI-3, qc_fail 0, in_cohort 1; per edge the
   median of len_mean over the controls having the edge (len_mean > 0), NaN when fewer than half of them have it; and the
   >= 5 streamline variant (several readings tried, the one that reproduces nothing is reported as such).
4. Length arrays per ruler (MNI: distance on present edges; PP: own len_mean; CTRL: ruler on present edges with a ruler value)
   compared with each root's phase2/edges_uniform_v3.npz.
Writes out/edges_own.npz (identifier-free arrays; the row order is covariates.csv's) and out/build_edges.json.
"""
import chk_common as K
import numpy as np, pandas as pd
from multiprocessing import Pool

KINDS = {"len": "len_mean", "fd": "fd_sum", "count": "count", "fa": "fa_mean", "md": "md_mean", "rd": "rd_mean", "ad": "ad_mean"}
iu = np.triu_indices(166, 1)
keep154 = (iu[0] < K.N154) & (iu[1] < K.N154)


def load_one(sid):
    u = K.raw_unit(sid)
    out = {}
    for k, kind in KINDS.items():
        f = K.RAW / f"SC_AAL166_{u}_{kind}.csv"
        v = np.loadtxt(f, delimiter=",")[iu] if f.is_file() else np.full(len(iu[0]), np.nan)
        v = np.where(v > 0, v, np.nan); v[~keep154] = np.nan
        out[k] = v
    return out


def mni_distance():
    import nibabel as nib
    img = nib.load("/home/ec2-user/exp/atlas/AAL/AAL3v1_1mm.nii.gz")
    lab = np.rint(np.asarray(img.dataobj)).astype(int)
    nodes = pd.read_csv("/home/ec2-user/exp/atlas/AAL/aal3_node_map_166.csv")
    ctr = np.full((166, 3), np.nan)
    # one pass over the labelled voxels: per-label voxel-index sums
    vox = np.argwhere(lab > 0); vals = lab[lab > 0]
    for k, v in enumerate(nodes.orig_value.astype(int).to_numpy()[:166]):
        sel = vox[vals == v]
        if len(sel):
            ctr[k] = img.affine[:3, :3] @ sel.mean(0) + img.affine[:3, 3]
    return np.sqrt(((ctr[iu[0]] - ctr[iu[1]]) ** 2).sum(-1))


if __name__ == "__main__":
    cov, qc = K.covariates("MNI")
    sids = list(cov.index)
    with Pool(16) as p:
        parts = p.map(load_one, sids, chunksize=8)
    A = {k: np.vstack([q[k] for q in parts]) for k in KINDS}
    pres = np.isfinite(A["len"]) & np.isfinite(A["fd"])
    for k in ("fa", "md", "rd", "ad"):
        A[k][~pres] = np.nan
    rep = {"participants": len(sids), "edges_166": int(len(iu[0])), "edges_154": int(keep154.sum())}

    # ---- rulers
    dx = pd.read_csv(K.DX_FILE).set_index("subject_id").dx.reindex(cov.index)
    ref = ((dx == "CN") & (cov.phase == "ADNI-3") & (qc.qc_fail == 0) & (qc.in_cohort == 1)).values
    rep["reference_controls"] = int(ref.sum())
    # the ruler file's own control list, compared by membership only (identifiers are not written anywhere)
    rc = pd.read_csv(K.IT6 / "A3/rulers/reference_controls_real.csv")
    idcol = [c for c in rc.columns if "subject" in c.lower()][0]
    rep["reference_controls_same_set_as_ruler_file"] = bool(set(rc[idcol]) == set(cov.index[ref]))
    # median over all 166-node edges of the reference controls (raw len_mean, absent = <= 0)
    Lref = []
    Cref = []
    for s in cov.index[ref]:
        d = K.load_raw(s, ("len_mean", "count"))
        Lref.append(d["len_mean"][iu]); Cref.append(d["count"][iu])
    Lref = np.array(Lref, float); Cref = np.array(Cref, float)
    X = np.where(Lref > 0, Lref, np.nan)
    share = np.isfinite(X).mean(0)
    with np.errstate(all="ignore"):
        med = np.nanmedian(X, 0)
    ruler = med.copy(); ruler[share < 0.5] = np.nan
    given = np.load(K.RULER_FILE)["value"]
    both = np.isfinite(ruler) & np.isfinite(given)
    rep["ruler"] = dict(values=int(ruler.size), defined_166=int(np.isfinite(ruler).sum()), defined_154=int(np.isfinite(ruler[keep154]).sum()),
                        undefined_154=int((~np.isfinite(ruler[keep154])).sum()), file_defined_154=int(np.isfinite(given[keep154]).sum()),
                        same_nan_pattern=bool((np.isfinite(ruler) == np.isfinite(given)).all()),
                        max_abs_diff=float(np.abs(ruler[both] - given[both]).max()), identical=bool(np.array_equal(ruler, given, equal_nan=True)),
                        present_in_any_control_154=int((share[keep154] > 0).sum()))
    # >= 5 streamlines variants
    g5 = np.load(K.RULER5_FILE)["value"]
    variants = {}
    X5 = np.where((Lref > 0) & (Cref >= 5), Lref, np.nan)
    with np.errstate(all="ignore"):
        m5 = np.nanmedian(X5, 0)
    for name, sh in {"share_of_all_controls_with_count5": np.isfinite(X5).mean(0)}.items():
        r5 = m5.copy(); r5[sh < 0.5] = np.nan
        b5 = np.isfinite(r5) & np.isfinite(g5)
        variants[name] = dict(defined_154=int(np.isfinite(r5[keep154]).sum()), same_nan_pattern=bool((np.isfinite(r5) == np.isfinite(g5)).all()),
                              max_abs_diff=float(np.abs(r5[b5] - g5[b5]).max()) if b5.any() else None)
        ruler5 = r5
    rep["ruler_mincount5"] = dict(file_defined_154=int(np.isfinite(g5[keep154]).sum()), variants=variants)

    # ---- MNI distance
    mni = mni_distance()
    LEN = {"PP": A["len"].copy(),
           "MNI": np.where(pres, mni[None, :], np.nan),
           "CTRL": np.where(pres & np.isfinite(ruler)[None, :], ruler[None, :], np.nan)}
    rep["cache_check"] = {}
    for r in ("MNI", "PP", "CTRL"):
        E = np.load(K.RUN[r] / "phase2/edges_uniform_v3.npz", allow_pickle=True)
        assert list(E["sid"]) == sids
        c = {}
        for k in ("len", "fd", "count", "fa", "md", "rd", "ad"):
            mine = (LEN[r] if k == "len" else A[k])
            if r == "CTRL" and k in ("fa", "md", "rd", "ad"):       # the cache keeps diffusion only where len and fd are finite
                mine = np.where(np.isfinite(LEN["CTRL"]), mine, np.nan)
            mine32 = mine.astype(np.float32); theirs = E[k]
            same_nan = bool((np.isfinite(mine32) == np.isfinite(theirs)).all())
            ok = np.isfinite(mine32) & np.isfinite(theirs)
            d = np.abs(mine32[ok].astype(float) - theirs[ok].astype(float))
            rel = d / np.abs(theirs[ok].astype(float))
            c[k] = dict(same_nan=same_nan, exact_share=float((d == 0).mean()), max_rel_diff=float(rel.max()) if rel.size else 0.0)
        rep["cache_check"][r] = c
    # the CTRL view on disk: ruler on present edges (spot check of one participant's file is implied by the cache)
    np.savez_compressed(K.OUT / "edges_own.npz", **{k: A[k] for k in KINDS if k != "len"}, len_pp=LEN["PP"], len_mni=LEN["MNI"],
                        len_ctrl=LEN["CTRL"], mni=mni, ruler=ruler, ruler5=ruler5, ref=ref, i=iu[0], j=iu[1], keep154=keep154)
    K.dump(rep, "build_edges.json")
    print(K.json.dumps(rep, indent=1))
