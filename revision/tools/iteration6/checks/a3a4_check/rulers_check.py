"""Boundaries, bins, classes and exceptions of each ruler, recomputed from the own edge arrays (build_edges.py).

- Class boundaries (stage 17's rule, SPEC_A3): Q1 / Q3 of the pooled upper-triangle lengths > 0 of the CN at the scan of the
  analysis cohort (the tree's master cohort), lengths as the analysis tree reads them (the root's matrices_view: the ruler
  value written with 10 significant digits; PP = own len_mean wherever len_mean > 0).
- Phase 2's ten bins: deciles of the edge-cache lengths (float32) of the CN of the primary sample (P2) / of the cohort (P0).
- Per participant: SR / MR / LR edge counts on valid edges (length > 0 and SIFT2 > 0) and the exceptions (SIFT2 > mean + 3 SD
  of <= 30 adaptive equal-count length bins, >= 120 edges per bin), compared with the scratch tree's stage 17 files.
Writes out/rulers_check.json and out/exc_<ruler>.npz (exception flags: 'v64' from the view's lengths as stage 17 reads them,
'v32' from the float32 edge cache as Phase 3 reads it).
"""
import sys
import chk_common as K
import numpy as np, pandas as pd

E = np.load(K.OUT / "edges_own.npz")
cov, qc = K.covariates("MNI")
sids = np.array(cov.index)
W = E["fd"]; LRAW = E["len_pp"]


def round10(v):
    out = np.full(v.shape, np.nan)
    ok = np.isfinite(v)
    out[ok] = [float(f"{x:.10g}") for x in v[ok]]
    return out


def view_lengths(r):
    """Lengths as the root's matrices_view holds them (participants x 13695; NaN = 0 in the file)."""
    if r == "PP":
        return LRAW.copy()                                    # raw len_mean (>0), nodes beyond 154 zero
    val = round10(E["mni"] if r == "MNI" else E["ruler"])
    pres = np.isfinite(LRAW) & np.isfinite(W)
    return np.where(pres & np.isfinite(val)[None, :], val[None, :], np.nan)


def exceptions(L, Wt, k_sd=3.0, min_bin=120, max_bins=30):
    X = np.zeros(L.shape, bool)
    for p in range(L.shape[0]):
        l, w = L[p], Wt[p]
        v = np.isfinite(l) & (l > 0) & np.isfinite(w) & (w > 0)
        nv = int(v.sum())
        if nv < max(20, min_bin):
            continue
        nb = int(np.clip(nv // min_bin, 3, max_bins))
        cuts = np.unique(np.quantile(l[v], np.linspace(0, 1, nb + 1)))
        if len(cuts) < 3:
            continue
        b = np.full(l.shape, -1); b[v] = np.searchsorted(cuts[1:-1], l[v], side="right")
        for k in np.unique(b[v]):
            m = v & (b == k); vals = w[m]
            if vals.size < 20:
                continue
            X[p, m] = w[m] > vals.mean() + k_sd * vals.std(ddof=1)
    return X


if __name__ == "__main__":
    rep = {}
    for r in ("MNI", "PP", "CTRL"):
        tree = K.RUN[r] / "scratch_tree"
        master = pd.read_csv(tree / "00_master/master_cohort.csv", low_memory=False).set_index("subject_id")
        in_tree = np.isin(sids, master.index)
        tree_group = master.group.reindex(sids).values
        LV = view_lengths(r)
        # ---- class boundaries (stage 17)
        cn = in_tree & (tree_group == "CN")
        vals = LV[cn].ravel(); vals = vals[np.isfinite(vals) & (vals > 0)]
        q1, q3 = np.percentile(vals, [25, 75])
        th = K.rcsv(tree / "17_edr_exceptions/edr_exception_thresholds.csv").iloc[0]
        out = dict(cn_tree=int(cn.sum()), n_tree=int(in_tree.sum()), pooled_values=int(vals.size),
                   q1=q1, q3=q3, tree_q1=float(th.short_max_mm), tree_q3=float(th.long_min_mm),
                   q1_abs_diff=abs(q1 - th.short_max_mm), q3_abs_diff=abs(q3 - th.long_min_mm))
        if r == "PP":                                      # the same with the SIFT2 > 0 requirement (not the rule; for information)
            v2 = np.where(np.isfinite(W), LV, np.nan)[cn].ravel(); v2 = v2[np.isfinite(v2)]
            out["q1q3_if_present_requires_sift2"] = list(np.percentile(v2, [25, 75]))
        # ---- Phase 2 bins (edge cache, float32)
        Ecache = np.load(K.RUN[r] / "phase2/edges_uniform_v3.npz", allow_pickle=True)
        L32 = Ecache["len"].astype(float)
        cn_all = (cov.group.values == "CN") & (qc.in_cohort.values == 1)
        a34 = (cov.phase.values == "ADNI-3") & (qc.qc_fail.values == 0)
        for cond, sel in (("P2", cn_all & a34), ("P0", cn_all)):
            pool = L32[sel]; pool = pool[np.isfinite(pool)]
            dec = np.percentile(pool, np.linspace(0, 100, 11))[1:-1]
            notes = K.json.load(open(K.RUN[r] / f"phase2/results/notes_uniform_v3_{cond}.json"))
            out[f"bins_{cond}"] = [float(x) for x in dec]
            out[f"bins_{cond}_max_abs_diff_vs_run"] = float(np.max(np.abs(dec - np.array(notes["bins_mm"][1:-1]))))
            out[f"bins_{cond}_n_controls"] = int(sel.sum())
            if cond == "P2":
                out["quartile_scheme_in_run"] = notes["schemes"]["Quartiles (published)"]
        # ---- classes and exceptions per participant (stage 17 on the tree's participants)
        rows = np.flatnonzero(in_tree)
        valid = np.isfinite(LV) & (LV > 0) & np.isfinite(W) & (W > 0)
        sr = (valid & (LV <= th.short_max_mm)).sum(1); lr = (valid & (LV > th.long_min_mm)).sum(1)
        mr = valid.sum(1) - sr - lr
        subj = K.rcsv(tree / "17_edr_exceptions/edr_exception_subject_level_fd_sum_len_mean.csv").set_index("subject_id").reindex(sids[rows])
        X64 = exceptions(LV, W)
        out["class_counts_equal"] = {k: f"{int((a[rows] == subj[c].values).sum())} of {len(rows)}"
                                     for k, a, c in (("SR", sr, "sr_edge_count"), ("MR", mr, "mr_edge_count"), ("LR", lr, "lr_edge_count"),
                                                     ("valid", valid.sum(1), "n_edges_valid"), ("exceptions", X64.sum(1), "n_exceptions"))}
        out["sr_exception_count_equal"] = f"{int(((X64 & valid & (LV <= th.short_max_mm)).sum(1)[rows] == subj.sr_exception_count.values).sum())} of {len(rows)}"
        out["lr_exception_count_equal"] = f"{int(((X64 & valid & (LV > th.long_min_mm)).sum(1)[rows] == subj.lr_exception_count.values).sum())} of {len(rows)}"
        ed = K.rcsv(tree / "17_edr_exceptions/edr_exception_edge_level_fd_sum_len_mean.csv", usecols=["subject_id", "i", "j", "edr_class", "exception_flag"])
        ed = ed[ed.exception_flag == 1]
        pos = {s: k for k, s in enumerate(sids)}
        key = {(int(a) + 1, int(b) + 1): e for e, (a, b) in enumerate(zip(E["i"], E["j"]))}
        T = np.zeros_like(X64)
        cls_ok = 0
        for s, i, j, c in zip(ed.subject_id, ed.i, ed.j, ed.edr_class):
            e = key[(min(i, j), max(i, j))]; T[pos[s], e] = True
            mine = "SR" if LV[pos[s], e] <= th.short_max_mm else ("LR" if LV[pos[s], e] > th.long_min_mm else "MR")
            cls_ok += mine == c
        out["exception_flags_tree"] = int(T.sum()); out["exception_flags_mine"] = int(X64[rows].sum())
        out["exception_flags_differing"] = int((T[rows] != X64[rows]).sum())
        out["participants_identical_exceptions"] = f"{int((T[rows] == X64[rows]).all(1).sum())} of {len(rows)}"
        out["exception_edge_class_equal"] = f"{cls_ok} of {len(ed)}"
        X32 = exceptions(L32, Ecache["fd"].astype(float))
        out["phase3_float32_vs_view_flags_differing"] = int((X32[rows] != X64[rows]).sum())
        np.savez_compressed(K.OUT / f"exc_{r}.npz", v64=X64, v32=X32, in_tree=in_tree)
        rep[r] = out
        print(r, K.json.dumps(out, indent=1, default=float), flush=True)
    K.dump(rep, "rulers_check.json")
