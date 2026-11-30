"""Independent re-analysis of iteration-6 A1 / A2: shared data loading and statistics.

Written from SPEC_A1.md / SPEC_A2.md and the Phase 1 / Phase 3 engine definitions only (not from the A1/A2 run code).
No participant identifiers are written by anything in this folder; rows are positions in the edge file.
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

SCAN = Path("/data/derivatives/recipe_v4/chains/act10m_r2/phase1to5_dxscan/scan")
QCDIR = Path("/data/derivatives/recipe_v4/chains/inputs/act10m_r2/aal")
ORIG = Path("/data/derivatives/recipe_v4/chains/act10m_r2/iteration6")
HERE = Path(__file__).resolve().parent
REPLAY = os.environ.get("CHK_REPLAY") == "1"     # diagnosis: the original run's seed-to-stream mapping and draw call
OUT = HERE / ("out_replay" if REPLAY else "out")
OUT.mkdir(exist_ok=True)
GROUPS = ("CN", "MCI", "AD")
CONTRASTS = (("CN", "MCI"), ("CN", "AD"), ("MCI", "AD"))
CNAMES = tuple(f"{a}-{b}" for a, b in CONTRASTS)
SHORT_MAX, LONG_MIN = 46.65212815, 85.05919601
N_PAIRS_154 = 154 * 153 // 2          # 11,781
WORKERS = 16


# ------------------------------------------------------------------ data
def load():
    z = np.load(SCAN / "phase2/edges_uniform_v3.npz", allow_pickle=True)
    sid = np.asarray(z["sid"])
    L = z["len"].astype(np.float64)
    W = z["fd"].astype(np.float64)
    cov = pd.read_csv(SCAN / "phase1/covariates.csv").set_index("subject_id").reindex(sid)
    qc = pd.read_csv(SCAN / "phase1/qc.csv").set_index("subject_id").reindex(sid)
    s17 = pd.read_csv(SCAN / "scratch_tree/17_edr_exceptions/edr_exception_subject_level_fd_sum_len_mean.csv").set_index("subject_id").reindex(sid)
    ref = pd.read_csv(SCAN / "phase3/results/core_edges_uniform_v3.csv")
    d = dict(sid=sid, L=L, W=W, cov=cov, qc=qc, s17=s17, ref=ref,
             ei=np.asarray(z["i"]), ej=np.asarray(z["j"]), net_i=np.asarray(z["net_i"]), net_j=np.asarray(z["net_j"]))
    d["present"] = np.isfinite(W) & (W > 0) & np.isfinite(L) & (L > 0)
    d["core_def"] = (qc["in_cohort"] == 1).values
    d["primary"] = ((cov["phase"] == "ADNI-3") & (qc["qc_fail"] == 0) & cov["group"].isin(GROUPS)).values
    d["density"] = d["present"].sum(1) / N_PAIRS_154
    d["log_total"] = np.log(np.where(d["present"], W, 0.0).sum(1))
    d["site"] = np.array([s.split("_")[0] for s in sid])
    d["mni"] = L[0].copy()                                     # MNI distance is the same in every row
    return d


def load_mu(sid, image_id):
    mu = np.full(len(sid), np.nan)
    for r, (s, im) in enumerate(zip(sid, image_id)):
        f = QCDIR / f"SC_AAL166_{s}_I{int(im)}_qc.json"
        if f.exists():
            mu[r] = float(json.load(open(f))["mu"])
    return mu


# ------------------------------------------------------------------ exception rule (Phase 3 engine definition)
def exception_rule(L, W, present, k_sd=3.0, min_bin=120, max_bins=30, min_bin_exc=20):
    """Returns X (exceptions), bin id per edge (-1 absent), and the per-bin eligibility (bin has >= min_bin_exc edges)."""
    P, E = L.shape
    X = np.zeros((P, E), bool)
    B = np.full((P, E), -1, np.int16)
    elig = np.zeros((P, max_bins), bool)
    for p in range(P):
        v = present[p]
        nv = int(v.sum())
        if nv < max(20, min_bin):
            continue
        nb = int(min(max(nv // min_bin, 3), max_bins))
        q = np.unique(np.quantile(L[p, v], np.linspace(0.0, 1.0, nb + 1)))
        if q.size < 3:
            continue
        idx = np.flatnonzero(v)
        b = np.searchsorted(q[1:-1], L[p, idx], side="right")
        B[p, idx] = b
        for s in np.unique(b):
            m = idx[b == s]
            w = W[p, m]
            if w.size < min_bin_exc:
                continue
            elig[p, s] = True
            X[p, m] = w > w.mean() + k_sd * w.std(ddof=1)
    return X, B, elig


# ------------------------------------------------------------------ C2 statistics
def cliffs_delta(a, b):
    """P(a > b) - P(a < b), counted with sorted searches (written independently of the engines' rank formula)."""
    a = np.asarray(a, float); b = np.sort(np.asarray(b, float))
    lt = np.searchsorted(b, a, side="left")       # b < a
    le = np.searchsorted(b, a, side="right")      # b <= a
    gt = b.size - le                              # b > a
    return float((lt.sum() - gt.sum()) / (a.size * b.size))


def bm_p(a, b):
    return float(stats.brunnermunzel(a, b, alternative="two-sided", distribution="t").pvalue)


def bh(p):
    p = np.asarray(p, float); n = p.size
    o = np.argsort(p)
    adj = p[o] * n / np.arange(1, n + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    q = np.empty(n); q[o] = np.minimum(adj, 1.0)
    return q


def c2_adjust(y, g, Z):
    """value ~ 1 + group dummies + covariates (complete cases); covariate part subtracted."""
    y = np.asarray(y, float)
    if Z is None:
        return y.copy()
    Z = np.asarray(Z, float)
    ok = np.isfinite(y) & np.isfinite(Z).all(1)
    Zc = Z - Z[ok].mean(0)
    G = np.column_stack([(g == k).astype(float) for k in GROUPS[1:]])
    D = np.column_stack([np.ones(ok.sum()), G[ok], Zc[ok]])
    beta = np.linalg.lstsq(D, y[ok], rcond=None)[0]
    out = np.full_like(y, np.nan)
    out[ok] = y[ok] - Zc[ok] @ beta[1 + G.shape[1]:]
    return out


def c2_contrasts(y, g, with_p=True):
    """dict contrast -> (delta, p) on already adjusted values."""
    res = {}
    for (a, b), nm in zip(CONTRASTS, CNAMES):
        ya, yb = y[g == a], y[g == b]
        ya, yb = ya[np.isfinite(ya)], yb[np.isfinite(yb)]
        res[nm] = (cliffs_delta(ya, yb), bm_p(ya, yb) if with_p else np.nan)
    return res


def c2_table(y, g, Z):
    ya = c2_adjust(y, g, Z)
    r = c2_contrasts(ya, g)
    q = bh([r[k][1] for k in CNAMES])
    return {k: (r[k][0], r[k][1], q[i]) for i, k in enumerate(CNAMES)}


def strat_indices(g, rng):
    """One group-stratified participant resample (indices into the sample), CN then MCI then AD."""
    parts = []
    for k in GROUPS:
        m = np.flatnonzero(g == k)
        parts.append(rng.choice(m, m.size) if REPLAY else m[rng.integers(0, m.size, m.size)])
    return np.concatenate(parts)


def spawn(seed, n=WORKERS):
    ch = np.random.SeedSequence(seed).spawn(n)
    return [int(c.generate_state(1)[0]) for c in ch] if REPLAY else ch


# ------------------------------------------------------------------ within site, OLS + HC3 (Phase 7 H6 design as specified)
def within_site(y, g, Zcov, site, extra=None):
    """y ~ group dummies (CN ref) + centred covariates (+ extra) + site FE (ref = largest site). HC3, leverage-1 rows weight 0.
    Returns dict contrast -> (est, lo, hi, p), later - earlier."""
    y = np.asarray(y, float)
    Zc = Zcov - Zcov.mean(0)
    cols = [np.ones(y.size), (g == "MCI").astype(float), (g == "AD").astype(float), Zc]
    if extra is not None:
        cols.append(extra - extra.mean(0))
    sites, cnt = np.unique(site, return_counts=True)
    ref = sites[np.argmax(cnt)]
    cols.append(np.column_stack([(site == s).astype(float) for s in sites if s != ref]))
    X = np.column_stack(cols)
    XtXi = np.linalg.pinv(X.T @ X)
    beta = XtXi @ X.T @ y
    e = y - X @ beta
    h = np.einsum("ij,jk,ik->i", X, XtXi, X)
    w = np.where(h > 1 - 1e-8, 0.0, e ** 2 / np.clip(1 - h, 1e-12, None) ** 2)
    V = XtXi @ (X.T * w) @ X @ XtXi
    out = {}
    for nm, c in (("CN-MCI", np.r_[0, 1, 0]), ("CN-AD", np.r_[0, 0, 1]), ("MCI-AD", np.r_[0, -1, 1])):
        cv = np.zeros(X.shape[1]); cv[:3] = c
        est = cv @ beta; se = np.sqrt(cv @ V @ cv)
        out[nm] = (est, est - 1.959963984540054 * se, est + 1.959963984540054 * se, 2 * stats.norm.sf(abs(est / se)))
    return out


# ------------------------------------------------------------------ Monte Carlo agreement of percentile endpoints
def mc_band(boot, p, B=None, z=1.959963984540054):
    """Band of order statistics within which an independent bootstrap's percentile endpoint should fall (95%), allowing for
    Monte Carlo error in BOTH runs: ranks B*p +/- z*sqrt(2)*sqrt(B p (1-p))."""
    x = np.sort(np.asarray(boot, float)); x = x[np.isfinite(x)]; B = x.size
    c = B * p; h = z * np.sqrt(2.0) * np.sqrt(B * p * (1 - p))
    lo = int(np.clip(np.floor(c - h), 0, B - 1)); hi = int(np.clip(np.ceil(c + h), 0, B - 1))
    return x[lo], x[hi]
