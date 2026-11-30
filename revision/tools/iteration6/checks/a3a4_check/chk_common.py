"""Shared settings and own statistics of the A3 / A4 independent re-analysis (iteration 6).

Written from SPEC_A3.md / SPEC_A4.md and the definitions of the Phase 1 / 2 / 3 engines (tools/phase1to5_dxscan/p1_engine.py,
p2_engine.py, p3_engine.py) and stage 17 (connectome_analysis/analysis_edr_exceptions.py) only. The A3 / A4 run code
(tools/iteration6/A3/*, tools/iteration6/A4/*) is not read or imported. Import this module before numpy: one thread per process
and the numerical environment of the specs (AVX-512 kernels off, OpenBLAS Zen kernels).
"""
import os

ENV = {"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1", "NUMEXPR_NUM_THREADS": "1",
       "NPY_DISABLE_CPU_FEATURES": "AVX512F AVX512CD AVX512_KNL AVX512_KNM AVX512_SKX AVX512_CLX AVX512_CNL AVX512_ICL",
       "OPENBLAS_CORETYPE": "ZEN"}
for _k, _v in ENV.items():
    os.environ.setdefault(_k, _v)

from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
OUT = HERE / "out"
OUT.mkdir(exist_ok=True)
CHAINS = Path("/data/derivatives/recipe_v4/chains")
CH = CHAINS / "act10m_r2"
IT6 = CH / "iteration6"
ROOTS = {"MNI": CHAINS / "act10m_r2", "PP": CHAINS / "act10m_r2_it6_pp", "CTRL": CHAINS / "act10m_r2_it6_ctrl"}
RUN = {k: v / "phase1to5_dxscan/scan" for k, v in ROOTS.items()}
RAW = CHAINS / "inputs/act10m_r2/aal"                   # the raw act10m_r2 matrices (all three roots link here)
DX_FILE = Path("/data/derivatives/recipe_v4/cohort/dx_at_scan/dx_at_scan.csv")
RULER_FILE = IT6 / "A3/rulers/ruler_cnscan_real.npz"
RULER5_FILE = IT6 / "A3/rulers/ruler_cnscan_real_mincount5.npz"
A3T = IT6 / "A3/tables_real"
A4T = IT6 / "A4/tables_run"
A4R = IT6 / "A4/recompute_run"
CONTRASTS = [("CN", "MCI"), ("CN", "AD"), ("MCI", "AD")]
CT = [f"{a}-{b}" for a, b in CONTRASTS]
MEAS = ["FA", "MD", "RD", "AxD"]
NETS = ["Visual", "Somatomotor", "DorsalAttention", "Salience_VAN", "Limbic", "Frontoparietal", "DMN", "Subcortical", "Cerebellar",
        "Brainstem"]
COVS = ["age", "female", "education"]
N154 = 154
LABELLED = ("CN", "MCI", "AD")


# ------------------------------------------------------------------ own statistics
def cliff(a, b, minn=3):
    """Cliff's delta(a, b) = P(a > b) - P(a < b), NaN-aware; computed by counting through a sorted b (ties count half).
    The final step is written as 2 U / (na nb) - 1 with U = #(a > b) + 0.5 #(a = b), the same float as a rank-sum U."""
    a = a[np.isfinite(a)]; b = b[np.isfinite(b)]
    if len(a) < minn or len(b) < minn:
        return np.nan
    bs = np.sort(b)
    lt = np.searchsorted(bs, a, "left"); le = np.searchsorted(bs, a, "right")
    u = float(lt.sum()) + 0.5 * float((le - lt).sum())
    return 2 * u / (len(a) * len(b)) - 1


def cliff_cols(A, B, minn):
    out = np.full(A.shape[1], np.nan)
    for c in range(A.shape[1]):
        out[c] = cliff(A[:, c], B[:, c], minn)
    return out


def brunner_munzel_p(a, b, minn=3):
    """Two-sided Brunner-Munzel p (t approximation, as scipy's default), own implementation."""
    a = a[np.isfinite(a)]; b = b[np.isfinite(b)]
    n1, n2 = len(a), len(b)
    if n1 < minn or n2 < minn:
        return np.nan
    allr = stats.rankdata(np.concatenate([a, b]))
    r1, r2 = allr[:n1], allr[n1:]
    w1, w2 = stats.rankdata(a), stats.rankdata(b)
    m1, m2 = r1.mean(), r2.mean()
    s1 = ((r1 - w1 - m1 + (n1 + 1) / 2) ** 2).sum() / (n1 - 1)
    s2 = ((r2 - w2 - m2 + (n2 + 1) / 2) ** 2).sum() / (n2 - 1)
    den = np.sqrt(n1 * s1 + n2 * s2)
    if den == 0:
        return np.nan
    w = n1 * n2 * (m2 - m1) / ((n1 + n2) * den)
    df = (n1 * s1 + n2 * s2) ** 2 / ((n1 * s1) ** 2 / (n1 - 1) + (n2 * s2) ** 2 / (n2 - 1))
    p = 2 * min(stats.t.cdf(abs(w), df), stats.t.sf(abs(w), df))
    return float(p) if np.isfinite(p) else np.nan


def bh(p):
    p = np.asarray(p, float); q = np.full(p.shape, np.nan); ok = np.isfinite(p)
    if ok.any():
        v = p[ok]; n = len(v); o = np.argsort(v)
        r = v[o] * n / np.arange(1, n + 1)
        r = np.minimum.accumulate(r[::-1])[::-1]
        t = np.empty(n); t[o] = np.minimum(r, 1); q[ok] = t
    return q


def adjust_cols(X, groups, Z, min_ok=20, cn_ref=False):
    """value ~ group + covariates per column (complete cases of that column), covariate part subtracted. Covariates centred
    on the whole analysis sample (as the engines). Group dummies: reference = the alphabetically first level (AD), the other
    levels in the order CN, MCI (cn_ref=True: CN reference); the covariate part is the same in either coding."""
    if Z is None:
        return X.copy()
    X = np.asarray(X, float); Z = np.asarray(Z, float); g = np.asarray(groups)
    Zc = Z - Z.mean(0)
    levels = [k for k in ("CN", "MCI", "AD") if (g == k).any()]
    ref = levels[0] if cn_ref else sorted(levels)[0]
    G = np.column_stack([(g == k).astype(float) for k in levels if k != ref]) if len(levels) > 1 else np.zeros((len(g), 0))
    out = np.full(X.shape, np.nan)
    for c in range(X.shape[1]):
        ok = np.isfinite(X[:, c])
        if ok.sum() < min_ok:
            continue
        D = np.column_stack([np.ones(ok.sum()), G[ok], Zc[ok]])
        beta = np.linalg.lstsq(D, X[ok, c], rcond=None)[0]
        out[ok, c] = X[ok, c] - Zc[ok] @ beta[1 + G.shape[1]:]
    return out


def pct(x, q):
    return np.percentile(np.asarray(x, float), q)


def nanpct(x, q):
    return np.nanpercentile(np.asarray(x, float), q)


def tost_row(draws, nan_aware=False, margin=0.05):
    f = nanpct if nan_aware else pct
    lo95, hi95 = f(draws, [2.5, 97.5]); lo90, hi90 = f(draws, [5, 95])
    bound = max(abs(lo90), abs(hi90))
    return dict(lo95=lo95, hi95=hi95, lo90=lo90, hi90=hi90, bound=bound, tost=bool((lo90 > -margin) and (hi90 < margin)),
                category=("short larger" if lo95 > 0 else "long larger" if hi95 < 0 else "neither"))


# ------------------------------------------------------------------ data access
def covariates(root="MNI"):
    S = RUN[root] / "phase1"
    cov = pd.read_csv(S / "covariates.csv").set_index("subject_id")
    qc = pd.read_csv(S / "qc.csv", index_col=0).reindex(cov.index)
    return cov, qc


def primary_mask(cov, qc):
    return ((cov.phase == "ADNI-3") & (qc.qc_fail == 0) & cov.group.isin(LABELLED)).values


def raw_unit(sid):
    hits = sorted(RAW.glob(f"SC_AAL166_{sid}_I*_len_mean.csv"))
    return hits[0].name[len("SC_AAL166_"):-len("_len_mean.csv")] if hits else None


def load_raw(sid, kinds=("len_mean", "fd_sum", "count")):
    u = raw_unit(sid)
    if u is None:
        return None
    return {k: np.loadtxt(RAW / f"SC_AAL166_{u}_{k}.csv", delimiter=",") for k in kinds}


def dump(obj, name):
    (OUT / name).write_text(json.dumps(obj, indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o)) + "\n")


def rcsv(f, **kw):
    """read_csv with exact float round trip (the default C parser can be 1 ulp off)."""
    kw.setdefault("float_precision", "round_trip")
    return pd.read_csv(f, **kw)
