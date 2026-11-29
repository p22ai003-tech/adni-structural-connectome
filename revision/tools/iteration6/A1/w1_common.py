"""Shared code of iteration-6 analyses A1 (strongest-edges backbone) and A2 (core-coverage modelling), workstream W1.

Everything is read from the iteration-5 analysis outputs (labels = ADNI diagnosis at the scan), read only:
  SCAN/phase2/edges_uniform_v3.npz      per participant x edge: SIFT2 weight (fd), MNI distance (len), i, j
  SCAN/phase1/covariates.csv, qc.csv    groups at the scan, age, sex, education, vendor, eTIV, MTL ratio; QC; WM Dice
  SCAN/scratch_tree/17_edr_exceptions/  each participant's EDR fit (edr_intercept, edr_slope), length-class thresholds
  inputs/act10m_r2/aal/*_qc.json        the SIFT2 proportionality coefficient mu of each session
Rules copied from the iteration-5 code (tools/phase1to5_dxscan/p3_engine.py, p1_engine.py; validation_dxscan/v/vcommon.py):
  exception rule, core, coverage, covariate adjustment, Cliff's delta, Brunner-Munzel, BH, within-site OLS with HC3.
No participant identifiers are written by anything in this module.
"""
from __future__ import annotations

import hashlib
import json
import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from scipy.stats import rankdata

T = Path("/home/ec2-user/exp/docs/iit_dipanjan/tools")
IT6 = T / "iteration6"
CH = Path("/data/derivatives/recipe_v4/chains/act10m_r2")
SCAN = CH / "phase1to5_dxscan/scan"
OUT_ROOT = CH / "iteration6"
FREEZE = IT6 / "FREEZE_it6.md"
INPUTS = {
    "edges": SCAN / "phase2/edges_uniform_v3.npz",
    "covariates": SCAN / "phase1/covariates.csv",
    "qc": SCAN / "phase1/qc.csv",
    "stage17_subject": SCAN / "scratch_tree/17_edr_exceptions/edr_exception_subject_level_fd_sum_len_mean.csv",
    "stage17_thresholds": SCAN / "scratch_tree/17_edr_exceptions/edr_exception_thresholds.csv",
    "core_reference": SCAN / "phase3/results/core_edges_uniform_v3.csv",
}
QC_JSON_DIR = Path("/data/derivatives/recipe_v4/chains/inputs/act10m_r2/aal")
GROUPS = ("CN", "MCI", "AD")
CT = [("CN", "MCI"), ("CN", "AD"), ("MCI", "AD")]
CTN = [f"{a}-{b}" for a, b in CT]
COVS = ["age", "female", "education"]
N_POSSIBLE_154 = 154 * 153 // 2          # 11,781 region pairs of the 154 estimable AAL3 regions
Z975 = float(stats.norm.ppf(0.975))


# ------------------------------------------------------------------------------------------------ hashing, gate, I/O
def sha256(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def check_gate(aid: str, spec_md: Path, spec_json: Path) -> dict:
    """Refuse unless the last freeze line of `aid` in FREEZE_it6.md carries the sha256 of both spec files, and the code
    and input files still have the sha256 the spec records."""
    if not FREEZE.is_file():
        raise SystemExit(f"REFUSED: {FREEZE} does not exist")
    lines = [ln.split() for ln in FREEZE.read_text().splitlines() if ln.strip().startswith(aid + " ")]
    if not lines:
        raise SystemExit(f"REFUSED: no freeze line for {aid} in {FREEZE}")
    last = lines[-1]
    if len(last) < 4 or last[2] != sha256(spec_md) or last[3] != sha256(spec_json):
        raise SystemExit(f"REFUSED: the spec files of {aid} differ from the frozen sha256 ({FREEZE}, line {' '.join(last)})")
    spec = json.loads(Path(spec_json).read_text())
    for rel, h in spec["code_sha256"].items():
        if sha256(IT6 / rel) != h:
            raise SystemExit(f"REFUSED: code file {rel} changed after the freeze")
    for key, h in spec["input_sha256"].items():
        if sha256(INPUTS[key]) != h:
            raise SystemExit(f"REFUSED: input {key} changed after the freeze")
    return dict(freeze_line=" ".join(last), spec=spec)


def out_dir(aid: str, mode: str) -> Path:
    sub = {"real": "results", "repro": "repro"}.get(mode, f"dev_{mode}")
    d = OUT_ROOT / aid / sub
    d.mkdir(parents=True, exist_ok=True)
    return d


def write_csv(df: pd.DataFrame, path: Path) -> None:
    bad = [c for c in df.columns if "subject" in c.lower() or c.lower() in ("sid", "rid", "image_id")]
    if bad:
        raise SystemExit(f"refusing to write identifiers {bad} to {path}")
    df.to_csv(path, index=False, float_format="%.10g")


def save_json(obj, path: Path) -> None:
    def conv(o):
        if isinstance(o, np.floating): return float(o)
        if isinstance(o, np.integer): return int(o)
        if isinstance(o, np.bool_): return bool(o)
        if isinstance(o, np.ndarray): return o.tolist()
        return str(o)
    Path(path).write_text(json.dumps(obj, indent=1, default=conv))


# ------------------------------------------------------------------------------------------------ data
class Data:
    pass


def load() -> Data:
    D = Data()
    E = np.load(INPUTS["edges"], allow_pickle=True)
    D.sid = E["sid"]
    D.i, D.j = E["i"].astype(int), E["j"].astype(int)
    D.within_network = np.asarray(E["net_i"]) == np.asarray(E["net_j"])
    D.L = E["len"].astype(float)
    D.W = E["fd"].astype(float)
    D.NE = D.L.shape[1]
    D.valid = np.isfinite(D.L) & (D.L > 0) & np.isfinite(D.W) & (D.W > 0)
    cov = pd.read_csv(INPUTS["covariates"]).set_index("subject_id").loc[D.sid]
    qc = pd.read_csv(INPUTS["qc"], index_col=0).reindex(cov.index)
    D.group_real = cov.group.values.astype(object)
    for c in ("age", "female", "education", "etiv", "mtl_ratio"):
        setattr(D, c, cov[c].values.astype(float))
    D.vendor = cov.vendor.values.astype(object)
    D.phase = cov.phase.values.astype(object)
    D.site = np.array([int(s[:3]) for s in D.sid])            # ADNI site code = first three digits of the ID
    D.wm_dice = qc.reg_fa_corr_rebuild.values.astype(float)   # = the recipe's wm_dice (qc.json), checked in w1_repro.py
    D.in_cohort = (qc.in_cohort == 1).values
    D.qc_fail = (qc.qc_fail == 1).values
    has = np.isfinite(D.L).any(1)
    D.D671 = D.in_cohort & has                                 # the 671 not enrolled with SMC: the core is defined on them
    D.P2_base = (D.phase == "ADNI-3") & ~D.qc_fail & has       # primary sample before the label filter
    D.density = np.isfinite(D.W).sum(1) / N_POSSIBLE_154       # share of the 11,781 region pairs with streamlines
    D.log_total = np.log(np.nansum(D.W, 1))                    # log of the summed SIFT2 weights (not multiplied by mu)
    mu = []
    for s, iid in zip(D.sid, cov.image_id.values):
        f = QC_JSON_DIR / f"SC_AAL166_{s}_I{iid}_qc.json"
        mu.append(json.loads(f.read_text()).get("mu", np.nan) if f.is_file() else np.nan)
    D.mu = np.array(mu, float)
    D.log_mu_total = np.log(D.mu) + D.log_total               # log(mu x summed SIFT2 weights)
    st = pd.read_csv(INPUTS["stage17_subject"]).set_index("subject_id").reindex(D.sid)
    D.edr_intercept = st.edr_intercept.values.astype(float)
    D.edr_slope = st.edr_slope.values.astype(float)
    D.stage17_n_exceptions = st.n_exceptions.values.astype(float)
    th = pd.read_csv(INPUTS["stage17_thresholds"]).iloc[0]
    D.short_max, D.long_min = float(th.short_max_mm), float(th.long_min_mm)
    with np.errstate(all="ignore"):
        D.edge_len = np.nanmedian(np.where(D.valid[D.D671], D.L[D.D671], np.nan), 0)   # MNI distance: one value per edge
    D.edge_class = np.where(D.edge_len <= D.short_max, "short", np.where(D.edge_len > D.long_min, "long", "mid"))
    D.edge_class = np.where(np.isfinite(D.edge_len), D.edge_class, "none")
    return D


def groups(D: Data, mode: str) -> np.ndarray:
    """Group labels. mode 'real' = diagnosis at the scan; 'shuffled<seed>' = the labels of the primary sample permuted
    among its participants (everything else keeps its label; labels outside the primary sample are never read)."""
    g = D.group_real.copy()
    if mode in ("real", "repro"):
        return g
    if not mode.startswith("shuffled"):
        raise SystemExit(f"unknown label mode {mode}")
    seed = int(mode[len("shuffled"):])
    p2 = np.flatnonzero(D.P2_base & np.isin(g, GROUPS))
    g[p2] = np.random.default_rng(seed).permutation(g[p2])
    return g


def primary(D: Data, g: np.ndarray) -> np.ndarray:
    return D.P2_base & np.isin(g, GROUPS)


# ------------------------------------------------------------------------------------------------ exception rule
def exceptions(L, W, k_sd=3.0, min_bin_edges=120, max_bins=30, rows=None, with_bins=False):
    """The manuscript's rule as in p3_engine.exceptions: per participant, adaptive equal-count length bins (>= 120 edges,
    at most 30), exception = weight > bin mean + k SD (ddof 1); bins with < 20 edges have no exceptions.
    with_bins: also the per-edge expected-exception probabilities of the two redistribution nulls of A2:
      p_bin[p, e] = k_s / n_s of edge e's bin s (labels redistributed among the participant's valid edges of each bin);
      p_dec[p, e] = k_sd / n_sd of edge e's bin x weight-decile stratum (deciles of SIFT2 weight within the bin, ranks
                    ascending, ties by edge index; decile = floor(10 * rank / n_s))."""
    P, NE = L.shape
    rows = range(P) if rows is None else rows
    X = np.zeros((P, NE), bool)
    if with_bins:
        p_bin = np.zeros((P, NE)); p_dec = np.zeros((P, NE))
    for p in rows:
        l, w = L[p], W[p]
        v = np.isfinite(l) & (l > 0) & np.isfinite(w) & (w > 0)
        nv = int(v.sum())
        if nv < max(20, min_bin_edges):
            continue
        nb = int(np.clip(nv // min_bin_edges, 3, max_bins))
        edges = np.unique(np.nanquantile(l[v], np.linspace(0, 1, nb + 1)))
        if len(edges) < 3:
            continue
        ids = np.full(NE, -1)
        ids[v] = np.searchsorted(edges[1:-1], l[v], side="right")
        for b in np.unique(ids[v]):
            m = v & (ids == b)
            vals = w[m]
            if vals.size >= 20:
                cut = vals.mean() + k_sd * vals.std(ddof=1)
                X[p, m] = w[m] > cut
            if with_bins:
                idx = np.flatnonzero(m)
                kx = X[p, idx]
                p_bin[p, idx] = kx.sum() / idx.size
                order = np.lexsort((idx, w[idx]))               # ascending weight, ties by edge index
                rank = np.empty(idx.size, int); rank[order] = np.arange(idx.size)
                dec = (10 * rank) // idx.size
                for d in np.unique(dec):
                    s = dec == d
                    p_dec[p, idx[s]] = kx[s].sum() / s.sum()
    if with_bins:
        return X, p_bin, p_dec
    return X


def core_of(S: np.ndarray, rows) -> np.ndarray:
    """Edges in the participant sets S (bool participants x edges) of more than half of `rows`."""
    return S[rows].mean(0) > 0.5


def coverage(S: np.ndarray, core: np.ndarray) -> np.ndarray:
    return S[:, core].sum(1) / max(int(core.sum()), 1)


def topn(score: np.ndarray, valid: np.ndarray, n: np.ndarray, rows) -> np.ndarray:
    """Per participant, the n[p] valid edges with the largest score (ties: lower edge index first)."""
    out = np.zeros(score.shape, bool)
    for p in rows:
        v = np.flatnonzero(valid[p])
        order = np.lexsort((v, -score[p, v]))
        out[p, v[order[: int(n[p])]]] = True
    return out


# ------------------------------------------------------------------------------------------------ iteration-4 statistics
def cliff(a, b):
    """delta(first, second) = P(first > second) - P(first < second); positive = lower in the later group."""
    a = a[np.isfinite(a)]; b = b[np.isfinite(b)]
    if len(a) < 3 or len(b) < 3:
        return np.nan
    r = rankdata(np.concatenate([a, b])); u = r[:len(a)].sum() - len(a) * (len(a) + 1) / 2
    return 2 * u / (len(a) * len(b)) - 1


def bm(a, b):
    a = a[np.isfinite(a)]; b = b[np.isfinite(b)]
    if min(len(a), len(b)) < 3:
        return np.nan
    with np.errstate(all="ignore"):
        p = stats.brunnermunzel(a, b, alternative="two-sided").pvalue
    return float(p) if np.isfinite(p) else np.nan


def bh(p):
    p = np.asarray(p, float); q = np.full_like(p, np.nan); ok = np.isfinite(p)
    if ok.sum():
        pv = p[ok]; o = np.argsort(pv); n = len(pv)
        r = pv[o] * n / np.arange(1, n + 1); r = np.minimum.accumulate(r[::-1])[::-1]
        res = np.empty(n); res[o] = np.minimum(r, 1); q[ok] = res
    return q


def adjust(y, g, Z):
    """value ~ group + covariates (complete cases); subtract the covariate part (Phase 1 / Phase 3 recipe)."""
    if Z is None:
        return y
    ok = np.isfinite(y) & np.isfinite(Z).all(1); out = np.full_like(y, np.nan, dtype=float)
    Zc = Z - np.nanmean(Z[ok], 0); G = pd.get_dummies(pd.Series(g), drop_first=True).values.astype(float)
    Dm = np.column_stack([np.ones(ok.sum()), G[ok], Zc[ok]]); beta = np.linalg.lstsq(Dm, y[ok], rcond=None)[0]
    out[ok] = y[ok] - Zc[ok] @ beta[1 + G.shape[1]:]
    return out


def c2(y, g, Z, with_p=True):
    """C2 group effects: adjust, then Cliff's delta, Brunner-Munzel p and BH q over the three contrasts."""
    ya = adjust(y, g, Z)
    d = np.array([cliff(ya[g == a], ya[g == b]) for a, b in CT])
    if not with_p:
        return d
    p = np.array([bm(ya[g == a], ya[g == b]) for a, b in CT])
    return d, p, bh(p)


def boot_index(g, rng):
    """One participant bootstrap resample, stratified by group."""
    return np.concatenate([rng.choice(np.flatnonzero(g == k), int((g == k).sum())) for k in GROUPS if (g == k).any()])


def split_cn(g, rng):
    """Controls-only split (Phase 3 B): CN permuted; first half defines the core, the rest of the sample is compared."""
    cn = np.flatnonzero(g == "CN")
    perm = rng.permutation(cn)
    disc = perm[: len(cn) // 2]
    test = np.setdiff1d(np.arange(len(g)), disc)
    return disc, test


# ------------------------------------------------------------------------------------------------ within site (Phase 7)
def design_site(g, Zcov, site, extra=None):
    """[1, MCI, AD, centred covariates (+ extra), site dummies (reference = largest site)] as in vcommon.design."""
    cols, names = [np.ones(len(g))], ["const"]
    for k in ("MCI", "AD"):
        cols.append((g == k).astype(float)); names.append(k)
    Zs = Zcov if extra is None else np.column_stack([Zcov, extra])
    for c in range(Zs.shape[1]):
        cols.append(Zs[:, c] - Zs[:, c].mean()); names.append(f"z{c}")
    levels = pd.Series(site).value_counts().index
    for lv in levels[1:]:
        cols.append((site == lv).astype(float)); names.append(f"site_{lv}")
    return np.column_stack(cols), names


def ols_hc3(X, y):
    """OLS with HC3 covariance; participants with leverage 1 (alone at a site) get weight 0 (vcommon.ols_hc3)."""
    keep = np.abs(X).sum(0) > 0
    X = X[:, keep]
    XtXi = np.linalg.pinv(X.T @ X)
    b = XtXi @ (X.T @ y)
    e = y - X @ b
    h = np.einsum("ij,jk,ik->i", X, XtXi, X)
    w = np.where(h < 1 - 1e-8, (e / (1 - h)) ** 2, 0.0)
    V = XtXi @ (X.T * w) @ X @ XtXi
    return b, V, keep


CVEC = {"CN-MCI": {"MCI": 1.0}, "CN-AD": {"AD": 1.0}, "MCI-AD": {"AD": 1.0, "MCI": -1.0}}


def within_site(y, g, Zcov, site, extra=None):
    """Later minus earlier group difference of y within site (site fixed effects), HC3 95% CI, normal p."""
    X, names = design_site(g, Zcov, site, extra)
    b, V, keep = ols_hc3(X, y)
    nm = [n for n, k in zip(names, keep) if k]
    out = {}
    for ct in CTN:
        c = np.zeros(len(nm))
        for k, wt in CVEC[ct].items():
            c[nm.index(k)] = wt
        est = float(c @ b); se = float(np.sqrt(c @ V @ c))
        out[ct] = dict(est=est, se=se, lo=est - Z975 * se, hi=est + Z975 * se, p=float(2 * stats.norm.sf(abs(est / se))))
    return out


def zscore_cn(y, g):
    cn = g == "CN"
    return (y - y[cn].mean()) / y[cn].std(ddof=1)


def fmt_ci(est, lo, hi, nd=3):
    return f"{est:+.{nd}f} [{lo:+.{nd}f}, {hi:+.{nd}f}]"


def code_hashes(files) -> dict:
    return {f: sha256(IT6 / f) for f in files}


def input_hashes() -> dict:
    return {k: sha256(v) for k, v in INPUTS.items()}


# ------------------------------------------------------------------------------------------------ A2 models
def expit(x):
    return 0.5 * (1 + np.tanh(0.5 * x))


def zcols(M):
    """Standardise columns on the fitting sample (the AMEs and g-computation effects do not depend on it)."""
    M = np.asarray(M, float)
    return (M - M.mean(0)) / M.std(0, ddof=0)


def design_a2(g, cont, vendor):
    """[1, MCI, AD, standardised continuous columns, vendor GE, vendor Philips] (Siemens = reference)."""
    cols = [np.ones(len(g)), (g == "MCI").astype(float), (g == "AD").astype(float)]
    if cont is not None and np.size(cont):
        cols.append(zcols(cont))
    cols += [(vendor == "GE").astype(float), (vendor == "Philips").astype(float)]
    return np.column_stack(cols)


def squeeze(y, n):
    return (y * (n - 1) + 0.5) / n


def beta_fit(y_sq, X, start=None):
    """Beta regression, logit mean link, constant precision (log link), maximum likelihood (statsmodels BetaModel).
    Returns mean coefficients, their covariance, converged flag."""
    import warnings
    from statsmodels.othermod.betareg import BetaModel
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        m = BetaModel(y_sq, X).fit(disp=0, maxiter=2000, start_params=start)
    k = X.shape[1]
    conv = bool(m.mle_retvals.get("converged", False)) and np.all(np.isfinite(m.params))
    return np.asarray(m.params[:k]), np.asarray(m.cov_params())[:k, :k], conv


def fraclogit_fit(y, X):
    """Fractional logit: binomial quasi-likelihood GLM on the share, Pearson-chi2 dispersion."""
    import warnings
    import statsmodels.api as sm
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        m = sm.GLM(y, X, family=sm.families.Binomial()).fit(scale="X2")
    return np.asarray(m.params), np.asarray(m.cov_params()), bool(m.converged)


def set_group(X, grp):
    Xg = X.copy(); Xg[:, 1] = float(grp == "MCI"); Xg[:, 2] = float(grp == "AD")
    return Xg


def ame(beta, X, a, b, factor=1.0, cov=None):
    """Average marginal effect of moving everyone from group a to group b: mean predicted share at b minus at a, times
    `factor` (n / (n - 1) undoes the squeeze). With cov: also the delta-method SE."""
    Xa, Xb = set_group(X, a), set_group(X, b)
    ma, mb = expit(Xa @ beta), expit(Xb @ beta)
    est = factor * float(np.mean(mb - ma))
    if cov is None:
        return est
    grad = factor * (((mb * (1 - mb))[:, None] * Xb) - ((ma * (1 - ma))[:, None] * Xa)).mean(0)
    return est, float(np.sqrt(grad @ cov @ grad))
