"""Own ComBat (parametric empirical Bayes; Johnson et al. 2007, Fortin et al. 2018), written for the A5 check.

Rows = participants, columns = features (the library uses features x participants). It follows the numerical
definitions that SPEC_A5 fixes by naming neuroCombat 0.2.12: pooled variance divided by n, per-batch variances with
ddof 1, EB hyperpriors per batch over features, iteration until the relative change is <= 1e-4, and the training-data
transform (x - grand mean - covariate part - sigma*gamma*) / sqrt(delta*) * sigma + grand mean + covariate part.
Two library details are reproduced on purpose, so that the check can match the run to rounding error:
  cont_float32  continuous covariates enter the design rounded to float32 (make_design_matrix casts them);
  signed_change the convergence test divides |new - old| by the signed old value (it_sol), so only features with a
                positive gamma / delta drive the stopping rule.
The held-out transform is the one SPEC_A5 3.2 describes for neuroCombatFromTraining: the held-out covariates are not
read; the training mean of the covariate part is used, and the whole deviation is divided by sqrt(delta*).
"""
import numpy as np


def design(batch, cats, conts, cont_float32=True):
    levels = np.unique(batch)
    Bd = (batch[:, None] == levels[None, :]).astype(float)
    parts = [Bd]
    for c in cats:
        u = np.unique(c)
        if len(u) > 1:
            parts.append((c[:, None] == u[None, 1:]).astype(float))
    for c in conts:
        v = np.asarray(c, float)
        parts.append((v.astype(np.float32).astype(float) if cont_float32 else v)[:, None])
    return levels, Bd, np.hstack(parts)


def fit(Y, batch, cats=(), conts=(), cont_float32=True, signed_change=True, conv=1e-4):
    """Y: n x p without missing values. Returns (harmonised Y, estimates)."""
    Y = np.asarray(Y, float); n = Y.shape[0]
    levels, Bd, Dm = design(np.asarray(batch), [np.asarray(c) for c in cats], conts, cont_float32)
    k = Bd.shape[1]; nb = Bd.sum(0)
    beta = np.linalg.solve(Dm.T @ Dm, Dm.T @ Y)
    grand = (nb / n) @ beta[:k]
    covpart = Dm[:, k:] @ beta[k:] if Dm.shape[1] > k else np.zeros_like(Y)
    vp = ((Y - Dm @ beta) ** 2).sum(0) / n
    S = (Y - grand - covpart) / np.sqrt(vp)
    idx = [np.flatnonzero(Bd[:, i] == 1) for i in range(k)]
    g_hat = np.array([S[ix].mean(0) for ix in idx])                     # k x p
    d_hat = np.array([S[ix].var(0, ddof=1) for ix in idx]); d_hat[d_hat == 0] = 1
    g_bar = g_hat.mean(1); t2 = g_hat.var(1, ddof=1)
    m = d_hat.mean(1); s2 = d_hat.var(1, ddof=1)
    a = (2 * s2 + m ** 2) / s2; b = (m * s2 + m ** 3) / s2
    g_star = np.empty_like(g_hat); d_star = np.empty_like(d_hat); iters = []
    for i, ix in enumerate(idx):
        ni = len(ix); g_old, d_old = g_hat[i].copy(), d_hat[i].copy(); change, it = 1.0, 0
        while change > conv:
            g_new = (t2[i] * ni * g_hat[i] + d_old * g_bar[i]) / (t2[i] * ni + d_old)
            ss = ((S[ix] - g_new) ** 2).sum(0)
            d_new = (0.5 * ss + b[i]) / (ni / 2.0 + a[i] - 1.0)
            if signed_change:
                change = max((np.abs(g_new - g_old) / g_old).max(), (np.abs(d_new - d_old) / d_old).max())
            else:
                change = max((np.abs(g_new - g_old) / np.abs(g_old)).max(), (np.abs(d_new - d_old) / d_old).max())
            g_old, d_old = g_new, d_new; it += 1
        g_star[i], d_star[i] = g_new, d_new; iters.append(it)
    H = np.empty_like(Y)
    for i, ix in enumerate(idx):
        H[ix] = (S[ix] - g_star[i]) / np.sqrt(d_star[i])
    H = H * np.sqrt(vp) + grand + covpart
    est = dict(levels=levels, grand=grand, covpart=covpart, covmean=covpart.mean(0), vp=vp, g_star=g_star, d_star=d_star,
               g_hat=g_hat, d_hat=d_hat, iters=iters)
    return H, est


def apply_from_training(Y, batch, est):
    """Held-out transform (neuroCombatFromTraining semantics as disclosed in SPEC_A5 3.2)."""
    Y = np.asarray(Y, float); lv = list(est["levels"])
    w = np.array([lv.index(x) for x in np.asarray(batch)])          # raises if a batch is not in training
    stand = est["grand"] + est["covmean"]
    Z = (Y - stand) / np.sqrt(est["vp"])
    Z = (Z - est["g_star"][w]) / np.sqrt(est["d_star"][w])
    return Z * np.sqrt(est["vp"]) + stand


def usable(Xraw_tr, batch_tr):
    """C3's rule: every vendor of the training fold has >= 3 non-missing values and a positive SD."""
    ok = np.ones(Xraw_tr.shape[1], bool)
    for v in np.unique(batch_tr):
        sub = Xraw_tr[batch_tr == v]; fin = np.isfinite(sub); cnt = fin.sum(0)
        with np.errstate(all="ignore"):
            sd = np.nanstd(sub, 0, ddof=1)
        ok &= (cnt >= 3) & (np.nan_to_num(sd, nan=0.0) > 0)
    return ok
