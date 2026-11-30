"""Own implementations: beta regression (logit mean, log precision) by maximum likelihood, fractional logit (quasi-binomial
IRLS with Pearson scale), OLS; average marginal effects and their delta-method SEs. Written for the independent check."""
import numpy as np
from scipy.special import expit, gammaln, digamma, polygamma
from scipy.optimize import minimize


# ------------------------------------------------------------------ beta regression
def _beta_ll_grad(theta, X, y, ly, l1y):
    k = X.shape[1]
    b, g = theta[:k], theta[k]
    eta = X @ b; mu = expit(eta); phi = np.exp(g)
    a, c = mu * phi, (1 - mu) * phi
    ll = np.sum(gammaln(phi) - gammaln(a) - gammaln(c) + (a - 1) * ly + (c - 1) * l1y)
    dmu = phi * (ly - l1y - digamma(a) + digamma(c))            # d ll / d mu
    gb = X.T @ (dmu * mu * (1 - mu))
    gg = phi * np.sum(digamma(phi) - mu * digamma(a) - (1 - mu) * digamma(c) + mu * ly + (1 - mu) * l1y)
    return ll, np.r_[gb, gg]


def _beta_hess(theta, X, y, ly, l1y):
    """Analytic observed Hessian of the log likelihood in (beta, log phi)."""
    k = X.shape[1]
    b, g = theta[:k], theta[k]
    eta = X @ b; mu = expit(eta); phi = np.exp(g)
    a, c = mu * phi, (1 - mu) * phi
    t1a, t1c = polygamma(1, a), polygamma(1, c)
    s = ly - l1y - digamma(a) + digamma(c)                        # d ll_i / d mu / phi
    dm = mu * (1 - mu); d2m = dm * (1 - 2 * mu)
    # d2 ll / d mu2 = -phi^2 (t1a + t1c)
    w_bb = -phi ** 2 * (t1a + t1c) * dm ** 2 + phi * s * d2m
    Hbb = (X * w_bb[:, None]).T @ X
    # d/dphi of (phi * s) = s + phi * (-mu t1a + (1-mu) t1c); times dphi/dg = phi
    dsdphi = s + phi * (-mu * t1a + (1 - mu) * t1c)
    Hbg = X.T @ (dsdphi * phi * dm)
    # gg: d/dg [phi * h(phi)] = phi*h + phi^2 h'
    h = digamma(phi) - mu * digamma(a) - (1 - mu) * digamma(c) + mu * ly + (1 - mu) * l1y
    hp = polygamma(1, phi) - mu ** 2 * t1a - (1 - mu) ** 2 * t1c
    Hgg = np.sum(phi * h + phi ** 2 * hp)
    H = np.zeros((k + 1, k + 1)); H[:k, :k] = Hbb; H[:k, k] = H[k, :k] = Hbg; H[k, k] = Hgg
    return H


def beta_fit(X, y, tol=1e-10, maxit=200):
    """Newton-Raphson with step halving from an OLS-on-logit start; BFGS fallback. Returns (theta, cov, converged)."""
    ly, l1y = np.log(y), np.log1p(-y)
    z = ly - l1y
    b0 = np.linalg.lstsq(X, z, rcond=None)[0]
    mu0 = expit(X @ b0); r = z - X @ b0
    s2 = r @ r / (len(y) - X.shape[1]) * (mu0 * (1 - mu0)) ** 2
    phi0 = max(np.mean(mu0 * (1 - mu0) / s2) - 1, 1.0)
    th = np.r_[b0, np.log(phi0)]
    ll, gr = _beta_ll_grad(th, X, y, ly, l1y)
    conv = False
    for _ in range(maxit):
        H = _beta_hess(th, X, y, ly, l1y)
        try:
            step = np.linalg.solve(H, -gr)
        except np.linalg.LinAlgError:
            break
        if gr @ step <= 0:                         # not an ascent direction: use gradient
            step = gr / max(np.abs(gr).max(), 1.0)
        t = 1.0
        while t > 1e-8:
            nt = th + t * step
            nll, ngr = _beta_ll_grad(nt, X, y, ly, l1y)
            if np.isfinite(nll) and nll >= ll - 1e-12:
                break
            t /= 2
        th, ll_old, ll, gr = nt, ll, nll, ngr
        if np.max(np.abs(gr)) < tol * max(1.0, abs(ll)) or abs(ll - ll_old) < 1e-14 * max(1.0, abs(ll)):
            conv = np.max(np.abs(gr)) < 1e-7 * max(1.0, abs(ll))      # relative: |ll| is ~900 here
            break
    if not conv:
        res = minimize(lambda t_: tuple(-v for v in _beta_ll_grad(t_, X, y, ly, l1y)), th, jac=True, method="BFGS",
                       options=dict(gtol=1e-9, maxiter=2000))
        th = res.x; ll, gr = _beta_ll_grad(th, X, y, ly, l1y); conv = np.max(np.abs(gr)) < 1e-7 * max(1.0, abs(ll))
    H = _beta_hess(th, X, y, ly, l1y)
    try:
        cov = np.linalg.inv(-H)
    except np.linalg.LinAlgError:
        cov = np.full_like(H, np.nan); conv = False
    return th, cov, bool(conv and np.all(np.isfinite(th)))


# ------------------------------------------------------------------ fractional logit
def fraclogit_fit(X, y, tol=1e-12, maxit=100):
    b = np.linalg.lstsq(X, np.log((y + 0.01) / (1.01 - y)), rcond=None)[0]
    conv = False
    for _ in range(maxit):
        mu = expit(X @ b); w = mu * (1 - mu)
        zw = X @ b + (y - mu) / w
        nb = np.linalg.solve((X * w[:, None]).T @ X, (X * w[:, None]).T @ zw)
        if np.max(np.abs(nb - b)) < tol:
            b = nb; conv = True; break
        b = nb
    mu = expit(X @ b); w = mu * (1 - mu)
    scale = np.sum((y - mu) ** 2 / w) / (len(y) - X.shape[1])
    cov = scale * np.linalg.inv((X * w[:, None]).T @ X)
    return b, cov, conv


# ------------------------------------------------------------------ AMEs
def ame(beta, cov, Xa, Xb, factor=1.0):
    """mean over rows of expit(Xb beta) - expit(Xa beta), times factor; delta-method SE from cov (beta block)."""
    k = Xa.shape[1]
    b = beta[:k]
    ma, mb = expit(Xa @ b), expit(Xb @ b)
    est = factor * np.mean(mb - ma)
    g = factor * ((Xb * (mb * (1 - mb))[:, None]).mean(0) - (Xa * (ma * (1 - ma))[:, None]).mean(0))
    se = float(np.sqrt(g @ cov[:k, :k] @ g)) if cov is not None else np.nan
    return est, se


def ols(X, y):
    return np.linalg.lstsq(X, y, rcond=None)[0]
