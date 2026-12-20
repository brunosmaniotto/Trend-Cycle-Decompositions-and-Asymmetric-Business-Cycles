"""Best-achievable benchmarks for the simulated designs with an I(2) trend.

The data-generating process is a nonlinear state-space model without measurement error:

    z_t   = rho z_{t-1} + eps_t                 eps  ~ N(0, sigma_eps^2)
    c_t   = f(z_t) = z_t (1 - kappa 1{z_t > 0})
    g_t   = g_{t-1} + zeta_t                    zeta ~ N(0, sigma_zeta^2)
    tau_t = tau_{t-1} + g_t
    y_t   = tau_t + c_t

particle_smoother   posterior mean of the trend given the whole sample (and given data up
                    to t), from a fully adapted particle filter. Given a particle's past,
                    the density of z_t is a two-piece truncated normal, so z_t is drawn
                    from its exact conditional and all particles keep equal weight.
                    Smoothed means come from the particles' ancestral lines.
linear_smoother     the best linear smoother (generalised least squares with the AR(1)
                    covariance of the cycle and a diffuse I(2) trend). It equals the
                    posterior mean when kappa = 0, which is the check on the particle code.

Both use the true parameters. They are bounds on what a filter can achieve, not filters.
"""
from __future__ import annotations

import numpy as np
from scipy.special import log_ndtr, ndtri_exp

from .dgp import Calibration
from .filters import second_difference_matrix

LOG2PI = np.log(2.0 * np.pi)


def _lognorm(x, var):
    return -0.5 * (LOG2PI + np.log(var) + x * x / var)


def _systematic(logw, rng):
    w = np.exp(logw - logw.max())
    w /= w.sum()
    n = w.size
    pos = (rng.random() + np.arange(n)) / n
    return np.minimum(np.searchsorted(np.cumsum(w), pos), n - 1)


def particle_smoother(y, kappa: float, cal: Calibration = Calibration(), n_particles: int = 20000,
                      rng: np.random.Generator | None = None):
    """Returns dict with 'smoothed' and 'filtered' trend means, the log likelihood
    (conditional on the first two observations) and the number of distinct ancestors
    at the first date."""
    rng = rng or np.random.default_rng(0)
    y = np.asarray(y, dtype=float)
    T, N = y.size, n_particles
    a = 1.0 - kappa
    ve, vz = cal.sigma_eps ** 2, cal.sigma_zeta ** 2
    s2m = 1.0 / (1.0 / ve + 1.0 / vz)
    s2p = 1.0 / (1.0 / ve + a * a / vz)
    sm, sp = np.sqrt(s2m), np.sqrt(s2p)

    def f(z):
        return np.where(z > 0.0, a * z, z)

    Z = np.empty((T, N))
    A = np.empty((T, N), dtype=np.int32)
    z = rng.normal(0.0, cal.sd_z, N)
    Z[0] = z
    A[0] = np.arange(N)
    tau_prev = y[0] - f(z)
    z = cal.rho * z + rng.normal(0.0, cal.sigma_eps, N)
    Z[1] = z
    A[1] = np.arange(N)
    tau = y[1] - f(z)
    g = tau - tau_prev
    filtered = np.empty(T)
    filtered[0] = tau_prev.mean()
    filtered[1] = tau.mean()
    loglik = 0.0
    for t in range(2, T):
        m = cal.rho * z
        r = y[t] - tau - g
        mu_m = s2m * (m / ve + r / vz)
        mu_p = s2p * (m / ve + a * r / vz)
        lm = _lognorm(m - r, ve + vz) + log_ndtr(-mu_m / sm)
        lp = _lognorm(r - a * m, vz + a * a * ve) + log_ndtr(mu_p / sp)
        lw = np.logaddexp(lm, lp)
        loglik += lw.max() + np.log(np.mean(np.exp(lw - lw.max())))
        idx = _systematic(lw, rng)
        A[t] = idx
        mu_m, mu_p, lm, lp, lw = mu_m[idx], mu_p[idx], lm[idx], lp[idx], lw[idx]
        tau, g = tau[idx], g[idx]
        neg = np.log(rng.random(N)) < lm - lw
        lu = np.log(rng.random(N))
        # z <= 0: N(mu_m, s2m) truncated above at 0;  z > 0: N(mu_p, s2p) truncated below at 0
        z_neg = mu_m + sm * ndtri_exp(lu + log_ndtr(-mu_m / sm))
        z_pos = mu_p - sp * ndtri_exp(lu + log_ndtr(mu_p / sp))
        z = np.where(neg, np.minimum(z_neg, 0.0), np.maximum(z_pos, 0.0))
        Z[t] = z
        tau_new = y[t] - f(z)
        g = tau_new - tau
        tau = tau_new
        filtered[t] = tau.mean()
    smoothed = np.empty(T)
    idx = np.arange(N)
    for t in range(T - 1, -1, -1):
        smoothed[t] = y[t] - f(Z[t, idx]).mean()
        if t > 0:
            idx = A[t, idx]
    return {"smoothed": smoothed, "filtered": filtered, "loglik": loglik,
            "ancestors_at_start": int(np.unique(idx).size)}


def linear_smoother(y, cal: Calibration = Calibration(), cycle_var_scale: float = 1.0):
    """Best linear smoother of the trend for an AR(1) cycle with the calibrated
    autocorrelation and a diffuse I(2) trend."""
    y = np.asarray(y, dtype=float)
    T = y.size
    D = second_difference_matrix(T)
    D = D.toarray() if hasattr(D, "toarray") else np.asarray(D)
    # precision of a stationary AR(1): tridiagonal
    P = np.zeros((T, T))
    i = np.arange(T)
    P[i, i] = 1.0 + cal.rho ** 2
    P[0, 0] = P[-1, -1] = 1.0
    P[i[:-1], i[:-1] + 1] = P[i[:-1] + 1, i[:-1]] = -cal.rho
    P /= cal.sigma_eps ** 2 * cycle_var_scale
    return np.linalg.solve(P + D.T @ D / cal.sigma_zeta ** 2, P @ y)
