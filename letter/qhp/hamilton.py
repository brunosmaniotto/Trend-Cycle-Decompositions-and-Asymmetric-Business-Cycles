"""Hamilton (2018) regression filter and its quantile-regression versions.

    y_{t+h} = a + b_1 y_t + ... + b_p y_{t-p+1} + v_{t+h}

The cycle is the residual v. Least squares gives Hamilton's filter. The check
loss rho_tau gives a quantile version; tau = 0.5 is the least-absolute-deviations
filter of the dissertation ("L1-Hamilton").

Because the regression has a constant, the least-squares cycle sums to zero in
every sample, and it is orthogonal to the p lags. The tau version has a share of
negative residuals of at most tau (Koenker and Bassett 1978).
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import linprog

from .filters import FilterError


def design(y, h: int = 8, p: int = 4):
    y = np.asarray(y, dtype=float).ravel()
    T = y.size
    n = T - h - p + 1
    if n <= p + 1:
        raise ValueError(f"series of length {T} too short for h={h}, p={p}")
    X = np.ones((n, p + 1))
    for j in range(p):
        X[:, j + 1] = y[p - 1 - j: T - h - j]
    return X, y[h + p - 1:]


def hamilton_filter(y, h: int = 8, p: int = 4, tau: float | None = None):
    """Returns (fitted, cycle), each of length T with NaN in the first h+p-1 places.
    tau=None: least squares. tau in (0,1): quantile regression at tau."""
    y = np.asarray(y, dtype=float).ravel()
    X, target = design(y, h, p)
    n, k = X.shape
    if tau is None:
        beta = np.linalg.lstsq(X, target, rcond=None)[0]
    else:
        if not 0.0 < tau < 1.0:
            raise ValueError("tau must lie in (0, 1)")
        # min tau*1'u + (1-tau)*1'v  s.t.  X b + u - v = target, u, v >= 0
        c = np.concatenate([np.zeros(k), np.full(n, tau), np.full(n, 1.0 - tau)])
        A = np.hstack([X, np.eye(n), -np.eye(n)])
        bounds = [(None, None)] * k + [(0.0, None)] * (2 * n)
        res = linprog(c, A_eq=A, b_eq=target, bounds=bounds, method="highs")
        if res.status != 0:
            raise FilterError(f"quantile Hamilton regression failed: {res.message}")
        beta = res.x[:k]
    fitted = np.full(y.size, np.nan)
    cycle = np.full(y.size, np.nan)
    fitted[h + p - 1:] = X @ beta
    cycle[h + p - 1:] = target - X @ beta
    return fitted, cycle
