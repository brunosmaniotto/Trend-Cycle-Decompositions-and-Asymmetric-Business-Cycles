"""A filter that centres the cycle on its mode (exploratory, 2026-12-12).

    min_x  - sum_t K((y_t - x_t) / h)  +  lam * sum_t (D x)_t^2,     K(u) = exp(-u^2 / 2)

The fit term rewards observations close to the trend and ignores those far from it on
either side, so the trend settles where output is most often found. If the cycle's
distribution has a single peak at zero (output is at potential more often than at any
other distance from it), this centre is right whether the cycle is symmetric or not.

The problem is not convex. It is solved by iterated weighted HP steps (weights
exp(-c^2 / 2h^2)), starting from the HP trend with a wide bandwidth that shrinks to h.
h = b * s, with s a robust scale of the HP-1600 cycle and b the bandwidth factor.
"""
from __future__ import annotations

import numpy as np
from scipy.linalg import solveh_banded

from .filters import FilterError, _penta_bands, hp_filter


def robust_scale(y):
    c = hp_filter(y, 1600.0)[1]
    return 1.4826 * np.median(np.abs(c - np.median(c)))


def modal_hp_filter(y, lam: float, b: float = 1.0, max_iter: int = 500, tol: float = 1e-7,
                    start=None, steps=(8.0, 4.0, 2.0, 1.5, 1.0)):
    """Returns (trend, cycle). b is the bandwidth in units of the robust scale of the HP cycle."""
    y = np.asarray(y, dtype=float).ravel()
    T = len(y)
    h_target = b * robust_scale(y)
    base = _penta_bands(T, lam)
    base[2] -= 1.0
    x = hp_filter(y, lam)[0] if start is None else np.asarray(start, dtype=float)
    for mult in steps:
        h = h_target * mult
        for _ in range(max_iter):
            w = np.exp(-0.5 * ((y - x) / h) ** 2) / h ** 2 + 1e-10
            ab = base.copy()
            ab[2] += 0.5 * w            # stationarity: 0.5 * w * (x - y) + lam D'D x = 0
            x_new = solveh_banded(ab, 0.5 * w * y)
            done = np.max(np.abs(x_new - x)) < tol * max(1.0, np.max(np.abs(x)))
            x = x_new
            if done:
                break
        else:
            raise FilterError("modal HP filter did not converge")
    return x, y - x


def objective(y, x, lam, h):
    return -np.sum(np.exp(-0.5 * ((y - x) / h) ** 2)) + lam * np.sum(np.diff(x, 2) ** 2)
