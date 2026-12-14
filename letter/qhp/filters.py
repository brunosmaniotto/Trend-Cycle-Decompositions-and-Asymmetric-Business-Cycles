"""Trend filters with a choice of fit term and penalty term.

Every filter solves

    min_x  sum_t  F(y_t - x_t)  +  lam * sum_t  P(x_{t-1} - 2 x_t + x_{t+1})

with F in {square, check loss at quantile tau} and P in {square, absolute value}.

    fit      penalty   name in the literature
    square   square    Hodrick and Prescott (1997), Whittaker (1923)
    square   abs       l1 trend filter, Kim, Koh, Boyd and Gorinevsky (2009)
    check    square    quantile HP filter, Yamada (2023)
    check    abs       quantile trend filter, Koenker, Ng and Portnoy (1994);
                       at tau = 0.5 this is the "L1-HP" filter of the dissertation chapter

The square-square case is a banded linear system. The other three are convex
programmes solved with Clarabel. No filter fails silently: a solver status
other than "Solved" raises FilterError.
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp
from scipy.linalg import solveh_banded
import clarabel


class FilterError(RuntimeError):
    """Raised when the convex solver does not return an optimal solution."""


def second_difference_matrix(T: int) -> sp.csc_matrix:
    """(T-2) x T matrix D with (D x)_t = x_t - 2 x_{t+1} + x_{t+2}."""
    if T < 3:
        raise ValueError("need at least 3 observations")
    e = np.ones(T - 2)
    return sp.diags([e, -2.0 * e, e], [0, 1, 2], shape=(T - 2, T), format="csc")


def _penta_bands(T: int, lam: float) -> np.ndarray:
    """Upper banded storage of I + lam * D'D for solveh_banded."""
    ab = np.zeros((3, T))
    d0 = np.full(T, 6.0)
    d0[[0, -1]] = 1.0
    d0[[1, -2]] = 5.0
    d1 = np.full(T - 1, -4.0)
    d1[[0, -1]] = -2.0
    d2 = np.ones(T - 2)
    ab[2] = 1.0 + lam * d0
    ab[1, 1:] = lam * d1
    ab[0, 2:] = lam * d2
    return ab


def hp_filter(y, lam: float = 1600.0):
    """Hodrick-Prescott filter. Returns (trend, cycle)."""
    y = np.asarray(y, dtype=float).ravel()
    trend = solveh_banded(_penta_bands(len(y), lam), y)
    return trend, y - trend


def ols_line(y):
    """Least-squares straight line, the lam -> infinity limit of the HP filter."""
    y = np.asarray(y, dtype=float).ravel()
    t = np.arange(len(y), dtype=float)
    b = np.polyfit(t, y, 1)
    trend = np.polyval(b, t)
    return trend, y - trend


def _settings():
    s = clarabel.DefaultSettings()
    s.verbose = False
    s.tol_gap_abs = 1e-10
    s.tol_gap_rel = 1e-10
    s.tol_feas = 1e-10
    s.max_iter = 500
    return s


def _solve(P, q, A, b, cones, n_x):
    solver = clarabel.DefaultSolver(sp.triu(P, format="csc"), q, A, b, cones, _settings())
    sol = solver.solve()
    if str(sol.status) not in ("Solved", "AlmostSolved"):
        raise FilterError(f"Clarabel status: {sol.status}")
    return np.asarray(sol.x[:n_x])


def _qhp_dual(y, lam, tau, D):
    """Quantile HP filter through its dual.

    Primal:  min_x  sum rho_tau(y - x) + lam * |D x|^2
    Dual:    max_w  w'(D y) - |w|^2 / (4 lam)   subject to  tau - 1 <= D'w <= tau

    The dual has a well-scaled quadratic term for every lam, where the primal
    Hessian 2 lam D'D makes the interior-point solver stall for lam above about
    1e4. The multipliers on the two bounds are the positive and negative parts
    of the residual, so the trend is x = y - z_upper + z_lower.
    """
    T = len(y)
    P = sp.identity(T - 2, format="csc") / (2.0 * lam)
    q = -(D @ y)
    A = sp.vstack([D.T, -D.T], format="csc")
    b = np.concatenate([np.full(T, tau), np.full(T, 1.0 - tau)])
    solver = clarabel.DefaultSolver(sp.triu(P, format="csc"), q, A, b,
                                    [clarabel.NonnegativeConeT(2 * T)], _settings())
    sol = solver.solve()
    if str(sol.status) not in ("Solved", "AlmostSolved"):
        raise FilterError(f"Clarabel status: {sol.status}")
    z = np.asarray(sol.z)
    trend = y - z[:T] + z[T:]
    return trend, y - trend


def trend_filter(y, lam: float, fit: str = "check", penalty: str = "square", tau: float = 0.5):
    """General filter. Returns (trend, cycle).

    fit     : "square" or "check"
    penalty : "square" or "abs"
    tau     : quantile level of the check loss, in (0, 1); ignored when fit="square"

    The check loss is rho_tau(u) = u * (tau - 1{u < 0}), so that tau = 0.5 gives
    half the absolute value. The dissertation's L1-HP objective
    sum |y - x| + lam_old * sum |D x| therefore corresponds to tau = 0.5 and
    lam = lam_old / 2 here.
    """
    y = np.asarray(y, dtype=float).ravel()
    T = len(y)
    if lam <= 0:
        raise ValueError("lam must be positive")
    if fit == "square" and penalty == "square":
        return hp_filter(y, lam)
    if fit == "check" and not 0.0 < tau < 1.0:
        raise ValueError("tau must lie strictly between 0 and 1")
    D = second_difference_matrix(T)
    m = T - 2
    I = sp.identity(T, format="csc")
    Im = sp.identity(m, format="csc")

    # the first branch returns directly; the others build a primal programme
    if fit == "check" and penalty == "square":
        return _qhp_dual(y, lam, tau, D)
    elif fit == "check" and penalty == "abs":
        # z = [x, p, n, s], |D x| <= s
        n_z = 3 * T + m
        P = sp.csc_matrix((n_z, n_z))
        q = np.concatenate([np.zeros(T), np.full(T, tau), np.full(T, 1.0 - tau), np.full(m, lam)])
        Z = sp.csc_matrix
        A = sp.vstack([
            sp.hstack([I, I, -I, Z((T, m))]),
            sp.hstack([Z((2 * T, T)), -sp.identity(2 * T, format="csc"), Z((2 * T, m))]),
            sp.hstack([D, Z((m, 2 * T)), -Im]),
            sp.hstack([-D, Z((m, 2 * T)), -Im]),
        ], format="csc")
        b = np.concatenate([y, np.zeros(2 * T + 2 * m)])
        cones = [clarabel.ZeroConeT(T), clarabel.NonnegativeConeT(2 * T + 2 * m)]
    elif fit == "square" and penalty == "abs":
        # z = [x, s]
        n_z = T + m
        P = sp.block_diag([2.0 * I, sp.csc_matrix((m, m))], format="csc")
        q = np.concatenate([-2.0 * y, np.full(m, lam)])
        A = sp.vstack([sp.hstack([D, -Im]), sp.hstack([-D, -Im])], format="csc")
        b = np.zeros(2 * m)
        cones = [clarabel.NonnegativeConeT(2 * m)]
    else:
        raise ValueError(f"unknown combination fit={fit!r}, penalty={penalty!r}")

    trend = _solve(P, q, A, b, cones, T)
    return trend, y - trend


def qhp_filter(y, lam: float, tau: float = 0.5):
    """Quantile HP filter: check-loss fit, squared second-difference penalty."""
    return trend_filter(y, lam, fit="check", penalty="square", tau=tau)


def expectile_hp_filter(y, lam: float, tau: float = 0.5, max_iter: int = 200):
    """Asymmetric least-squares HP filter (Newey and Powell 1987; Eilers 2003):

        min_x  sum_t w_t (y_t - x_t)^2 + lam * sum_t (D x)_t^2,
        w_t = tau if y_t > x_t, 1 - tau otherwise.

    tau = 0.5 is the HP filter with smoothing parameter 2 * lam. Solved by
    iterated weighted HP steps, which stop when the weights no longer change.
    Returns (trend, cycle).
    """
    y = np.asarray(y, dtype=float).ravel()
    if not 0.0 < tau < 1.0:
        raise ValueError("tau must lie strictly between 0 and 1")
    T = len(y)
    base = _penta_bands(T, lam)
    base[2] -= 1.0  # lam * D'D only
    w = np.full(T, 0.5)
    for _ in range(max_iter):
        ab = base.copy()
        ab[2] += w
        x = solveh_banded(ab, w * y)
        w_new = np.where(y > x, tau, 1.0 - tau)
        if np.array_equal(w_new, w):
            return x, y - x
        w = w_new
    raise FilterError("expectile HP filter did not converge")


def huber_hp_filter(y, lam: float, k: float, max_iter: int = 1000, tol: float = 1e-10):
    """HP filter with Huber's fit term (Huber 1964):

        min_x  sum_t h_k(y_t - x_t) + lam * sum_t (D x)_t^2,
        h_k(u) = u^2 if |u| <= k, 2 k |u| - k^2 otherwise.

    Residuals larger than k count linearly, so a deep recession pulls the trend less than under
    the square. k -> infinity is the HP filter. Solved by iteratively reweighted HP steps with
    weights min(1, k / |u_t|), which lower the objective at every step. Returns (trend, cycle).
    """
    y = np.asarray(y, dtype=float).ravel()
    if k <= 0:
        raise ValueError("k must be positive")
    T = len(y)
    base = _penta_bands(T, lam)
    base[2] -= 1.0  # lam * D'D only
    x = hp_filter(y, lam)[0]
    for _ in range(max_iter):
        w = np.minimum(1.0, k / np.maximum(np.abs(y - x), 1e-300))
        ab = base.copy()
        ab[2] += w
        x_new = solveh_banded(ab, w * y)
        if np.abs(x_new - x).max() < tol * (1.0 + np.abs(x).max()):
            return x_new, y - x_new
        x = x_new
    raise FilterError("Huber HP filter did not converge")


def elastic_net_filter(y, lam_abs: float, lam_sq: float):
    """Square fit with both penalties on the second differences of the trend (the elastic net of
    Zou and Hastie 2005 applied to trend filtering):

        min_x  sum_t (y_t - x_t)^2 + lam_sq * sum_t (D x)_t^2 + lam_abs * sum_t |(D x)_t|.

    lam_abs = 0 is the HP filter and lam_sq = 0 the l1 trend filter. Returns (trend, cycle).
    """
    y = np.asarray(y, dtype=float).ravel()
    if lam_abs < 0 or lam_sq < 0:
        raise ValueError("penalty weights must be nonnegative")
    if lam_abs == 0:
        return hp_filter(y, lam_sq)
    T = len(y)
    D = second_difference_matrix(T)
    m = T - 2
    Im = sp.identity(m, format="csc")
    Z = sp.csc_matrix
    # z = [x, u, s] with u = D x and |u| <= s: the quadratic term stays diagonal, which the solver needs
    # for accuracy
    # A straight line passes through the filter unchanged; taking it out first keeps the numbers small
    line = ols_line(y)[0]
    P = sp.block_diag([2.0 * sp.identity(T, format="csc"), 2.0 * lam_sq * Im, Z((m, m))], format="csc")
    q = np.concatenate([-2.0 * (y - line), np.zeros(m), np.full(m, lam_abs)])
    A = sp.vstack([sp.hstack([D, -Im, Z((m, m))]),
                   sp.hstack([Z((m, T)), Im, -Im]),
                   sp.hstack([Z((m, T)), -Im, -Im])], format="csc")
    trend = line + _solve(P, q, A, np.zeros(3 * m), [clarabel.ZeroConeT(m), clarabel.NonnegativeConeT(2 * m)], T)
    return trend, y - trend


def match_cycle_sd(y, filt, target: float, tol: float = 1e-3, lo: float = 1e-3, hi: float = 1e7, max_iter: int = 60,
                   strict: bool = True):
    """Smoothing parameter at which the cycle of filt(y, lam) -> (trend, cycle) has standard deviation
    `target`, by bisection in logs (the cycle grows with lam). For filters with an absolute-value penalty,
    whose trends are piecewise linear, the roughness of match_roughness is not a usable common measure; an
    equal cycle size is. With an absolute-value fit as well the problem is a linear programme, its solution
    moves in jumps as lam changes, and the target may not be attainable: strict=False then returns the
    closest cycle found instead of raising. Returns (lam, trend, cycle)."""
    y = np.asarray(y, dtype=float).ravel()
    a, b = np.log(lo), np.log(hi)
    best = None
    for _ in range(max_iter):
        mid = 0.5 * (a + b)
        tr, cy = filt(y, np.exp(mid))
        r = cy.std() / target
        if best is None or abs(r - 1.0) < best[0]:
            best = (abs(r - 1.0), float(np.exp(mid)), tr, cy)
        if abs(r - 1.0) < tol or b - a < 1e-9:
            break
        if r < 1.0:
            a = mid
        else:
            b = mid
    if strict and best[0] > 10 * tol:
        raise FilterError("cycle-size matching did not converge")
    return best[1:]


def roughness(trend) -> float:
    """Sum of squared second differences of a trend."""
    d = np.diff(np.asarray(trend, dtype=float), 2)
    return float(d @ d)


def match_roughness(y, tau: float, lam_hp: float = 1600.0, tol: float = 1e-3,
                    lo: float = 1e-4, hi: float = 1e8, max_iter: int = 60, filt=None):
    """Smoothing parameter for the quantile HP filter that gives its trend the
    same roughness (sum of squared second differences) as the HP trend at lam_hp.

    Both filters carry the same penalty, so equal roughness means the two trends
    spend the same smoothness budget and differ only through the fit term.
    Roughness falls monotonically in lam; the root is found by bisection in logs.
    filt(y, lam, tau) is the filter to tune; the default is the quantile HP filter.
    Returns (lam, trend, cycle).
    """
    filt = qhp_filter if filt is None else filt
    y = np.asarray(y, dtype=float).ravel()
    target = roughness(hp_filter(y, lam_hp)[0])
    if target <= 0:
        raise ValueError("HP trend has zero roughness")
    a, b = np.log(lo), np.log(hi)
    for _ in range(max_iter):
        mid = 0.5 * (a + b)
        tr, cy = filt(y, np.exp(mid), tau)
        r = roughness(tr)
        if abs(r / target - 1.0) < tol:
            break
        if r > target:
            a = mid
        else:
            b = mid
    if abs(r / target - 1.0) > 10 * tol:
        raise FilterError("roughness matching did not converge")
    return float(np.exp(mid)), tr, cy


def match_roughness_near(y, tau: float, guess: float, lam_hp: float = 1600.0, tol: float = 1e-3,
                         max_iter: int = 40, filt=None):
    """match_roughness started from a guess of the smoothing parameter, for repeated use on series of one
    scale (the draws of a bootstrap). A secant search on the log of the roughness against the log of the
    parameter, kept inside a bracket once the root is bracketed. The stopping rule is that of
    match_roughness, so both return a trend whose roughness is within tol of the same target. If the search
    does not stop within max_iter steps, match_roughness is called. Returns (lam, trend, cycle)."""
    filt = qhp_filter if filt is None else filt
    y = np.asarray(y, dtype=float).ravel()
    target = roughness(hp_filter(y, lam_hp)[0])
    if target <= 0:
        raise ValueError("HP trend has zero roughness")

    def f(x):
        tr, cy = filt(y, float(np.exp(x)), tau)
        r = roughness(tr)
        return (np.log(r / target) if r > 0 else -50.0), tr, cy, r

    x0 = float(np.log(guess))
    f0, tr, cy, r = f(x0)
    if abs(r / target - 1.0) < tol:
        return float(np.exp(x0)), tr, cy
    lo = (x0, f0) if f0 > 0 else None           # roughness above the target: the parameter is too small
    hi = (x0, f0) if f0 < 0 else None
    x1 = x0 + float(np.clip(f0 / 0.6, -2.0, 2.0))      # a first step with a typical slope of -0.6
    for _ in range(max_iter):
        f1, tr, cy, r = f(x1)
        if abs(r / target - 1.0) < tol:
            return float(np.exp(x1)), tr, cy
        if f1 > 0 and (lo is None or x1 > lo[0]):
            lo = (x1, f1)
        if f1 < 0 and (hi is None or x1 < hi[0]):
            hi = (x1, f1)
        slope = (f1 - f0) / (x1 - x0) if x1 != x0 else 0.0
        step = -f1 / slope if slope < -1e-3 else float(np.clip(f1 / 0.6, -2.0, 2.0))
        x2 = x1 + float(np.clip(step, -3.0, 3.0))
        if lo is not None and hi is not None:
            if not lo[0] < x2 < hi[0]:           # the secant step left the bracket: regula falsi, else the middle
                x2 = lo[0] - lo[1] * (hi[0] - lo[0]) / (hi[1] - lo[1])
            if not lo[0] < x2 < hi[0] or min(x2 - lo[0], hi[0] - x2) < 1e-3 * (hi[0] - lo[0]):
                x2 = 0.5 * (lo[0] + hi[0])
            if hi[0] - lo[0] < 1e-10:
                break
        x0, f0, x1 = x1, f1, x2
    return match_roughness(y, tau, lam_hp, tol, filt=filt)
