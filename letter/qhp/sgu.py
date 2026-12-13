"""Schmitt-Grohe and Uribe (2016, JPE): downward nominal wage rigidity under a currency peg.

A small open economy with a traded endowment y^T and a nontraded good produced with labour, h^alpha.
Households borrow abroad at the country interest rate r. Nominal wages cannot fall by more than the
factor gamma a quarter. Under a peg the nominal wage is the wage in terms of traded goods, so

    w_t = max(gamma * w_{t-1}, w_full(c^T_t)),     w_full = (1 - a) / a * (c^T)^(1 / xi) * alpha,

and when the floor binds hours fall below the endowment of one until the wage equals the value of the
marginal product of labour. Under the optimal exchange-rate policy employment is full in every period:
that economy is the natural one. With equal intra- and intertemporal elasticities (xi = 1 / sigma, the
paper's baseline) traded consumption and debt do not depend on employment, so both economies share the
same debt and traded consumption and differ only in hours.

Built from the authors' own statement of the model, calibration and numerical method in the slides of
chapter 9 of their book (columbia.edu/~mu2166/book/dnwr/slides_dnwr.pdf, sections 9.5 to 9.10, same
baseline as the paper) and the paper's online appendix. Debt is found by value function iteration on
21 x 11 x 501 points. Their discretised driving process (tpm.mat in their code archive) could not be
obtained; `discretise` follows the simulation approach they describe elsewhere (Schmitt-Grohe and Uribe
2009): equally spaced grids, the VAR simulated and each draw assigned to the nearest grid point.
"""
from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache

import numpy as np

from .dgp import Calibration


@dataclass(frozen=True)
class SGUParams:
    gamma: float = 0.99        # wages can fall by at most 1 percent a quarter
    sigma: float = 2.0
    xi: float = 0.5
    a: float = 0.26            # share of tradables in the aggregator
    alpha: float = 0.75        # labour share in the nontraded sector
    beta: float = 0.9635
    r_bar: float = 0.0316      # mean country interest rate, quarterly
    a11: float = 0.79          # VAR(1) of (ln yT, ln((1 + r) / (1 + r_bar))), OLS on Argentine data
    a12: float = -1.36
    a21: float = -0.01
    a22: float = 0.86
    s11: float = 0.00123       # innovation covariance
    s12: float = -0.00008
    s22: float = 0.00004
    n_y: int = 21
    n_r: int = 11
    n_d: int = 501
    d_min: float = 1.0
    d_max: float = 8.34
    width: float = 10.0 ** 0.5   # half-width of the exogenous grids in unconditional standard deviations
    n_sim_tpm: int = 5_000_000
    seed_tpm: int = 20261214

    @property
    def A(self):
        return np.array([[self.a11, self.a12], [self.a21, self.a22]])

    @property
    def Sigma(self):
        return np.array([[self.s11, self.s12], [self.s12, self.s22]])


def unconditional_cov(p: SGUParams):
    A, S = p.A, p.Sigma
    return np.linalg.solve(np.eye(4) - np.kron(A, A), S.ravel()).reshape(2, 2)


def discretise(p: SGUParams):
    """Markov chain for (ln yT, ln((1 + r) / (1 + r_bar))): grid values (n, 2) and transition matrix (n, n).
    Grid points never visited in the simulation are dropped."""
    V = unconditional_cov(p)
    gy = np.linspace(-1.0, 1.0, p.n_y) * p.width * np.sqrt(V[0, 0])
    gr = np.linspace(-1.0, 1.0, p.n_r) * p.width * np.sqrt(V[1, 1])
    rng = np.random.default_rng(p.seed_tpm)
    eps = rng.standard_normal((p.n_sim_tpm, 2)) @ np.linalg.cholesky(p.Sigma).T
    A = p.A
    a11, a12, a21, a22 = A[0, 0], A[0, 1], A[1, 0], A[1, 1]
    x0, x1 = 0.0, 0.0
    path = np.empty((p.n_sim_tpm, 2))
    for t in range(p.n_sim_tpm):               # plain loop: the recursion is not vectorisable
        x0, x1 = a11 * x0 + a12 * x1 + eps[t, 0], a21 * x0 + a22 * x1 + eps[t, 1]
        path[t, 0], path[t, 1] = x0, x1
    step_y, step_r = gy[1] - gy[0], gr[1] - gr[0]
    iy = np.clip(np.rint((path[:, 0] - gy[0]) / step_y), 0, p.n_y - 1).astype(np.int64)
    ir = np.clip(np.rint((path[:, 1] - gr[0]) / step_r), 0, p.n_r - 1).astype(np.int64)
    s = iy * p.n_r + ir
    n = p.n_y * p.n_r
    counts = np.zeros((n, n))
    np.add.at(counts, (s[:-1], s[1:]), 1.0)
    keep = counts.sum(axis=1) > 0
    keep &= counts.sum(axis=0) > 0
    counts = counts[np.ix_(keep, keep)]
    P = counts / counts.sum(axis=1, keepdims=True)
    grid = np.column_stack([np.repeat(gy, p.n_r), np.tile(gr, p.n_y)])[keep]
    return grid, P


@dataclass
class SGUSolution:
    grid: np.ndarray        # (n, 2) exogenous states
    P: np.ndarray           # (n, n)
    d: np.ndarray           # debt grid
    policy: np.ndarray      # (n, n_d) index of next period's debt
    cT: np.ndarray          # (n, n_d) traded consumption
    v: np.ndarray
    iterations: int


def solve(p: SGUParams = SGUParams(), tol: float = 1e-7, max_iter: int = 2000, howard: int = 40) -> SGUSolution:
    """Debt and traded consumption: v(yT, r, d) = max a cT^(1-sigma) / (1-sigma) + beta E v(yT', r', d'),
    cT + d = yT + d' / (1 + r), d' on the grid (its upper end is the debt limit)."""
    grid, P = discretise(p)
    n = grid.shape[0]
    d = np.linspace(p.d_min, p.d_max, p.n_d)
    yT = np.exp(grid[:, 0])
    R = (1.0 + p.r_bar) * np.exp(grid[:, 1])
    u = np.empty((n, p.n_d, p.n_d), dtype=np.float32)
    for s in range(n):
        c = yT[s] - d[:, None] + d[None, :] / R[s]
        with np.errstate(divide="ignore", invalid="ignore"):
            u[s] = np.where(c > 0, p.a * np.maximum(c, 1e-12) ** (1.0 - p.sigma) / (1.0 - p.sigma), -1e10)
    v = np.zeros((n, p.n_d))
    pol = np.zeros((n, p.n_d), dtype=np.int64)
    rows = np.arange(p.n_d)
    for it in range(max_iter):
        ev = p.beta * (P @ v)
        v_new = np.empty_like(v)
        for s in range(n):
            tot = u[s] + ev[s][None, :]
            pol[s] = tot.argmax(axis=1)
            v_new[s] = tot[rows, pol[s]]
        u_pol = np.take_along_axis(u, pol[:, :, None], axis=2)[:, :, 0].astype(float)
        for _ in range(howard):                         # policy evaluation steps between maximisations
            ev = p.beta * (P @ v_new)
            v_new = u_pol + np.take_along_axis(ev, pol, axis=1)
        err = np.abs(v_new - v).max()
        v = v_new
        if err < tol:
            break
    cT = yT[:, None] - d[None, :] + d[pol] / R[:, None]
    return SGUSolution(grid, P, d, pol, cT, v, it + 1)


def full_employment_wage(cT, p: SGUParams):
    return (1.0 - p.a) / p.a * cT ** (1.0 / p.xi) * p.alpha


def simulate_quarters(T, rng, sol: SGUSolution, p: SGUParams = SGUParams(), burn: int = 1000, gamma=None,
                      wage_grid=None):
    """Exogenous chain, debt, traded consumption, and wages and hours under the peg. The wage is carried as
    a number. wage_grid=(low, high, n) instead moves it to the nearest point of a grid equally spaced in
    logs, as the authors' method does with (0.25, 6, 500): a step of 0.64 percent, when gamma = 0.99 lets
    the wage fall by 1 percent a quarter. Only for comparison with their printed numbers."""
    gamma = p.gamma if gamma is None else gamma
    n = sol.grid.shape[0]
    cum = np.cumsum(sol.P, axis=1)
    cum[:, -1] = 1.0
    uu = rng.random(T + burn)
    s = np.empty(T + burn, dtype=np.int64)
    j = np.empty(T + burn, dtype=np.int64)
    s_now, j_now = n // 2, p.n_d // 2
    for t in range(T + burn):
        s_now = int(np.searchsorted(cum[s_now], uu[t]))
        s[t], j[t] = s_now, j_now
        j_now = sol.policy[s_now, j_now]
    cT = sol.cT[s, j]
    wf = full_employment_wage(cT, p)
    w = np.empty(T + burn)
    w_prev = wf[0]
    if wage_grid is None:
        for t in range(T + burn):
            w_prev = max(gamma * w_prev, wf[t])
            w[t] = w_prev
    else:
        lo, hi, n_w = wage_grid
        step = (np.log(hi) - np.log(lo)) / (n_w - 1)
        on_grid = lambda x: float(np.exp(np.log(lo) + step * min(max(np.rint((np.log(x) - np.log(lo)) / step), 0), n_w - 1)))  # noqa: E731
        w_prev = on_grid(w_prev)
        for t in range(T + burn):
            w_prev = on_grid(max(gamma * w_prev, wf[t]))
            w[t] = w_prev
    h = np.minimum(1.0, (wf / w) ** (1.0 / (1.0 + p.alpha * (1.0 / p.xi - 1.0))))
    sl = slice(burn, None)
    return dict(yT=np.exp(sol.grid[s, 0])[sl], r=((1.0 + p.r_bar) * np.exp(sol.grid[s, 1]) - 1.0)[sl], d=sol.d[j][sl],
                cT=cT[sl], w=w[sl], w_full=wf[sl], h=h[sl], binds=(w > wf * (1.0 + 1e-12))[sl],
                p_full=((1.0 - p.a) / p.a * cT ** (1.0 / p.xi))[sl], at_limit=(j == p.n_d - 1)[sl])


@lru_cache(maxsize=None)
def solution(p: SGUParams = SGUParams()):
    sol = solve(p)
    long = simulate_quarters(400_000, np.random.default_rng(p.seed_tpm), sol, p)
    return sol, float(long["p_full"].mean()), float(np.log(long["yT"] + long["p_full"].mean()).mean())


def simulate_sgu(T, rng, p: SGUParams = SGUParams(), cal: Calibration = Calibration()):
    """Quarterly output for the model section, 100 x log. Output is traded output plus nontraded output
    valued at a constant price (the mean relative price of nontraded goods under full employment). Natural
    output is output with full employment (the optimal exchange-rate policy), which has the same traded
    output, debt and traded consumption. The gap is never positive."""
    sol, p_bar, mean_log = solution(p)
    trend_shocks = rng.standard_normal(T)
    m = simulate_quarters(T, rng, sol, p)
    nat = np.log(m["yT"] + p_bar)
    out = np.log(m["yT"] + p_bar * m["h"] ** p.alpha)
    natural = 100.0 * (nat - mean_log)
    gap = 100.0 * (out - nat)
    tr = np.cumsum(cal.g0 + np.cumsum(cal.sigma_zeta * trend_shocks))
    return dict(y=tr + natural + gap, trend=tr, natural=natural, gap=gap, at_bound=m["binds"], u=100.0 * (1.0 - m["h"]))
