"""Search and matching with downward nominal wage rigidity: a plucking model.

This is the model of Dupraz, Nakamura and Steinsson (2025, Journal of Monetary Economics)
without match heterogeneity: all matches have the same productivity and separations are
exogenous. Their footnote 18 reports that an earlier version with a constant separation
rate also has the plucking property. Monthly frequency.

    log A_t = rho_a log A_{t-1} + eps_t                          aggregate productivity
    J_t     = A_t - w_t + beta (1 - delta) E_t J_{t+1}           value of a match to the firm
    c / q_t = J_t,  q = theta^(-eta),  f = theta^(1 - eta)       free entry, matching
    u_t     = (1 - f_t) (u_{t-1} + delta (1 - u_{t-1}))          unemployment
    w_t     = max(w^N_t, w_{t-1} / Pi)                           wage: Nash, or last month's nominal wage

w^N is the wage under Nash bargaining now and in every future period (their equations
11 and 12 with match productivity one):

    J^N_t = (1 - gamma)(A_t - z) + beta (1 - delta) E_t[(1 - gamma f^N_{t+1}) J^N_{t+1}]
    w^N_t = gamma A_t + (1 - gamma) z + beta (1 - delta) gamma E_t[f^N_{t+1} J^N_{t+1}]

Inflation Pi is constant. States: A_t and the lagged real wage. Given the wage rule the
firm's value does not depend on tightness, so J solves a linear recursion (value iteration
on a grid; a contraction with modulus beta (1 - delta)). J is never above J^N, so the
job-finding rate is never above, and unemployment never below, their values under Nash
bargaining with the same shocks.

Output is A_t (1 - u_t). In 100 x log:
    natural   log A_t + log(1 - u^N_t) - log(1 - u_ss)    natural output around trend
    gap       log(1 - u_t) - log(1 - u^N_t)               never positive
with u^N unemployment under Nash bargaining and u_ss its value without shocks. Quarterly
series are averages of the three months.

Parameters follow their Table 2 (beta, eta, c, z, rho_a, Pi). The separation rate, the
bargaining power of workers and the standard deviation of productivity are set so that
the model gives their targets: mean unemployment 5.7 percent, its standard deviation
1.6 points, and a mean exit rate from employment of 2 percent a month.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .dgp import Calibration
from .nk import rouwenhorst


@dataclass(frozen=True)
class PluckParams:
    beta: float = 0.96 ** (1.0 / 12.0)
    eta: float = 0.5
    c: float = 0.30
    z: float = 0.95
    rho_a: float = 0.98
    infl: float = 1.02 ** (1.0 / 12.0)     # gross monthly inflation
    delta: float = 0.0305                  # monthly separation rate
    gamma: float = 0.409                   # bargaining power of workers
    sd_a: float = 0.015                    # unconditional sd of log productivity
    n_a: int = 41
    n_w: int = 301

    @property
    def sigma_eps(self) -> float:
        return self.sd_a * np.sqrt(1.0 - self.rho_a ** 2)


def finding_rate(J, p: PluckParams):
    """Job-finding rate implied by free entry."""
    return np.minimum(1.0, (np.maximum(J, 0.0) / p.c) ** ((1.0 - p.eta) / p.eta))


def steady_state(p: PluckParams = PluckParams()):
    """Without shocks: (J, f, u, w) under Nash bargaining. The wage floor is slack with positive inflation."""
    bd = p.beta * (1.0 - p.delta)
    J = 0.1
    for _ in range(100000):
        J_new = (1.0 - p.gamma) * (1.0 - p.z) + bd * (1.0 - p.gamma * finding_rate(J, p)) * J
        if abs(J_new - J) < 1e-14:
            break
        J = J_new
    f = float(finding_rate(J, p))
    u = (1.0 - f) * p.delta / ((1.0 - f) * p.delta + f)
    return dict(J=J, f=f, u=u, w=p.gamma + (1.0 - p.gamma) * p.z + bd * p.gamma * f * J)


def solve(p: PluckParams = PluckParams(), tol: float = 1e-12, max_iter: int = 20000):
    """Returns dict(a, P, A, JN, wN, wg, J, iterations): JN and wN on the productivity grid,
    J on the grid (productivity, lagged real wage)."""
    a, P = rouwenhorst(p.n_a, p.rho_a, p.sigma_eps)
    A = np.exp(a)
    bd = p.beta * (1.0 - p.delta)
    JN = np.full(p.n_a, steady_state(p)["J"])
    for it in range(max_iter):
        new = (1.0 - p.gamma) * (A - p.z) + bd * P @ ((1.0 - p.gamma * finding_rate(JN, p)) * JN)
        step = np.abs(new - JN).max()
        JN = new
        if step < tol:
            break
    else:
        raise RuntimeError("Nash value did not converge")
    wN = p.gamma * A + (1.0 - p.gamma) * p.z + bd * p.gamma * P @ (finding_rate(JN, p) * JN)
    if np.any(np.diff(wN) <= 0):
        raise RuntimeError("Nash wage is not increasing in productivity")
    wg = np.linspace(wN[0], wN[-1], p.n_w)                      # the wage never leaves this range
    w = np.maximum(wN[:, None], wg[None, :] / p.infl)           # wage paid at (A_i, lagged wage_j)
    J = np.tile(JN[:, None], (1, p.n_w))
    for it in range(1, max_iter + 1):
        G = P @ J                                               # E J' as a function of today's wage
        new = A[:, None] - w + bd * np.vstack([np.interp(w[i], wg, G[i]) for i in range(p.n_a)])
        step = np.abs(new - J).max()
        J = new
        if step < tol:
            return dict(a=a, P=P, A=A, JN=JN, wN=wN, wg=wg, J=J, iterations=it)
    raise RuntimeError("value iteration did not converge")


def _interp2(a, wg, F, av, wv):
    """Bilinear interpolation of F (n_a, n_w) at one point."""
    i = min(max(np.searchsorted(a, av, side="right") - 1, 0), a.size - 2)
    j = min(max(np.searchsorted(wg, wv, side="right") - 1, 0), wg.size - 2)
    s = (av - a[i]) / (a[i + 1] - a[i])
    t = (wv - wg[j]) / (wg[j + 1] - wg[j])
    return ((1 - s) * (1 - t) * F[i, j] + s * (1 - t) * F[i + 1, j]
            + (1 - s) * t * F[i, j + 1] + s * t * F[i + 1, j + 1])


def simulate_months(n: int, rng: np.random.Generator, sol: dict, p: PluckParams = PluckParams(), burn: int = 600):
    """Monthly paths: dict(a, u, uN, f, fN, w, binds), each of length n."""
    ss = steady_state(p)
    e = rng.normal(0.0, 1.0, n + burn + 1)
    a = np.empty(n + burn)
    prev = e[0] * p.sd_a
    for t in range(n + burn):
        prev = p.rho_a * prev + p.sigma_eps * e[t + 1]
        a[t] = prev
    if a.min() < sol["a"][0] or a.max() > sol["a"][-1]:
        raise RuntimeError("productivity outside the solution grid")
    wN = np.interp(a, sol["a"], sol["wN"])
    fN = finding_rate(np.interp(a, sol["a"], sol["JN"]), p)
    u, uN, f, w = (np.empty(n + burn) for _ in range(4))
    binds = np.zeros(n + burn, dtype=bool)
    u_prev = uN_prev = ss["u"]
    w_prev = wN[0]
    for t in range(n + burn):
        f[t] = finding_rate(_interp2(sol["a"], sol["wg"], sol["J"], a[t], w_prev), p)
        floor = w_prev / p.infl
        binds[t] = floor > wN[t]
        w[t] = max(wN[t], floor)
        u[t] = (1.0 - f[t]) * (u_prev + p.delta * (1.0 - u_prev))
        uN[t] = (1.0 - fN[t]) * (uN_prev + p.delta * (1.0 - uN_prev))
        u_prev, uN_prev, w_prev = u[t], uN[t], w[t]
    k = slice(burn, None)
    return dict(a=a[k], u=u[k], uN=uN[k], f=f[k], fN=fN[k], w=w[k], binds=binds[k])


def simulate_pluck(T: int, rng: np.random.Generator, sol: dict, p: PluckParams = PluckParams(),
                   cal: Calibration = Calibration()):
    """T quarters. Returns dict(y, trend, natural, gap, at_bound, u): output is the I(2) trend of
    dgp.py plus natural plus gap; at_bound marks quarters with the wage floor binding in at
    least two of the three months; u is the quarterly mean unemployment rate, in percent."""
    shocks = rng.normal(0.0, 1.0, T)
    m = simulate_months(3 * T, rng, sol, p)
    q = lambda v: np.asarray(v, dtype=float).reshape(T, 3).mean(axis=1)
    ss = steady_state(p)
    natural = 100.0 * q(m["a"] + np.log(1.0 - m["uN"]) - np.log(1.0 - ss["u"]))
    gap = 100.0 * q(np.log(1.0 - m["u"]) - np.log(1.0 - m["uN"]))
    tr = np.cumsum(cal.g0 + np.cumsum(cal.sigma_zeta * shocks))
    return dict(y=tr + natural + gap, trend=tr, natural=natural, gap=gap, at_bound=q(m["binds"]) > 0.5,
                u=100.0 * q(m["u"]))
