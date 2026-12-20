"""Three-equation New Keynesian model, with and without the zero lower bound.

    x_t  = E_t x_{t+1} - (1/sigma) (i_t - E_t pi_{t+1} - r_t)        output gap
    pi_t = beta E_t pi_{t+1} + kappa x_t                             inflation
    i_t  = phi_pi pi_t + phi_x x_t                  without the bound
    i_t  = max(-i_ss, phi_pi pi_t + phi_x x_t)      with the bound
    r_t  = rho r_{t-1} + eps_t,  eps ~ N(0, sigma_eps^2)              natural-rate shock

All variables are quarterly, in percent, in deviation from a steady state with zero
inflation and nominal rate i_ss = 100 (1/beta - 1), so the bound on the level of the
nominal rate is i_t >= -i_ss.

The only state is r_t. It is put on a Rouwenhorst grid, which reproduces the conditional
mean and variance of the AR(1) exactly, and the model is solved on that grid:

  without the bound the system is linear and the grid solution equals the textbook one,
      x = r / (sigma (1 - rho) + phi_x + (phi_pi - rho) kappa / (1 - beta rho));
  with the bound the solution is found by time iteration: given next period's policy
      functions, each state is solved under the rule and, where the implied rate is below
      the bound, under the bound. This is a global solution: agents know the bound may
      bind in the future, which lowers inflation today even when the bound is slack.

An equilibrium does not exist for every calibration. With persistent or volatile shocks
the expected time at the bound lowers expected inflation, which raises the real rate at
the bound, and the iteration diverges (a deflationary spiral). A necessary condition is
sigma (1 - rho) (1 - beta rho) > rho kappa; given that, the shock variance must be small
enough. solve() raises when the iteration does not converge.

Two facts about the solution with the bound, both visible in the output of solve():
  the mean gap is close to zero. Taking means of the Phillips curve gives
      E x = (1 - beta) E pi / kappa,
  so a deflationary bias of 0.1 percent a quarter is a mean gap of only -0.04;
  the gap is slightly positive when the shock is zero: inflation is below target because
  of the risk of the bound, the rule cuts the rate, and output is above its natural level.
So the bound makes the gap skewed, with rare deep recessions, and leaves its mean and
median near zero.

Output is trend plus natural-output deviation plus gap. With demand shocks only
(tech_share = 0) natural output is the trend, and the deviation from trend is the gap.
With tech_share = s a stationary technology process n_t with the same persistence moves
natural output, y_t = trend_t + n_t + x_t, and lowers the natural rate by
sigma (1 - rho) n_t; a share s of the variance of r_t comes from it, so the solution is
the same for every s and only the split of r_t changes.

Simulation draws the continuous AR(1) and interpolates the grid solution linearly.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .dgp import Calibration


@dataclass(frozen=True)
class NKParams:
    beta: float = 0.99
    sigma: float = 1.0
    kappa: float = 0.024
    phi_pi: float = 1.5
    phi_x: float = 0.125
    rho: float = 0.8
    sigma_eps: float = 0.50
    i_ss: float = 100.0 * (1.0 / 0.99 - 1.0)   # steady-state nominal rate, percent per quarter
    n_grid: int = 101


def rouwenhorst(n: int, rho: float, sigma_eps: float):
    """Grid and transition matrix for r' = rho r + eps (Rouwenhorst 1995; Kopecky and Suen 2010)."""
    p = (1.0 + rho) / 2.0
    P = np.array([[p, 1 - p], [1 - p, p]])
    for m in range(3, n + 1):
        Q = np.zeros((m, m))
        Q[:-1, :-1] += p * P
        Q[:-1, 1:] += (1 - p) * P
        Q[1:, :-1] += (1 - p) * P
        Q[1:, 1:] += p * P
        Q[1:-1, :] /= 2.0
        P = Q
    sd = sigma_eps / np.sqrt(1.0 - rho ** 2)
    half = sd * np.sqrt(n - 1.0)
    return np.linspace(-half, half, n), P


def linear_coefficient(p: NKParams) -> float:
    """x_t = coefficient * r_t without the bound."""
    return 1.0 / (p.sigma * (1.0 - p.rho) + p.phi_x + (p.phi_pi - p.rho) * p.kappa / (1.0 - p.beta * p.rho))


def solve(p: NKParams = NKParams(), zlb: bool = True, max_iter: int = 20000, tol: float = 1e-11):
    """Returns dict(grid, P, x, pi, i, binds, iterations). Raises RuntimeError when time
    iteration does not converge (no equilibrium for this calibration)."""
    r, P = rouwenhorst(p.n_grid, p.rho, p.sigma_eps)
    x = linear_coefficient(p) * r
    pi = p.kappa * x / (1.0 - p.beta * p.rho)
    if not zlb:
        return dict(grid=r, P=P, x=x, pi=pi, i=p.phi_pi * pi + p.phi_x * x,
                    binds=np.zeros(r.size, dtype=bool), iterations=0)
    den = 1.0 + (p.phi_x + p.phi_pi * p.kappa) / p.sigma
    for it in range(1, max_iter + 1):
        Ex, Epi = P @ x, P @ pi
        # rule holds: x = Ex - (phi_pi pi + phi_x x - Epi - r) / sigma, pi = beta Epi + kappa x
        x_rule = (Ex + (Epi + r - p.phi_pi * p.beta * Epi) / p.sigma) / den
        shadow = p.phi_pi * (p.beta * Epi + p.kappa * x_rule) + p.phi_x * x_rule
        binds = shadow < -p.i_ss
        # at the bound: x = Ex - (-i_ss - Epi - r) / sigma
        x_new = np.where(binds, Ex + (Epi + r + p.i_ss) / p.sigma, x_rule)
        pi_new = p.beta * Epi + p.kappa * x_new
        step = max(np.abs(x_new - x).max(), np.abs(pi_new - pi).max())
        x, pi = x_new, pi_new
        if not np.isfinite(step) or np.abs(x).max() > 1e6:
            raise RuntimeError("time iteration diverges: no equilibrium for this calibration")
        if step < tol:
            return dict(grid=r, P=P, x=x, pi=pi, i=np.maximum(p.phi_pi * pi + p.phi_x * x, -p.i_ss),
                        binds=binds, iterations=it)
    raise RuntimeError("time iteration did not converge")


def residuals(sol: dict, p: NKParams = NKParams(), zlb: bool = True, width: float = 3.0, n_nodes: int = 21):
    """Errors in the two equilibrium conditions for the continuous AR(1), with expectations
    by Gauss-Hermite quadrature over the interpolated policy functions, at 400 points within
    `width` unconditional standard deviations. Returns (max |Euler error|, max |Phillips
    error|), in percent of output and percent inflation."""
    g = sol["grid"]
    sd = p.sigma_eps / np.sqrt(1.0 - p.rho ** 2)
    nodes, w = np.polynomial.hermite_e.hermegauss(n_nodes)
    w = w / w.sum()
    r = np.linspace(-width * sd, width * sd, 400)
    nxt = p.rho * r[:, None] + p.sigma_eps * nodes[None, :]
    Ex = np.interp(nxt, g, sol["x"]) @ w
    Epi = np.interp(nxt, g, sol["pi"]) @ w
    x = np.interp(r, g, sol["x"])
    pi = np.interp(r, g, sol["pi"])
    i = p.phi_pi * pi + p.phi_x * x
    if zlb:
        i = np.maximum(i, -p.i_ss)
    euler = x - Ex + (i - Epi - r) / p.sigma
    phillips = pi - p.beta * Epi - p.kappa * x
    return float(np.abs(euler).max()), float(np.abs(phillips).max())


def simulate_nk(T: int, rng: np.random.Generator, sol: dict, p: NKParams = NKParams(),
                trend: str = "i2", cal: Calibration = Calibration(), tech_share: float = 0.0):
    """Returns dict(y, trend, natural, gap, at_bound, r). natural is the stationary deviation
    of natural output from trend (zero when tech_share = 0), so y = trend + natural + gap.
    The draws do not depend on sol, so the model with and without the bound can be run on
    the same shocks by passing the same seed."""
    if not 0.0 <= tech_share < 1.0:
        raise ValueError("tech_share must lie in [0, 1)")
    shocks = rng.normal(0.0, 1.0, T)
    u = rng.normal(0.0, 1.0, (2, T + 1))
    scale = 1.0 / np.sqrt(1.0 - p.rho ** 2)
    u[:, 0] *= scale                      # start from the stationary distribution
    a = np.empty((2, T))
    prev = u[:, 0]
    for t in range(T):
        prev = p.rho * prev + u[:, t + 1]
        a[:, t] = prev
    demand = np.sqrt(1.0 - tech_share) * p.sigma_eps * a[0]
    natural = np.sqrt(tech_share) * p.sigma_eps / (p.sigma * (1.0 - p.rho)) * a[1]
    r = demand - p.sigma * (1.0 - p.rho) * natural
    g = sol["grid"]
    if r.min() < g[0] or r.max() > g[-1]:
        raise RuntimeError("shock outside the solution grid")
    gap = np.interp(r, g, sol["x"])
    shadow = p.phi_pi * np.interp(r, g, sol["pi"]) + p.phi_x * gap
    if trend == "i2":
        tr = np.cumsum(cal.g0 + np.cumsum(cal.sigma_zeta * shocks))
    elif trend == "rw":
        tr = np.cumsum(cal.g0 + cal.sigma_eta * shocks)
    elif trend == "linear":
        tr = cal.g0 * np.arange(1, T + 1, dtype=float)
    else:
        raise ValueError(f"unknown trend {trend!r}")
    return dict(y=tr + natural + gap, trend=tr, natural=natural, gap=gap,
                at_bound=shadow < -p.i_ss, r=r)
