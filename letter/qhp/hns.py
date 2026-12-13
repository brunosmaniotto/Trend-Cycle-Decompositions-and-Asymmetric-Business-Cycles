"""Hills, Nakata and Schmidt (2019, European Economic Review; FEDS 2019-077): the stylised New Keynesian
model with an effective lower bound on the interest rate, solved globally.

Equilibrium conditions (their equations (4) to (10)), with a discount-factor shock delta:

    C^-chi_c = beta delta R E[C'^-chi_c / Pi']
    w = N^chi_n C^chi_c,      Y = N,      Y = C + phi / 2 (Pi - 1)^2 Y
    Y / C^chi_c [phi (Pi - 1) Pi - (1 - theta) - theta (1 - tau) w] = beta delta E[Y' / C'^chi_c phi (Pi' - 1) Pi']
    R = max(R_elb, Pi_target / beta (Pi / Pi_target)^phi_pi)
    delta - 1 = rho (delta_-1 - 1) + eps

The only state is delta. Time iteration on their grid (201 equally spaced points on 1 +/- 4 sigma_delta,
sigma_delta the innovation's standard deviation, which is 2.4 unconditional standard deviations) with
linear interpolation, linear extrapolation outside the grid and Gauss-Hermite quadrature, as in their
appendix B.

Three things found in the replication (CHANGELOG.md):
  1. Their Table 2 is reproduced with an inflation coefficient of 2 in the rule, not the 1.5 printed in
     their Table 1. In both rows of Table 2 the wedge of the policy rate is exactly twice the wedge of
     inflation, which a coefficient of 1.5 cannot give. The default here is 2.
  2. The solution rests on the truncated grid. With the grid carried out to 3.4 unconditional standard
     deviations or more the iteration finds no equilibrium with positive interest rates (the linearised
     model is at the edge of existence: (1 - rho)(1 - beta rho) = 0.0407 against rho kappa = 0.04).
     About 1.6 percent of simulated quarters fall outside the grid, where the policies are extrapolated.
  3. The risky steady state moves by 3 basis points with the number of quadrature nodes.
The main text's equation (6) leaves out a production subsidy tau with theta (1 - tau) = theta - 1, which
is in the appendix (equation (A.15), footnote 34); with it the flexible-price real wage and output are one.
Flexible-price output is constant, so the output gap is output against that constant.
"""
from __future__ import annotations

from dataclasses import dataclass, replace
from functools import lru_cache

import numpy as np

from .dgp import Calibration


@dataclass(frozen=True)
class HNSParams:
    beta: float = 1.0 / 1.004365
    chi_c: float = 1.0
    chi_n: float = 1.0
    theta: float = 6.0
    phi: float = 200.0          # price adjustment cost
    pi_target: float = 1.005    # 2 percent a year
    phi_pi: float = 2.0         # printed as 1.5; 2 reproduces their Table 2 (see the note above)
    r_elb: float = 1.0          # set to 0 to remove the bound
    rho: float = 0.8
    sd: float = 0.0038          # innovation of the discount-factor shock
    n_grid: int = 201
    width: float = 4.0          # grid half-width in standard deviations of the innovation
    n_quad: int = 21
    subsidy: bool = True        # theta (1 - tau) = theta - 1, as in their appendix A

    @property
    def sd_unconditional(self):
        return self.sd / np.sqrt(1.0 - self.rho ** 2)

    def without_bound(self):
        return replace(self, r_elb=0.0)


@dataclass
class HNSSolution:
    grid: np.ndarray
    C: np.ndarray
    Pi: np.ndarray
    Y: np.ndarray
    R: np.ndarray
    iterations: int
    error: float


def _interp(x, grid, values):
    """Linear interpolation with linear extrapolation outside the grid."""
    j = np.clip(np.searchsorted(grid, x) - 1, 0, grid.size - 2)
    t = (x - grid[j]) / (grid[j + 1] - grid[j])
    return values[j] + t * (values[j + 1] - values[j])


def deterministic_steady_state(p: HNSParams):
    Pi = p.pi_target
    w = (p.theta - 1.0 + p.phi * (Pi - 1.0) * Pi * (1.0 - p.beta)) / _mc_weight(p)
    share = 1.0 - p.phi / 2.0 * (Pi - 1.0) ** 2                  # C / Y
    Y = (w / share ** p.chi_c) ** (1.0 / (p.chi_n + p.chi_c))
    return dict(Pi=Pi, Y=Y, C=share * Y, R=Pi / p.beta)


def _mc_weight(p: HNSParams):
    return p.theta - 1.0 if p.subsidy else p.theta


def flexible_price_output(p: HNSParams):
    return ((p.theta - 1.0) / _mc_weight(p)) ** (1.0 / (p.chi_n + p.chi_c))


def _rate(Pi, p):
    return np.maximum(p.r_elb, p.pi_target / p.beta * (Pi / p.pi_target) ** p.phi_pi)


def _static(Pi, delta, e1, p):
    R = _rate(Pi, p)
    C = (p.beta * delta * R * e1) ** (-1.0 / p.chi_c)
    Y = C / (1.0 - p.phi / 2.0 * (Pi - 1.0) ** 2)
    return R, C, Y


def solve(p: HNSParams = HNSParams(), tol: float = 1e-11, max_iter: int = 20000, damp: float = 1.0, start=None) -> HNSSolution:
    ss = deterministic_steady_state(p)
    grid = 1.0 + np.linspace(-1.0, 1.0, p.n_grid) * p.width * p.sd
    nodes, weights = np.polynomial.hermite_e.hermegauss(p.n_quad)
    weights = weights / weights.sum()
    nxt = 1.0 + p.rho * (grid[:, None] - 1.0) + p.sd * nodes[None, :]
    if start is None and p.r_elb > 0.0:
        start = solve(p.without_bound(), tol, max_iter, damp)          # begin from the economy without the bound
    if start is None:
        C, Pi, Y = np.full(p.n_grid, ss["C"]), np.full(p.n_grid, ss["Pi"]), np.full(p.n_grid, ss["Y"])
    else:
        C, Pi, Y = start.C.copy(), start.Pi.copy(), start.Y.copy()
    for it in range(max_iter):
        Cn, Pn, Yn = _interp(nxt, grid, C), _interp(nxt, grid, Pi), _interp(nxt, grid, Y)
        e1 = (Cn ** (-p.chi_c) / Pn) @ weights
        e2 = (Yn / Cn ** p.chi_c * p.phi * (Pn - 1.0) * Pn) @ weights

        def root(bound):
            # one equation in inflation, with the rule (bound False) or with the rate held at the bound (True)
            def resid(x):
                R = np.full(p.n_grid, p.r_elb) if bound else p.pi_target / p.beta * (x / p.pi_target) ** p.phi_pi
                c = (p.beta * grid * R * e1) ** (-1.0 / p.chi_c)
                y = c / (1.0 - p.phi / 2.0 * (x - 1.0) ** 2)
                w = y ** p.chi_n * c ** p.chi_c
                return y / c ** p.chi_c * (p.phi * (x - 1.0) * x - (1.0 - p.theta) - _mc_weight(p) * w) - p.beta * grid * e2
            lo, hi = np.full(p.n_grid, 0.96), np.full(p.n_grid, 1.04)
            for _ in range(60):                               # bisection: the residual rises with inflation
                mid = 0.5 * (lo + hi)
                up = resid(mid) > 0
                hi = np.where(up, mid, hi)
                lo = np.where(up, lo, mid)
            return 0.5 * (lo + hi)

        # as in their appendix B: solve with the rule; where the rule asks for a rate below the bound, solve
        # again with the rate at the bound
        Pi_new = root(False)
        below = p.pi_target / p.beta * (Pi_new / p.pi_target) ** p.phi_pi < p.r_elb
        if below.any():
            Pi_new = np.where(below, root(True), Pi_new)
        R, C_new, Y_new = _static(Pi_new, grid, e1, p)
        err = max(np.abs(Pi_new - Pi).max(), np.abs(C_new - C).max())
        C, Pi, Y = C + damp * (C_new - C), Pi + damp * (Pi_new - Pi), Y + damp * (Y_new - Y)
        if err < tol:
            break
    return HNSSolution(grid, C, Pi, Y, _rate(Pi, p), it + 1, err)


def risky_steady_state(sol: HNSSolution, p: HNSParams):
    """Inflation and the policy rate (annualised percent) and output (percent from the deterministic steady
    state) at delta = 1: the point the economy settles at when no shock arrives but shocks are expected."""
    one = np.array([1.0])
    ss = deterministic_steady_state(p)
    Pi = _interp(one, sol.grid, sol.Pi)[0]
    return dict(inflation=400.0 * (Pi - 1.0), output=100.0 * np.log(_interp(one, sol.grid, sol.Y)[0] / ss["Y"]),
                rate=400.0 * (_rate(Pi, p) - 1.0))


def simulate_paths(T, rng, sol: HNSSolution, p: HNSParams, burn: int = 200):
    e = p.sd * rng.standard_normal(T + burn)
    d = np.empty(T + burn)
    x = 0.0
    for t in range(T + burn):
        x = p.rho * x + e[t]
        d[t] = 1.0 + x
    d = d[burn:]
    Pi = _interp(d, sol.grid, sol.Pi)
    return dict(delta=d, Pi=Pi, Y=_interp(d, sol.grid, sol.Y), R=_rate(Pi, p))


@lru_cache(maxsize=None)
def solution(p: HNSParams = HNSParams()):
    return solve(p)


def simulate_hns(T, rng, p: HNSParams = HNSParams(), cal: Calibration = Calibration()):
    """Quarterly output for the model section, 100 x log: the common stochastic trend plus the output gap.
    Natural output (flexible prices) is constant, so the deviation from trend and the gap are one series.
    The gap is measured against flexible-price output; 0.17 of its mean is the effect of 2 percent trend
    inflation with unindexed price costs and has nothing to do with the bound. at_bound marks quarters at
    the lower bound (never, in the economy without it)."""
    sol = solution(p)
    trend_shocks = rng.standard_normal(T)
    m = simulate_paths(T, rng, sol, p)
    gap = 100.0 * np.log(m["Y"] / flexible_price_output(p))
    tr = np.cumsum(cal.g0 + np.cumsum(cal.sigma_zeta * trend_shocks))
    return dict(y=tr + gap, trend=tr, natural=np.zeros(T), gap=gap,
                at_bound=(m["R"] <= p.r_elb + 1e-12) & (p.r_elb > 0.0), pi=400.0 * (m["Pi"] - 1.0))
