"""Garga and Singh (2021, JME): output hysteresis and optimal monetary policy.

The benchmark model of their section 2, read in the Federal Reserve Bank of Boston working paper 19-19:
a New Keynesian model with staggered wages in which entrepreneurs invest in research, so that the growth
rate of productivity is endogenous and a shortfall of demand lowers the level of output for good. The
paper gives the model in log-linear form (its equations 22 to 30) with a lower bound of zero on the
interest rate, which makes it piecewise linear; it is solved here with qhp/occbin.py.

Variables, in log deviations from the balanced growth path: consumption and output relative to
productivity (c, y; with no technology shock y is also employment), the growth rate of productivity
between this quarter and the next (g), the value of a patent (V), wage inflation (pw), the interest rate
(i), the liquidity-demand shock (xi; a rise of 0.0025 lowers the annualised natural rate by one point) and
the monetary shock (em). `a` is the level of productivity relative to the initial balanced growth path:
the sum of past deviations of growth, which is the paper's measure of hysteresis.

Parameters are the paper's Table 1, with one exception. The text gives a coefficient on employment of
0.5 in the interest-rate rule; the paper's Figure 2 is reproduced with 0.25 and not with 0.5 (see the
change log). The paper gives no variance for the shocks of this model; sd_xi is ours.
"""
from __future__ import annotations

from dataclasses import dataclass, replace
from functools import lru_cache

import numpy as np

from .dgp import Calibration
from .occbin import Constraint, PiecewiseLinear

NAMES = ("c", "y", "g", "V", "pw", "i", "xi", "em", "a")
IX = {k: j for j, k in enumerate(NAMES)}


@dataclass(frozen=True)
class GSParams:
    beta: float = 0.99
    lam_w: float = 0.10          # steady-state wage markup
    theta_w: float = 0.75
    nu: float = 2.0              # inverse Frisch elasticity
    gamma: float = 1.20          # step of an innovation
    varrho: float = 1.47         # inverse elasticity of innovation to research spending
    growth: float = 0.02         # a year
    rd_share: float = 0.25       # research spending over GDP
    phi_pi: float = 1.5
    phi_y: float = 0.25          # the text says 0.5; Figure 2 needs 0.25
    rho_xi: float = 0.90
    rho_m: float = 0.92
    sd_xi: float = 0.0033        # ours: innovation to the natural rate of 1.3 points a year
    sd_m: float = 0.0
    bound: bool = True

    def without_bound(self):
        return replace(self, bound=False)


def coefficients(p: GSParams):
    g = (1.0 + p.growth) ** 0.25 - 1.0
    z = g / (p.gamma - 1.0)                                   # share of sectors with an innovation
    return dict(g=g, z=z, eta_g=(1.0 + g) / g, eta_y=1.0 - (1.0 - z) * p.beta / (1.0 + g),
                eta_z=p.beta / (p.gamma - 1.0), eta_q=(1.0 - z) * p.beta / (1.0 + g),
                kappa_w=(1.0 - p.theta_w) * (1.0 - p.beta * p.theta_w) / (p.theta_w * (1.0 + p.nu * (1.0 + 1.0 / p.lam_w))),
                floor=-(1.0 - p.beta))                        # -i/(1+i) at a steady-state rate of 1/beta - 1


def model(p: GSParams):
    k = coefficients(p)
    cy = 1.0 - p.rd_share

    def f(yp, y, ym, e, regime):
        c, out, g, V, pw, i, xi, em, a = y
        cp, Vp, pwp = yp[IX["c"]], yp[IX["V"]], yp[IX["pw"]]
        return [c - cp + i - pwp + xi,                                              # (22), with (28) and (29)
                (p.varrho - 1.0) * k["eta_g"] * g + (cp - c + g) - Vp,              # (23)
                V - (k["eta_y"] * out - k["eta_z"] * g - k["eta_q"] * (cp - c + g) + k["eta_q"] * Vp),    # (24)
                cy * c + p.rd_share * p.varrho * k["eta_g"] * g - out,              # (25)
                pw - (p.beta * pwp + k["kappa_w"] * (c + p.nu * out)),              # (27)
                (i - k["floor"] if regime[0] else i - (p.phi_pi * pw + p.phi_y * out + em)),             # (30)
                xi - (p.rho_xi * ym[IX["xi"]] + e[0]),
                em - (p.rho_m * ym[IX["em"]] + e[1]),
                a - (ym[IX["a"]] + ym[IX["g"]])]
    return f


def constraints(p: GSParams):
    floor = coefficients(p)["floor"]
    rule = lambda Y: p.phi_pi * Y[:, IX["pw"]] + p.phi_y * Y[:, IX["y"]] + Y[:, IX["em"]]
    return [Constraint(relax=lambda Y, L: rule(Y) < floor - 1e-12, rebind=lambda Y, L: rule(Y) > floor + 1e-12)]


@lru_cache(maxsize=None)
def solution(p: GSParams = GSParams(), horizon: int = 120):
    return PiecewiseLinear(model(p), np.zeros(len(NAMES)), 2, constraints(p), horizon=horizon)


def low_state(p: GSParams, mu, natural_rate):
    """The paper's lower-bound experiment (its section 3.3 and Proposition 7): the natural rate is at
    `natural_rate` (a quarter, in levels) and stays there with probability mu; afterwards wage inflation
    is on target and all deviations are zero. Returns c, y, g, V, pw while the bound binds."""
    k = coefficients(p)
    cy = 1.0 - p.rd_share
    A = np.zeros((5, 5)); b = np.zeros(5)
    A[0] = [1.0 - mu, 0, 0, 0, -mu]; b[0] = natural_rate
    A[1] = [-(1.0 - mu), 0, (p.varrho - 1.0) * k["eta_g"] + 1.0, -mu, 0]
    A[2] = [-k["eta_q"] * (1.0 - mu), -k["eta_y"], k["eta_z"] + k["eta_q"], 1.0 - k["eta_q"] * mu, 0]
    A[3] = [cy, -1.0, p.rd_share * p.varrho * k["eta_g"], 0, 0]
    A[4] = [-k["kappa_w"], -k["kappa_w"] * p.nu, 0, 0, 1.0 - p.beta * mu]
    return dict(zip(("c", "y", "g", "V", "pw"), np.linalg.solve(A, b)))


def simulate_gs(T, rng, p: GSParams = GSParams(), cal: Calibration = Calibration(), burn=200):
    """Quarterly output for the model section, 100 x log: the common stochastic trend (in place of the
    model's constant growth), plus the level of productivity relative to the initial balanced growth path,
    plus output relative to productivity. `natural` is that level of productivity, which is potential output
    in the paper's sense (what the economy can produce now, given the research done so far); it is set to
    zero at the start of the sample. `gap` is output relative to it. The deviation from trend, y - trend, is
    then output relative to the path it would have followed without shocks, which has a unit root: the
    paper's output hysteresis. at_bound marks quarters at the lower bound."""
    sol = solution(replace(p, bound=True))
    trend_shocks = rng.standard_normal(T)
    shocks = rng.standard_normal((T + burn, 2)) * np.array([p.sd_xi, p.sd_m])
    if p.bound:
        Y, regimes = sol.simulate(shocks)
    else:
        Y, regimes = sol.simulate_linear(shocks), np.zeros((T + burn, 1), dtype=bool)
    Y = Y[burn:]
    a = 100.0 * (Y[:, IX["a"]] - Y[0, IX["a"]])
    gap = 100.0 * Y[:, IX["y"]]
    tr = np.cumsum(cal.g0 + np.cumsum(cal.sigma_zeta * trend_shocks))
    return dict(y=tr + a + gap, trend=tr, natural=a, gap=gap, at_bound=regimes[burn:, 0],
                growth=400.0 * Y[:, IX["g"]], pw=400.0 * Y[:, IX["pw"]], rate=400.0 * (Y[:, IX["i"]] - coefficients(p)["floor"]))
