"""Guerrieri and Iacoviello (2017, JME): collateral constraints and macroeconomic asymmetries.

The estimated DSGE model of their section 3 and appendix B: patient and impatient households, housing in
fixed supply that serves as collateral for the impatient, a borrowing limit that binds only occasionally,
sticky prices and wages, habits, investment adjustment costs and an interest-rate rule with a lower bound
of zero. Parameters are their Table 1 (calibrated values and posterior modes). Solved, as in the paper, by
the piecewise-linear method of Guerrieri and Iacoviello (2015), here in qhp/occbin.py. The reference regime
has the borrowing limit binding and the interest rate following the rule.

Variables are in levels. Marginal utilities carry internal habits, as the scaling factors of the paper's
footnote 5 imply. The patient household's budget constraint is replaced by the resource constraint
y = c + c' + i (Walras' law).
"""
from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from types import SimpleNamespace

import numpy as np

from .dgp import Calibration
from .occbin import Constraint, PiecewiseLinear
from .perturb import exp, log

NAMES = ("c", "c2", "h", "h2", "i", "k", "y", "b", "n", "n2", "w", "w2", "pi", "q", "R", "lam", "xp", "xw", "xw2",
         "rk", "qk", "uc", "uc2", "uh", "uh2", "Rn", "pl1", "pl2", "pl3", "lj", "lz", "la", "le")
IX = {k: j for j, k in enumerate(NAMES)}
SHOCKS = ("j", "k", "p", "r", "w", "z")     # housing, investment, price markup, monetary, wage markup, intertemporal


@dataclass(frozen=True)
class GIParams:
    m: float = 0.9
    eta: float = 1.0
    beta: float = 0.995
    pi_bar: float = 1.005
    alpha: float = 0.3
    delta: float = 0.025
    j: float = 0.04
    xp: float = 1.2
    xw: float = 1.2
    beta2: float = 0.9922       # impatient households
    eps_c: float = 0.6842
    eps_h: float = 0.8799
    phi: float = 4.1209
    sigma: float = 0.5013       # wage share of the impatient
    r_pi: float = 1.7196        # Table 1 prints 1.5379, the 5th percentile; see the module docstring
    r_R: float = 0.5509
    r_Y: float = 0.0944
    theta_pi: float = 0.9182    # Table 1 prints 0.8913
    theta_w: float = 0.9163
    gamma: float = 0.6945       # inertia of the borrowing limit
    rho_j: float = 0.9835
    rho_k: float = 0.7859
    rho_r: float = 0.6232
    rho_z: float = 0.7556
    sd_j: float = 0.0737        # Table 1 prints 0.0513
    sd_k: float = 0.0360
    sd_p: float = 0.0030
    sd_r: float = 0.0013        # Table 1 prints 0.0012
    sd_w: float = 0.0100
    sd_z: float = 0.0163
    as_coded: bool = True       # impatient wage curve discounted with beta, as in the authors' files

    @property
    def sds(self):
        return np.array([self.sd_j, self.sd_k, self.sd_p, self.sd_r, self.sd_w, self.sd_z])


def steady_state(p: GIParams):
    """Steady state with the borrowing limit binding (beta2 < beta)."""
    R = p.pi_bar / p.beta
    lam = (1.0 - p.beta2 / p.beta) / (1.0 - p.beta2 * p.gamma / p.pi_bar)
    rk = 1.0 / p.beta - 1.0 + p.delta
    k_y = p.alpha / (p.xp * rk)
    i_y = p.delta * k_y
    D2 = 1.0 - p.beta2 - lam * (1.0 - p.gamma) * p.m
    kb = (1.0 - p.gamma) * p.m / (1.0 - p.gamma / p.pi_bar)
    c2_y = (1.0 - p.alpha) * p.sigma / p.xp / (1.0 + (1.0 / p.beta - 1.0) * kb * p.j / D2)
    c_y = 1.0 - c2_y - i_y
    n = ((1.0 - p.alpha) * (1.0 - p.sigma) / (p.xp * p.xw * c_y)) ** (1.0 / (1.0 + p.eta))
    n2 = ((1.0 - p.alpha) * p.sigma / (p.xp * p.xw * c2_y)) ** (1.0 / (1.0 + p.eta))
    y = (n ** ((1.0 - p.sigma) * (1.0 - p.alpha)) * n2 ** (p.sigma * (1.0 - p.alpha)) * k_y ** p.alpha) ** (1.0 / (1.0 - p.alpha))
    c, c2, k, i = c_y * y, c2_y * y, k_y * y, i_y * y
    qh, qh2 = p.j * c / (1.0 - p.beta), p.j * c2 / D2
    q = qh + qh2
    h, h2 = qh / q, qh2 / q
    b = kb * qh2
    w = (1.0 - p.alpha) * (1.0 - p.sigma) * y / (p.xp * n)
    w2 = (1.0 - p.alpha) * p.sigma * y / (p.xp * n2)
    v = dict(c=c, c2=c2, h=h, h2=h2, i=i, k=k, y=y, b=b, n=n, n2=n2, w=w, w2=w2, pi=p.pi_bar, q=q, R=R, lam=lam,
             xp=p.xp, xw=p.xw, xw2=p.xw, rk=rk, qk=1.0, uc=1.0 / c, uc2=1.0 / c2, uh=p.j / h, uh2=p.j / h2, Rn=R,
             pl1=p.pi_bar, pl2=p.pi_bar, pl3=p.pi_bar, lj=0.0, lz=0.0, la=0.0, le=0.0)
    return np.array([v[k] for k in NAMES])


def model(p: GIParams, ybar):
    s = SimpleNamespace(**{k: ybar[j] for k, j in IX.items()})
    Gc = (1.0 - p.eps_c) / (1.0 - p.beta * p.eps_c)
    Gc2 = (1.0 - p.eps_c) / (1.0 - p.beta2 * p.eps_c)
    Gh = (1.0 - p.eps_h) / (1.0 - p.beta * p.eps_h)
    Gh2 = (1.0 - p.eps_h) / (1.0 - p.beta2 * p.eps_h)
    e_pi = (1.0 - p.theta_pi) * (1.0 - p.beta * p.theta_pi) / p.theta_pi
    e_w = (1.0 - p.theta_w) * (1.0 - p.beta * p.theta_w) / p.theta_w
    b_w2 = p.beta if p.as_coded else p.beta2
    e_w2 = (1.0 - p.theta_w) * (1.0 - b_w2 * p.theta_w) / p.theta_w

    def f(yp, y, ym, e, regime):
        slack, at_bound = regime
        a = SimpleNamespace(**{k: y[j] for k, j in IX.items()})
        f1 = SimpleNamespace(**{k: yp[j] for k, j in IX.items()})
        l1 = SimpleNamespace(**{k: ym[j] for k, j in IX.items()})
        e_j, e_k, e_p, e_r, e_w_, e_z = e
        z, zp = exp(a.lz), exp(f1.lz)
        jj, jjp = p.j * exp(a.lj), p.j * exp(f1.lj)
        at, atp = exp(a.la), exp(f1.la)
        di, dip = (a.i - l1.i) / s.i, (f1.i - a.i) / s.i
        om, omp = a.w * a.pi / l1.w, f1.w * f1.pi / a.w               # wage inflation, patient
        om2, om2p = a.w2 * a.pi / l1.w2, f1.w2 * f1.pi / a.w2
        pi_a = (a.pi * a.pl1 * a.pl2 * a.pl3) ** 0.25
        return [
            # marginal utilities with internal habits
            a.uc - (z * Gc / (a.c - p.eps_c * l1.c) - p.beta * p.eps_c * zp * Gc / (f1.c - p.eps_c * a.c)),
            a.uc2 - (z * Gc2 / (a.c2 - p.eps_c * l1.c2) - p.beta2 * p.eps_c * zp * Gc2 / (f1.c2 - p.eps_c * a.c2)),
            a.uh - (z * jj * Gh / (a.h - p.eps_h * l1.h) - p.beta * p.eps_h * zp * jjp * Gh / (f1.h - p.eps_h * a.h)),
            a.uh2 - (z * jj * Gh2 / (a.h2 - p.eps_h * l1.h2) - p.beta2 * p.eps_h * zp * jjp * Gh2 / (f1.h2 - p.eps_h * a.h2)),
            # (B.2) to (B.4): investment and capital
            a.uc * a.qk * (1.0 - p.phi * di) - (a.uc - p.beta * f1.uc * f1.qk * p.phi * dip),
            a.uc * a.qk / at - p.beta * f1.uc * (f1.rk + f1.qk * (1.0 - p.delta) / atp),
            a.k - (at * (a.i - p.phi * (a.i - l1.i) * (a.i - l1.i) / (2.0 * s.i)) + (1.0 - p.delta) * l1.k),
            # (B.5) to (B.7): patient households
            a.uc - p.beta * f1.uc * a.R / f1.pi,
            a.w / a.xw * a.uc - z * a.n ** p.eta,
            a.q * a.uc - (a.uh + p.beta * f1.q * f1.uc),
            # (B.8): budget of the impatient (their union dividends included)
            a.c2 + a.q * (a.h2 - l1.h2) + l1.R * l1.b / a.pi - (a.w2 * a.n2 + a.b),
            # (B.9): borrowing limit, or a multiplier of zero when it is slack
            (a.lam if slack else a.b - (p.gamma * l1.b / a.pi + (1.0 - p.gamma) * p.m * a.q * a.h2)),
            # (B.10) to (B.12): impatient households
            (1.0 - a.lam) * a.uc2 - p.beta2 * (a.R - p.gamma * f1.lam) / f1.pi * f1.uc2,
            a.w2 / a.xw2 * a.uc2 - z * a.n2 ** p.eta,
            a.q * a.uc2 - (a.uh2 + p.beta2 * f1.q * f1.uc2 + a.uc2 * a.lam * (1.0 - p.gamma) * p.m * a.q),
            # (B.13) to (B.16): production and factor demands
            a.y - a.n ** ((1.0 - p.sigma) * (1.0 - p.alpha)) * a.n2 ** (p.sigma * (1.0 - p.alpha)) * l1.k ** p.alpha,
            (1.0 - p.alpha) * (1.0 - p.sigma) * a.y - a.xp * a.w * a.n,
            (1.0 - p.alpha) * p.sigma * a.y - a.xp * a.w2 * a.n2,
            p.alpha * a.y - a.xp * a.rk * l1.k,
            # (B.17) to (B.19): Phillips curves
            log(a.pi / p.pi_bar) - (p.beta * log(f1.pi / p.pi_bar) - e_pi * log(a.xp / p.xp) + e_p),
            log(om / p.pi_bar) - (p.beta * log(omp / p.pi_bar) - e_w * log(a.xw / p.xw) + e_w_),
            log(om2 / p.pi_bar) - (b_w2 * log(om2p / p.pi_bar) - e_w2 * log(a.xw2 / p.xw) + e_w_),
            # (B.20): the rule gives the notional rate; the actual rate is the notional rate or the bound
            a.Rn - l1.R ** p.r_R * (pi_a / p.pi_bar) ** ((1.0 - p.r_R) * p.r_pi) * (a.y / s.y) ** ((1.0 - p.r_R) * p.r_Y)
            * s.R ** (1.0 - p.r_R) * exp(a.le),
            (a.R - 1.0 if at_bound else a.R - a.Rn),
            # (B.21) and the resource constraint
            a.h + a.h2 - 1.0,
            a.y - (a.c + a.c2 + a.i),
            # lags of inflation and shock processes
            a.pl1 - l1.pi,
            a.pl2 - l1.pl1,
            a.pl3 - l1.pl2,
            a.lj - (p.rho_j * l1.lj + e_j),
            a.lz - (p.rho_z * l1.lz + e_z),
            a.la - (p.rho_k * l1.la + e_k),
            a.le - (p.rho_r * l1.le + e_r),
        ]
    return f


def constraints(p: GIParams):
    lam, b, q, h2, pi, Rn = IX["lam"], IX["b"], IX["q"], IX["h2"], IX["pi"], IX["Rn"]

    def limit_exceeded(Y, L):
        # with the limit slack, borrowing above the limit brings the limit back
        return Y[:, b] > p.gamma * L[:, b] / Y[:, pi] + (1.0 - p.gamma) * p.m * Y[:, q] * Y[:, h2] + 1e-10

    collateral = Constraint(relax=lambda Y, L: Y[:, lam] < -1e-10, rebind=limit_exceeded)
    bound = Constraint(relax=lambda Y, L: Y[:, Rn] < 1.0 - 1e-10, rebind=lambda Y, L: Y[:, Rn] > 1.0 + 1e-10)
    return [collateral, bound]


@lru_cache(maxsize=None)
def solution(p: GIParams = GIParams(), horizon: int = 60):
    ybar = steady_state(p)
    return PiecewiseLinear(model(p, ybar), ybar, len(SHOCKS), constraints(p), horizon=horizon)


def measures(Y, p: GIParams, ybar):
    """Series as the authors' files measure them, in percent of the steady state: output, total consumption,
    hours (their weighted sum), house prices; the multiplier and the annualised policy rate. The model is
    linear in levels within a regime, so percent deviations are taken in levels, as the authors do: logs
    would give the linear model a skewness of about -0.09 that is not in it."""
    col = lambda k: Y[:, IX[k]]
    return dict(y=100.0 * (col("y") / ybar[IX["y"]] - 1.0),
                c=100.0 * ((col("c") + col("c2")) / (ybar[IX["c"]] + ybar[IX["c2"]]) - 1.0),
                hours=100.0 * (p.sigma * col("n") / ybar[IX["n"]] + (1.0 - p.sigma) * col("n2") / ybar[IX["n2"]] - 1.0),
                q=100.0 * (col("q") / ybar[IX["q"]] - 1.0), lam=col("lam"), R=400.0 * (col("R") - 1.0))


def simulate_gi(T, rng, p: GIParams = GIParams(), cal: Calibration = Calibration(), burn=200, constrained=True):
    """Quarterly output for the model section: the common stochastic trend plus the model's output in percent
    deviation from its steady state. The paper defines no natural output, so `natural` is zero and the gap
    is the deviation from the steady state. constrained=False gives the same economy, on the same shocks, with
    the borrowing limit always binding and no lower bound on the interest rate (the linear model). at_bound
    marks quarters in which the borrowing limit is slack; `elb` marks quarters at the lower bound."""
    sol = solution(p)
    trend_shocks = rng.standard_normal(T)
    shocks = rng.standard_normal((T + burn, len(SHOCKS))) * p.sds
    if constrained:
        Y, regimes = sol.simulate(shocks)
    else:
        Y, regimes = sol.simulate_linear(shocks), np.zeros((T + burn, 2), dtype=bool)
    m = measures(Y[burn:], p, sol.ybar)
    tr = np.cumsum(cal.g0 + np.cumsum(cal.sigma_zeta * trend_shocks))
    return dict(y=tr + m["y"], trend=tr, natural=np.zeros(T), gap=m["y"], at_bound=regimes[burn:, 0],
                elb=regimes[burn:, 1], c=m["c"], q=m["q"], hours=m["hours"])
