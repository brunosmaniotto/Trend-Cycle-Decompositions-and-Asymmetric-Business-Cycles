"""Abbritti and Fahr (2013, JME; ECB Working Paper 1321, 2011): a New Keynesian model with search
frictions in the labour market and asymmetric costs of adjusting nominal wages.

Built from the working paper (equations (1) to (11), Table 4), detrended by the growth factor gamma.
A match produces with capital and hours; hiring and capital are productive in the period they are chosen.
Prices carry a quadratic (Rotemberg) adjustment cost. The wage bill carries the cost

    c(W) = (phi_w - 1) / 2 * d^2 + (exp(-psi d) + psi d - 1) / psi^2,     d = W_t / W_{t-1} - gamma * Pi_star,

which is quadratic when psi goes to zero and makes cuts in the nominal wage dearer than rises when psi > 0.
Wages and hours come from Nash bargaining, with a bargaining weight that moves with the wage cost
(equations (8) to (11)). The authors solve the model by a second-order approximation around the steady
state, and so does this module (qhp/perturb.py). With psi = 35,000 the true cost function is far from its
second-order expansion a fraction of a percent away from the steady state, so the published model IS the
second-order approximation: only phi_w (curvature) and psi (third derivative) of the cost matter.

Variables are in levels, as in the Dynare file used once to check this code (scratch/abbritti_fahr.mod).

    controls  c, i, h, v, w, Pi, R, J, N, phi, tau, y
    states    k(-1), n(-1), w(-1), R(-1), y(-1), log Z, log F, monetary shock, risk premium

The risk-premium shock is not in Abbritti and Fahr. Aiyar and Voigts (2019, IMF WP/19/183) use it in place
of the preference shock: households earn R_t exp(b_t) on bonds. It is off (sd_b = 0) by default.
"""
from __future__ import annotations

from dataclasses import dataclass, replace
from functools import lru_cache
from types import SimpleNamespace

import numpy as np

from .dgp import Calibration
from .perturb import Solution, exp, simulate, solve_second_order

CONTROLS = ("c", "i", "h", "v", "w", "Pi", "R", "J", "N", "phi", "tau", "y")
STATES = ("kl", "nl", "wl", "Rl", "yl", "lz", "lF", "em", "lb")
IY = {k: j for j, k in enumerate(CONTROLS)}
IX = {k: j for j, k in enumerate(STATES)}


@dataclass(frozen=True)
class AFParams:
    beta: float = 0.992        # discount factor
    phi: float = 4.0           # curvature of the disutility of hours
    eps: float = 6.0           # elasticity of substitution between goods
    alpha: float = 0.7         # elasticity of output to hours (the paper's Table 4 prints the capital share, 0.3)
    delta: float = 0.025       # depreciation
    theta_i: float = 6.0       # investment adjustment cost
    gamma: float = 1.004       # growth factor, quarterly
    pi_star: float = 1.0       # trend inflation (not stated; immaterial as long as the wage cost is centred at gamma * pi_star)
    u_rate: float = 0.09       # steady-state unemployment
    s: float = 0.35            # steady-state job finding rate
    q: float = 0.9             # steady-state job filling rate
    b: float = 0.85            # unemployment benefit (replacement ratio 0.66 in steady state)
    vartheta: float = 0.4      # elasticity of matches to searchers
    eta: float = 0.4           # workers' bargaining power
    phi_p: float = 22.7        # price adjustment cost
    phi_w: float = 25.0        # wage adjustment cost, curvature
    psi: float = 35000.0       # wage adjustment cost, asymmetry (0 = symmetric)
    w_pi: float = 1.5          # rule: inflation
    w_r: float = 0.85          # rule: smoothing
    w_dy: float = 0.0          # rule: output growth (zero in the baseline)
    rho_z: float = 0.95
    rho_f: float = 0.85
    sd_z: float = 0.0054
    sd_f: float = 0.012
    sd_m: float = 0.00115
    rho_b: float = 0.0         # risk-premium shock of Aiyar and Voigts (off by default)
    sd_b: float = 0.0
    flexible_wages: bool = False   # no wage adjustment cost at all

    @property
    def rho(self):             # separation rate that reconciles u_rate and s (0.053)
        return self.s * self.u_rate / ((1.0 - self.u_rate) * (1.0 - self.s))

    def flexible(self):
        """The same economy with flexible prices and wages (the natural economy)."""
        return replace(self, phi_p=0.0, flexible_wages=True)


# Shocks in the manner of Aiyar and Voigts (2019): a risk-premium shock and technology only, set so that
# the quarterly output gap has standard deviation 1.77 and autocorrelation 0.61 and natural output has
# standard deviation 0.3 around its steady state (their three targets, read as quarterly moments).
# NOT checked against their paper: the mean gap is -0.58 here and -1.02 there (see CHANGELOG.md).
AV_SHOCKS = dict(sd_f=0.0, sd_m=0.0, rho_b=0.8387, sd_b=0.002564, sd_z=0.000606)


def steady_state(p: AFParams):
    """Steady state with hours normalised to one; returns the controls, the states and the three
    parameters pinned down by it (matching efficiency, vacancy cost, weight on the disutility of hours)."""
    n, s, q = 1.0 - p.u_rate, p.s, p.q
    rho = p.rho
    u = 1.0 - (1.0 - rho) * n
    m = s * u
    v = m / q
    mbar = m / (u ** p.vartheta * v ** (1.0 - p.vartheta))
    phi = (p.eps - 1.0) / p.eps
    ky = (1.0 - p.alpha) * phi / (1.0 - p.beta * (1.0 - p.delta) / p.gamma)
    y = n * ky ** ((1.0 - p.alpha) / p.alpha)
    k = ky * y
    i = k * (1.0 - (1.0 - p.delta) / p.gamma)
    mrs = phi * p.alpha ** 2 * y / n
    dJ = 1.0 - (1.0 - rho) * p.beta
    dN = 1.0 - (1.0 - rho) * p.beta * (1.0 - s)
    w = (p.eta * p.alpha * phi * y / n / dJ + (1.0 - p.eta) * (p.b + mrs / (1.0 + p.phi)) / dN) / (p.eta / dJ + (1.0 - p.eta) / dN)
    J = (p.alpha * phi * y / n - w) / dJ
    N = (w - p.b - mrs / (1.0 + p.phi)) / dN
    c = y - i - q * J * v
    R = p.gamma * p.pi_star / p.beta
    ys = np.array([c, i, 1.0, v, w, p.pi_star, R, J, N, phi, 1.0, y])
    xs = np.array([k, n, w, R, y, 0.0, 0.0, 0.0, 0.0])
    return ys, xs, SimpleNamespace(mbar=mbar, kappa=q * J / c, chi=mrs / c, rho=rho, n=n, y=y, w=w, b_ratio=p.b / w)


def _period(p: AFParams, k3, ctrl, st):
    """Everything dated t that follows from the controls and the states of period t."""
    c, i, h, v, w, Pi, R, J, N, phi, tau, y = ctrl
    kl, nl, wl, Rl, yl, lz, lF, em, lb = st
    u = 1.0 - (1.0 - k3.rho) * nl
    m = k3.mbar * u ** p.vartheta * v ** (1.0 - p.vartheta)
    n = (1.0 - k3.rho) * nl + m
    k = (1.0 - p.delta) * kl / p.gamma + i
    x = p.gamma * i / kl
    dp = p.gamma - (1.0 - p.delta)
    Om = Pi * p.gamma * w / wl
    d = Om - p.gamma * p.pi_star
    if p.flexible_wages:
        cw, cwp = 0.0 * d, 0.0 * d
    elif p.psi == 0.0:
        cw, cwp = p.phi_w / 2.0 * d * d, p.phi_w * d
    else:
        e = exp(-p.psi * d)
        cw = (p.phi_w - 1.0) / 2.0 * d * d + (e + p.psi * d - 1.0) / p.psi ** 2
        cwp = (p.phi_w - 1.0) * d + (1.0 - e) / p.psi
    return SimpleNamespace(c=c, i=i, h=h, v=v, w=w, Pi=Pi, R=R, J=J, N=N, phi=phi, tau=tau, y=y,
                           u=u, m=m, n=n, q=m / v, s=m / u, k=k, x=x, Q=1.0 + p.theta_i * (x - dp),
                           dTdk=p.theta_i / 2.0 * (x - dp) * (x - dp) - p.theta_i * (x - dp) * x,
                           T=p.theta_i / 2.0 * (x - dp) * (x - dp) * kl / p.gamma,
                           Om=Om, cw=cw, cwp=cwp, F=exp(lF), Z=exp(lz), em=em, prem=exp(lb), Rl=Rl, yl=yl,
                           mrs=k3.chi * c * h ** p.phi)


def residuals(p: AFParams, k3):
    """The model as f(y', y, x', x) for qhp.perturb."""
    def f(yp, y, xp, x):
        a = _period(p, k3, y, x)
        b = _period(p, k3, yp, xp)
        sdf = p.beta * (b.F / a.F) * (a.c / b.c)          # discount factor for detrended values
        gp, gpp = p.phi_p * (a.Pi - p.pi_star), p.phi_p * (b.Pi - p.pi_star)
        cost_p = p.phi_p / 2.0 * (a.Pi - p.pi_star) * (a.Pi - p.pi_star)
        om = p.eta / (p.eta + (1.0 - p.eta) * a.tau)
        r_ss = p.gamma * p.pi_star / p.beta
        return [
            # consumption Euler equation
            a.F / a.c - p.beta * a.R * a.prem * b.F / (b.c * p.gamma * b.Pi),
            # value of a job to the household, equation (2)
            a.N - (a.w * a.h - p.b - a.mrs * a.h / (1.0 + p.phi) + (1.0 - k3.rho) * sdf * (1.0 - b.s) * b.N),
            # Phillips curve, equation (4)
            gp * a.Pi - (p.eps * (a.phi + cost_p) - (p.eps - 1.0) + sdf * (b.y / a.y) * gpp * b.Pi),
            # investment, equation (5)
            a.Q - ((1.0 - p.alpha) * a.phi * a.y / a.k + sdf / p.gamma * ((1.0 - p.delta) * b.Q - b.dTdk)),
            # value of a job to the firm and free entry, equation (6)
            a.J - (p.alpha * a.phi * a.y / a.n - a.w * a.h * (1.0 + a.cw) + (1.0 - k3.rho) * sdf * b.J),
            a.J - k3.kappa * a.c / (a.F * a.q),
            # wage-cost term of the bargain, equation (10)
            a.tau - (1.0 + a.cw + a.cwp * a.Om - (1.0 - k3.rho) * sdf / p.gamma * (b.h / a.h) * b.cwp * b.Om * b.Om / b.Pi),
            # sharing rule, equations (8) and (9)
            om * a.J - (1.0 - om) * a.N,
            # hours, equation (11)
            (1.0 + a.cw) * a.mrs - (a.phi * p.alpha ** 2 * a.y / (a.n * a.h) + (a.tau - 1.0 - a.cw) * (a.w - a.mrs)),
            # interest-rate rule
            a.R / r_ss - (a.Rl / r_ss) ** p.w_r * ((a.Pi / p.pi_star) ** p.w_pi * (a.y / a.yl) ** p.w_dy) ** (1.0 - p.w_r) * exp(a.em),
            # resource constraint
            a.c + a.i - (a.y * (1.0 - cost_p) - k3.kappa * a.c / a.F * a.v - a.cw * a.w * a.h * a.n - a.T),
            # production
            a.y - a.Z * (a.n * a.h) ** p.alpha * a.k ** (1.0 - p.alpha),
            # states
            xp[IX["kl"]] - a.k,
            xp[IX["nl"]] - a.n,
            xp[IX["wl"]] - a.w,
            xp[IX["Rl"]] - a.R,
            xp[IX["yl"]] - a.y,
            xp[IX["lz"]] - p.rho_z * x[IX["lz"]],
            xp[IX["lF"]] - p.rho_f * x[IX["lF"]],
            xp[IX["em"]] - 0.0 * x[IX["em"]],
            xp[IX["lb"]] - p.rho_b * x[IX["lb"]],
        ]
    return f


def solve(p: AFParams = AFParams()) -> Solution:
    ys, xs, k3 = steady_state(p)
    eta = np.zeros((len(STATES), 4))
    eta[IX["lz"], 0], eta[IX["lF"], 1], eta[IX["em"], 2], eta[IX["lb"], 3] = p.sd_z, p.sd_f, p.sd_m, p.sd_b
    return solve_second_order(residuals(p, k3), ys, xs, eta)


@lru_cache(maxsize=None)
def solution_pair(p: AFParams = AFParams()):
    """The model and its flexible-price, flexible-wage twin."""
    return solve(p), solve(p.flexible())


def paths(sol: Solution, innovations, p: AFParams = AFParams(), pruned=True):
    """Simulated series by name: the controls, plus employment n, capital k and unemployment u (percent),
    for a T by 4 array of standard normal innovations (technology, preference, monetary, risk premium)."""
    x, y = simulate(sol, innovations, pruned=pruned)
    out = {k: y[:, j] for k, j in IY.items()}
    # x[t] holds last period's capital and employment, so this period's are next period's states;
    # the last period is filled by one more step of the state equation with a zero innovation.
    e = np.atleast_2d(np.asarray(innovations, float))
    x_more, _ = simulate(sol, np.vstack([e, np.zeros((1, e.shape[1]))]), pruned=pruned)
    out["n"] = x_more[1:, IX["nl"]]
    out["k"] = x_more[1:, IX["kl"]]
    out["u"] = 100.0 * (1.0 - out["n"])
    out["Om"] = out["Pi"] * p.gamma * out["w"] / x[:, IX["wl"]]      # gross growth of the nominal wage
    return out


def simulate_af(T, rng, p: AFParams = AFParams(), cal: Calibration = Calibration(), burn=200):
    """Quarterly output for the model section: the common stochastic trend plus the deviation of natural
    output from its steady state plus the gap, 100 x log. Natural output is output in the economy with
    flexible prices and wages hit by the same shocks (the definition of Aiyar and Voigts 2019), with its
    own capital and employment. at_bound marks quarters in which the nominal wage grows by less than in
    the steady state, the side on which the cost is steep."""
    sol, flex = solution_pair(p)
    trend_shocks = rng.standard_normal(T)
    e = rng.standard_normal((T + burn, 4))
    a = paths(sol, e, p)
    b = paths(flex, e, p)
    sl = slice(burn, None)
    natural = 100.0 * (np.log(b["y"][sl]) - np.log(flex.ys[IY["y"]]))
    gap = 100.0 * (np.log(a["y"][sl]) - np.log(b["y"][sl]))
    tr = np.cumsum(cal.g0 + np.cumsum(cal.sigma_zeta * trend_shocks))
    return dict(y=tr + natural + gap, trend=tr, natural=natural, gap=gap,
                at_bound=a["Om"][sl] < p.gamma * p.pi_star, u=a["u"][sl])
