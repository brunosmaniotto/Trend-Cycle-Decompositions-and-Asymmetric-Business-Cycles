"""Downward nominal wage rigidity in the demand block of nk.py.

The labour market is that of Schmitt-Grohe and Uribe (2016): labour supply is fixed at
full employment, firms are competitive with output A h^alpha, and the nominal wage cannot
fall by more than a fixed rate,

    W_t >= gamma W_{t-1},    h_t <= 1,    (1 - h_t) (W_t - gamma W_{t-1}) = 0.

Prices are flexible. Demand and policy are those of nk.py: the Euler equation, a
natural-rate shock r_t that follows an AR(1), and an interest-rate rule on inflation and
the gap. In percent, in deviation from a steady state with inflation at target:

    s_t  = max(0, s_{t-1} - delta - pi_t)             real-wage overhang
    x_t  = -theta s_t,  theta = alpha / (1 - alpha)   output gap (never positive)
    x_t  = E_t x_{t+1} - (phi_pi pi_t + phi_x x_t - E_t pi_{t+1} - r_t) / sigma

s_t is the log real wage minus its full-employment value, and
delta = target inflation + productivity growth - log(gamma) is the rate at which the
full-employment nominal wage rises above the floor each quarter. With wages that cannot
be cut (gamma = 1), 2 percent inflation and 1.8 percent productivity growth a year,
delta is about 1 percent a quarter.

States: s_{t-1} and r_t. The model is solved globally by time iteration. Given next
period's policy functions, a state is at full employment (s_t = 0, inflation from the
Euler equation) when that inflation rate keeps the wage above its floor. Otherwise the
floor binds, pi_t = s_{t-1} - delta - s_t, and s_t solves the Euler equation (bisection).

Limits. Prices are flexible, so a shock moves inflation one for one when the floor is
slack and the model's inflation is far more volatile than in the data. The model is used
for the shape of its gap, not for inflation. The model is homogeneous of degree one in
(delta, sigma_eps): doubling both doubles the gap and nothing else, so the shape of the
gap depends on delta / sigma_eps only.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .dgp import Calibration
from .nk import rouwenhorst


@dataclass(frozen=True)
class DNWRParams:
    sigma: float = 1.0
    phi_pi: float = 1.5
    phi_x: float = 0.125
    alpha: float = 2.0 / 3.0
    delta: float = 1.0
    rho: float = 0.8
    sigma_eps: float = 1.0
    n_r: int = 41
    n_s: int = 241
    s_max_sd: float = 40.0     # upper end of the grid for s, in units of sigma_eps

    @property
    def theta(self) -> float:
        return self.alpha / (1.0 - self.alpha)


def _expect(sv, sg, E):
    """E[:, j] interpolated at sv[:, j]."""
    return np.column_stack([np.interp(sv[:, j], sg, E[:, j]) for j in range(E.shape[1])])


def solve(p: DNWRParams = DNWRParams(), max_iter: int = 5000, tol: float = 1e-10):
    """Returns dict(r, P, sg, s, pi, iterations): s and pi on the grid (s_{t-1}, r_t)."""
    r, P = rouwenhorst(p.n_r, p.rho, p.sigma_eps)
    s_max = p.s_max_sd * p.sigma_eps
    sg = s_max * np.linspace(0.0, 1.0, p.n_s) ** 2          # denser near zero, where the kink is
    S1, R = np.meshgrid(sg, r, indexing="ij")
    pi = np.tile(r / (p.phi_pi - p.rho), (p.n_s, 1))        # flexible-wage solution
    s = np.zeros((p.n_s, p.n_r))
    th = p.theta

    for it in range(1, max_iter + 1):
        EX = (-th * s) @ P.T          # E_t x_{t+1} given s_t (row) and r_t (column)
        EPI = pi @ P.T

        def euler(sv):
            return (-th * sv * (1.0 + p.phi_x / p.sigma) - _expect(sv, sg, EX)
                    + (p.phi_pi * (S1 - p.delta - sv) - _expect(sv, sg, EPI) - R) / p.sigma)

        binds = euler(np.zeros_like(S1)) > 0.0
        lo, hi = np.zeros_like(S1), np.full_like(S1, s_max)
        if (euler(hi)[binds] > 0.0).any():
            raise RuntimeError("overhang above the grid: raise s_max_sd")
        for _ in range(50):
            mid = 0.5 * (lo + hi)
            up = euler(mid) > 0.0
            lo, hi = np.where(up, mid, lo), np.where(up, hi, mid)
        s_new = np.where(binds, 0.5 * (lo + hi), 0.0)
        pi_full = (R + EPI[0][None, :] + p.sigma * EX[0][None, :]) / p.phi_pi
        pi_new = np.where(binds, S1 - p.delta - s_new, pi_full)
        step = max(np.abs(s_new - s).max(), np.abs(pi_new - pi).max())
        s, pi = s_new, pi_new
        if not np.isfinite(step) or step > 1e8:
            raise RuntimeError("time iteration diverges")
        if step < tol:
            return dict(r=r, P=P, sg=sg, s=s, pi=pi, iterations=it, EX=(-th * s) @ P.T, EPI=pi @ P.T)
    raise RuntimeError("time iteration did not converge")


def policy(sol: dict, s_prev, r, p: DNWRParams = DNWRParams()):
    """(s_t, pi_t) at the states (s_{t-1}, r_t), arrays of equal shape or scalars.

    The period's problem is solved again at each state instead of interpolating the policy
    functions, which have a kink where the floor starts to bind. The expectations E x' and
    E pi' are interpolated linearly, in r_t and in s_t. The Euler equation is then piecewise
    linear in s_t with breaks at the grid points, and its root is found exactly."""
    shape = np.shape(s_prev)
    sp, rv = np.atleast_1d(np.asarray(s_prev, dtype=float)).ravel(), np.atleast_1d(np.asarray(r, dtype=float)).ravel()
    sg, rg = sol["sg"], sol["r"]
    j = np.clip(np.searchsorted(rg, rv, side="right") - 1, 0, rg.size - 2)
    b = (rv - rg[j]) / (rg[j + 1] - rg[j])
    ex = (1.0 - b) * sol["EX"][:, j] + b * sol["EX"][:, j + 1]        # (n_s, points)
    ep = (1.0 - b) * sol["EPI"][:, j] + b * sol["EPI"][:, j + 1]
    pi_full = (rv + ep[0] + p.sigma * ex[0]) / p.phi_pi
    f = (-p.theta * sg[:, None] * (1.0 + p.phi_x / p.sigma) - ex
         + (p.phi_pi * (sp[None, :] - p.delta - sg[:, None]) - ep - rv[None, :]) / p.sigma)
    binds = f[0] > 0.0                      # same condition as s_{t-1} - delta - pi_full > 0
    k = np.argmax(f <= 0.0, axis=0)         # first grid point at or beyond the root
    if (binds & (k == 0)).any():
        raise RuntimeError("overhang above the solution grid")
    k = np.maximum(k, 1)
    cols = np.arange(sp.size)
    f0, f1 = f[k - 1, cols], f[k, cols]
    with np.errstate(divide="ignore", invalid="ignore"):
        root = sg[k - 1] + (sg[k] - sg[k - 1]) * f0 / (f0 - f1)
    s = np.where(binds, root, 0.0)
    pi = np.where(binds, sp - p.delta - s, pi_full)
    return s.reshape(shape), pi.reshape(shape)


def residuals(sol: dict, p: DNWRParams = DNWRParams(), width: float = 3.0, n_nodes: int = 15):
    """Largest absolute Euler error for the continuous shock (Gauss-Hermite quadrature over
    policy()), in percent of output, on 40 x 41 states with s_{t-1} up to a quarter of its
    grid and r_t within `width` standard deviations. The wage floor and complementary
    slackness hold exactly by the construction of policy()."""
    sd = p.sigma_eps / np.sqrt(1.0 - p.rho ** 2)
    nodes, w = np.polynomial.hermite_e.hermegauss(n_nodes)
    w = w / w.sum()
    S1, R = np.meshgrid(np.linspace(0.0, sol["sg"][-1] / 4.0, 40), np.linspace(-width * sd, width * sd, 41),
                        indexing="ij")
    s, pi = policy(sol, S1, R, p)
    nxt = p.rho * R[..., None] + p.sigma_eps * nodes
    s2, pi2 = policy(sol, np.broadcast_to(s[..., None], nxt.shape), nxt, p)
    x = -p.theta * s
    euler = x - (-p.theta * s2) @ w + (p.phi_pi * pi + p.phi_x * x - pi2 @ w - R) / p.sigma
    return float(np.abs(euler).max())


def simulate_dnwr(T: int, rng: np.random.Generator, sol: dict, p: DNWRParams = DNWRParams(),
                  cal: Calibration = Calibration(), burn: int = 200):
    """Returns dict(y, trend, natural, gap, at_bound, r, pi). Output is the I(2) trend of
    dgp.py plus the gap; at_bound marks quarters with the wage at its floor (gap below zero)."""
    shocks = rng.normal(0.0, 1.0, T)
    u = rng.normal(0.0, 1.0, T + burn + 1)
    r = np.empty(T + burn)
    prev = u[0] * p.sigma_eps / np.sqrt(1.0 - p.rho ** 2)
    for t in range(T + burn):
        prev = p.rho * prev + p.sigma_eps * u[t + 1]
        r[t] = prev
    if r.min() < sol["r"][0] or r.max() > sol["r"][-1]:
        raise RuntimeError("shock outside the solution grid")
    s = np.empty(T + burn)
    pi = np.empty(T + burn)
    sp = 0.0
    for t in range(T + burn):
        st, pt = policy(sol, sp, r[t], p)
        s[t], pi[t] = float(st), float(pt)
        sp = s[t]
    if s.max() > sol["sg"][-1]:
        raise RuntimeError("overhang above the solution grid")
    s, pi, r = s[burn:], pi[burn:], r[burn:]
    tr = np.cumsum(cal.g0 + np.cumsum(cal.sigma_zeta * shocks))
    gap = -p.theta * s
    return dict(y=tr + gap, trend=tr, natural=np.zeros(T), gap=gap, at_bound=s > 0.0, r=r, pi=pi)
