"""Simulated series with a known trend and a cycle whose asymmetry is one parameter.

    y_t   = trend_t + c_t                         (units: 100 x log)
    z_t   = rho * z_{t-1} + eps_t,  eps ~ N(0, sigma_eps^2)
    c_t   = z_t                 if z_t <= 0
          = (1 - kappa) * z_t   if z_t >  0

An optional white-noise term with sd sigma_u can be added to c_t, so that
output is never exactly at trend (robustness designs only).

kappa = 0 is a symmetric AR(1) cycle. kappa = 1 is a pure plucking cycle:
output never rises above trend. The trend is the median of y_t for every kappa,
and the mean gap is -kappa * sd(z) / sqrt(2 pi).

Trend processes
    "i2"     second differences are N(0, sigma_zeta^2): the process under which
             the HP filter is the optimal linear smoother
    "linear" deterministic straight line
    "rw"     random walk with drift, innovation sd sigma_eta
    "breaks" piecewise-linear: growth changes by N(0, sigma_break^2) with probability
             break_prob per quarter. The defaults give one break every 15 years on
             average and the same variance of second differences as "i2".

Calibration (see calibration.py, sample 1949Q1-2019Q4, values in results/calibration.json):
    sigma_zeta, g0    sd of the second difference, and mean growth, of 100 x log CBO potential
    rho, sigma_eps    AR(1) fitted to the CBO output gap
"""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np


@dataclass(frozen=True)
class Calibration:
    rho: float = 0.9236
    sigma_eps: float = 0.8741
    sigma_zeta: float = 0.04296
    g0: float = 0.7845
    sigma_eta: float = 0.5306
    sigma_u: float = 0.0   # sd of white noise added to the cycle (robustness only)
    break_prob: float = 1.0 / 60.0
    sigma_break: float = 0.3328   # sigma_zeta * sqrt(60)

    @property
    def sd_z(self) -> float:
        return self.sigma_eps / np.sqrt(1.0 - self.rho ** 2)

    def mean_gap(self, kappa: float) -> float:
        return -kappa * self.sd_z / np.sqrt(2.0 * np.pi)


def simulate(T: int, kappa: float, trend: str, rng: np.random.Generator,
             cal: Calibration = Calibration()):
    """Returns (y, true_trend, true_cycle). The same rng state gives the same
    z and trend innovations for every kappa, so designs differ only in kappa."""
    if not 0.0 <= kappa <= 1.0:
        raise ValueError("kappa must lie in [0, 1]")
    eps = rng.normal(0.0, cal.sigma_eps, T)
    z0 = rng.normal(0.0, cal.sd_z)
    shocks = rng.normal(0.0, 1.0, T)
    z = np.empty(T)
    prev = z0
    for t in range(T):
        prev = cal.rho * prev + eps[t]
        z[t] = prev
    cycle = np.where(z > 0.0, (1.0 - kappa) * z, z)
    if cal.sigma_u > 0.0:
        cycle = cycle + rng.normal(0.0, cal.sigma_u, T)
    if trend == "i2":
        growth = cal.g0 + np.cumsum(cal.sigma_zeta * shocks)
        tr = np.cumsum(growth)
    elif trend == "linear":
        tr = cal.g0 * np.arange(1, T + 1, dtype=float)
    elif trend == "rw":
        tr = np.cumsum(cal.g0 + cal.sigma_eta * shocks)
    elif trend == "breaks":
        hit = rng.random(T) < cal.break_prob
        jumps = rng.normal(0.0, cal.sigma_break, T)
        tr = np.cumsum(cal.g0 + np.cumsum(np.where(hit, jumps, 0.0)))
    else:
        raise ValueError(f"unknown trend {trend!r}")
    return tr + cycle, tr, cycle
