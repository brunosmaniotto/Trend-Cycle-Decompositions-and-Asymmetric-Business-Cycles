"""Kim and Nelson (1999, JMCB 31(3)), "Friedman's plucking model of business fluctuations: tests and
estimates of permanent and transitory components": their unobserved-components model with a Markov
switching pluck, as estimated for the log of US real GDP (their Table 1).

    y_t   = tau_t + c_t                                              (their 1)
    c_t   = phi1 c_{t-1} + phi2 c_{t-2} + pi S_t + u_t               (2)-(4)
    u_t   ~ N(0, sd_u0^2) if S_t = 0,  N(0, sd_u1^2) if S_t = 1      (5)-(6)
    Pr[S_t = 1 | S_{t-1} = 1] = p,  Pr[S_t = 0 | S_{t-1} = 0] = q    (8)-(9)
    tau_t = g_{t-1} + tau_{t-1} + v_t                                (10)
    g_t   = g_{t-1} + w_t                                            (11)
    v_t   ~ N(0, sd_v0^2) if S_t = 0,  N(0, sd_v1^2) if S_t = 1      (13)-(14)

This is a statistical model, not a structural one: the paper reports estimates and no simulated moments.
What can be checked against it is the parameter table itself and what the text derives from it (the sum
of the autoregressive coefficients, 0.7969 in Model 1 and 0.9458 in Model 4), and the size of the
transitory component in their Figure 2 (troughs of 3.4 to 4.6 percent in the recessions from 1954 to
1982, 1.8 in 1991).

Model 1 is the unrestricted plucking model. Model 4 is Clark's (1987) linear model that the authors
estimate on the same data as the symmetric alternative: no pluck, one variance for each shock.

The paper gives no value for trend growth in the main model. Footnote 7 reports 0.00868 a quarter before
1973 and 0.00868 - 0.00296 after, from a version with a break; the simulation starts growth at their
average, 0.0072, which is ours.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class KNParams:
    phi1: float = 1.2565
    phi2: float = -0.4595
    pi: float = -0.0111        # pluck per quarter while S = 1
    p: float = 0.7116          # Pr[S stays 1]
    q: float = 0.9326          # Pr[S stays 0]
    sd_u0: float = 0.0024      # symmetric transitory shock, normal times
    sd_u1: float = 0.0         # the same in recessions (the estimate is on the boundary)
    sd_v0: float = 0.0057      # shock to the level of the trend, normal times
    sd_v1: float = 0.0098      # the same in recessions
    sd_w: float = 0.0007       # shock to trend growth
    g0: float = 0.0072         # trend growth at the start of the sample (ours, see the module text)

    @staticmethod
    def model4() -> "KNParams":
        """Clark's linear model, column 5 of their Table 1."""
        return KNParams(phi1=1.5346, phi2=-0.5888, pi=0.0, p=0.0, q=1.0, sd_u0=0.0061, sd_u1=0.0061,
                        sd_v0=0.0056, sd_v1=0.0056, sd_w=0.0002)


def moments(p: KNParams = KNParams()):
    """Implied by the parameters: share of quarters with S = 1, expected length of a spell of S = 1 and of
    S = 0, mean and standard deviation of the transitory component (in percent)."""
    if p.pi == 0.0 and p.q == 1.0:
        share = 0.0
    else:
        share = (1.0 - p.q) / (2.0 - p.p - p.q)
    a = 1.0 - p.phi1 - p.phi2
    mean = p.pi * share / a
    # variance of c: AR(2) driven by x_t = pi (S_t - share) + u_t, x autocorrelated through S
    lam = p.p + p.q - 1.0                      # autocorrelation of S
    var_s = p.pi ** 2 * share * (1.0 - share)
    var_u = (1.0 - share) * p.sd_u0 ** 2 + share * p.sd_u1 ** 2
    psi = np.zeros(2000)
    psi[0], psi[1] = 1.0, p.phi1
    for k in range(2, psi.size):
        psi[k] = p.phi1 * psi[k - 1] + p.phi2 * psi[k - 2]
    acf = np.array([np.sum(psi[:psi.size - k] * psi[k:]) for k in range(400)])
    var = var_u * acf[0] + var_s * (acf[0] + 2.0 * np.sum(acf[1:] * lam ** np.arange(1, 400)))
    return dict(share=share, spell1=1.0 / (1.0 - p.p) if p.p < 1 else np.inf,
                spell0=1.0 / (1.0 - p.q) if p.q < 1 else np.inf, mean=100.0 * mean, sd=100.0 * np.sqrt(var),
                ar_sum=p.phi1 + p.phi2)


def simulate_kn(T, rng, p: KNParams = KNParams(), burn=200):
    """Quarterly output for the model section, 100 x log. The trend is the model's own (level shocks whose
    variance depends on the regime, and a random walk in growth), so `natural` is zero and the gap is the
    transitory component. The regime and the transitory component start from their stationary
    distribution (a burn-in); trend growth starts at g0 at the start of the sample. at_bound marks the
    quarters with S = 1. The draws are taken in the same order whatever the parameters, so that two
    parameter sets on the same seed share their random numbers."""
    n = T + burn
    uni = rng.random(n)
    eu, ev, ew = rng.standard_normal(n), rng.standard_normal(n), rng.standard_normal(T)
    S = np.zeros(n, dtype=bool)
    c = np.zeros(n)
    s = False
    for t in range(n):
        s = (uni[t] < p.p) if s else (uni[t] >= p.q)
        S[t] = s
        u = (p.sd_u1 if s else p.sd_u0) * eu[t]
        c[t] = p.phi1 * (c[t - 1] if t > 0 else 0.0) + p.phi2 * (c[t - 2] if t > 1 else 0.0) + p.pi * s + u
    S, c, ev = S[burn:], c[burn:], ev[burn:]
    v = np.where(S, p.sd_v1, p.sd_v0) * ev
    g = p.g0 + np.cumsum(p.sd_w * ew)
    g_lag = np.concatenate([[p.g0], g[:-1]])
    tau = np.cumsum(g_lag + v)
    gap, tr = 100.0 * c, 100.0 * tau
    return dict(y=tr + gap, trend=tr, natural=np.zeros(T), gap=gap, at_bound=S, growth=400.0 * g)
