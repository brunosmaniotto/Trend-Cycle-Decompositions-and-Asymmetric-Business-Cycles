"""Unobserved-components filter (Clark 1987), estimated by maximum likelihood.

    y_t   = trend_t + c_t
    trend_t = trend_{t-1} + g_{t-1} + v_t,   g_t = g_{t-1} + w_t
    c_t   = phi_1 c_{t-1} + phi_2 c_{t-2} + e_t

The cycle estimate is the Kalman-smoothed c_t at the estimated parameters. The model
has no intercept in the cycle, so it assumes a cycle that is symmetric around zero,
but unlike a least-squares filter it does not force the sample mean of the estimate
to zero.

The likelihood of this model is known to have several local maxima. Two starting
points are tried (the statsmodels default, and one that gives most of the variance of
growth to the cycle) and the fit with the higher likelihood is kept.

A fit whose autoregressive coefficients sum to UNIT_ROOT or more is rejected: the cycle
is then a unit-root process, its level is not pinned down, and the smoothed cycle and
trend can drift apart by arbitrary amounts. If both starts end there the filter fails.
"""
from __future__ import annotations

import warnings

import numpy as np
import statsmodels.api as sm

UNIT_ROOT = 0.9999


def clark_uc(y, maxiter: int = 200):
    """Returns dict(trend, cycle, params, loglik, start, converged)."""
    y = np.asarray(y, dtype=float).ravel()
    mod = sm.tsa.UnobservedComponents(y, level=True, stochastic_level=True, trend=True,
                                      stochastic_trend=True, autoregressive=2, irregular=False)
    dy = np.diff(y)
    alt = dict(zip(mod.param_names, mod.start_params))
    alt.update({"sigma2.level": 0.01 * dy.var(), "sigma2.trend": 0.001 * dy.var(),
                "sigma2.ar": 0.8 * dy.var(), "ar.L1": 1.2, "ar.L2": -0.3})
    starts = [("default", mod.start_params), ("cycle", np.array([alt[n] for n in mod.param_names]))]
    best = None
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for name, sp in starts:
            try:
                res = mod.fit(start_params=sp, disp=0, maxiter=maxiter)
            except Exception:
                continue
            if not np.isfinite(res.llf):
                continue
            pars = dict(zip(mod.param_names, res.params))
            if pars["ar.L1"] + pars["ar.L2"] >= UNIT_ROOT:
                continue
            if best is None or res.llf > best[1].llf + 1e-6:
                best = (name, res)
    if best is None:
        raise RuntimeError("unobserved-components model could not be fitted with a stationary cycle")
    name, res = best
    return dict(trend=np.asarray(res.level.smoothed), cycle=np.asarray(res.autoregressive.smoothed),
                params=dict(zip(mod.param_names, map(float, res.params))), loglik=float(res.llf),
                start=name, converged=bool(res.mle_retvals.get("converged", False)))
