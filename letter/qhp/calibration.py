"""Calibration of the simulated series to U.S. data, 1949Q1-2019Q4.

Writes results/calibration.json. The defaults in dgp.Calibration are these
numbers rounded; tests/test_filters.py checks that they agree.

    sigma_zeta, g0   sd of the second difference and mean of the first difference
                     of 100 x log CBO potential GDP
    rho, sigma_eps   AR(1) with intercept fitted by OLS to the CBO output gap
    sigma_eta        level-innovation sd of an unobserved-components model with a
                     random-walk-with-drift trend and an AR(2) cycle, fitted by
                     maximum likelihood to 100 x log real GDP (robustness design only)
"""
from __future__ import annotations

import json
import warnings
from pathlib import Path

import numpy as np
import statsmodels.api as sm

from .us import HERE, load


def main(out=HERE / "results" / "calibration.json"):
    d = load().loc[:"2019-12-31"]
    pot = 100.0 * np.log(d["gdppot"].to_numpy())
    gap = d["cbo_gap"].to_numpy()
    ar = sm.tsa.AutoReg(gap, 1, trend="c").fit()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        uc = sm.tsa.UnobservedComponents(d["y"].to_numpy(), level="rwdrift", autoregressive=2).fit(disp=0, maxiter=500)
    names = dict(zip(uc.param_names, uc.params))
    cal = {
        "sample": "1949Q1-2019Q4",
        "sigma_zeta": float(np.diff(pot, 2).std(ddof=1)),
        "g0": float(np.diff(pot).mean()),
        "rho": float(ar.params[1]),
        "sigma_eps": float(np.sqrt(ar.sigma2)),
        "sigma_eta": float(np.sqrt(names["sigma2.level"])),
        "uc_ar1": float(names["ar.L1"]), "uc_ar2": float(names["ar.L2"]),
        "uc_sigma_cycle": float(np.sqrt(names["sigma2.ar"])),
        "cbo_gap_mean": float(gap.mean()), "cbo_gap_sd": float(gap.std(ddof=1)),
        "cbo_gap_share_negative": float((gap < 0).mean()),
    }
    Path(out).write_text(json.dumps(cal, indent=2))
    return cal


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
