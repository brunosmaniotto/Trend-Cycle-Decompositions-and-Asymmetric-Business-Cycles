"""Does the symmetry restriction carry over to Hamilton's regression filter?

For each simulated series the estimated cycle of five filters is compared with
the true cycle on the quarters where Hamilton's filter is defined (t >= h+p-1):

    Ham-OLS    Hamilton (2018), least squares
    Ham-LAD    least absolute deviations (the dissertation's "L1-Hamilton")
    Ham-Q80    quantile regression at tau = 0.8
    HP         HP filter, lambda = 1600
    qHP80      quantile HP at tau = 0.8, roughness matched to HP-1600

Seeds are the same as in montecarlo.py and feasible.py.
"""
from __future__ import annotations

import os
from multiprocessing import Pool

import numpy as np
import pandas as pd
from scipy.stats import skew

from .dgp import Calibration, simulate
from .filters import FilterError, hp_filter, match_roughness
from .hamilton import hamilton_filter

ZERO = 1e-6
H, P = 8, 4


def _one(args):
    rep, kappas, T, trend_kind, seed, cal = args
    rows = []
    for kappa in kappas:
        rng = np.random.default_rng([seed, rep])
        y, tr, c = simulate(T, kappa, trend_kind, rng, cal)
        s = slice(H + P - 1, None)
        true = c[s]

        def add(label, est):
            e = est[s] - true
            rows.append(dict(rep=rep, kappa=kappa, filter=label,
                             mean_true=true.mean(), mean_est=est[s].mean(), mean_err=e.mean(),
                             rmse=np.sqrt(np.mean(e ** 2)),
                             rmse_demeaned=np.sqrt(np.mean((e - e.mean()) ** 2)),
                             corr=np.corrcoef(est[s], true)[0, 1],
                             share_neg=(est[s] < -ZERO).mean(), skew=skew(est[s]),
                             skew_true=skew(true), sd_est=est[s].std(), sd_true=true.std()))
        try:
            add("Ham-OLS", hamilton_filter(y, H, P)[1])
            add("Ham-LAD", hamilton_filter(y, H, P, 0.5)[1])
            add("Ham-Q80", hamilton_filter(y, H, P, 0.8)[1])
            add("HP", hp_filter(y, 1600.0)[1])
            add("qHP80", match_roughness(y, 0.8)[2])
        except FilterError as err:
            rows.append(dict(rep=rep, kappa=kappa, filter="FAILED", note=str(err)))
    return rows


def run(trend_kind="i2", kappas=(0.0, 0.25, 0.5, 0.75, 1.0), T=304, n_rep=500, seed=20261212,
        cal=Calibration(), out_dir="results", workers=None):
    jobs = [(r, tuple(kappas), T, trend_kind, seed, cal) for r in range(n_rep)]
    with Pool(workers or os.cpu_count()) as pool:
        out = pool.map(_one, jobs, chunksize=5)
    df = pd.DataFrame([r for rows in out for r in rows])
    fails = int((df["filter"] == "FAILED").sum())
    df = df[df["filter"] != "FAILED"]
    cols = ["mean_true", "mean_est", "mean_err", "rmse", "rmse_demeaned", "corr", "share_neg",
            "skew", "skew_true", "sd_est", "sd_true"]
    summ = df.groupby(["kappa", "filter"], sort=False)[cols].mean().reset_index()
    summ["n_rep"] = n_rep
    summ["failures"] = fails
    os.makedirs(out_dir, exist_ok=True)
    summ.to_csv(os.path.join(out_dir, f"hamilton_{trend_kind}_T{T}.csv"), index=False, float_format="%.4f")
    return summ


if __name__ == "__main__":
    import sys
    kind = sys.argv[1] if len(sys.argv) > 1 else "i2"
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 500
    pd.set_option("display.width", 200)
    print(run(kind, n_rep=n).round(3).to_string(index=False))
