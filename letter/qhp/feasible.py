"""Feasible rules only: full-sample and end-of-sample accuracy in simulation.

No smoothing parameter here uses the truth. HP runs at 1600. The quantile HP
and the asymmetric least-squares (expectile) HP filters get the roughness of
the HP-1600 trend, series by series. "HP+shift" moves the HP trend up by a
constant so that a share tau of observations lies below it.

Two errors are recorded per replication: the RMSE over the whole sample and the
error at the last observation, which is the one-sided problem faced in real time.
The replications use the same seeds as montecarlo.py, so the full-sample
columns must reproduce the feasible rows of that run.
"""
from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from .dgp import Calibration, simulate
from .filters import (FilterError, expectile_hp_filter, hp_filter,
                      match_roughness, trend_filter)

TAUS = [0.5, 0.65, 0.8, 0.9]
EXPECTILE_TAUS = [0.8, 0.9, 0.95]
ZERO = 1e-6  # gaps smaller than this in absolute value count as zero


def _one(args):
    seed, rep, T, kappas, trend_kind, cal = args
    rows = []
    for kappa in kappas:
        rng = np.random.default_rng([seed, rep])
        y, tr, cy = simulate(T, kappa, trend_kind, rng, cal)

        def add(label, th):
            e = th - tr
            rows.append((rep, kappa, label, np.sqrt(np.mean(e ** 2)), e.mean(), e[-1], (y - th < -ZERO).mean()))

        def fail(label):
            rows.append((rep, kappa, label, np.nan, np.nan, np.nan, np.nan))

        hp, c = hp_filter(y, 1600.0)
        add("HP", hp)
        for tau in TAUS:
            add(f"HP+shift{int(tau*100)}", hp + np.quantile(c, tau))
            try:
                add(f"qHP{int(tau*100)}", match_roughness(y, tau, 1600.0)[1])
            except FilterError:
                fail(f"qHP{int(tau*100)}")
        for tau in EXPECTILE_TAUS:
            try:
                add(f"eHP{int(tau*100)}", match_roughness(y, tau, 1600.0, filt=expectile_hp_filter)[1])
            except FilterError:
                fail(f"eHP{int(tau*100)}")
        try:
            add("abs-abs", trend_filter(y, 300.0, "check", "abs", 0.5)[0])
        except FilterError:
            fail("abs-abs")
    return rows


def run(trend_kind="i2", kappas=(0.0, 0.25, 0.5, 0.75, 1.0), T=304, n_rep=1000, seed=20261212,
        cal=Calibration(), workers=4, out_dir="results", tag=None):
    jobs = [(seed, rep, T, tuple(kappas), trend_kind, cal) for rep in range(n_rep)]
    rows = []
    with ProcessPoolExecutor(workers) as ex:
        for r in ex.map(_one, jobs, chunksize=8):
            rows.extend(r)
    raw = pd.DataFrame(rows, columns=["rep", "kappa", "filter", "rmse", "bias", "end_err", "share_negative"])
    out = []
    for kappa, gk in raw.groupby("kappa"):
        base = gk[gk["filter"] == "HP"].set_index("rep")
        for f, g in gk.groupby("filter"):
            g = g.set_index("rep")
            e = g["end_err"].dropna()
            ms = (e ** 2).mean()
            d = (g["rmse"] - base["rmse"]).dropna()
            d_end = (g["end_err"] ** 2 - base["end_err"] ** 2).dropna()
            out.append({
                "kappa": kappa, "filter": f,
                "rmse": g["rmse"].mean(), "rmse_se": g["rmse"].sem(),
                "ratio_to_HP1600": g["rmse"].mean() / base["rmse"].mean(),
                "diff_vs_HP1600": d.mean(), "diff_se": d.sem(),
                "bias": g["bias"].mean(), "share_negative": g["share_negative"].mean(),
                "end_rmse": np.sqrt(ms),
                "end_rmse_se": (e ** 2).std(ddof=1) / np.sqrt(len(e)) / (2 * np.sqrt(ms)),
                "end_ratio_to_HP1600": np.sqrt(ms / (base["end_err"] ** 2).mean()),
                "end_mse_diff_vs_HP1600": d_end.mean(), "end_mse_diff_se": d_end.sem(),
                "end_bias": e.mean(), "n": len(e), "n_failed": int(g["rmse"].isna().sum()),
            })
    summary = pd.DataFrame(out)
    tag = tag or f"feasible_{trend_kind}_T{T}"
    summary.to_csv(Path(out_dir) / f"{tag}.csv", index=False, float_format="%.5f")
    return summary


if __name__ == "__main__":
    pd.set_option("display.width", 250)
    print(run().round(3).to_string())
