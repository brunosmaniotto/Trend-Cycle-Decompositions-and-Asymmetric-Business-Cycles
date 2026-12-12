"""Monte Carlo comparison of fit terms and penalty terms.

For each replication and each asymmetry level kappa the same innovations are
filtered by every estimator. Reported per estimator: trend RMSE (identical to
cycle RMSE, since the cycle error is minus the trend error), mean trend error,
and the RMSE left after removing the mean error ("shape" error).

Smoothing parameters
    oracle   the single value on a log grid that minimises mean RMSE over
             replications, per estimator and design; a flag marks optima on the
             grid edge
    feasible HP at 1600; quantile HP with roughness matched to HP-1600 series by
             series; the abs-abs filter at the dissertation default (600 in its
             units, 300 here)

Solver failures raise and are counted. Nothing is replaced by NaN.
"""
from __future__ import annotations

import json
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from .dgp import Calibration, simulate
from .filters import (FilterError, hp_filter, match_roughness, ols_line,
                      trend_filter)

GRIDS = {
    # 13 to 15 points, half-decade steps
    ("square", "square"): 10.0 ** np.arange(1.0, 8.01, 0.5),
    ("square", "abs"): 10.0 ** np.arange(-1.0, 5.01, 0.5),
    ("check", "square"): 10.0 ** np.arange(-1.0, 6.01, 0.5),
    ("check", "abs"): 10.0 ** np.arange(-1.0, 5.01, 0.5),
}
ORACLE_SPECS = [
    # (label, fit, penalty, tau)
    ("HP", "square", "square", None),
    ("sq-abs", "square", "abs", None),
    ("qHP50", "check", "square", 0.5),
    ("abs-abs", "check", "abs", 0.5),
    ("qHP80", "check", "square", 0.8),
]
MATCHED_TAUS = [0.5, 0.65, 0.8, 0.9]


def _stats(trend_hat, trend_true):
    e = trend_hat - trend_true
    b = e.mean()
    return np.sqrt(np.mean(e ** 2)), b, np.sqrt(np.mean((e - b) ** 2))


def one_replication(args):
    seed, rep, T, kappas, trend_kind, cal = args
    rows, failures = [], []
    for kappa in kappas:
        rng = np.random.default_rng([seed, rep])  # same draws for every kappa
        y, tr, cy = simulate(T, kappa, trend_kind, rng, cal)

        def add(label, lam, trend_hat, rule):
            r, b, s = _stats(trend_hat, tr)
            rows.append((rep, kappa, label, rule, lam, r, b, s))

        add("OLS line", np.inf, ols_line(y)[0], "fixed")
        hp1600, c1600 = hp_filter(y, 1600.0)
        add("HP", 1600.0, hp1600, "feasible")
        for tau in MATCHED_TAUS:
            # HP trend shifted by a constant so that a share tau of observations lies below it
            add(f"HP+shift{int(tau*100)}", 1600.0, hp1600 + np.quantile(c1600, tau), "feasible")
            try:
                lam, th, _ = match_roughness(y, tau, 1600.0)
                add(f"qHP{int(tau*100)}", lam, th, "feasible")
            except FilterError as err:
                failures.append((rep, kappa, f"qHP{int(tau*100)}", "feasible", str(err)))
        try:
            add("abs-abs", 300.0, trend_filter(y, 300.0, "check", "abs", 0.5)[0], "feasible")
        except FilterError as err:
            failures.append((rep, kappa, "abs-abs", "feasible", str(err)))
        for label, fit, pen, tau in ORACLE_SPECS:
            for lam in GRIDS[(fit, pen)]:
                try:
                    th = trend_filter(y, lam, fit, pen, tau if tau else 0.5)[0]
                    add(label, lam, th, "grid")
                except FilterError as err:
                    failures.append((rep, kappa, label, f"grid {lam:g}", str(err)))
        rows.append((rep, kappa, "_truth", "mean_gap", np.nan, np.nan, cy.mean(), np.nan))
    return rows, failures


def run(trend_kind: str, kappas, T: int = 304, n_rep: int = 1000, seed: int = 20261212,
        cal: Calibration = Calibration(), workers: int = 4, out_dir: str | Path = "results"):
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    jobs = [(seed, rep, T, tuple(kappas), trend_kind, cal) for rep in range(n_rep)]
    rows, failures = [], []
    with ProcessPoolExecutor(workers) as ex:
        for r, f in ex.map(one_replication, jobs, chunksize=8):
            rows.extend(r)
            failures.extend(f)
    raw = pd.DataFrame(rows, columns=["rep", "kappa", "filter", "rule", "lam", "rmse", "bias", "shape_rmse"])
    truth = raw[raw["filter"] == "_truth"].set_index(["rep", "kappa"])["bias"].rename("true_mean_gap")
    raw = raw[raw["filter"] != "_truth"]
    summary = summarise(raw, truth, n_rep)
    tag = f"mc_{trend_kind}_T{T}"
    summary.to_csv(out_dir / f"{tag}_summary.csv", index=False, float_format="%.5f")
    grid = (raw[raw.rule == "grid"].groupby(["kappa", "filter", "lam"])["rmse"]
            .agg(["mean", "sem", "count"]).reset_index())
    grid.to_csv(out_dir / f"{tag}_lambda_curves.csv", index=False, float_format="%.5f")
    pd.DataFrame(failures, columns=["rep", "kappa", "filter", "rule", "error"]).to_csv(
        out_dir / f"{tag}_failures.csv", index=False)
    meta = {"trend": trend_kind, "T": T, "n_rep": n_rep, "seed": seed, "kappas": list(kappas),
            "calibration": cal.__dict__, "n_failures": len(failures),
            "n_solves": int(len(raw)), "seconds": round(time.time() - t0, 1)}
    (out_dir / f"{tag}_meta.json").write_text(json.dumps(meta, indent=2))
    return summary, meta


def summarise(raw: pd.DataFrame, truth: pd.Series, n_rep: int) -> pd.DataFrame:
    out = []
    for kappa, g in raw.groupby("kappa"):
        base = g[(g["filter"] == "HP") & (g.rule == "feasible")].set_index("rep")["rmse"]

        def line(label, rule, sub, lam_desc, edge=False):
            s = sub.set_index("rep")
            diff = (s["rmse"] - base).dropna()
            out.append({
                "kappa": kappa, "filter": label, "rule": rule, "lam": lam_desc,
                "rmse": s["rmse"].mean(), "rmse_se": s["rmse"].sem(),
                "bias": s["bias"].mean(), "bias_se": s["bias"].sem(),
                "shape_rmse": s["shape_rmse"].mean(),
                "ratio_to_HP1600": s["rmse"].mean() / base.mean(),
                "diff_vs_HP1600": diff.mean(), "diff_se": diff.sem(),
                "n": int(s["rmse"].notna().sum()), "oracle_on_grid_edge": edge,
            })

        for (label, rule), sub in g[g.rule != "grid"].groupby(["filter", "rule"]):
            lam = sub["lam"]
            desc = f"{lam.iloc[0]:g}" if lam.nunique() == 1 else f"median {lam.median():.3g}"
            line(label, rule, sub, desc)
        for label, sub in g[g.rule == "grid"].groupby("filter"):
            means = sub.groupby("lam")["rmse"].mean()
            best = means.idxmin()
            edge = best in (means.index.min(), means.index.max())
            line(label, "oracle", sub[sub.lam == best], f"{best:g}", edge)
        tm = truth.xs(kappa, level="kappa")
        out.append({"kappa": kappa, "filter": "true mean gap", "rule": "", "lam": "",
                    "bias": tm.mean(), "bias_se": tm.sem(), "n": len(tm)})
    return pd.DataFrame(out)
