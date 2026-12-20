"""Hamilton's regression with another fit, on the published designs.

Hamilton (2018) regresses y(t+8) on a constant and y(t), ..., y(t-3) by least squares and takes the residual
as the cycle. Least squares is a squared fit, so the residual has mean zero. This module replaces it by the
absolute fit (least absolute deviations, a median regression) and by the check function at a quantile of
0.8, and scores the three cycles against the true one on the series of the model section (same seeds) and
on the same interior quarters as every other filter (modelrepairs.one).

    Ham-OLS    least squares, the filter as published
    Ham-LAD    absolute fit
    Ham-Q80    check function at 0.8

    python -m qhp.hamiltonfit [series per design] [workers]

Writes results/repairs/hamilton_raw.csv.gz and results/repairs/hamilton_summary.csv. In the summary, vs_ols is
the mean RMSE over the mean RMSE of Ham-OLS, and vs_ols_se the standard error of that ratio from the paired
differences across series.
"""
from __future__ import annotations

import sys
import warnings
from multiprocessing import Pool

import numpy as np
import pandas as pd

from . import modelsection as M
from .filters import FilterError
from .hamilton import hamilton_filter
from .modelrepairs import KEEP, OUT, designs
from .simsection import K, _single_thread, score

FITS = (("Ham-OLS", None), ("Ham-LAD", 0.5), ("Ham-Q80", 0.8))


def one(args):
    design, rep = args
    warnings.filterwarnings("ignore")
    sim = M.draw(design, rep)
    y = sim["y"]
    s = slice(K, y.size - K)
    rows = []
    for target, c in dict(trend=sim["natural"] + sim["gap"], gap=sim["gap"]).items():
        for name, tau in FITS:
            try:
                v = score(hamilton_filter(y, 8, 4, tau)[1], c, s)
            except FilterError:
                continue
            rows.append(dict(design=design["id"], rep=rep, target=target, filter=name, **{k: v[k] for k in KEEP},
                             mean_true=v["mean_true"], sd_true=v["sd_true"], skew_true=v["skew_true"]))
    return rows


def run(n_rep=300, workers=2):
    OUT.mkdir(parents=True, exist_ok=True)
    out = []
    for d in designs():
        with Pool(workers, initializer=_single_thread) as p:
            res = p.map(one, [(d, r) for r in range(n_rep)], chunksize=5)
        out += [r for x in res for r in x]
        print(d["id"], "done", flush=True)
    df = pd.DataFrame(out)
    df.to_csv(OUT / "hamilton_raw.csv.gz", index=False, float_format="%.5f")
    return summarise(df)


def summarise(df=None):
    df = pd.read_csv(OUT / "hamilton_raw.csv.gz") if df is None else df
    rows = []
    for (design, target), g in df.groupby(["design", "target"], sort=False):
        base = g[g["filter"] == "Ham-OLS"].set_index("rep")["rmse"]
        for name, x in g.groupby("filter", sort=False):
            b = base.reindex(x["rep"]).to_numpy()
            diff = x["rmse"].to_numpy() - b
            rows.append(dict(design=design, target=target, filter=name, n=len(x), rmse=x["rmse"].mean(),
                             vs_ols=x["rmse"].mean() / b.mean(), vs_ols_se=diff.std(ddof=1) / np.sqrt(len(x)) / b.mean(),
                             mean_err=x["mean_err"].mean(), sd_err=x["sd_err"].mean(), corr=x["corr"].mean(),
                             skew_est=x["skew_est"].mean(), skew_true=x["skew_true"].mean(), mean_true=x["mean_true"].mean()))
    s = pd.DataFrame(rows)
    s.to_csv(OUT / "hamilton_summary.csv", index=False, float_format="%.4f")
    return s


if __name__ == "__main__":
    a = sys.argv[1:]
    s = run(int(a[0]) if a else 300, int(a[1]) if len(a) > 1 else 2)
    print(s[s["target"] == "trend"].pivot(index="design", columns="filter", values="vs_ols").round(3).to_string())
