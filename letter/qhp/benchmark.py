"""How far are the filters from the best achievable trend estimate?

For each simulated series (I(2) trend) the particle smoother is run under every assumed
asymmetry on a grid. This gives (a) the best achievable RMSE when the asymmetry is known,
(b) the cost of assuming the wrong asymmetry, and (c) the asymmetry chosen by the
likelihood, with the RMSE that follows from it. All other parameters are the true ones.
"""
from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from .dgp import Calibration, simulate
from .filters import hp_filter, match_roughness
from .smoother import linear_smoother, particle_smoother

GRID = (0.0, 0.25, 0.5, 0.75, 1.0)


def _one(args):
    seed, rep, T, n_particles = args
    cal = Calibration()
    rows = []
    for kappa in GRID:
        rng = np.random.default_rng([seed, rep])
        y, tr, cy = simulate(T, kappa, "i2", rng, cal)

        def add(label, th, **kw):
            e = th - tr
            rows.append(dict(rep=rep, kappa=kappa, method=label, rmse=np.sqrt(np.mean(e ** 2)),
                             bias=e.mean(), end_err=e[-1], **kw))

        add("HP", hp_filter(y, 1600.0)[0])
        add("qHP80", match_roughness(y, 0.8, 1600.0)[1])
        add("linear smoother", linear_smoother(y, cal))
        best = None
        for j, k_assumed in enumerate(GRID):
            res = particle_smoother(y, k_assumed, cal, n_particles, np.random.default_rng([seed, rep, 7, j]))
            add(f"particle, assumed {k_assumed:g}", res["smoothed"], loglik=res["loglik"],
                ancestors=res["ancestors_at_start"])
            e = res["filtered"] - tr
            rows.append(dict(rep=rep, kappa=kappa, method=f"particle real time, assumed {k_assumed:g}",
                             rmse=np.sqrt(np.mean(e[40:] ** 2)), bias=e[40:].mean(), end_err=e[-1]))
            if np.isfinite(res["loglik"]) and (best is None or res["loglik"] > best[0]):
                best = (res["loglik"], k_assumed, res["smoothed"])
        add("particle, likelihood-chosen", best[2], chosen=best[1])
    return rows


def run(n_rep=160, T=304, seed=20261212, n_particles=10000, workers=4, out_dir="results"):
    jobs = [(seed, rep, T, n_particles) for rep in range(n_rep)]
    rows = []
    with ProcessPoolExecutor(workers) as ex:
        for r in ex.map(_one, jobs, chunksize=2):
            rows.extend(r)
    raw = pd.DataFrame(rows)
    raw.to_csv(Path(out_dir) / "benchmark_raw.csv", index=False, float_format="%.5f")
    g = raw.groupby(["kappa", "method"], sort=False)
    summ = g.agg(rmse=("rmse", "mean"), rmse_se=("rmse", "sem"), bias=("bias", "mean"),
                 end_rmse=("end_err", lambda x: np.sqrt(np.mean(x ** 2))),
                 chosen_mean=("chosen", "mean"), n=("rmse", "size")).reset_index()
    summ.to_csv(Path(out_dir) / "benchmark_summary.csv", index=False, float_format="%.5f")
    return raw, summ


if __name__ == "__main__":
    import sys
    raw, summ = run(n_rep=int(sys.argv[1]) if len(sys.argv) > 1 else 160)
    pd.set_option("display.width", 200); pd.set_option("display.max_rows", 300)
    print(summ.round(3).to_string(index=False))
