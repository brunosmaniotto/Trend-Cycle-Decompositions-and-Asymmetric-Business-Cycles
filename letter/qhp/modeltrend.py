"""The model section on other trends: does it matter that every structural design was given
the same I(2) trend, the kind the Hodrick-Prescott filter is built for, with one set of seeds?

For each published design with an added trend (the fifteen designs of modelsection.py that are
not Kim and Nelson's, whose trend is part of the model) and each replication, the model's
natural-output deviation and gap are kept and the trend is replaced:

    i2      the trend of modelsection.py itself (same seeds): reproduces results/models
    i2s     the same I(2) process with fresh seeds, independent of the model's shocks
    rw      a random walk with drift (sd of the growth shock as in dgp.py), fresh seeds
    linear  a straight line

The fresh trend of replication r uses default_rng([20261216, r]); the model's series are those
of default_rng([20261214, r]) as before. Filters, sample and statistics are those of
modelsection.py.

The model draws are kept in results/cache/draws_<design>.npz (not tracked) so that other
runs on the same series (qhp/morefilters.py) need not solve the models again.

Usage (from letter/):  python -m qhp.modeltrend [n_rep] [workers] [design prefix list]
Writes results/modeltrend/raw_<design>.csv.gz and results/modeltrend/summary.csv.
"""
from __future__ import annotations

import sys
import warnings
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

from .dgp import Calibration
from .modelsection import TARGETS, designs as model_designs, draw
from .simsection import FILTERS, K, _single_thread, apply_filters, score

HERE = Path(__file__).resolve().parent.parent
OUT = HERE / "results" / "modeltrend"
CACHE = HERE / "results" / "cache"
TRENDS = ("i2", "i2s", "rw", "linear")
PUBLISHED = ("dns", "af", "sgu", "hns", "gi", "gs")
SEED = 20261216


def designs():
    return [d for d in model_designs() if d["model"] in PUBLISHED]


def new_trend(kind: str, T: int, rep: int, cal: Calibration = Calibration()):
    shocks = np.random.default_rng([SEED, rep]).standard_normal(T)
    if kind == "i2s":
        return np.cumsum(cal.g0 + np.cumsum(cal.sigma_zeta * shocks))
    if kind == "rw":
        return np.cumsum(cal.g0 + cal.sigma_eta * shocks)
    if kind == "linear":
        return cal.g0 * np.arange(1, T + 1, dtype=float)
    raise ValueError(kind)


def _draw(args):
    design, rep = args
    warnings.filterwarnings("ignore")
    s = draw(design, rep)
    return np.stack([s["trend"], s["natural"], s["gap"], s["at_bound"].astype(float)])


def cached_draws(design, n_rep: int, workers: int = 4):
    """Array (n_rep, 4, T): trend, natural, gap, at_bound of modelsection.draw(design, r)."""
    CACHE.mkdir(parents=True, exist_ok=True)
    f = CACHE / f"draws_{design['id']}.npz"
    if f.exists():
        a = np.load(f)["a"]
        if a.shape[0] >= n_rep:
            return a[:n_rep]
    with Pool(workers, initializer=_single_thread) as p:
        out = p.map(_draw, [(design, r) for r in range(n_rep)], chunksize=5)
    a = np.stack(out)
    np.savez_compressed(f, a=a)
    return a


def one(args):
    did, rep, a = args
    warnings.filterwarnings("ignore")
    tr0, natural, gap, bound = a
    T = gap.size
    s = slice(K, T - K)
    b = bound[s] > 0.5
    truth = dict(trend=natural + gap, gap=gap)
    rows = []
    for kind in TRENDS:
        tr = tr0 if kind == "i2" else new_trend(kind, T, rep)
        est, info = apply_filters(tr + natural + gap)
        for target in TARGETS:
            c = truth[target]
            for name in FILTERS:
                e = est[name]
                rows.append(dict(design=did, trend_kind=kind, rep=rep, target=target, filter=name,
                                 **score(e, c, s), bound_share=b.mean(),
                                 bound_err=(e[s] - c[s])[b].mean() if b.any() else np.nan,
                                 **(info if name == "UC" else {})))
    return rows


def run(n_rep: int = 500, workers: int = 4, only=None):
    OUT.mkdir(parents=True, exist_ok=True)
    for d in designs():
        if only and not any(d["id"].startswith(o) for o in only):
            continue
        f = OUT / f"raw_{d['id']}.csv.gz"
        if f.exists() and len(pd.read_csv(f)) == n_rep * len(FILTERS) * len(TARGETS) * len(TRENDS):
            continue
        a = cached_draws(d, n_rep, workers)
        with Pool(workers, initializer=_single_thread) as p:
            out = p.map(one, [(d["id"], r, a[r]) for r in range(n_rep)], chunksize=5)
        pd.DataFrame([r for x in out for r in x]).to_csv(f, index=False, float_format="%.6f")
        print(d["id"], "done", flush=True)


def summarise():
    rows = []
    for d in designs():
        f = OUT / f"raw_{d['id']}.csv.gz"
        if not f.exists():
            continue
        df = pd.read_csv(f)
        hp = df[df["filter"] == "HP"].set_index(["trend_kind", "target", "rep"])
        for (kind, target, name), g in df.groupby(["trend_kind", "target", "filter"], sort=False):
            h = hp.loc[(kind, target)].loc[g["rep"].values]
            rows.append(dict(design=d["id"], model=d["model"], tag=d["tag"], trend_kind=kind, target=target,
                             filter=name, n=len(g), failed=int(g["rmse"].isna().sum()),
                             mean_true=g["mean_true"].mean(), mean_est=g["mean_est"].mean(),
                             mean_err=g["mean_err"].mean(), rmse=g["rmse"].mean(),
                             rmse_centred=g["sd_err"].mean(),
                             rel_rmse=g["rmse"].mean() / h["rmse"].mean(),
                             rel_centred=g["sd_err"].mean() / h["sd_err"].mean(),
                             corr=g["corr"].mean(), sd_ratio=(g["sd_est"] / g["sd_true"]).mean(),
                             skew_est=g["skew_est"].mean(), skew_true=g["skew_true"].mean(),
                             pos_est=g["pos_est"].mean(), pos_true=g["pos_true"].mean(),
                             end_rmse=np.sqrt((g["end_err"] ** 2).mean()), end_bias=g["end_err"].mean(),
                             rel_end=np.sqrt((g["end_err"] ** 2).mean()) / np.sqrt((h["end_err"] ** 2).mean()),
                             bound_share=g["bound_share"].mean(), bound_err=g["bound_err"].mean()))
    s = pd.DataFrame(rows)
    s.to_csv(OUT / "summary.csv", index=False, float_format="%.4f")
    return s


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 500
    w = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    only = sys.argv[3].split(",") if len(sys.argv) > 3 else None
    run(n, w, only)
    summarise()
