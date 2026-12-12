"""Simulated-series section: HP, Baxter-King, Hamilton and unobserved components on
series with a known cycle.

Designs
    kappa    I(2) trend, calibrated persistence, asymmetry kappa in {0, .25, .5, .75, 1}
    length   I(2) trend, persistence of the driver in {.5, .8, .97} with its sd held fixed,
             kappa in {0, .5, 1}
    trend    random-walk, broken-line and straight-line trends, kappa in {0, 1}
    ms       Donayre (2023): random walk with drift plus a Markov-switching AR(1) cycle,
             phi in {.5, .9}, recession intercept in {0, -0.4, -2.0}, T in {200, 500}

Filters: HP (1600), Baxter-King (6 to 32 quarters, K = 12), Hamilton (h = 8, p = 4, least
squares with a constant), unobserved components (Clark 1987, maximum likelihood).

All statistics use the quarters where every filter is defined: 12 dropped at each end.
The end-of-sample error is the error in the last quarter (not defined for Baxter-King).

Replication r of the kappa, length and trend designs uses default_rng([20261212, r]), so
the same shocks appear in every design. The ms designs use default_rng([20261213, r]).

Usage (from letter/):  python -m qhp.simsection [n_rep] [workers]
Writes results/sim/raw_<design>.csv (one per design, skipped when present with n_rep rows
per filter) and results/sim/summary.csv.
"""
from __future__ import annotations

import sys
import warnings
from dataclasses import replace
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import skew
from statsmodels.tsa.filters.bk_filter import bkfilter
from threadpoolctl import threadpool_limits

from .dgp import Calibration, simulate, simulate_ms
from .filters import hp_filter
from .hamilton import hamilton_filter
from .uc import clark_uc

HERE = Path(__file__).resolve().parent.parent
OUT = HERE / "results" / "sim"
K = 12
FILTERS = ("HP", "Baxter-King", "Hamilton", "UC")


def designs():
    base = Calibration()
    d = []
    for kappa in (0.0, 0.25, 0.5, 0.75, 1.0):
        d.append(dict(id=f"kappa_k{int(kappa*100):03d}", family="kappa", kind="pluck", trend="i2",
                      rho=base.rho, kappa=kappa, T=304))
    for rho in (0.5, 0.8, 0.97):
        for kappa in (0.0, 0.5, 1.0):
            d.append(dict(id=f"length_r{int(round(rho*100)):02d}_k{int(kappa*100):03d}", family="length",
                          kind="pluck", trend="i2", rho=rho, kappa=kappa, T=304))
    for trend in ("rw", "breaks", "linear"):
        for kappa in (0.0, 1.0):
            d.append(dict(id=f"trend_{trend}_k{int(kappa*100):03d}", family="trend", kind="pluck",
                          trend=trend, rho=base.rho, kappa=kappa, T=304))
    for T in (200, 500):
        for phi in (0.5, 0.9):
            for tau1 in (0.0, -0.4, -2.0):
                d.append(dict(id=f"ms_T{T}_p{int(phi*10)}_t{int(round(-tau1*10)):02d}", family="ms", kind="ms",
                              trend="rwdrift", phi=phi, tau1=tau1, T=T))
    return d


def draw(design, rep):
    if design["kind"] == "pluck":
        base = Calibration()
        cal = replace(base, rho=design["rho"], sigma_eps=base.sd_z * np.sqrt(1.0 - design["rho"] ** 2))
        return simulate(design["T"], design["kappa"], design["trend"], np.random.default_rng([20261212, rep]), cal)
    return simulate_ms(design["T"], design["phi"], design["tau1"], np.random.default_rng([20261213, rep]))


def apply_filters(y):
    T = y.size
    est = {"HP": hp_filter(y, 1600.0)[1]}
    bk = np.full(T, np.nan)
    bk[K:T - K] = bkfilter(y, 6, 32, K)
    est["Baxter-King"] = bk
    est["Hamilton"] = hamilton_filter(y, 8, 4)[1]
    try:
        uc = clark_uc(y)
        est["UC"] = uc["cycle"]
        info = dict(uc_start=uc["start"], uc_conv=uc["converged"], uc_s2level=uc["params"]["sigma2.level"],
                    uc_arsum=uc["params"]["ar.L1"] + uc["params"]["ar.L2"])
    except RuntimeError:
        est["UC"] = np.full(T, np.nan)
        info = dict(uc_start="failed", uc_conv=False, uc_s2level=np.nan, uc_arsum=np.nan)
    return est, info


def score(e_full, c_full, s):
    """Statistics of one estimated cycle against the true one, on the sample s."""
    e, tc = e_full[s], c_full[s]
    err = e - tc
    return dict(mean_true=tc.mean(), mean_est=e.mean(), mean_err=err.mean(),
                rmse=np.sqrt((err ** 2).mean()), sd_err=err.std(),
                corr=np.corrcoef(e, tc)[0, 1] if np.isfinite(e).all() and e.std() > 0 else np.nan,
                sd_est=e.std(), sd_true=tc.std(), skew_est=skew(e), skew_true=skew(tc),
                pos_est=(e > 0).mean(), pos_true=(tc > 0).mean(),
                end_err=e_full[-1] - c_full[-1])


def one(args):
    design, rep = args
    warnings.filterwarnings("ignore")
    y, tr, c = draw(design, rep)
    T = y.size
    s = slice(K, T - K)
    est, info = apply_filters(y)
    return [dict(design=design["id"], rep=rep, filter=name, **score(est[name], c, s),
                 **(info if name == "UC" else {})) for name in FILTERS]


def _single_thread():
    # one linear-algebra thread per worker: with more, the workers fight over the cores
    global _LIMIT
    _LIMIT = threadpool_limits(1)


def run(n_rep: int = 1000, workers: int = 4, only=None):
    OUT.mkdir(parents=True, exist_ok=True)
    for d in designs():
        if only and not any(d["id"].startswith(o) for o in only):
            continue
        f = OUT / f"raw_{d['id']}.csv"
        if f.exists() and len(pd.read_csv(f)) == n_rep * len(FILTERS):
            continue
        with Pool(workers, initializer=_single_thread) as p:
            out = p.map(one, [(d, r) for r in range(n_rep)], chunksize=10)
        pd.DataFrame([r for x in out for r in x]).to_csv(f, index=False, float_format="%.6f")
        print(d["id"], "done", flush=True)


def refresh(threshold: float = 0.9999):
    """Recompute the replications whose stored unobserved-components fit had a unit-root
    cycle (they predate the rejection rule in uc.py). A full run gives the same files."""
    ds = {d["id"]: d for d in designs()}
    n = 0
    for f in sorted(OUT.glob("raw_*.csv")):
        df = pd.read_csv(f)
        reps = df.loc[(df["filter"] == "UC") & (df["uc_arsum"] >= threshold), "rep"].tolist()
        if not reps:
            continue
        d = ds[f.stem[4:]]
        new = pd.DataFrame([r for rep in reps for r in one((d, rep))])
        df = pd.concat([df[~df["rep"].isin(reps)], new]).sort_values(["rep"], kind="stable")
        order = {name: i for i, name in enumerate(FILTERS)}
        df = df.assign(_o=df["filter"].map(order)).sort_values(["rep", "_o"]).drop(columns="_o")
        df.to_csv(f, index=False, float_format="%.6f")
        n += len(reps)
        print(f.stem, "recomputed", len(reps), flush=True)
    return n


def summarise():
    meta = pd.DataFrame(designs()).set_index("id")
    rows = []
    for d in designs():
        f = OUT / f"raw_{d['id']}.csv"
        if not f.exists():
            continue
        df = pd.read_csv(f)
        for name, g in df.groupby("filter", sort=False):
            rows.append(dict(design=d["id"], family=d["family"], trend=d["trend"], T=d["T"],
                             rho=d.get("rho", d.get("phi")), asym=d.get("kappa", d.get("tau1")),
                             filter=name, n=len(g), failed=int(g["rmse"].isna().sum()),
                             mean_true=g["mean_true"].mean(), mean_est=g["mean_est"].mean(),
                             mean_err=g["mean_err"].mean(), rmse=g["rmse"].mean(),
                             rmse_se=g["rmse"].std(ddof=1) / np.sqrt(g["rmse"].notna().sum()),
                             rmse_centred=g["sd_err"].mean(), corr=g["corr"].mean(),
                             sd_ratio=(g["sd_est"] / g["sd_true"]).mean(),
                             skew_est=g["skew_est"].mean(), skew_true=g["skew_true"].mean(),
                             pos_est=g["pos_est"].mean(), pos_true=g["pos_true"].mean(),
                             end_rmse=np.sqrt((g["end_err"] ** 2).mean()), end_bias=g["end_err"].mean()))
    s = pd.DataFrame(rows)
    s.to_csv(OUT / "summary.csv", index=False, float_format="%.4f")
    return s


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
    w = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    only = sys.argv[3].split(",") if len(sys.argv) > 3 else None
    run(n, w, only)
    summarise()
