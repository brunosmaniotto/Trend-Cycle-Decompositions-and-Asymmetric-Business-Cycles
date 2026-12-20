"""Three filters proposed after Hamilton (2018), on the series of the simulated and model sections.

    BN    Kamber, Morley and Wong (2018): Beveridge-Nelson cycle from an AR(12) for output growth
          whose signal-to-noise ratio delta (variance of trend shocks over the variance of the
          forecast error) is imposed. The sum of the AR coefficients is fixed at 1 - 1/sqrt(delta);
          the coefficients on the lagged second differences have the prior N(0, 0.5/j^2) and are set
          at their posterior mean given the least-squares error variance of the unrestricted AR(12).
          Growth is measured from its sample mean and the lags before the sample are set to that
          mean. delta is the first local maximum of the ratio of the variance of the cycle to the
          variance of the forecast error, searched upwards from 0.01 in steps of 0.01 (the paper
          gives the rule and not the step).
    bHP   Phillips and Shi (2021): the HP filter (1600) applied again to its own cycle, m times,
          with m chosen by their information criterion as coded in the authors' R function
          BoostedHP: IC(m) = var(c_m)/var(c_1) + log(n) tr(B_m)/tr(I - S), stop at the first
          increase and keep the iteration before it, at most 100 passes.
    QW    Quast and Wolters (2022): the mean of the residuals of Hamilton's regression (four lags
          and a constant) over horizons of 4 to 12 quarters.

HP and Hamilton's filter are run beside them so that every ratio is on one sample: quarters
15 to T - 13 (the first quarter with a Quast-Wolters residual, and the last of the interior
sample of simsection.py). Statistics are those of simsection.score, and the error in the
last quarter.

Series: replication r of each design of simsection.py (same seeds) and of the seventeen
published designs of modelsection.py (same seeds; the model draws come from the cache of
modeltrend.py).

Usage (from letter/):  python -m qhp.morefilters [n_rep] [workers] [design prefix list]
Writes results/morefilters/raw_<design>.csv.gz and results/morefilters/summary.csv.
"""
from __future__ import annotations

import sys
import warnings
from functools import lru_cache
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

from . import modelsection, simsection
from .filters import hp_filter
from .hamilton import hamilton_filter
from .modeltrend import PUBLISHED, cached_draws
from .simsection import K, _single_thread, score

HERE = Path(__file__).resolve().parent.parent
OUT = HERE / "results" / "morefilters"
FILTERS = ("HP", "Hamilton", "BN", "bHP", "QW")
FIRST = 15


# ---------------------------------------------------------------- Kamber, Morley and Wong
def _bn_fit(x, p, delta, s2):
    """Restricted AR(p) of demeaned growth x with signal-to-noise ratio delta.
    Returns (phi, cycle, residual variance)."""
    n = x.size
    rho = 1.0 - 1.0 / np.sqrt(delta)
    xp = np.concatenate([np.zeros(p), x])                 # lags before the sample at the mean
    lag = lambda j: xp[p - j: p - j + n]                  # x_{t-j}
    Z = np.column_stack([lag(j) - lag(j + 1) for j in range(1, p)])
    w = x - rho * lag(1)
    prec = np.arange(1, p) ** 2 / 0.5
    star = np.linalg.solve(Z.T @ Z + s2 * np.diag(prec), Z.T @ w)
    phi = np.empty(p)
    phi[0] = rho + star[0]
    phi[1:p - 1] = star[1:] - star[:-1]
    phi[p - 1] = -star[-1]
    F = np.zeros((p, p))
    F[0] = phi
    F[1:, :-1] = np.eye(p - 1)
    wts = -(F @ np.linalg.inv(np.eye(p) - F))[0]
    X = np.column_stack([lag(j) for j in range(p)])       # x_t, ..., x_{t-p+1}
    cycle = X @ wts
    resid = w - Z @ star
    return phi, cycle, resid.var()


def bn_filter(y, p: int = 12, delta: float | None = None, step: float = 0.01, delta_max: float = 4.0):
    """Returns (cycle, delta). The cycle has length T with NaN in the first place."""
    y = np.asarray(y, dtype=float).ravel()
    x = np.diff(y)
    x = x - x.mean()
    n = x.size
    xp = np.concatenate([np.zeros(p), x])
    L = np.column_stack([xp[p - j: p - j + n] for j in range(1, p + 1)])
    b = np.linalg.lstsq(L, x, rcond=None)[0]
    s2 = ((x - L @ b) ** 2).sum() / (n - p)
    if delta is None:
        best, d = None, step
        while d <= delta_max + 1e-12:
            _, c, v = _bn_fit(x, p, d, s2)
            a = c.var() / v
            if best is not None and a < best[0]:
                break
            best = (a, d, c)
            d += step
        _, delta, c = best
    else:
        _, c, _ = _bn_fit(x, p, delta, s2)
    return np.concatenate([[np.nan], c]), float(delta)


# ---------------------------------------------------------------- Phillips and Shi
@lru_cache(maxsize=8)
def _bhp_setup(n, lam, max_iter):
    D = np.zeros((n - 2, n))
    for i in range(n - 2):
        D[i, i:i + 3] = (1.0, -2.0, 1.0)
    S = np.linalg.inv(np.eye(n) + lam * D.T @ D)
    mu = np.clip(np.linalg.eigvalsh(np.eye(n) - S), 0.0, 1.0)
    tr_B = np.array([n - (mu ** r).sum() for r in range(1, max_iter + 1)])
    return np.eye(n) - S, tr_B, n - np.trace(S)


def boosted_hp(y, lam: float = 1600.0, max_iter: int = 100):
    """Returns (cycle, m): the boosted HP cycle and the number of passes kept."""
    y = np.asarray(y, dtype=float).ravel()
    n = y.size
    IS, tr_B, tr_IS = _bhp_setup(n, lam, max_iter)
    c = IS @ y
    v1 = c.var()
    cycles, ic = [c], [1.0 + np.log(n) / tr_IS * tr_B[0]]
    for r in range(2, max_iter + 1):
        c = IS @ c
        cycles.append(c)
        ic.append(c.var() / v1 + np.log(n) / tr_IS * tr_B[r - 1])
        if ic[-2] < ic[-1]:
            break
    m = len(cycles) - 1                                    # the pass before the last one computed
    return cycles[m - 1], m


# ---------------------------------------------------------------- Quast and Wolters
def quast_wolters(y, horizons=range(4, 13), p: int = 4):
    """Cycle of length T, NaN before quarter 15."""
    return np.mean([hamilton_filter(y, h, p)[1] for h in horizons], axis=0)


def apply(y):
    bn, delta = bn_filter(y)
    bhp, m = boosted_hp(y)
    est = {"HP": hp_filter(y, 1600.0)[1], "Hamilton": hamilton_filter(y, 8, 4)[1], "BN": bn, "bHP": bhp,
           "QW": quast_wolters(y)}
    return est, dict(BN=delta, bHP=float(m))


def designs():
    d = [dict(x, source="sim") for x in simsection.designs()]
    d += [dict(x, source="model") for x in modelsection.designs() if x["model"] in PUBLISHED + ("kn",)]
    return d


def one(args):
    did, source, rep, payload = args
    warnings.filterwarnings("ignore")
    if source == "sim":
        y, _, c = payload
        truth = dict(trend=c)
    else:
        _, natural, gap, _ = payload
        y = payload[0] + natural + gap
        truth = dict(trend=natural + gap, gap=gap)
    s = slice(FIRST, y.size - K)
    est, par = apply(y)
    return [dict(design=did, rep=rep, target=target, filter=name, **score(est[name], c, s), param=par.get(name, np.nan))
            for target, c in truth.items() for name in FILTERS]


def _series(design, n_rep, workers):
    if design["source"] == "sim":
        return [simsection.draw(design, r) for r in range(n_rep)]
    if design["model"] == "kn":
        out = []
        for r in range(n_rep):
            s = modelsection.draw(design, r)
            out.append(np.stack([s["trend"], s["natural"], s["gap"], s["at_bound"].astype(float)]))
        return out
    return list(cached_draws(design, n_rep, workers))


def run(n_rep: int = 500, workers: int = 4, only=None):
    OUT.mkdir(parents=True, exist_ok=True)
    for d in designs():
        if only and not any(d["id"].startswith(o) for o in only):
            continue
        f = OUT / f"raw_{d['id']}.csv.gz"
        nt = 1 if d["source"] == "sim" else 2
        if f.exists() and len(pd.read_csv(f)) == n_rep * len(FILTERS) * nt:
            continue
        ser = _series(d, n_rep, workers)
        with Pool(workers, initializer=_single_thread) as p:
            out = p.map(one, [(d["id"], d["source"], r, ser[r]) for r in range(n_rep)], chunksize=10)
        pd.DataFrame([r for x in out for r in x]).to_csv(f, index=False, float_format="%.6f")
        print(d["id"], "done", flush=True)


def summarise():
    rows = []
    for d in designs():
        f = OUT / f"raw_{d['id']}.csv.gz"
        if not f.exists():
            continue
        df = pd.read_csv(f)
        for target, gt in df.groupby("target", sort=False):
            hp = gt[gt["filter"] == "HP"]
            for name, g in gt.groupby("filter", sort=False):
                rows.append(dict(design=d["id"], source=d["source"], target=target, filter=name, n=len(g),
                                 mean_true=g["mean_true"].mean(), mean_est=g["mean_est"].mean(),
                                 mean_err=g["mean_err"].mean(), rmse=g["rmse"].mean(),
                                 rmse_centred=g["sd_err"].mean(),
                                 rel_rmse=g["rmse"].mean() / hp["rmse"].mean(),
                                 rel_centred=g["sd_err"].mean() / hp["sd_err"].mean(),
                                 corr=g["corr"].mean(), sd_ratio=(g["sd_est"] / g["sd_true"]).mean(),
                                 skew_est=g["skew_est"].mean(), skew_true=g["skew_true"].mean(),
                                 pos_est=g["pos_est"].mean(), pos_true=g["pos_true"].mean(),
                                 end_rmse=np.sqrt((g["end_err"] ** 2).mean()), end_bias=g["end_err"].mean(),
                                 rel_end=np.sqrt((g["end_err"] ** 2).mean()) / np.sqrt((hp["end_err"] ** 2).mean()),
                                 param=g["param"].mean()))
    s = pd.DataFrame(rows)
    s.to_csv(OUT / "summary.csv", index=False, float_format="%.4f")
    return s


def us_check():
    """delta chosen on US real GDP, against the 0.24 of Kamber, Morley and Wong (1947Q1 to 2016Q2;
    our file starts in 1949Q1 and is a later vintage), and the number of passes of the boosted filter."""
    from .us import load
    d = load()
    rows = []
    for end in ("2016-06-30", "2019-12-31", "2024-12-31"):
        y = d.loc[:end, "y"].to_numpy()
        c, delta = bn_filter(y)
        b, m = boosted_hp(y)
        rows.append(dict(sample_end=end, bn_delta=delta, bn_sd=np.nanstd(c), bn_mean=np.nanmean(c),
                         bhp_passes=m, bhp_sd=b.std(), hp_sd=hp_filter(y)[1].std(),
                         qw_sd=np.nanstd(quast_wolters(y))))
    out = pd.DataFrame(rows)
    OUT.mkdir(parents=True, exist_ok=True)
    out.to_csv(OUT / "us_check.csv", index=False, float_format="%.4f")
    return out


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 500
    w = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    only = sys.argv[3].split(",") if len(sys.argv) > 3 else None
    run(n, w, only)
    summarise()
    us_check()
