"""The diagnostic when the asymmetry is in the permanent component and not in the cycle.

A rejection of symmetry is read in the paper as evidence on the cycle. The alternative reading is that of
Hamilton (1989): recessions are shifts of the trend, the permanent component is asymmetric, and the
transitory component is symmetric. Kim and Nelson (1999) set the two readings against each other. This run
asks which of them the diagnostic responds to.

Designs (304 quarters; the cycle is that of qhp/dgp.py with its calibration):

    ms_k000     trend growth follows a two-state Markov chain, 1.16 percent a quarter in expansions and
                -0.36 in recessions, with probabilities 0.90 and 0.75 of staying in each (the estimates of
                Hamilton 1989 for US GNP, rounded); the cycle is the symmetric autoregression (kappa = 0)
    skew_k000   random walk with drift whose shock is, with probability 0.05, drawn from a normal centred
                three standard deviations below zero (a rare permanent loss), rescaled to the mean and the
                standard deviation of the random-walk trend of the calibrated process; kappa = 0
    ms_k100, skew_k100   the same trends with the fully asymmetric cycle (kappa = 1)
    outlier_k000         the trend of the calibrated process (second differences are normal draws) and the
                symmetric cycle, with output 8 percent lower in one quarter, drawn uniformly among the quarters
                at least 40 from either end (a fall of the size of 2020Q2 that is gone a quarter later)

With kappa = 0 the process behind the cycle is symmetric and a rejection is a false alarm. With kappa = 1 the
rejection rate is power. Both versions of the bootstrap of asymtest.py, one bootstrap series for each simulated series.

    python -m qhp.permanent [n] [workers]       (from letter/; OMP_NUM_THREADS=1)

Writes results/asymtest/permanent_raw.csv.gz and permanent_summary.csv.
"""
from __future__ import annotations

import sys
import warnings
from multiprocessing import Pool

import numpy as np
import pandas as pd
from scipy.signal import lfilter
from scipy.stats import skew

from .asymtest import OUT, SEED, _single_thread, sieve_fit, sieve_null, sieve_null_wild, statistics
from .dgp import Calibration

DESIGNS = ("ms_k000", "skew_k000", "ms_k100", "skew_k100", "outlier_k000")
# an asymmetric cycle and one outlying quarter in the same series: not in the run of this module, used by qhp.fullboot
WITH_OUTLIER = ("outlier_k050", "outlier_k100")
STREAM = dict(ms=0, skew=1, outlier=2)
KEEP = ("l1l2", "triples_hp", "skew_hp", "medgap_hp")
MS = dict(expansion=1.16, recession=-0.36, stay_expansion=0.90, stay_recession=0.75)
RARE = dict(prob=0.05, shift=-3.0)
OUTLIER = dict(size=-8.0, margin=40)


def series(design, rep, T=304, cal=Calibration()):
    """Returns (y, cycle, trend)."""
    kind, kappa = design.rsplit("_k", 1)[0], int(design[-3:]) / 100
    rng = np.random.default_rng([SEED, 8, STREAM[kind], rep])      # one set of draws for both kappa
    z = lfilter([1.0], [1.0, -cal.rho], rng.normal(0.0, cal.sigma_eps, T + 200))[200:]
    c = np.where(z > 0.0, (1.0 - kappa) * z, z)
    if kind == "ms":
        u = rng.random(T + 50)
        s, g = 0, np.empty(T + 50)
        for t in range(T + 50):
            s = (1 if u[t] < MS["stay_recession"] else 0) if s == 1 else (0 if u[t] < MS["stay_expansion"] else 1)
            g[t] = MS["recession"] if s == 1 else MS["expansion"]
        tr = np.cumsum(g[50:])
    elif kind == "skew":
        hit = rng.random(T) < RARE["prob"]
        e = np.where(hit, rng.normal(RARE["shift"], 1.0, T), rng.normal(0.0, 1.0, T))
        m = RARE["prob"] * RARE["shift"]
        v = 1.0 + RARE["prob"] * (1.0 - RARE["prob"]) * RARE["shift"] ** 2
        tr = np.cumsum(cal.g0 + cal.sigma_eta * (e - m) / np.sqrt(v))
    elif kind == "outlier":
        tr = np.cumsum(cal.g0 + np.cumsum(cal.sigma_zeta * rng.normal(size=T)))
        c = c.copy()
        c[rng.integers(OUTLIER["margin"], T - OUTLIER["margin"])] += OUTLIER["size"]
    else:
        raise ValueError(design)
    return tr + c, c, tr


def _one(args):
    design, rep = args
    warnings.filterwarnings("ignore")
    y, c, tr = series(design, rep)
    rng = np.random.default_rng([SEED, 9, rep])
    fit = sieve_fit(y)
    a, b, w = statistics(y), statistics(sieve_null(y, rng, fit)), statistics(sieve_null_wild(y, rng, fit))
    rows = [dict(design=design, rep=rep, stat=k, actual=a[k], boot=b[k], wild=w[k]) for k in KEEP]
    for k, v in (("true_skew", skew(c)), ("skew_trend_growth", skew(np.diff(tr)))):
        rows.append(dict(design=design, rep=rep, stat=k, actual=v, boot=np.nan, wild=np.nan))
    return rows


def run(n=500, workers=4):
    with Pool(workers, initializer=_single_thread) as p:
        out = p.map(_one, [(d, r) for d in DESIGNS for r in range(n)], chunksize=5)
    OUT.mkdir(parents=True, exist_ok=True)
    pd.DataFrame([r for x in out for r in x]).to_csv(OUT / "permanent_raw.csv.gz", index=False, float_format="%.6f")
    return summary()


def summary(level=0.05):
    df = pd.read_csv(OUT / "permanent_raw.csv.gz")
    truth = df[df["stat"].isin(["true_skew", "skew_trend_growth"])].groupby(["design", "stat"])["actual"].mean()
    rows = []
    for (d, stat), x in df[df["stat"].isin(KEEP)].groupby(["design", "stat"], sort=False):
        a = x["actual"].dropna().to_numpy()
        row = dict(design=d, stat=stat, n=len(a), true_skew=truth[(d, "true_skew")],
                   skew_trend_growth=truth[(d, "skew_trend_growth")], mean_stat=a.mean(), sd_stat=a.std())
        for null in ("boot", "wild"):
            b = x[null].dropna().to_numpy()
            lo, hi, lo1 = np.quantile(b, [level / 2, 1 - level / 2, level])
            row.update({f"reject_{null}": ((a < lo) | (a > hi)).mean(), f"reject_low_{null}": (a < lo1).mean()})
        rows.append(row)
    s = pd.DataFrame(rows)
    s.to_csv(OUT / "permanent_summary.csv", index=False, float_format="%.4f")
    return s


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 500
    w = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    print(run(n, w).round(3).to_string())
