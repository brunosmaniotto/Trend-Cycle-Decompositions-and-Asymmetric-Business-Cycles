"""Two small checks for draft 16, each an answer to a sentence that draft 15 left open.

1. cycle_without_trend: in the wage-rigidity model with the paper's shocks the true cycle is close to
   symmetric and the Hodrick-Prescott cycle of the series is skewed. The filter is applied to the true cycle
   alone, without a trend, and the true cycle is split into the part that the filter keeps and the slow part
   that it gives to the trend.

2. wild_shrink: how often the autoregression of the wild bootstrap (asymtest.sieve_fit) has a root of modulus
   0.999 or more, so that its coefficients are shrunk, and the order that the Akaike criterion chooses, by
   design and sample length, on the series of the runs of fullboot.

    python -m qhp.draft16 cycle
    python -m qhp.draft16 shrink [workers]
"""
from __future__ import annotations

import sys
import warnings
from multiprocessing import Pool

import numpy as np
import pandas as pd
from scipy.stats import skew

from . import asymtest as A
from . import fullboot as F
from .filters import hp_filter

CYCLE = ("af_base", "af_av")


def cycle_without_trend():
    full = pd.read_csv(A.OUT / "full_summary.csv").set_index(["design", "stat", "T"])
    rows = []
    for d in CYCLE:
        n = int(full.loc[(d, "l1l2", 304), "n"])
        out = []
        for r in range(n):
            y, c = F.series(d, r)
            h = hp_filter(c, 1600.0)[1]          # what the filter keeps of the true cycle alone
            out.append((skew(c), skew(hp_filter(y, 1600.0)[1]), skew(h), skew(c - h), h.var() / c.var()))
        m = np.mean(out, axis=0)
        rows.append(dict(design=d, n=n, skew_true=m[0], skew_hp_series=m[1], skew_hp_cycle=m[2], skew_slow=m[3], var_share_hp=m[4]))
    res = pd.DataFrame(rows)
    res.to_csv(A.OUT / "cycle_without_trend.csv", index=False, float_format="%.4f")
    return res


def _fit(y, hmax=12):
    """The fit of asymtest.sieve_fit, returning the order chosen and whether a root is at 0.999 or more."""
    z = np.diff(y)
    z = z - z.mean()
    n = z.size
    X = np.column_stack([z[hmax - k - 1:n - k - 1] for k in range(hmax)])
    t = z[hmax:]
    best = None
    for h in range(1, hmax + 1):
        b = np.linalg.lstsq(X[:, :h], t, rcond=None)[0]
        e = t - X[:, :h] @ b
        aic = t.size * np.log(e.var()) + 2 * h
        if best is None or aic < best[0]:
            best = (aic, b)
    b = best[1]
    return b.size, float(np.abs(np.roots(np.concatenate([[1.0], -b]))).max())


def _one(args):
    design, rep = args
    warnings.filterwarnings("ignore")
    y, _ = F.series(design, rep)
    rows = []
    for L in F.LENGTHS:
        if L > y.size:
            continue
        order, root = _fit(y[-L:])
        rows.append(dict(design=design, rep=rep, T=L, order=order, root=root))
    return rows


def wild_shrink(workers=6):
    full = pd.read_csv(A.OUT / "full_summary.csv")
    n = full[full["stat"] == "l1l2"].groupby("design")["n"].max()
    jobs = [(d, r) for d in F.DESIGNS for r in range(int(n[d]))]
    with Pool(workers, initializer=A._single_thread) as p:
        out = p.map(_one, jobs, chunksize=5)
    df = pd.DataFrame([r for x in out for r in x])
    g = df.groupby(["design", "T"], sort=False)
    res = pd.DataFrame(dict(n=g.size(), shrunk=g["root"].apply(lambda x: float((x >= 0.999).mean())),
                            root_mean=g["root"].mean(), root_q90=g["root"].quantile(0.9), order_mean=g["order"].mean(),
                            order_12=g["order"].apply(lambda x: float((x == 12).mean())))).reset_index()
    res.to_csv(A.OUT / "wild_shrink.csv", index=False, float_format="%.4f")
    return res


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "cycle"
    if what == "cycle":
        print(cycle_without_trend().to_string())
    else:
        print(wild_shrink(int(sys.argv[2]) if len(sys.argv) > 2 else 6).to_string())
