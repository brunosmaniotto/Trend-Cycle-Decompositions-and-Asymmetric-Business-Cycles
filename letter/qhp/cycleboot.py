"""The existing test beside ours: a sieve bootstrap of the filtered cycle itself.

Psaradakis and Sola (2003) and Psaradakis and Vavra (2019) test the symmetry of a stationary series with
an autoregressive sieve bootstrap whose residuals are drawn from their symmetrised empirical distribution.
Applied to detrended output, the series is the Hodrick-Prescott cycle and the bootstrap never filters. The
bootstrap of this paper (asymtest.sieve_null_wild, run by fullboot) fits the autoregression to the change of
the series, keeps each residual at its date with a random sign, and passes every artificial series through
the filter. This module runs the first on the series of the second, so that the two can be set side by side.

The procedure is that of Section 3 of Psaradakis and Vavra (2019), read in the accepted manuscript:

    1. X is the cycle, centred at its mean. An autoregression of order h is fitted by least squares, h chosen
       by Akaike's criterion log(s2_h) + 2 h / (n - h) over 1 <= h <= floor(10 log10 n).
    2. The residuals are centred. Bootstrap errors are drawn with replacement from the residuals and their
       negatives, with equal probability.
    3. A bootstrap series of n + 100 values is built by the recursion from zeros, and the first 100 are dropped.
    4. The statistic is computed on each of B bootstrap series, and the p-value is the share of them whose
       absolute value is at least that of the data.

The skewness coefficient, the triples statistic and the mean minus the median over the standard deviation
are their statistics S1, S20 and S3 up to a factor that depends on n only, so the tests are the same. One
thing is ours. Where the fitted
autoregression has a root of modulus 0.999 or more the coefficients are shrunk as in asymtest.sieve_fit; the
column `shrunk` of the raw files counts these cases.

The series, the lengths and the number of bootstrap draws are those of fullboot, with seeds of their own.

    python -m qhp.cycleboot [B] [workers] [block]      every design of fullboot, as many series as its summary has
    python -m qhp.cycleboot summary
"""
from __future__ import annotations

import sys
import warnings
from multiprocessing import Pool

import numpy as np
import pandas as pd
from scipy.signal import lfilter
from scipy.stats import skew

from . import asymtest as A
from . import fullboot as F
from .filters import hp_filter

OUT = A.OUT / "cycle"
KEEP = ("triples_hp", "skew_hp", "medgap_hp")


def three(c):
    return dict(triples_hp=A.triples(c), skew_hp=float(skew(c)), medgap_hp=float((c.mean() - np.median(c)) / c.std()))


def ar_fit(x):
    """Least-squares autoregression of the centred series, order by Akaike's criterion as in Psaradakis and
    Vavra (2019). Returns (coefficients, centred residuals, whether the coefficients were shrunk)."""
    z = x - x.mean()
    n = z.size
    best = None
    for h in range(1, int(np.floor(10 * np.log10(n))) + 1):
        X = np.column_stack([z[h - k - 1:n - k - 1] for k in range(h)])
        t = z[h:]
        b = np.linalg.lstsq(X, t, rcond=None)[0]
        e = t - X @ b
        aic = np.log((e ** 2).mean()) + 2.0 * h / (n - h)
        if best is None or aic < best[0]:
            best = (aic, b, e)
    _, b, e = best
    shrunk = False
    while np.abs(np.roots(np.concatenate([[1.0], -b]))).max() >= 0.999:
        b = b * 0.98 ** np.arange(1, b.size + 1)
        shrunk = True
    return b, e - e.mean(), shrunk


def draw(n, b, e, rng):
    eps = e[rng.integers(e.size, size=n + 100)] * rng.choice([-1.0, 1.0], size=n + 100)
    return lfilter([1.0], np.concatenate([[1.0], -b]), eps)[100:]


def pvalues(c, B, rng):
    """Statistics of the cycle c and their bootstrap p-values (two-sided as in the source, and lower tail)."""
    a = three(c)
    b, e, shrunk = ar_fit(c)
    s = pd.DataFrame([three(draw(c.size, b, e, rng)) for _ in range(B)])
    out = {}
    for k in KEEP:
        x = s[k].to_numpy()
        out[k] = (a[k], (1 + (np.abs(x) >= abs(a[k])).sum()) / (B + 1), (1 + (x <= a[k]).sum()) / (B + 1))
    return out, b.size, shrunk


def _one(args):
    design, rep, B = args
    warnings.filterwarnings("ignore")
    y, c0 = F.series(design, rep)
    rows = []
    for L in F.LENGTHS:
        if L > y.size:
            continue
        c = hp_filter(y[-L:], 1600.0)[1]
        rng = np.random.default_rng([A.SEED, 12, F.DESIGNS.index(design), rep, L])
        res, h, shrunk = pvalues(c, B, rng)
        for k, (v, p2, pl) in res.items():
            rows.append(dict(design=design, rep=rep, T=L, stat=k, value=v, p_two=p2, p_low=pl, order=h, shrunk=int(shrunk)))
    return rows


def targets():
    """Number of series of each design in the summary of fullboot."""
    s = pd.read_csv(A.OUT / "full_summary.csv")
    return s.groupby("design")["n"].max().to_dict()


def run(B=399, workers=6, block=125):
    OUT.mkdir(parents=True, exist_ok=True)
    n = targets()
    for design in F.DESIGNS:
        for start in range(0, n[design], block):
            f = OUT / f"cycle_{design}_B{B}_{start:04d}.csv.gz"
            if f.exists():
                continue
            jobs = [(design, r, B) for r in range(start, min(start + block, n[design]))]
            with Pool(workers, initializer=A._single_thread) as p:
                out = p.map(_one, jobs, chunksize=1)
            pd.DataFrame([r for x in out for r in x]).to_csv(f, index=False, float_format="%.6f")
            print(design, start, "done", flush=True)
    summarise(B)


def summarise(B=399):
    """Rejection rates by design, length and statistic, for the designs whose blocks are all there."""
    n = targets()
    rows = []
    for design in F.DESIGNS:
        files = sorted(OUT.glob(f"cycle_{design}_B{B}_*.csv.gz"))
        if not files:
            continue
        df = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
        if df["rep"].nunique() != n[design]:
            continue
        for (T, stat), g in df.groupby(["T", "stat"], sort=False):
            row = dict(design=design, T=T, stat=stat, n=len(g), B=B, mean_stat=g["value"].mean(),
                       mean_order=g["order"].mean(), shrunk=g["shrunk"].mean())
            for lv in F.LEVELS:
                tag = f"{int(round(100 * lv)):02d}"
                for side, col in (("two", "p_two"), ("low", "p_low")):
                    r = float((g[col] <= lv).mean())
                    row[f"reject_{side}_{tag}"] = r
                    row[f"se_{side}_{tag}"] = float(np.sqrt(r * (1 - r) / len(g)))
            rows.append(row)
    if not rows:
        return None
    res = pd.DataFrame(rows)
    res["design"] = pd.Categorical(res["design"], F.DESIGNS, ordered=True)
    res = res.sort_values(["design", "T", "stat"]).reset_index(drop=True)
    res.to_csv(A.OUT / "cycle_summary.csv", index=False, float_format="%.4f")
    return res


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[:1] == ["summary"]:
        s = summarise(int(a[1]) if len(a) > 1 else 399)
        print(s.pivot_table(index=["design", "T"], columns="stat", values="reject_two_05", observed=True).round(3).to_string())
    else:
        run(int(a[0]) if len(a) > 0 else 399, int(a[1]) if len(a) > 1 else 6, int(a[2]) if len(a) > 2 else 125)
