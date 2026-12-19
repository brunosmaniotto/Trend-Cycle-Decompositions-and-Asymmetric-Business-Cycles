"""Why does the bootstrap with resampled residuals reject too often when the shocks have fat tails?

Two checks behind one paragraph of the section on the diagnostic.

1. Independent draws, with no time series and no filter. The skewness of a sample of 291 draws (the
   number of residuals of the sieve in a series of 304 quarters) is tested against two symmetric nulls:
   values resampled with replacement and given a random sign, and values kept in place and given a random
   sign. Rejection rates at 5 percent, two-sided, by the method of asymtest.run (one artificial sample for
   each sample, critical values from the artificial samples).
2. The residuals of the sieve in the designs of asymtest.ROBUST: the autocorrelation of their squares at
   lags 1 to 4, which is what clusters of large residuals would show.

Writes results/asymtest/tail_check.csv.

Check 1 is superseded (19 December 2026). It scores every sample against one pair of critical values, and with
fat tails that gives the opposite of a bootstrap for every sample, which is what a user runs. The paper now
uses qhp.resampleboot.iid, and the keys tail: of check 1 are no longer in the text. Check 2 stands.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import skew

from . import asymtest as A

OUT = Path(__file__).resolve().parent.parent / "results" / "asymtest"
DRAWS = {"normal": lambda rng, n: rng.normal(size=n), "t4": lambda rng, n: rng.standard_t(4, size=n),
         "t6": lambda rng, n: rng.standard_t(6, size=n)}


def iid_size(dist, N=20000, n=291, level=0.05, seed=A.SEED):
    """Rejection rates of the skewness test on N independent samples of size n: (resampled, signs in place)."""
    rng = np.random.default_rng([seed, 21, list(DRAWS).index(dist)])
    a, b1, b2 = np.empty(N), np.empty(N), np.empty(N)
    for i in range(N):
        x = DRAWS[dist](rng, n)
        x = x - x.mean()
        a[i] = skew(x)
        b1[i] = skew(x[rng.integers(n, size=n)] * rng.choice([-1.0, 1.0], size=n))
        b2[i] = skew(x * rng.choice([-1.0, 1.0], size=n))
    out = []
    for b in (b1, b2):
        lo, hi = np.quantile(b, [level / 2, 1 - level / 2])
        out.append(float(((a < lo) | (a > hi)).mean()))
    return tuple(out)


def squared_acf(design, n=500, lags=(1, 2, 3, 4)):
    """Mean over n series of the autocorrelations of the squared residuals of the sieve, with standard errors."""
    ac = np.empty((n, len(lags)))
    for rep in range(n):
        e = A.sieve_fit(A.robust_series(design, rep)[0])[2]
        q = e ** 2 - (e ** 2).mean()
        ac[rep] = [np.corrcoef(q[k:], q[:-k])[0, 1] for k in lags]
    return ac.mean(0), ac.std(0, ddof=1) / np.sqrt(n)


def run(N=20000, n_series=500):
    rows = []
    for dist in DRAWS:
        r, w = iid_size(dist, N)
        for null, v in (("resampled", r), ("in place", w)):
            rows.append(dict(check="independent draws", design=dist, item=null, value=v, se=float(np.sqrt(v * (1 - v) / N)), n=N))
    for design in ("plain_k000", "fat_tails_k000", "vol_garch_k000"):
        m, s = squared_acf(design, n_series)
        for k, (a, b) in enumerate(zip(m, s), start=1):
            rows.append(dict(check="squared residuals", design=design, item=f"lag {k}", value=float(a), se=float(b), n=n_series))
    out = pd.DataFrame(rows)
    out.to_csv(OUT / "tail_check.csv", index=False, float_format="%.5f")
    return out


if __name__ == "__main__":
    print(run().to_string(index=False))
