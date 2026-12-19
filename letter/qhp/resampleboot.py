"""Our bootstrap with resampled residuals beside the wild one, with a bootstrap for every series.

The appendix compared the two versions by a faster method, with one critical value for a design. That method
does not condition on the large residuals of a series, and with fat-tailed shocks it gave the opposite of what
a test with a bootstrap for every series gives. This module runs both versions as a user would, on the first
series of six designs of qhp.fullboot at 304 quarters, for the three statistics of the Hodrick-Prescott cycle
(the fit difference is left out: its rates with the wild bootstrap are in full_summary.csv, and it takes
nearly all of the time).

It also redoes the check on independent draws of qhp.tailcheck with a bootstrap for every sample.

Writes results/asymtest/resample_check.csv (rates) and results/asymtest/resample/ (one file for a design).

    python -m qhp.resampleboot [series] [B] [workers]
"""
from __future__ import annotations

import sys
import warnings
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import skew

from . import asymtest as A
from . import fullboot as F
from .filters import hp_filter

OUT = Path(__file__).resolve().parent.parent / "results" / "asymtest"
DESIGNS = ("kappa_k000", "fat_tails_k000", "vol_garch_k000", "vol_break_k000", "outlier_k000", "kappa_k100")
T = 304
DRAWS = {"normal": lambda rng, n: rng.normal(size=n), "t4": lambda rng, n: rng.standard_t(4, size=n)}


def three(y):
    c = hp_filter(y, 1600.0)[1]
    return dict(triples_hp=A.triples(c), skew_hp=skew(c), medgap_hp=(c.mean() - np.median(c)) / c.std())


def _p(v, x):
    """Two-sided p-value centred on the bootstrap mean, and the lower-tail one, as in qhp.fullboot."""
    return ((1 + (np.abs(x - x.mean()) >= abs(v - x.mean())).sum()) / (x.size + 1), (1 + (x <= v).sum()) / (x.size + 1))


def _one(args):
    design, rep, B = args
    warnings.filterwarnings("ignore")
    y = F.series(design, rep)[0][-T:]
    a = three(y)
    fit = A.sieve_fit(y)
    rows = []
    for j, (name, draw) in enumerate((("resampled", A.sieve_null), ("wild", A.sieve_null_wild))):
        rng = np.random.default_rng([A.SEED, 13, F.DESIGNS.index(design), rep, j])
        b = pd.DataFrame([three(draw(y, rng, fit)) for _ in range(B)])
        for k, v in a.items():
            p2, pl = _p(v, b[k].to_numpy())
            rows.append(dict(design=design, rep=rep, T=T, bootstrap=name, stat=k, value=v, p_two=p2, p_low=pl))
    return rows


def iid(dist, N=4000, n=291, B=399, seed=A.SEED):
    """Skewness test on N independent samples of size n, with B artificial samples for each: share rejected at
    5 percent, two-sided, with values resampled and given a random sign, and with values kept in place and
    given a random sign. The p-value is the share of artificial samples with a skewness at least as large in
    absolute value."""
    rng = np.random.default_rng([seed, 22, list(DRAWS).index(dist)])
    pr, pw = np.empty(N), np.empty(N)
    for i in range(N):
        x = DRAWS[dist](rng, n)
        x = x - x.mean()
        a = abs(skew(x))
        sr = skew(x[rng.integers(n, size=(B, n))] * rng.choice([-1.0, 1.0], size=(B, n)), axis=1)
        sw = skew(x[None, :] * rng.choice([-1.0, 1.0], size=(B, n)), axis=1)
        pr[i] = (1 + (np.abs(sr) >= a).sum()) / (B + 1)
        pw[i] = (1 + (np.abs(sw) >= a).sum()) / (B + 1)
    return float((pr <= 0.05).mean()), float((pw <= 0.05).mean())


def summarise(N=4000):
    rows = []
    for f in sorted((OUT / "resample").glob("resample_*.csv.gz")):
        x = pd.read_csv(f)
        for (d, bs, st), g in x.groupby(["design", "bootstrap", "stat"], sort=False):
            r, rl = float((g["p_two"] <= 0.05).mean()), float((g["p_low"] <= 0.05).mean())
            rows.append(dict(check="series", design=d, bootstrap=bs, stat=st, n=len(g), reject_two_05=r,
                             se_two_05=float(np.sqrt(r * (1 - r) / len(g))), reject_low_05=rl))
    for dist in DRAWS:
        r, w = iid(dist, N)
        for name, v in (("resampled", r), ("wild", w)):
            rows.append(dict(check="independent draws", design=dist, bootstrap=name, stat="skew", n=N, reject_two_05=v,
                             se_two_05=float(np.sqrt(v * (1 - v) / N)), reject_low_05=np.nan))
    out = pd.DataFrame(rows)
    out.to_csv(OUT / "resample_check.csv", index=False, float_format="%.5f")
    return out


def run(n=500, B=399, workers=6):
    (OUT / "resample").mkdir(parents=True, exist_ok=True)
    for design in DESIGNS:
        f = OUT / "resample" / f"resample_{design}_B{B}.csv.gz"
        if f.exists():
            continue
        with Pool(workers, initializer=A._single_thread) as p:
            out = p.map(_one, [(design, r, B) for r in range(n)], chunksize=1)
        pd.DataFrame([r for x in out for r in x]).to_csv(f, index=False, float_format="%.6f")
        print(design, "done", flush=True)
    print(summarise().to_string())


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "summary":
        print(summarise().to_string())
    else:
        a = [int(v) for v in sys.argv[1:]]
        run(*a)
