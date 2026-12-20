"""The gap without the search for a smoothing parameter.

The gap of the paper compares the Hodrick-Prescott trend with the trend with an absolute fit whose smoothing
parameter is found by a search, so that the two trends have the same roughness (filters.match_roughness).
That takes about a dozen quadratic programmes for one series. A fixed smoothing parameter is not an
alternative as it stands, because the absolute fit is not invariant to the scale of the series: if y is
multiplied by k the fit term is multiplied by k and the penalty by k squared.

This module tries a rule that needs one quadratic programme. With u the Hodrick-Prescott cycle, the squared
fit u^2 has slope 2|u| and the fit of this code at a quantile of 0.5, |u|/2, has slope 1/2. The two slopes
are equal on average when the absolute fit is multiplied by 4 mean|u|, which is the same as dividing the
smoothing parameter by it:

    lam_rule = 1600 / (4 mean|u|)                     ("slope")

A second rule equates the two fit terms on average instead of their slopes:

    lam_rule = 1600 * mean|u| / (2 mean u^2)          ("value")

For five designs and the first 300 series of each, the module computes the gap of the paper and the gap under
each rule, for the series and for one artificial series drawn from it with the residuals at their dates
(asymtest.sieve_null_wild). It reports how close the rules come to the search (the ratio of the smoothing
parameters, the correlation of the statistics across series) and the rejection rates of each version at
the 5 percent level, two-sided, with the critical values of the fast method.

    python -m qhp.gapvariants [series per design] [workers]

Output: results/asymtest/gap_variants.csv
"""
from __future__ import annotations

import sys
import warnings
from multiprocessing import Pool

import numpy as np
import pandas as pd

from . import asymtest as A
from .filters import FilterError, hp_filter, match_roughness, qhp_filter
from .fullboot import series

DESIGNS = ("kappa_k000", "kappa_k050", "kappa_k100", "dns_pi2", "hns_elb")
VERSIONS = ("search", "slope", "value")


def gaps(y):
    """The gap of the paper and the gap under the two rules, with the three smoothing parameters."""
    c = hp_filter(y, 1600.0)[1]
    sd, m1, m2 = c.std(ddof=0), np.abs(c).mean(), (c ** 2).mean()
    out = {}
    try:
        lam, _, cy = match_roughness(y, 0.5)
        out["search"], out["lam_search"] = cy.mean() / sd, lam
    except (FilterError, ValueError):
        out["search"] = out["lam_search"] = np.nan
    for name, lam in (("slope", 1600.0 / (4.0 * m1)), ("value", 1600.0 * m1 / (2.0 * m2))):
        try:
            out[name], out[f"lam_{name}"] = qhp_filter(y, lam, 0.5)[1].mean() / sd, lam
        except (FilterError, ValueError):
            out[name] = out[f"lam_{name}"] = np.nan
    return out


def _one(args):
    design, rep = args
    warnings.filterwarnings("ignore")
    y = series(design, rep)[0]
    rng = np.random.default_rng([A.SEED, 13, DESIGNS.index(design), rep])
    a, b = gaps(y), gaps(A.sieve_null_wild(y, rng, A.sieve_fit(y)))
    return dict(design=design, rep=rep, **{f"actual_{k}": v for k, v in a.items()}, **{f"null_{k}": v for k, v in b.items()})


def run(n=300, workers=2):
    jobs = [(d, r) for d in DESIGNS for r in range(n)]
    with Pool(workers, initializer=A._single_thread) as p:
        raw = pd.DataFrame(p.map(_one, jobs, chunksize=10))
    rows = []
    for design, g in raw.groupby("design", sort=False):
        g = g.dropna()
        for v in VERSIONS:
            x, a = g[f"null_{v}"].to_numpy(), g[f"actual_{v}"].to_numpy()
            rej = float((np.abs(a - x.mean()) > np.quantile(np.abs(x - x.mean()), 0.95)).mean())
            rows.append(dict(design=design, version=v, n=len(g), mean_actual=a.mean(), sd_null=x.std(),
                             reject=rej, reject_se=float(np.sqrt(rej * (1 - rej) / len(g))),
                             corr_actual=np.corrcoef(a, g["actual_search"])[0, 1],
                             corr_null=np.corrcoef(x, g["null_search"])[0, 1],
                             lam_ratio_median=(g[f"actual_lam_{v}"] / g["actual_lam_search"]).median(),
                             lam_ratio_min=(g[f"actual_lam_{v}"] / g["actual_lam_search"]).min(),
                             lam_ratio_max=(g[f"actual_lam_{v}"] / g["actual_lam_search"]).max()))
    res = pd.DataFrame(rows)
    res.to_csv(A.OUT / "gap_variants.csv", index=False, float_format="%.4f")
    return res


if __name__ == "__main__":
    a = sys.argv[1:]
    print(run(int(a[0]) if a else 300, int(a[1]) if len(a) > 1 else 2).to_string(index=False))
