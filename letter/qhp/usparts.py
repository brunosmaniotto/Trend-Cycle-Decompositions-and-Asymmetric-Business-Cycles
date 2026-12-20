"""Two checks on the tests of symmetry for US real GDP.

1. Where the fit difference comes from. The statistic is the mean of the cycle with an absolute fit over the
   standard deviation of the Hodrick-Prescott cycle, over the whole sample. This file splits the sum of that
   cycle between the first 12 quarters, the first 40, the last 12 and the rest, and gives the statistic on the
   interior alone (12 quarters left out at each end, both cycles).
2. The existing test on the same series: the sieve bootstrap of the Hodrick-Prescott cycle itself
   (qhp.cycleboot, after Psaradakis and Vavra 2019), with 999 bootstrap series.

3. The same bootstrap of the cycle on the unemployment rate and industrial production, on the samples of
   qhp.usother, and on the unemployment rate with a smoothing parameter of 100,000 and in logs (to 2019Q4).

    python -m qhp.usparts          writes results/asymtest/us_fit_difference_parts.csv, us_cycle_bootstrap.csv
                                   and us_other_cycle_bootstrap.csv
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from . import asymtest as A
from . import cycleboot as C
from . import us
from . import usother
from .filters import hp_filter, match_roughness

ENDS = {"2019Q4": "2019-12-31", "2024Q4": "2024-12-31"}


def main(B=999):
    g = us.load()
    parts, boot = [], []
    for tag, end in ENDS.items():
        y = g.loc[:end, "y"].to_numpy()
        c = hp_filter(y, 1600.0)[1]
        m = match_roughness(y, 0.5)[2]
        n = y.size
        parts.append(dict(sample=tag, n=n, fit_difference=m.mean() / c.std(), mean_abs_cycle=m.mean(),
                          share_first12=m[:12].sum() / m.sum(), share_first40=m[:40].sum() / m.sum(),
                          share_last12=m[-12:].sum() / m.sum(), mean_first12=m[:12].mean(),
                          mean_interior=m[12:-12].mean(), fit_difference_interior=m[12:-12].mean() / c[12:-12].std()))
        res, h, shrunk = C.pvalues(c, B, np.random.default_rng([A.SEED, 13, n]))
        for k, (v, p2, pl) in res.items():
            boot.append(dict(sample=tag, n=n, stat=k, value=v, p_two_sided=p2, p_deep_slumps=pl, order=h, shrunk=int(shrunk), B=B))
    pd.DataFrame(parts).to_csv(A.OUT / "us_fit_difference_parts.csv", index=False, float_format="%.4f")
    pd.DataFrame(boot).to_csv(A.OUT / "us_cycle_bootstrap.csv", index=False, float_format="%.4f")
    other = []
    d = usother.load()
    cases = [(name, start, end, "level_1600") for name, start in usother.SERIES for end in usother.ENDS]
    cases += [("unrate", "1948Q1", "2019Q4", "level_100000"), ("unrate", "1948Q1", "2019Q4", "log_1600")]
    for i, (name, start, end, variant) in enumerate(cases):
        y = d.loc[start:end, name].to_numpy()
        if variant == "log_1600":
            y = -100 * np.log(-y)             # usother.load gives the rate with its sign changed
        c = hp_filter(y, 1e5 if variant == "level_100000" else 1600.0)[1]
        res, h, shrunk = C.pvalues(c, B, np.random.default_rng([A.SEED, 14, i]))
        for k, (v, p2, pl) in res.items():
            other.append(dict(series=name, start=start, end=end, variant=variant, n=y.size, stat=k, value=v, p_two_sided=p2,
                              p_deep_slumps=pl, order=h, shrunk=int(shrunk), B=B))
    pd.DataFrame(other).to_csv(A.OUT / "us_other_cycle_bootstrap.csv", index=False, float_format="%.4f")
    return pd.DataFrame(parts), pd.DataFrame(boot), pd.DataFrame(other)


if __name__ == "__main__":
    a, b, o = main()
    print(a.T.to_string())
    print(b.to_string())
    print(o.to_string())
