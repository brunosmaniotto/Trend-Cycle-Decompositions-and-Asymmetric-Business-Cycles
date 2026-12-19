"""Two checks on the tests of symmetry for US real GDP.

1. Where the fit difference comes from. The statistic is the mean of the cycle with an absolute fit over the
   standard deviation of the Hodrick-Prescott cycle, over the whole sample. This file splits the sum of that
   cycle between the first 12 quarters, the first 40, the last 12 and the rest, and gives the statistic on the
   interior alone (12 quarters left out at each end, both cycles).
2. The existing test on the same series: the sieve bootstrap of the Hodrick-Prescott cycle itself
   (qhp.cycleboot, after Psaradakis and Vavra 2019), with 999 bootstrap series.

    python -m qhp.usparts          writes results/asymtest/us_fit_difference_parts.csv and us_cycle_bootstrap.csv
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from . import asymtest as A
from . import cycleboot as C
from . import us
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
    return pd.DataFrame(parts), pd.DataFrame(boot)


if __name__ == "__main__":
    a, b = main()
    print(a.T.to_string())
    print(b.to_string())
