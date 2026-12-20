"""The repairs of modelrepairs.py on U.S. real GDP: the same estimates, built by the same function, for
the sample that ends in 2019Q4 and for the one that ends in 2024Q4, next to the four filters.

There is no true cycle here. Each estimated cycle is described (mean, standard deviation, skewness, share
of quarters above zero, lowest value, mean in NBER recession quarters) and compared with the CBO gap,
which is a production-function estimate and not the truth: correlation, RMSE, and RMSE after the mean
difference is taken out. Statistics are on the interior sample (12 quarters dropped at each end, as in
the simulations).

Run from letter/:  python -m qhp.usrepairs
Writes results/us/us_repairs.csv (statistics and the rules' choices) and us_repairs_gaps.csv (the series).
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import skew

from .modelrepairs import estimates
from .simsection import FILTERS, K, apply_filters
from .us import HERE, load

OUT = HERE / "results" / "us"
SAMPLES = (("2019Q4", "2019-12-31"), ("2024Q4", "2024-12-31"))


def describe(e, cbo, rec):
    err = e - cbo
    return dict(mean=e.mean(), sd=e.std(), skew=skew(e), positive=(e > 0).mean(), min=e.min(), max=e.max(),
                mean_in_recessions=e[rec].mean(), mean_in_expansions=e[~rec].mean(),
                corr_cbo=np.corrcoef(e, cbo)[0, 1], rmse_cbo=np.sqrt((err ** 2).mean()), rmse_cbo_demeaned=err.std())


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    d = load()
    rows, series = [], []
    for label, end in SAMPLES:
        w = d.loc[:end]
        y = w["y"].to_numpy()
        est, info, _ = estimates(y)
        four, _ = apply_filters(y)
        est = {**{k: four[k] for k in FILTERS if k != "HP"}, **est}
        s = slice(K, y.size - K)
        cbo, rec = w["cbo_gap"].to_numpy()[s], w["usrec"].to_numpy()[s] == 1
        chosen = {f"qHP{int(100 * info[k]):02d}": k for k in ("tau_mode_full", "tau_mode_upper", "tau_fit_full", "tau_fit_upper")}
        rows.append(dict(sample=label, gap="CBO", **describe(cbo, cbo, rec)))
        for name, e in est.items():
            if name.startswith(("likelihood rule", "mode rule")):
                continue
            rows.append(dict(sample=label, gap=name, **describe(e[s], cbo, rec)))
        for k in ("tau_fit_upper", "tau_fit_full", "tau_mode_upper", "tau_mode_full"):
            rows.append(dict(sample=label, gap=k.replace("tau_fit", "likelihood rule").replace("tau_mode", "mode rule").replace("_", ", "),
                             chosen_quantile=info[k], **describe(est[f"qHP{int(100 * info[k]):02d}"][s], cbo, rec)))
        g = pd.DataFrame({k: v for k, v in est.items() if not k.startswith(("likelihood", "mode"))}, index=w.index)
        g.insert(0, "sample", label)
        g.insert(1, "cbo_gap", w["cbo_gap"])
        g.insert(2, "usrec", w["usrec"])
        series.append(g)
    t = pd.DataFrame(rows)
    t.to_csv(OUT / "us_repairs.csv", index=False, float_format="%.4f")
    pd.concat(series).to_csv(OUT / "us_repairs_gaps.csv", float_format="%.5f")
    return t


if __name__ == "__main__":
    pd.set_option("display.width", 250); pd.set_option("display.max_rows", 200); pd.set_option("display.max_columns", 30)
    print(main().round(3).to_string())
