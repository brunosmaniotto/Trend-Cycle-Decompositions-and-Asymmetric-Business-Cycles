"""Abbritti and Fahr (2013) at the printed parameters against their Tables 5 and 6 (working paper version),
and the output gap against the flexible-price, flexible-wage economy.

Usage (from letter/):  python scratch/abbritti_fahr_check.py [periods]
Writes scratch/abbritti_fahr_check.csv (moments) and prints the gap statistics.
"""
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import skew

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from qhp.abbritti_fahr import AV_SHOCKS, IY, AFParams, paths, solve  # noqa: E402
from qhp.filters import hp_filter  # noqa: E402

ROWS = ("wage inflation", "inflation", "real wage", "unemployment", "hours", "employment", "vacancies", "investment", "output")
PAPER = {  # sd, sd relative to output, correlation with output (Table 5); skewness of annual log changes (Table 6)
    "dnwr": dict(sd=[.82, .47, .93, 4.59, .83, .47, 10.67, 3.81, 1.26], rel=[.65, .38, .74, 3.76, .62, .37, 8.45, 3.02, 1.0],
                 corr=[.16, .39, -.11, -.83, .73, .83, .75, .69, 1.0], skew=[1.06, .48, .12, .54, -.06, -.56, -.59, -.08, -.36]),
    "sym": dict(sd=[.32, .47, .50, 3.94, .70, .39, 8.97, 3.60, 1.17], rel=[.27, .40, .43, 3.38, .60, .33, 7.70, 3.08, 1.0],
                corr=[.74, .49, .39, -.83, .68, .83, .74, .65, 1.0], skew=[np.nan] * 9),
}
BLOCK = 4000


def moments(p, T, seed=20261214):
    e = np.random.default_rng(seed).standard_normal((T + 200, 4))
    a = {k: v[200:] for k, v in paths(solve(p), e, p).items()}
    ser = [np.log(a["Om"]), np.log(a["Pi"]), np.log(a["w"]), np.log(a["u"] / 100), np.log(a["h"]), np.log(a["n"]),
           np.log(a["v"]), np.log(a["i"]), np.log(a["y"])]
    cyc = [np.concatenate([hp_filter(100 * s[b:b + BLOCK], 1600.0)[1] for b in range(0, T, BLOCK)]) for s in ser]
    sd = np.array([c.std() for c in cyc])
    corr = np.array([np.corrcoef(c, cyc[-1])[0, 1] for c in cyc])
    sk = [skew(np.convolve(s, np.ones(4), "valid")) if j < 2 else skew(s[4:] - s[:-4]) for j, s in enumerate(ser)]
    sk[6] = skew(ser[6])                      # vacancies in levels (their footnote 24)
    annual = [np.convolve(s, np.ones(4), "valid") for s in ser[:2]]
    return sd, sd / sd[-1], corr, np.array(sk), np.corrcoef(ser[0], ser[1])[0, 1], np.corrcoef(*annual)[0, 1]


def gap_statistics(p, T, seed=20261214):
    e = np.random.default_rng(seed).standard_normal((T + 200, 4))
    sol, flex = solve(p), solve(p.flexible())
    a, b = paths(sol, e, p), paths(flex, e, p)
    ly, lf = 100 * np.log(a["y"][200:]), 100 * np.log(b["y"][200:])
    gap, nat = ly - lf, lf - 100 * np.log(flex.ys[IY["y"]])
    return dict(gap_mean=gap.mean(), gap_sd=gap.std(), gap_skew=skew(gap), gap_autocorr=np.corrcoef(gap[1:], gap[:-1])[0, 1],
                share_positive=(gap > 0).mean(), natural_sd=nat.std(), deviation_mean=(gap + nat).mean(),
                deviation_sd=(gap + nat).std(), deviation_skew=skew(gap + nat), unemployment=a["u"][200:].mean(),
                unemployment_flexible=b["u"][200:].mean(), wage_growth_below_steady=(a["Om"][200:] < p.gamma).mean())


if __name__ == "__main__":
    T = int(sys.argv[1]) if len(sys.argv) > 1 else 100000
    out = []
    for name, p in (("dnwr", AFParams()), ("sym", AFParams(psi=0.0))):
        sd, rel, corr, sk, c_q, c_a = moments(p, T)
        for j, row in enumerate(ROWS):
            out.append(dict(model=name, variable=row, sd=sd[j], sd_paper=PAPER[name]["sd"][j], rel=rel[j], rel_paper=PAPER[name]["rel"][j],
                            corr=corr[j], corr_paper=PAPER[name]["corr"][j], skew=sk[j], skew_paper=PAPER[name]["skew"][j]))
        print(f"{name}: correlation of wage and price inflation {c_q:.2f} quarterly, {c_a:.2f} annual (paper: 0.40 with DNWR)")
    df = pd.DataFrame(out)
    df.to_csv(Path(__file__).with_name("abbritti_fahr_check.csv"), index=False, float_format="%.3f")
    print(df.to_string(index=False, float_format=lambda v: f"{v:.2f}"))
    for name, p in (("published shocks", AFParams()), ("symmetric cost", AFParams(psi=0.0)),
                    ("no monetary shock", AFParams(sd_m=0.0)), ("Aiyar-Voigts style shocks", replace(AFParams(), **AV_SHOCKS))):
        print(name, {k: round(float(v), 2) for k, v in gap_statistics(p, T).items()})
