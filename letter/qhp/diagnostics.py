"""Feasible diagnostics and a data-chosen asymmetry (exploratory, 2026-12-12).

For each simulated series:
  skew_hp        skewness of the HP cycle
  band           quantile-band asymmetry: with quantile-HP trends at 0.2, 0.5, 0.8 (all with the
                 roughness of HP-1600),
                     [(x80 - x50) - (x50 - x20)] / (x80 - x20), averaged over time.
                 Zero when the cycle is symmetric, negative when slumps are deeper than booms.
  tau chosen     the quantile (or expectile weight) whose implied cycle density fits best:
                 asymmetric Laplace for the check loss, two-piece normal for the asymmetric
                 square loss. The trend's roughness is the same for every candidate, so only
                 the cycle term of the likelihood differs.
and the trend RMSE of the filter at the chosen value.
"""
from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import skew

from .dgp import Calibration, simulate
from .filters import expectile_hp_filter, hp_filter, match_roughness

Q_TAUS = (0.2, 0.35, 0.5, 0.65, 0.8, 0.9)
E_TAUS = (0.5, 0.65, 0.8, 0.9, 0.95)


def ald_criterion(c, tau):
    """Profile log likelihood per observation of an asymmetric Laplace cycle (up to a constant)."""
    return np.log(tau * (1.0 - tau)) - np.log(np.mean(c * (tau - (c < 0))))


def two_piece_criterion(c):
    """Profile log likelihood per observation of a two-piece normal cycle with mode zero."""
    s1, s2 = np.sum(c[c < 0] ** 2), np.sum(c[c > 0] ** 2)
    return -1.5 * np.log(np.cbrt(s1) + np.cbrt(s2))


def analyse(y):
    """Diagnostics and data-chosen filters for one series. Returns (dict of statistics, dict of trends)."""
    hp, c = hp_filter(y, 1600.0)
    stats, trends = {"skew_hp": skew(c)}, {"HP": hp}
    q, crit = {}, {}
    for tau in Q_TAUS:
        _, x, cy = match_roughness(y, tau, 1600.0)
        q[tau] = x
        crit[tau] = ald_criterion(cy, tau)
    trends["qHP80"] = q[0.8]
    stats["band"] = np.mean((q[0.8] - q[0.5]) - (q[0.5] - q[0.2])) / np.mean(q[0.8] - q[0.2])
    cand = [t for t in Q_TAUS if t >= 0.5]
    best = max(cand, key=lambda t: crit[t])
    stats["tau_q"] = best
    stats["lr_q"] = crit[best] - crit[0.5]
    trends["qHP chosen"] = q[best]
    e, ecrit = {}, {}
    for tau in E_TAUS:
        _, x, cy = match_roughness(y, tau, 1600.0, filt=expectile_hp_filter)
        e[tau] = x
        ecrit[tau] = two_piece_criterion(cy)
    best = max(E_TAUS, key=lambda t: ecrit[t])
    stats["tau_e"] = best
    stats["lr_e"] = ecrit[best] - ecrit[0.5]
    trends["eHP chosen"] = e[best]
    trends["eHP90"] = e[0.9]
    return stats, trends


def _one(args):
    seed, rep, T, kappas, cal = args
    rows = []
    for kappa in kappas:
        rng = np.random.default_rng([seed, rep])
        y, tr, cy = simulate(T, kappa, "i2", rng, cal)
        stats, trends = analyse(y)
        row = dict(rep=rep, kappa=kappa, **stats)
        for k, x in trends.items():
            row[f"rmse {k}"] = np.sqrt(np.mean((x - tr) ** 2))
        rows.append(row)
    return rows


def run(n_rep=300, kappas=(0.0, 0.25, 0.5, 0.75, 1.0), T=304, seed=20261212, cal=Calibration(),
        workers=4, tag="diagnostics"):
    jobs = [(seed, rep, T, tuple(kappas), cal) for rep in range(n_rep)]
    rows = []
    with ProcessPoolExecutor(workers) as ex:
        for r in ex.map(_one, jobs, chunksize=4):
            rows.extend(r)
    df = pd.DataFrame(rows)
    df.to_csv(Path("results") / f"{tag}_raw.csv", index=False, float_format="%.5f")
    return df


def report(df):
    null = df[df.kappa == 0.0]
    out = []
    crit = {"skew_hp": null.skew_hp.quantile(0.05), "band": null.band.quantile(0.05),
            "lr_q": null.lr_q.quantile(0.95), "lr_e": null.lr_e.quantile(0.95)}
    for kappa, g in df.groupby("kappa"):
        r = dict(kappa=kappa,
                 power_skew=(g.skew_hp < crit["skew_hp"]).mean(), power_band=(g.band < crit["band"]).mean(),
                 power_lr_q=(g.lr_q > crit["lr_q"]).mean(), power_lr_e=(g.lr_e > crit["lr_e"]).mean(),
                 mean_skew=g.skew_hp.mean(), mean_band=g.band.mean(),
                 mean_tau_q=g.tau_q.mean(), mean_tau_e=g.tau_e.mean())
        for c in [c for c in g.columns if c.startswith("rmse ")]:
            r[c] = g[c].mean()
        out.append(r)
    return pd.DataFrame(out), crit


if __name__ == "__main__":
    import sys
    df = run(int(sys.argv[1]) if len(sys.argv) > 1 else 300)
    rep, crit = report(df)
    pd.set_option("display.width", 250)
    print(crit)
    print(rep.round(3).to_string(index=False))
    print(pd.crosstab(df.kappa, df.tau_q)); print(pd.crosstab(df.kappa, df.tau_e))
