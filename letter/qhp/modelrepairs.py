"""Repairs on the published structural models: does changing the fit term, the penalty term or the
centre of the filter bring the estimated cycle closer to the true one?

For every series of the published designs of modelsection.py (same seeds, so the same series as the
four filters there) the following are computed.

    HP             Hodrick-Prescott, 1600
    HP+shift q     the HP cycle moved by a constant, so that a share q of quarters lies below the trend:
                   the same trend shape, another centre
    qHP q          quantile HP (check loss at q, squared penalty), smoothing parameter set series by
                   series so that the trend is as rough as the HP trend; q = 0.5 is the median trend
    eHP q          expectile HP (asymmetric least squares), roughness matched in the same way
    Huber          Huber's fit term with k = 1.345 robust standard deviations of the HP cycle, roughness
                   matched
    sq-abs         square fit, absolute-value penalty (l1 trend filter)
    abs-abs        absolute-value fit and penalty (the dissertation's L1-HP); also at its default of 300
    elastic net    square fit, squared penalty at half the HP weight (800) plus an absolute-value penalty
    likelihood rule, mode rule   the quantile of qHP chosen from the data: best asymmetric-Laplace fit,
                   and the quantile whose cycle has its mode closest to zero. Each on the upper grid
                   (0.5 and above, which presumes that slumps are the deep side) and on the full grid
    oracle         the quantile with the lowest RMSE for the series (not feasible)

The three filters with an absolute-value penalty have piecewise-linear trends, for which the roughness of
the HP trend is not a usable common measure; their smoothing parameter is set so that the cycle has the
standard deviation of the HP cycle (abs-abs is a linear programme whose solution moves in jumps, so it
takes the closest size it can reach). Each estimate is scored against the deviation of output from its
trend and against the model's gap, on the interior sample of modelsection.py.

Run from letter/:  python -m qhp.modelrepairs [n_rep] [workers] [design prefixes]
Writes results/repairs/raw_<design>.csv.gz and results/repairs/summary.csv, rules.csv. In the summary,
vs_hp is mean RMSE over mean RMSE of HP, vs_hp_se its standard error from the paired differences, and
level_share the part of the mean squared error that is the squared mean error of each series (the rest
is the variance of the error within the series: the shape).
"""
from __future__ import annotations

import sys
import warnings
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde

from . import modelsection as M
from .diagnostics import ald_criterion
from .filters import (FilterError, elastic_net_filter, expectile_hp_filter, hp_filter, huber_hp_filter, match_cycle_sd,
                      match_roughness, trend_filter)
from .simsection import K, _single_thread, score

OUT = M.HERE / "results" / "repairs"
PUBLISHED = ("dns", "af", "sgu", "hns", "gi", "gs", "kn")
TAUS = (0.05, 0.1, 0.2, 0.35, 0.5, 0.65, 0.8, 0.9, 0.95)
UPPER = tuple(t for t in TAUS if t >= 0.5)
E_TAUS = (0.2, 0.35, 0.65, 0.8, 0.9)
KEEP = ("rmse", "mean_err", "sd_err", "corr", "sd_est", "skew_est", "pos_est")


def designs():
    return [d for d in M.designs() if d["model"] in PUBLISHED]


def kde_mode(c):
    g = np.linspace(np.quantile(c, 0.02), np.quantile(c, 0.98), 400)
    return g[np.argmax(gaussian_kde(c)(g))]


def estimates(y):
    """All estimated cycles for one series, and the quantiles the rules choose."""
    est, info = {}, {}
    hp = hp_filter(y, 1600.0)[1]
    est["HP"] = hp
    for t in TAUS:
        if t != 0.5:
            est[f"HP+shift{int(100 * t):02d}"] = hp - np.quantile(hp, t)
    q = {t: match_roughness(y, t)[2] for t in TAUS}
    for t in TAUS:
        est[f"qHP{int(100 * t):02d}"] = q[t]
    for t in E_TAUS:
        est[f"eHP{int(100 * t):02d}"] = match_roughness(y, t, filt=expectile_hp_filter)[2]
    k = 1.345 * 1.4826 * np.median(np.abs(hp - np.median(hp)))
    est["Huber"] = match_roughness(y, 0.5, filt=lambda v, lam, tau: huber_hp_filter(v, lam, k))[2]
    sd = hp.std()
    info["lam_sq_abs"], _, est["sq-abs"] = match_cycle_sd(y, lambda v, lam: trend_filter(v, lam, "square", "abs"), sd)
    info["lam_abs_abs"], _, est["abs-abs"] = match_cycle_sd(y, lambda v, lam: trend_filter(v, lam, "check", "abs", 0.5), sd,
                                                               strict=False)
    est["abs-abs 300"] = trend_filter(y, 300.0, "check", "abs", 0.5)[1]
    info["lam_enet"], _, est["elastic net"] = match_cycle_sd(y, lambda v, lam: elastic_net_filter(v, lam, 800.0), sd)
    for name, grid in (("upper", UPPER), ("full", TAUS)):
        info[f"tau_fit_{name}"] = max(grid, key=lambda t: ald_criterion(q[t], t))
        info[f"tau_mode_{name}"] = min(grid, key=lambda t: abs(kde_mode(q[t])))
        est[f"likelihood rule, {name}"] = q[info[f"tau_fit_{name}"]]
        est[f"mode rule, {name}"] = q[info[f"tau_mode_{name}"]]
    return est, info, q


def one(args):
    design, rep = args
    warnings.filterwarnings("ignore")
    sim = M.draw(design, rep)
    y = sim["y"]
    s = slice(K, y.size - K)
    targets = dict(trend=sim["natural"] + sim["gap"], gap=sim["gap"])
    try:
        est, info, q = estimates(y)
    except FilterError as e:  # counted in the summary, never dropped silently
        return [], dict(design=design["id"], rep=rep, failed=str(e))
    rows = []
    for target, c in targets.items():
        sc = {name: score(e, c, s) for name, e in est.items()}
        rm = {t: sc[f"qHP{int(100 * t):02d}"]["rmse"] for t in TAUS}
        for name, grid in (("upper", UPPER), ("full", TAUS)):
            best = min(grid, key=rm.get)
            sc[f"oracle, {name}"] = score(q[best], c, s)
            info[f"tau_best_{name}_{target}"] = best
        first = next(iter(sc.values()))
        for name, v in sc.items():
            rows.append(dict(design=design["id"], rep=rep, target=target, filter=name, **{k: v[k] for k in KEEP},
                             mean_true=first["mean_true"], sd_true=first["sd_true"], skew_true=first["skew_true"],
                             pos_true=first["pos_true"]))
    return rows, dict(design=design["id"], rep=rep, **info)


def run(n_rep: int = 1000, workers: int = 4, only=None):
    OUT.mkdir(parents=True, exist_ok=True)
    for d in designs():
        if only and not any(d["id"].startswith(o) for o in only):
            continue
        f, g = OUT / f"raw_{d['id']}.csv.gz", OUT / f"rules_{d['id']}.csv"
        if f.exists() and g.exists() and len(pd.read_csv(g)) == n_rep:
            continue
        with Pool(workers, initializer=_single_thread) as p:
            out = p.map(one, [(d, r) for r in range(n_rep)], chunksize=5)
        pd.DataFrame([r for x, _ in out for r in x]).to_csv(f, index=False, float_format="%.5f")
        pd.DataFrame([i for _, i in out]).to_csv(g, index=False, float_format="%.5f")
        print(d["id"], "done", flush=True)


def summarise():
    rows, rules = [], []
    for d in designs():
        f, g = OUT / f"raw_{d['id']}.csv.gz", OUT / f"rules_{d['id']}.csv"
        if not (f.exists() and g.exists()):
            continue
        df = pd.read_csv(f)
        hp = df[df["filter"] == "HP"].set_index(["target", "rep"])["rmse"]
        for (target, name), x in df.groupby(["target", "filter"], sort=False):
            base = hp.loc[target].reindex(x["rep"]).to_numpy()
            ratio, diff = x["rmse"].to_numpy() / base, x["rmse"].to_numpy() - base
            rows.append(dict(design=d["id"], target=target, filter=name, n=len(x), rmse=x["rmse"].mean(),
                             rmse_se=x["rmse"].std(ddof=1) / np.sqrt(len(x)), vs_hp=x["rmse"].mean() / hp.loc[target].mean(),
                             vs_hp_se=diff.std(ddof=1) / np.sqrt(len(x)) / base.mean(),
                             better_than_hp=(ratio < 1.0).mean(), mean_err=x["mean_err"].mean(), sd_err=x["sd_err"].mean(),
                             level_share=(x["mean_err"] ** 2).mean() / (x["rmse"] ** 2).mean(),
                             corr=x["corr"].mean(), sd_ratio=(x["sd_est"] / x["sd_true"]).mean(), skew_est=x["skew_est"].mean(),
                             pos_est=x["pos_est"].mean(), mean_true=x["mean_true"].mean(), sd_true=x["sd_true"].mean(),
                             skew_true=x["skew_true"].mean(), pos_true=x["pos_true"].mean()))
        r = pd.read_csv(g)
        if "failed" in r and r["failed"].notna().any():
            print(d["id"], "failed series:", int(r["failed"].notna().sum()), flush=True)
        for col in [c for c in r.columns if c.startswith("tau_")]:
            share = r[col].dropna().round(4).value_counts(normalize=True)
            rules.append(dict(design=d["id"], rule=col, mean=r[col].mean(), **{f"{t:g}": share.get(t, 0.0) for t in TAUS}))
    s = pd.DataFrame(rows)
    s.to_csv(OUT / "summary.csv", index=False, float_format="%.4f")
    pd.DataFrame(rules).to_csv(OUT / "rules.csv", index=False, float_format="%.4f")
    return s


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
    w = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    only = sys.argv[3].split(",") if len(sys.argv) > 3 else None
    run(n, w, only)
    summarise()
