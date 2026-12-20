"""Exploratory, 2026-12-12: trend + cycle + irregular, with the cycle made of episodes.

    min  0.5 * sum (y - x - c)^2  +  lam * sum (D2 x)^2  +  mu * sum |c|  +  gam * sum |D2 c|

x  trend: smooth (square penalty on second differences)
c  cycle: zero most of the time (absolute penalty on its level) and piecewise linear with few
   kinks when it is not (absolute penalty on second differences), so each episode leaves
   zero, turns once and comes back
y - x - c  irregular: whatever is left, squared loss

"one-sided" adds c <= 0 (episodes are dips below potential). Convex in both versions.
Parameters are chosen on a grid to minimise average trend RMSE per design (oracle), as for
the other filters in results/grid. Run from letter/ with PYTHONPATH=. ."""
import sys, warnings, itertools
from dataclasses import replace
from concurrent.futures import ProcessPoolExecutor
import numpy as np, pandas as pd, cvxpy as cp
from qhp.dgp import Calibration, simulate
from qhp.filters import hp_filter, match_roughness
warnings.filterwarnings("ignore")
T = 304
LAMS = (1600.0, 1e4, 1e5)
MUS = (0.02, 0.05, 0.1, 0.2, 0.5)
GAMS = (0.5, 2.0, 8.0)
_cache = {}


def problem(one_sided):
    if one_sided not in _cache:
        x, c = cp.Variable(T), cp.Variable(T)
        y = cp.Parameter(T); lam = cp.Parameter(nonneg=True); mu = cp.Parameter(nonneg=True); gam = cp.Parameter(nonneg=True)
        obj = 0.5 * cp.sum_squares(y - x - c) + lam * cp.sum_squares(cp.diff(x, 2)) + mu * cp.norm1(c) + gam * cp.norm1(cp.diff(c, 2))
        _cache[one_sided] = (cp.Problem(cp.Minimize(obj), [c <= 0] if one_sided else []), x, c, y, lam, mu, gam)
    return _cache[one_sided]


def episode_filter(yv, lam_v, mu_v, gam_v, one_sided=False):
    prob, x, c, y, lam, mu, gam = problem(one_sided)
    y.value, lam.value, mu.value, gam.value = yv, lam_v, mu_v, gam_v
    prob.solve(solver=cp.CLARABEL)
    if prob.status not in ("optimal", "optimal_inaccurate"):
        raise RuntimeError(prob.status)
    return x.value.copy(), c.value.copy()


def turning_points(c, tol=1e-4):
    d = np.diff(c); d = d[np.abs(d) > tol]
    return int(np.sum(np.sign(d[1:]) != np.sign(d[:-1]))) if d.size > 1 else 0


def one(args):
    rep, sigma_u = args
    cal = replace(Calibration(), sigma_u=sigma_u)
    rows = []
    for kappa in (0.0, 0.5, 1.0):
        rng = np.random.default_rng([20261212, rep]); y, tr, cy = simulate(T, kappa, "i2", rng, cal)
        rm = lambda x: np.sqrt(np.mean((x - tr) ** 2))
        base = dict(rep=rep, sigma_u=sigma_u, kappa=kappa)
        rows.append(dict(base, method="HP", lam=1600.0, mu=0, gam=0, rmse=rm(hp_filter(y, 1600.0)[0])))
        rows.append(dict(base, method="qHP80", lam=0, mu=0, gam=0, rmse=rm(match_roughness(y, 0.8)[1])))
        for one_sided in (False, True):
            for l, m, g in itertools.product(LAMS, MUS, GAMS):
                try:
                    x, c = episode_filter(y, l, m, g, one_sided)
                    rows.append(dict(base, method="episodes, one-sided" if one_sided else "episodes", lam=l, mu=m, gam=g,
                                     rmse=rm(x), share_zero=float(np.mean(np.abs(c) < 1e-3)), turns=turning_points(c),
                                     mean_c=c.mean(), mean_true=(cy).mean()))
                except RuntimeError:
                    pass
    return rows


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 40
    jobs = [(r, s) for s in (0.0, 0.5) for r in range(n)]
    with ProcessPoolExecutor(4) as ex:
        out = [r for rows in ex.map(one, jobs, chunksize=1) for r in rows]
    df = pd.DataFrame(out); df.to_csv("results/episode_filter_check.csv", index=False, float_format="%.4f")
    g = df.groupby(["sigma_u", "kappa", "method", "lam", "mu", "gam"]).mean(numeric_only=True).drop(columns="rep").reset_index()
    cnt = df.groupby(["sigma_u", "kappa", "method", "lam", "mu", "gam"]).size().reset_index(name="n")
    g = g.merge(cnt)
    best = g[g.n >= 0.9 * n].sort_values("rmse").groupby(["sigma_u", "kappa", "method"]).head(1).sort_values(["sigma_u", "kappa", "method"])
    pd.set_option("display.width", 220)
    print(best.round(3).to_string(index=False))
    # one common parameter set across kappa (what a user who does not know the asymmetry could use)
    for s in (0.0, 0.5):
        for meth in ("episodes", "episodes, one-sided"):
            sub = g[(g.sigma_u == s) & (g.method == meth) & (g.n >= 0.9 * n)]
            hp = g[(g.sigma_u == s) & (g.method == "HP")].set_index("kappa").rmse
            piv = sub.pivot_table(index=["lam", "mu", "gam"], columns="kappa", values="rmse").dropna()
            rel = piv / hp
            k = rel.max(axis=1).idxmin()
            print(s, meth, "minimax common parameters", k, rel.loc[k].round(3).to_dict())
