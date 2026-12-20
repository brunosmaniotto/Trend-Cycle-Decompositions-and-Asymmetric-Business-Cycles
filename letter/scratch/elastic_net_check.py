"""Exploratory, 2026-12-12: does mixing the two penalty norms (elastic net on the second
differences of the trend) beat the better pure norm? Fit: square or check at 0.8.
Decade grids for both weights, best combination chosen on average RMSE over replications.
Run from letter/ with PYTHONPATH=. ; 100 replications."""
import sys, warnings
import numpy as np, pandas as pd, cvxpy as cp
from multiprocessing import Pool
from qhp.dgp import simulate
warnings.filterwarnings("ignore")
T = 304
L2 = [0.0, 1e2, 1e3, 1e4, 1e5]
L1 = [0.0, 1e0, 1e1, 1e2, 1e3]
_prob = {}

def problem(fit):
    if fit not in _prob:
        x = cp.Variable(T); y = cp.Parameter(T); l1 = cp.Parameter(nonneg=True); l2 = cp.Parameter(nonneg=True)
        d = cp.diff(x, 2); u = y - x
        loss = cp.sum_squares(u) if fit == "square" else cp.sum(0.8 * cp.pos(u) + 0.2 * cp.neg(u))
        _prob[fit] = (cp.Problem(cp.Minimize(loss + l1 * cp.norm1(d) + l2 * cp.sum_squares(d))), x, y, l1, l2)
    return _prob[fit]

def one(rep):
    rows = []
    for trend in ("i2", "breaks"):
        for kappa in (0.0, 1.0):
            rng = np.random.default_rng([20261212, rep]); yv, tr, c = simulate(T, kappa, trend, rng)
            for fit in ("square", "check80"):
                prob, x, y, l1, l2 = problem(fit)
                y.value = yv
                for a in L1:
                    for b in L2:
                        if a == 0.0 and b == 0.0:
                            continue
                        l1.value, l2.value = a, b
                        prob.solve(solver=cp.CLARABEL)
                        ok = prob.status in ("optimal", "optimal_inaccurate")
                        rows.append((rep, trend, kappa, fit, a, b, np.sqrt(np.mean((x.value - tr) ** 2)) if ok else np.nan))
    return rows

if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 100
    with Pool(2) as p:
        out = p.map(one, range(n), chunksize=5)
    df = pd.DataFrame([r for x in out for r in x], columns=["rep", "trend", "kappa", "fit", "l1", "l2", "rmse"])
    df.to_csv("results/elastic_net_check.csv", index=False, float_format="%.5f")
    g = df.groupby(["trend", "kappa", "fit", "l1", "l2"]).rmse.agg(["mean", "count"]).reset_index()
    res = []
    for key, s in g.groupby(["trend", "kappa", "fit"]):
        pure2 = s[s.l1 == 0].nsmallest(1, "mean").iloc[0]; pure1 = s[s.l2 == 0].nsmallest(1, "mean").iloc[0]
        mix = s[(s.l1 > 0) & (s.l2 > 0)].nsmallest(1, "mean").iloc[0]
        res.append(dict(trend=key[0], kappa=key[1], fit=key[2], best_square=pure2["mean"], lam_sq=pure2.l2,
                        best_abs=pure1["mean"], lam_abs=pure1.l1, best_mixed=mix["mean"], mix_l1=mix.l1, mix_l2=mix.l2,
                        n_min=s["count"].min()))
    pd.set_option("display.width", 200)
    print(pd.DataFrame(res).round(3).to_string(index=False))
