"""Exploratory, 2026-12-12: a filter learned from simulated economies.

Training data: 3,000 series from a prior over economies (asymmetry kappa ~ U[0,1], persistence
rho ~ U[0.5,0.97], cycle sd ~ U[1.2,3.5], trend roughness log-uniform on [0.02,0.09], 30 percent
with a broken trend). For each interior quarter the features are the 81-quarter window of the
series around it, with the window's straight line removed and divided by the sd of the series'
HP cycle, plus three whole-series numbers (skewness, sd and first autocorrelation of the HP
cycle). The target is the true gap. No parameter of the test economy is given to the model.

Tested on the calibrated designs (same seeds as the other tables), interior quarters only,
against HP, quantile HP at 0.8, the self-tuning quantile HP and the particle-smoother bound.
Run from letter/ with PYTHONPATH=. ."""
import sys, time, warnings
from dataclasses import replace
from concurrent.futures import ProcessPoolExecutor
import numpy as np, pandas as pd
from scipy.stats import skew
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.neural_network import MLPRegressor
from sklearn.preprocessing import StandardScaler
from qhp.dgp import Calibration, simulate
from qhp.filters import hp_filter, match_roughness
from qhp.diagnostics import analyse
from qhp.smoother import particle_smoother
warnings.filterwarnings("ignore")

K, T = 40, 304
J = np.arange(-K, K + 1)
PROJ = np.eye(2 * K + 1) - np.column_stack([np.ones(2 * K + 1), J]) @ np.linalg.pinv(np.column_stack([np.ones(2 * K + 1), J]))


def features(y):
    c = hp_filter(y, 1600.0)[1]
    s = c.std()
    W = np.lib.stride_tricks.sliding_window_view(y, 2 * K + 1) @ PROJ.T / s      # (T-2K, 2K+1)
    g = np.array([skew(c), np.corrcoef(c[1:], c[:-1])[0, 1]])
    return np.hstack([W, np.tile(g, (W.shape[0], 1))]), s


def draw(i):
    rng = np.random.default_rng([777, i])
    rho = rng.uniform(0.5, 0.97); sdz = rng.uniform(1.2, 3.5)
    cal = replace(Calibration(), rho=rho, sigma_eps=sdz * np.sqrt(1 - rho ** 2),
                  sigma_zeta=np.exp(rng.uniform(np.log(0.02), np.log(0.09))))
    cal = replace(cal, sigma_break=cal.sigma_zeta * np.sqrt(60))
    kappa = rng.uniform(0, 1); trend = "breaks" if rng.random() < 0.3 else "i2"
    y, tr, c = simulate(T, kappa, trend, rng, cal)
    X, s = features(y)
    return X.astype(np.float32), (c[K:T - K] / s).astype(np.float32)


def test_one(rep):
    rows = []
    for kappa in (0.0, 0.25, 0.5, 0.75, 1.0):
        rng = np.random.default_rng([20261212, rep]); y, tr, c = simulate(T, kappa, "i2", rng)
        X, s = features(y)
        stats, trends = analyse(y)
        pf = particle_smoother(y, kappa, n_particles=10000, rng=np.random.default_rng([5, rep]))["smoothed"]
        rows.append((rep, kappa, X.astype(np.float32), s, y, tr,
                     {"HP": trends["HP"], "qHP80": trends["qHP80"], "qHP self-tuned": trends["qHP chosen"], "bound": pf}))
    return rows


if __name__ == "__main__":
    n_train = int(sys.argv[1]) if len(sys.argv) > 1 else 3000
    n_test = int(sys.argv[2]) if len(sys.argv) > 2 else 100
    t0 = time.time()
    with ProcessPoolExecutor(4) as ex:
        tr_data = list(ex.map(draw, range(n_train), chunksize=50))
        te = [r for rows in ex.map(test_one, range(n_test), chunksize=2) for r in rows]
    X = np.vstack([d[0] for d in tr_data]); Y = np.concatenate([d[1] for d in tr_data])
    print("train", X.shape, round(time.time() - t0), "s", flush=True)
    models = {}
    t0 = time.time()
    models["boosted trees"] = HistGradientBoostingRegressor(max_iter=300, learning_rate=0.1, max_leaf_nodes=63,
                                                            random_state=0).fit(X, Y)
    print("trees", round(time.time() - t0), "s", flush=True)
    t0 = time.time()
    sc = StandardScaler().fit(X)
    mlp = MLPRegressor(hidden_layer_sizes=(256, 128), batch_size=512, max_iter=12, early_stopping=False,
                       random_state=0, learning_rate_init=1e-3).fit(sc.transform(X), Y)
    models["neural net"] = type("M", (), {"predict": staticmethod(lambda Z: mlp.predict(sc.transform(Z)))})
    print("mlp", round(time.time() - t0), "s", flush=True)
    out = []
    sl = slice(K, T - K)
    for rep, kappa, Xt, s, y, tr, trends in te:
        r = dict(rep=rep, kappa=kappa)
        for k, x in trends.items():
            r[k] = np.sqrt(np.mean((x[sl] - tr[sl]) ** 2))
        for k, m in models.items():
            gap = m.predict(Xt) * s
            r[k] = np.sqrt(np.mean((y[sl] - gap - tr[sl]) ** 2))
            r[k + " mean gap"] = gap.mean()
        r["true mean gap"] = (y[sl] - tr[sl]).mean()
        out.append(r)
    df = pd.DataFrame(out); df.to_csv("results/learned_filter_check.csv", index=False, float_format="%.4f")
    pd.set_option("display.width", 220)
    print(df.groupby("kappa").mean().drop(columns="rep").round(3).to_string())
