"""Exploratory check, 2026-12-12 (not part of the tracked results): Hamilton with and
without a constant, Baxter-King, Christiano-Fitzgerald and HP on the asymmetry family.
Run from letter/ with PYTHONPATH=. ; 300 replications, interior sample (12 quarters cut
at each end)."""
import numpy as np, pandas as pd, warnings
warnings.filterwarnings("ignore")
from scipy.stats import skew
from statsmodels.tsa.filters.bk_filter import bkfilter
from statsmodels.tsa.filters.cf_filter import cffilter
from qhp.dgp import simulate
from qhp.filters import hp_filter, match_roughness, expectile_hp_filter
from qhp.hamilton import design
from multiprocessing import Pool

H, P, K = 8, 4, 12
def ham_nocon(y):
    X, t = design(y, H, P)
    X = X[:, 1:]
    b = np.linalg.lstsq(X, t, rcond=None)[0]
    c = np.full(len(y), np.nan); c[H+P-1:] = t - X @ b
    return c
def ham_diff(y):  # Hamilton's random-walk shortcut: y_{t+h} - y_t, demeaned or not
    c = np.full(len(y), np.nan); c[H:] = y[H:] - y[:-H]; return c

def one(rep):
    rows = []
    for trend in ("i2", "rw"):
        for kappa in (0.0, 0.5, 1.0):
            rng = np.random.default_rng([20261212, rep])
            y, tr, c = simulate(304, kappa, trend, rng)
            s = slice(K, 304 - K)   # common interior sample (BK loses K at both ends; Hamilton defined from 11)
            est = {}
            X, t = design(y, H, P); b = np.linalg.lstsq(X, t, rcond=None)[0]
            v = np.full(304, np.nan); v[H+P-1:] = t - X @ b; est["Ham, constant"] = v
            est["Ham, no constant"] = ham_nocon(y)
            d = ham_diff(y); est["8q difference, raw"] = d
            bk = np.full(304, np.nan); bk[K:304-K] = bkfilter(y, 6, 32, K); est["Baxter-King 6-32"] = bk
            est["Christiano-Fitzgerald 6-32"] = cffilter(y, 6, 32, drift=True)[0]
            est["HP 1600"] = hp_filter(y, 1600.0)[1]
            for lab, e in est.items():
                e = e[s]; tc = c[s]; err = e - tc
                rows.append(dict(trend=trend, kappa=kappa, filter=lab, mean_true=tc.mean(), mean_est=e.mean(),
                                 mean_err=err.mean(), rmse=np.sqrt((err**2).mean()), corr=np.corrcoef(e, tc)[0,1],
                                 skew=skew(e), skew_true=skew(tc), sd=e.std()))
    return rows
if __name__ == "__main__":
    with Pool(4) as p: out = p.map(one, range(300), chunksize=10)
    df = pd.DataFrame([r for x in out for r in x])
    g = df.groupby(["trend","kappa","filter"], sort=False).mean(numeric_only=True).drop(columns="mean_true").round(3)
    pd.set_option("display.width", 200); pd.set_option("display.max_rows", 200)
    print(g.to_string())
    print(df.groupby(["trend","kappa"]).agg(mean_true=("mean_true","mean"), skew_true=("skew_true","mean")).round(3))
