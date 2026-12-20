"""Exploratory, 2026-12-12: unimodality as a rule for the self-tuning filter.
Candidates are quantile-HP trends at equal roughness. Rule "mode": pick the quantile whose
gap has its most common value (kernel-density mode) closest to zero. Rule "fit": the
asymmetric-Laplace fit rule of qhp/diagnostics.py. Also records the mode of the HP cycle,
which is zero under symmetry and positive when slumps are deeper than booms.
Run from letter/ with PYTHONPATH=. ."""
import sys, warnings
from dataclasses import replace
from concurrent.futures import ProcessPoolExecutor
import numpy as np, pandas as pd
from scipy.stats import gaussian_kde
from qhp.dgp import Calibration, simulate
from qhp.filters import hp_filter, match_roughness
from qhp.diagnostics import ald_criterion
warnings.filterwarnings("ignore")
TAUS = (0.5, 0.65, 0.8, 0.9)

def kde_mode(c):
    g = np.linspace(np.quantile(c, 0.02), np.quantile(c, 0.98), 400)
    return g[np.argmax(gaussian_kde(c)(g))]

def one(args):
    rep, rho = args
    base = Calibration(); cal = replace(base, rho=rho, sigma_eps=base.sd_z * np.sqrt(1 - rho ** 2))
    rows = []
    for kappa in (0.0, 0.25, 0.5, 0.75, 1.0):
        rng = np.random.default_rng([20261212, rep]); y, tr, c = simulate(304, kappa, "i2", rng, cal)
        rm = lambda x: np.sqrt(np.mean((x - tr) ** 2))
        hp, ch = hp_filter(y, 1600.0)
        q = {t: match_roughness(y, t, 1600.0)[1:] for t in TAUS}
        modes = {t: kde_mode(q[t][1]) for t in TAUS}
        t_mode = min(TAUS, key=lambda t: abs(modes[t]))
        t_fit = max(TAUS, key=lambda t: ald_criterion(q[t][1], t))
        rows.append(dict(rho=rho, kappa=kappa, rep=rep, HP=rm(hp), qHP80=rm(q[0.8][0]), fit_rule=rm(q[t_fit][0]),
                         mode_rule=rm(q[t_mode][0]), tau_fit=t_fit, tau_mode=t_mode,
                         hp_mode=kde_mode(ch) / ch.std(), true_mode=kde_mode(c)))
    return rows

if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    jobs = [(r, rho) for rho in (0.5, 0.9236, 0.97) for r in range(n)]
    with ProcessPoolExecutor(4) as ex: out = [r for rows in ex.map(one, jobs, chunksize=4) for r in rows]
    df = pd.DataFrame(out); df.to_csv("results/mode_rule_check.csv", index=False, float_format="%.4f")
    pd.set_option("display.width", 220)
    print(df.groupby(["rho", "kappa"]).mean().drop(columns="rep").round(3).to_string())
    null = df[df.kappa == 0].groupby("rho").hp_mode.quantile(0.95)
    for (rho, k), g in df.groupby(["rho", "kappa"]):
        print(rho, k, "power of HP-cycle mode test", round(float((g.hp_mode > null[rho]).mean()), 3))
