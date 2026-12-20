"""Calibration of the plucking model (qhp/plucking.py): separation rate, bargaining power and
productivity sd such that mean unemployment is 5.7 percent, its sd 1.6 points and the mean
exit rate from employment 2 percent a month (targets of Dupraz, Nakamura and Steinsson).
600,000 simulated months, same draws at every evaluation. Run from letter/ with PYTHONPATH=. ."""
import sys
from dataclasses import replace
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from qhp.plucking import PluckParams, simulate_months, solve

N = 600_000
TARGET = np.array([5.7, 1.6, 2.0])


def moments(x):
    p = replace(PluckParams(), delta=x[0], gamma=x[1], sd_a=x[2])
    m = simulate_months(N, np.random.default_rng(20261213), solve(p), p)
    return np.array([100 * m["u"].mean(), 100 * m["u"].std(), 100 * ((1 - m["f"]) * p.delta).mean()]), m


if __name__ == "__main__":
    out = least_squares(lambda x: moments(x)[0] - TARGET, x0=[0.028, 0.43, 0.015], x_scale=[0.01, 0.1, 0.005],
                        diff_step=0.02, xtol=1e-6, ftol=1e-10)
    mom, m = moments(out.x)
    print("delta, gamma, sd_a:", out.x.round(5), "moments:", mom.round(3), "evaluations:", out.nfev)
    print("Nash: mean u %.2f sd %.2f; floor binds %.3f of months; max u %.1f; share of months with u > 15: %.4f"
          % (100 * m["uN"].mean(), 100 * m["uN"].std(), m["binds"].mean(), 100 * m["u"].max(), (m["u"] > 0.15).mean()))
