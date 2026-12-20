"""Exploratory: how often does the likelihood rule pick a high quantile when the cycle is
symmetric? Series from dgp.simulate with the U.S. calibration (I(2) trend, AR(1) cycle with
persistence 0.9236), T = 284 and 304, kappa = 0 (symmetric), 0.5 and 1. 500 series each.
Run from letter/ with PYTHONPATH=. ."""
import sys, warnings
from multiprocessing import Pool
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from qhp.dgp import simulate
from qhp.diagnostics import ald_criterion
from qhp.filters import match_roughness
from qhp.simsection import _single_thread

TAUS = (0.5, 0.65, 0.8, 0.9, 0.95)


def one(args):
    T, kappa, rep = args
    warnings.filterwarnings("ignore")
    y = simulate(T, kappa, "i2", np.random.default_rng([20261215, rep]))[0]
    crit = {t: ald_criterion(match_roughness(y, t)[2], t) for t in TAUS}
    best = max(TAUS, key=crit.get)
    return dict(T=T, kappa=kappa, rep=rep, tau=best, lr=crit[best] - crit[0.5], lr80=max(crit[0.8], crit[0.9], crit[0.95]) - crit[0.5])


if __name__ == "__main__":
    jobs = [(T, k, r) for T in (284, 304) for k in (0.0, 0.5, 1.0) for r in range(500)]
    with Pool(4, initializer=_single_thread) as p:
        df = pd.DataFrame(p.map(one, jobs, chunksize=10))
    df.to_csv(Path(__file__).resolve().parent.parent / "results" / "us" / "us_rule_null.csv", index=False, float_format="%.5f")
    print(df.groupby(["T", "kappa"]).tau.value_counts(normalize=True).unstack().fillna(0).round(3).to_string())
    print(df[df.kappa == 0].groupby("T").lr.quantile([0.9, 0.95, 0.99]).unstack().round(4).to_string())
