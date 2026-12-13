"""Exploratory: rules that choose the quantile of the quantile HP filter from the data, on the
structural-model series. Candidates are quantile HP trends with the roughness of HP 1600.
  fit rule   the quantile with the best asymmetric-Laplace fit (qhp/diagnostics.py)
  mode rule  the quantile whose gap has its most common value closest to zero
  oracle     the candidate with the lowest RMSE (not feasible)
200 series per design, interior sample. Run from letter/ with PYTHONPATH=. ."""
import sys, warnings
from multiprocessing import Pool
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import gaussian_kde
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from qhp import modelsection as M
from qhp.diagnostics import ald_criterion
from qhp.filters import hp_filter, match_roughness
from qhp.simsection import K, _single_thread, score

TAUS = (0.5, 0.65, 0.8, 0.9, 0.95)


def kde_mode(c):
    g = np.linspace(np.quantile(c, 0.02), np.quantile(c, 0.98), 400)
    return g[np.argmax(gaussian_kde(c)(g))]


def one(args):
    did, rep = args
    warnings.filterwarnings("ignore")
    d = {x["id"]: x for x in M.designs()}[did]
    sim = M.draw(d, rep)
    y, c = sim["y"], sim["natural"] + sim["gap"]      # deviation from trend (the gap, except in pluck)
    s = slice(K, y.size - K)
    q = {t: match_roughness(y, t)[2] for t in TAUS}
    t_fit = max(TAUS, key=lambda t: ald_criterion(q[t], t))
    t_mode = min(TAUS, key=lambda t: abs(kde_mode(q[t])))
    rm = {t: score(q[t], c, s)["rmse"] for t in TAUS}
    t_best = min(TAUS, key=rm.get)
    hp = hp_filter(y, 1600.0)[1]
    return dict(design=did, rep=rep, HP=score(hp, c, s)["rmse"], fit_rule=rm[t_fit], mode_rule=rm[t_mode],
                oracle=rm[t_best], tau_fit=t_fit, tau_mode=t_mode, tau_best=t_best,
                fit_err=score(q[t_fit], c, s)["mean_err"], mode_err=score(q[t_mode], c, s)["mean_err"])


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    ids = sys.argv[2].split(",") if len(sys.argv) > 2 else ["nk_base", "nk_severe", "zlb_base", "zlb_severe", "dnwr_d20", "dnwr_d10", "dnwr_d05"]
    tag = "_" + sys.argv[3] if len(sys.argv) > 3 else ""
    jobs = [(d, r) for d in ids for r in range(n)]
    with Pool(4, initializer=_single_thread) as p:
        out = p.map(one, jobs, chunksize=5)
    df = pd.DataFrame(out)
    df.to_csv(Path(__file__).resolve().parent / f"models_tuning_check{tag}.csv", index=False, float_format="%.5f")
    pd.set_option("display.width", 220)
    print(df.groupby("design", sort=False).mean().drop(columns="rep").round(3).to_string())
    for col in ("tau_fit", "tau_mode"):
        print(col); print(df.groupby("design", sort=False)[col].value_counts(normalize=True).unstack().round(2).fillna(0).to_string())
