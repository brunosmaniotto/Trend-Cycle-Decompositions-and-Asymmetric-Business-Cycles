"""A learned filter on the published models: does a filter trained on some economies carry over to one
it has not seen, and what level does it report?

The filter is a small neural net. For each quarter it takes the 81-quarter window of the series around
that quarter (straight line removed, divided by the standard deviation of the series' Hodrick-Prescott
cycle) and two numbers for the whole series (skewness and first autocorrelation of the HP cycle), and
returns the deviation of output from trend in that quarter, in the same units.

Training series come from the seven published models (qhp/modelsection.py, designs of modelrepairs.py),
with seeds that the tracked runs do not use, and with a trend whose roughness is drawn anew for each
series (log-uniform between 0.02 and 0.09; the tracked designs have 0.043). Training mixes:

    all               every family, equal weights; designs equal within a family
    without <family>  the other six families: the test on that family's designs is "left out"
    symmetric         only the six designs without negative skewness
    skewed            only the eleven designs with a negatively skewed cycle

Test series are the tracked ones (the first n_test series of each design, as in the repairs run), so
the learned filter is compared with HP, the median trend, the two quantile rules and the best quantile
per series on the same series. All scores are over the quarters for which the net has a full window
(40 dropped at each end), which is fewer than in the other runs (12).
The estimate for the end of a sample comes from a second net, in qhp/learnedrealtime.py.

The same nets are applied to U.S. real GDP (sample to 2019Q4).

    python -m qhp.learned [n_train per family] [n_test per design] [workers] [n_seeds]      (from letter/)

Set OMP_NUM_THREADS=1 first. Writes results/learned/raw.csv.gz (one row per test series and estimate),
summary.csv and us.csv for the first training run, and seeds.csv and us_seeds.csv for all training runs
(the nets are trained n_seeds times, default 3, from different starting weights and orders of the data).
"""
from __future__ import annotations

import sys
import time
import warnings
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import skew

from . import modelsection as M
from .dgp import Calibration
from .diagnostics import ald_criterion
from .filters import hp_filter, match_roughness
from .modelrepairs import UPPER, designs, kde_mode

OUT = Path(__file__).resolve().parent.parent / "results" / "learned"
K, T = 40, 304
J = np.arange(-K, K + 1)
_Z = np.column_stack([np.ones(2 * K + 1), J])
PROJ = np.eye(2 * K + 1) - _Z @ np.linalg.pinv(_Z)
FAMILIES = ("dns", "af", "sgu", "hns", "gi", "gs", "kn")
SYMMETRIC = ("af_base", "hns_free", "gi_occ", "gi_lin", "gs_free", "kn_clark")
SEED = 20261215
HIDDEN, EPOCHS = (256, 128), 12
_D = {}


def _init():
    warnings.filterwarnings("ignore")
    _D.update({d["id"]: d for d in designs()})


def features(y):
    """One row per quarter with a full window; also the scale (sd of the HP cycle)."""
    c = hp_filter(y, 1600.0)[1]
    s = c.std()
    W = np.lib.stride_tricks.sliding_window_view(y, 2 * K + 1) @ PROJ.T / s
    g = np.array([skew(c), np.corrcoef(c[1:], c[:-1])[0, 1]])
    return np.hstack([W, np.tile(g, (W.shape[0], 1))]).astype(np.float32), s


def train_draw(fam, i):
    """Training series i of a family: design drawn at random, trend roughness drawn at random.
    Returns the design, the series, its deviation from trend, and the generator (for what follows)."""
    rng = np.random.default_rng([SEED, FAMILIES.index(fam), i])
    ids = [k for k, d in _D.items() if d["model"] == fam]
    did = ids[rng.integers(len(ids))]
    sim = M.draw(_D[did], 100_000 + i)
    dev = sim["natural"] + sim["gap"]
    cal = Calibration()
    sig = float(np.exp(rng.uniform(np.log(0.02), np.log(0.09))))
    y = np.cumsum(cal.g0 + np.cumsum(sig * rng.standard_normal(dev.size))) + dev
    return did, y, dev, rng


def train_series(args):
    """One training series of a family. Every second window is kept."""
    did, y, dev, rng = train_draw(*args)
    X, s = features(y)
    keep = slice(int(rng.integers(2)), None, 2)
    return did, X[keep], (dev[K:dev.size - K] / s).astype(np.float32)[keep]


def test_series(args):
    """One tracked test series: features, truth, and the estimates it is compared with."""
    did, rep = args
    sim = M.draw(_D[did], rep)
    y, dev = sim["y"], sim["natural"] + sim["gap"]
    X, s = features(y)
    sl = slice(K, y.size - K)
    q = {t: match_roughness(y, t)[2] for t in UPPER}
    lik = max(UPPER, key=lambda t: ald_criterion(q[t], t))
    mode = min(UPPER, key=lambda t: abs(kde_mode(q[t])))
    best = min(UPPER, key=lambda t: ((q[t][sl] - dev[sl]) ** 2).mean())
    est = {"HP": hp_filter(y, 1600.0)[1][sl], "median trend": q[0.5][sl], "likelihood rule": q[lik][sl], "mode rule": q[mode][sl],
           "best quantile": q[best][sl]}
    return did, rep, X, s, dev[sl], est


def _score(e, c):
    err = e - c
    return dict(rmse=np.sqrt((err ** 2).mean()), mean_err=err.mean(), mean_est=e.mean(), sd_est=e.std(), skew_est=skew(e),
                pos_est=(e > 0).mean(), corr=np.corrcoef(e, c)[0, 1], mean_true=c.mean(), sd_true=c.std())


_TRAIN, _XT, _XUS = None, None, None


def fit_predict(mix):
    """Train one net on a mix (name, list of design ids or None for all, family left out or None) and
    return its predictions for all test windows and for the U.S. windows."""
    from sklearn.neural_network import MLPRegressor
    from sklearn.preprocessing import StandardScaler
    name, only, without, seed = mix
    warnings.filterwarnings("ignore")
    rows = [(X, t) for fam in FAMILIES if fam != without for did, X, t in _TRAIN[fam] if only is None or did in only]
    X, Y = np.vstack([a for a, _ in rows]), np.concatenate([b for _, b in rows])
    sc = StandardScaler().fit(X)
    net = MLPRegressor(hidden_layer_sizes=HIDDEN, batch_size=512, max_iter=EPOCHS, early_stopping=False, random_state=seed,
                       learning_rate_init=1e-3).fit(sc.transform(X), Y)
    return name, seed, len(Y), net.predict(sc.transform(_XT)).astype(np.float32), net.predict(sc.transform(_XUS)).astype(np.float32)


def main(n_train=800, n_test=200, workers=3, n_seeds=3):
    global _TRAIN, _XT, _XUS
    from .us import load
    OUT.mkdir(parents=True, exist_ok=True)
    _init()
    t0 = time.time()
    with Pool(workers, initializer=_init) as pool:
        _TRAIN = {f: pool.map(train_series, [(f, i) for i in range(n_train)], chunksize=10) for f in FAMILIES}
        tests = pool.map(test_series, [(d, r) for d in _D for r in range(n_test)], chunksize=5)
    print("simulated", round(time.time() - t0), "s", flush=True)
    _XT = np.vstack([x[2] for x in tests])
    us = load().loc[:"2019-12-31"]
    yus = us["y"].to_numpy()
    _XUS, s_us = features(yus)
    skewed = [d for d in _D if d not in SYMMETRIC]
    mixes = [("all", None, None), ("symmetric", list(SYMMETRIC), None), ("skewed", skewed, None)] + [(f"without {f}", None, f) for f in FAMILIES]
    t0 = time.time()
    with Pool(workers) as pool:                      # forked after the data are in place
        every = {(name, seed): (n, pt, pu) for name, seed, n, pt, pu in
                 pool.imap_unordered(fit_predict, [m + (seed,) for seed in range(n_seeds) for m in mixes])}
    fits = {name: v for (name, seed), v in every.items() if seed == 0}       # the run reported; the others measure its variation
    print("trained", len(every), "nets", round(time.time() - t0), "s", {k: v[0] for k, v in fits.items()}, flush=True)

    rows, pos = [], 0
    for did, rep, X, s, c, est in tests:
        n = X.shape[0]
        fam = _D[did]["model"]
        learned = {"learned, all": fits["all"][1], "learned, family left out": fits[f"without {fam}"][1],
                   "learned, symmetric designs": fits["symmetric"][1], "learned, skewed designs": fits["skewed"][1]}
        for name, e in {**est, **{k: v[pos:pos + n] * s for k, v in learned.items()}}.items():
            rows.append(dict(design=did, rep=rep, estimate=name, **_score(np.asarray(e, dtype=float), c)))
        pos += n
    raw = pd.DataFrame(rows)
    raw.to_csv(OUT / "raw.csv.gz", index=False, float_format="%.5f")
    summarise(raw).to_csv(OUT / "summary.csv", index=False, float_format="%.4f")

    sl = slice(K, yus.size - K)
    seeds(tests, every, n_seeds, s_us, us["usrec"].to_numpy()[sl] == 1)
    cbo, rec = us["cbo_gap"].to_numpy()[sl], us["usrec"].to_numpy()[sl] == 1
    gaps = {"CBO": cbo, "HP": hp_filter(yus, 1600.0)[1][sl], **{f"learned, {k}": v[2] * s_us for k, v in fits.items()}}
    u = pd.DataFrame([dict(estimate=k, n=len(e), mean=e.mean(), sd=e.std(), skew=skew(e), positive=(e > 0).mean(), min=e.min(),
                           mean_in_recessions=e[rec].mean(), corr_cbo=np.corrcoef(e, cbo)[0, 1],
                           rmse_cbo=np.sqrt(((e - cbo) ** 2).mean())) for k, e in gaps.items()])
    u.to_csv(OUT / "us.csv", index=False, float_format="%.4f")
    pd.DataFrame(gaps, index=us.index[sl]).to_csv(OUT / "us_gaps.csv", float_format="%.4f")
    print(u.to_string(index=False, float_format=lambda v: f"{v:.2f}"))


def seeds(tests, every, n_seeds, s_us, rec):
    """The learned estimates for every training run: RMSE relative to HP and mean error by design, and the
    U.S. statistics. Run 0 is the one in raw.csv.gz and summary.csv."""
    kinds = {"learned, all": lambda fam: "all", "learned, family left out": lambda fam: f"without {fam}",
             "learned, symmetric designs": lambda fam: "symmetric", "learned, skewed designs": lambda fam: "skewed"}
    acc, pos = {}, 0
    for did, rep, X, s, c, est in tests:
        n = X.shape[0]
        fam = _D[did]["model"]
        a = acc.setdefault((did, "HP"), [])
        a.append((np.sqrt(((est["HP"] - c) ** 2).mean()), 0.0))
        for seed in range(n_seeds):
            for name, mix in kinds.items():
                err = every[(mix(fam), seed)][1][pos:pos + n] * s - c
                acc.setdefault((did, name, seed), []).append((np.sqrt((err ** 2).mean()), err.mean()))
        pos += n
    rows = []
    for key, v in acc.items():
        if key[1] == "HP":
            continue
        did, name, seed = key
        v, hp = np.array(v), np.array(acc[(did, "HP")])
        rows.append(dict(seed=seed, design=did, estimate=name, rmse=v[:, 0].mean(), vs_hp=v[:, 0].mean() / hp[:, 0].mean(), mean_err=v[:, 1].mean()))
    pd.DataFrame(rows).to_csv(OUT / "seeds.csv", index=False, float_format="%.4f")
    u = [dict(seed=seed, estimate=f"learned, {name}", mean=(pu * s_us).mean(), sd=(pu * s_us).std(), mean_in_recessions=(pu * s_us)[rec].mean())
         for (name, seed), (_, _, pu) in sorted(every.items())]
    pd.DataFrame(u).to_csv(OUT / "us_seeds.csv", index=False, float_format="%.4f")


def summarise(raw):
    rows = []
    for did, g in raw.groupby("design", sort=False):
        hp = g[g["estimate"] == "HP"].set_index("rep")["rmse"]
        for name, x in g.groupby("estimate", sort=False):
            base = hp.reindex(x["rep"]).to_numpy()
            diff = x["rmse"].to_numpy() - base
            rows.append(dict(design=did, estimate=name, n=len(x), rmse=x["rmse"].mean(), vs_hp=x["rmse"].mean() / base.mean(),
                             vs_hp_se=diff.std(ddof=1) / np.sqrt(len(x)) / base.mean(), better_than_hp=(diff < 0).mean(),
                             mean_err=x["mean_err"].mean(), mean_est=x["mean_est"].mean(), mean_true=x["mean_true"].mean(),
                             level_share=(x["mean_err"] ** 2).mean() / (x["rmse"] ** 2).mean(), skew_est=x["skew_est"].mean(),
                             pos_est=x["pos_est"].mean(), corr=x["corr"].mean(), sd_ratio=(x["sd_est"] / x["sd_true"]).mean()))
    return pd.DataFrame(rows)


if __name__ == "__main__":
    a = [int(v) for v in sys.argv[1:]]
    main(*a)
    s = pd.read_csv(OUT / "summary.csv")
    print(s.pivot(index="design", columns="estimate", values="vs_hp").round(2).to_string())
    print(s.pivot(index="design", columns="estimate", values="mean_err").round(2).to_string())
