"""The learned filter at the end of the sample: a net that sees only the past.

The net of qhp/learned.py takes the 81 quarters around a quarter, so it has no estimate for the last 40
quarters of a sample. Here the same kind of net is trained for the last quarter of a sample. Its inputs
are the last 81 quarters of the sample (straight line removed, divided by the standard deviation of the
Hodrick-Prescott cycle of the sample to date) and the skewness and first autocorrelation of that HP cycle.
Its target is the deviation of output from trend in the last quarter. Nothing after that quarter is used.

Training series are those of qhp/learned.py (same seeds); each is cut at about 46 end dates between
quarter 120 and quarter 304. Mixes: all seven families, and each family left out. Every net is trained
n_seeds times.

Tests are the tracked series of the end-of-sample run (qhp/modelrealtime.py), cut at four lengths (184,
224, 264 and 304 quarters). HP is computed on the same cut samples. At the full length the HP value must
equal the one in results/realtime/, and the other estimates of that run are read from there, so that the
learned filter is compared with the quantile rules on the same series and the same quarter.

The same nets are applied to U.S. real GDP for every end date from 1978Q4 to 2019Q4. Their revision is
measured against the two-sided net of qhp/learned.py (results/learned/us_gaps.csv), which ends in 2009Q4.

    python -m qhp.learnedrealtime [n_train per family] [n_test per design] [workers] [n_seeds]   (from letter/)

Set OMP_NUM_THREADS=1 first. Writes results/learned/end_raw.csv.gz (one row per test series, end date and
estimate), end_summary.csv, end_us.csv and end_us_gaps.csv.
"""
from __future__ import annotations

import sys
import time
import warnings
from multiprocessing import Pool

import numpy as np
import pandas as pd
from scipy.stats import skew

from . import learned as L
from . import modelsection as M
from .filters import hp_filter

OUT = L.OUT
W = 2 * L.K + 1
_Z = np.column_stack([np.ones(W), np.arange(W)])
PROJ = np.eye(W) - _Z @ np.linalg.pinv(_Z)
FIRST, STEP = 120, 4
ENDS = (184, 224, 264, 304)
REALTIME = OUT.parent / "realtime"
FROM_REALTIME = ("UC", "qHP50", "qHP80", "likelihood rule, upper", "mode rule, upper")


def features_end(y, n):
    """Inputs of the net for the last quarter of the sample y[:n]; also the scale and the HP cycle there."""
    c = hp_filter(y[:n], 1600.0)[1]
    s = c.std()
    g = [skew(c), np.corrcoef(c[1:], c[:-1])[0, 1]]
    return np.concatenate([PROJ @ y[n - W:n] / s, g]).astype(np.float32), s, c[-1]


def train_series(args):
    did, y, dev, _ = L.train_draw(*args)
    rng = np.random.default_rng([L.SEED, 7, L.FAMILIES.index(args[0]), args[1]])
    X, t = [], []
    for n in range(FIRST + int(rng.integers(STEP)), y.size + 1, STEP):
        x, s, _ = features_end(y, n)
        X.append(x)
        t.append(dev[n - 1] / s)
    return did, np.array(X), np.array(t, dtype=np.float32)


def test_series(args):
    did, rep = args
    sim = M.draw(L._D[did], rep)
    y, dev = sim["y"], sim["natural"] + sim["gap"]
    out = []
    for n in ENDS:
        x, s, hp = features_end(y, n)
        out.append((did, rep, n, x, s, hp, dev[n - 1], bool(sim["at_bound"][n - 1])))
    return out


_TRAIN, _XT, _XUS = None, None, None


def fit_predict(mix):
    from sklearn.neural_network import MLPRegressor
    from sklearn.preprocessing import StandardScaler
    without, seed = mix
    warnings.filterwarnings("ignore")
    rows = [(X, t) for fam in L.FAMILIES if fam != without for _, X, t in _TRAIN[fam]]
    X, Y = np.vstack([a for a, _ in rows]), np.concatenate([b for _, b in rows])
    sc = StandardScaler().fit(X)
    net = MLPRegressor(hidden_layer_sizes=L.HIDDEN, batch_size=512, max_iter=L.EPOCHS, early_stopping=False, random_state=seed,
                       learning_rate_init=1e-3).fit(sc.transform(X), Y)
    return without, seed, len(Y), net.predict(sc.transform(_XT)), net.predict(sc.transform(_XUS))


def main(n_train=800, n_test=300, workers=3, n_seeds=3):
    global _TRAIN, _XT, _XUS
    from .us import load
    L._init()
    t0 = time.time()
    with Pool(workers, initializer=L._init) as pool:
        _TRAIN = {f: pool.map(train_series, [(f, i) for i in range(n_train)], chunksize=10) for f in L.FAMILIES}
        tests = [r for x in pool.map(test_series, [(d, r) for d in L._D for r in range(n_test)], chunksize=5) for r in x]
    print("simulated", round(time.time() - t0), "s", flush=True)
    _XT = np.array([r[3] for r in tests])
    us = load().loc[:"2019-12-31"]
    yus = us["y"].to_numpy()
    us_ends = list(range(FIRST, yus.size + 1))
    fu = [features_end(yus, n) for n in us_ends]
    _XUS, s_us, hp_us = np.array([f[0] for f in fu]), np.array([f[1] for f in fu]), np.array([f[2] for f in fu])
    t0 = time.time()
    with Pool(workers) as pool:                      # forked after the data are in place
        every = {(w, seed): (n, pt, pu) for w, seed, n, pt, pu in
                 pool.imap_unordered(fit_predict, [(w, seed) for seed in range(n_seeds) for w in (None,) + L.FAMILIES])}
    print("trained", len(every), "nets", round(time.time() - t0), "s", {k: v[0] for k, v in every.items() if k[1] == 0}, flush=True)

    rows = []
    for i, (did, rep, n, _, s, hp, c, b) in enumerate(tests):
        fam = L._D[did]["model"]
        base = dict(design=did, rep=rep, end=n, true=c, at_bound=b)
        rows.append(dict(base, estimate="HP", seed=0, est=hp))
        for seed in range(n_seeds):
            rows.append(dict(base, estimate="learned, all", seed=seed, est=every[(None, seed)][1][i] * s))
            rows.append(dict(base, estimate="learned, family left out", seed=seed, est=every[(fam, seed)][1][i] * s))
    raw = pd.DataFrame(rows)
    raw.to_csv(OUT / "end_raw.csv.gz", index=False, float_format="%.5f")
    summarise(raw).to_csv(OUT / "end_summary.csv", index=False, float_format="%.4f")

    idx = us.index[[n - 1 for n in us_ends]]
    g = pd.DataFrame({"CBO": us["cbo_gap"].loc[idx], "recession": us["usrec"].loc[idx], "HP": hp_us}, index=idx)
    for (w, seed), (_, _, pu) in sorted(every.items(), key=lambda kv: (kv[0][1], str(kv[0][0]))):
        g[f"learned, {'all' if w is None else 'without ' + w}, run {seed}"] = pu * s_us
    g.index.name = "date"
    g.to_csv(OUT / "end_us_gaps.csv", float_format="%.4f")
    u = us_summary(g)
    u.to_csv(OUT / "end_us.csv", index=False, float_format="%.4f")
    print(u.to_string(index=False, float_format=lambda v: f"{v:.2f}"))


def _ratio(e, hp):
    """Root mean squared error relative to HP on the same points, and its standard error (series are the
    independent units; a series can have several end dates)."""
    d = pd.DataFrame({"e2": e ** 2, "h2": hp ** 2}).groupby(level="rep").sum()
    r = np.sqrt(d["e2"].sum() / d["h2"].sum())
    se = (d["e2"] - r ** 2 * d["h2"]).std(ddof=1) * np.sqrt(len(d)) / d["h2"].sum() / (2 * r)
    return r, se


def summarise(raw):
    """By design, estimate, training run and scope ("four dates": all end dates; "last": the full sample,
    where the estimates of results/realtime/ are added)."""
    rows = []
    for did, g in raw.groupby("design", sort=False):
        g = g.assign(err=g["est"] - g["true"])
        extra = []
        f = REALTIME / f"raw_{did}.csv.gz"
        if f.exists():
            r = pd.read_csv(f)
            r = r[(r["target"] == "trend") & r["filter"].isin(FROM_REALTIME + ("HP",)) & r["rep"].isin(g["rep"].unique())]
            extra = [(name, 0, x.assign(err=x["est"] - x["true"], end=ENDS[-1])) for name, x in r.groupby("filter", sort=False) if name != "HP"]
            a = r[r["filter"] == "HP"].set_index("rep")["est"]
            b = g[(g["estimate"] == "HP") & (g["end"] == ENDS[-1])].set_index("rep")["est"]
            assert np.abs(a - b.reindex(a.index)).max() < 1e-3, did       # same series, same HP value
        for scope, ends in (("four dates", ENDS), ("last", ENDS[-1:])):
            sub = g[g["end"].isin(ends)]
            hp = sub[sub["estimate"] == "HP"].set_index(["rep", "end"])["err"]
            groups = [(k[0], k[1], x) for k, x in sub.groupby(["estimate", "seed"], sort=False)] + (extra if scope == "last" else [])
            for name, seed, x in groups:
                e = x.set_index(["rep", "end"])["err"]
                ratio, se = _ratio(e, hp.reindex(e.index))
                b = x["at_bound"].to_numpy(bool)
                rows.append(dict(design=did, scope=scope, estimate=name, seed=seed, n=len(x), rmse=np.sqrt((e ** 2).mean()), vs_hp=ratio,
                                 vs_hp_se=se, mean_err=e.mean(), mean_true=x["true"].mean(), sd_true=x["true"].std(),
                                 sd_est=x["est"].std(), corr=np.corrcoef(x["est"], x["true"])[0, 1], share_at_bound=b.mean(),
                                 mean_err_at_bound=x["est"][b].mean() - x["true"][b].mean() if b.any() else np.nan))
    return pd.DataFrame(rows)


def us_summary(g):
    """U.S. statistics of the real-time estimates, over all end dates and against the two-sided net (to 2009Q4)."""
    fin = pd.read_csv(OUT / "us_gaps.csv", index_col=0, parse_dates=True)
    hpfin = pd.read_csv(OUT.parent / "us" / "us_realtime_gaps.csv", index_col=0, parse_dates=True)["final: HP"]
    common = g.index.intersection(fin.index)
    rec, rec_c = g["recession"] == 1, g["recession"].loc[common] == 1
    e = g["CBO"]
    rows = [dict(estimate="CBO", seed=0, n=len(e), mean=e.mean(), sd=e.std(ddof=0), mean_in_recessions=e[rec].mean(), n_final=len(common),
                 mean_realtime=e.loc[common].mean(), mean_realtime_in_recessions=e.loc[common][rec_c].mean())]
    for c in g.columns[2:]:
        if c == "HP":
            final, label = hpfin.reindex(common), "HP"
        else:
            mix, run = c.rsplit(", run ", 1)
            final, label = fin[mix].loc[common], mix
        a, e = g[c].loc[common], g[c]
        r = final - a
        rows.append(dict(estimate=label, seed=0 if c == "HP" else int(run), n=len(e), mean=e.mean(), sd=e.std(ddof=0),
                         mean_in_recessions=e[rec].mean(), corr_cbo=np.corrcoef(e, g["CBO"])[0, 1],
                         rmse_cbo=np.sqrt(((e - g["CBO"]) ** 2).mean()), n_final=len(common), mean_realtime=a.mean(), mean_final=final.mean(),
                         rms_revision=np.sqrt((r ** 2).mean()), sd_final=final.std(ddof=0),
                         noise_to_signal=np.sqrt((r ** 2).mean()) / final.std(ddof=0), corr_final=np.corrcoef(a, final)[0, 1],
                         mean_realtime_in_recessions=a[rec_c].mean(), mean_final_in_recessions=final[rec_c].mean()))
    return pd.DataFrame(rows)


if __name__ == "__main__":
    main(*[int(v) for v in sys.argv[1:]])
    s = pd.read_csv(OUT / "end_summary.csv")
    for scope in ("four dates", "last"):
        x = s[(s["scope"] == scope) & (s["seed"] == 0)]
        print(scope)
        print(x.pivot(index="design", columns="estimate", values="vs_hp").round(2).to_string())
        print(x.pivot(index="design", columns="estimate", values="mean_err").round(2).to_string())
