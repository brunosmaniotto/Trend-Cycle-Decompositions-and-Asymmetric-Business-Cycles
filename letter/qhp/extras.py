"""Small tracked runs behind the text of Sections 4 to 7.

example        One series of the plucking model at 2 percent inflation (the first of the run of the model
               section) with its true cycle and three estimated cycles: Hodrick-Prescott, the trend with an
               absolute fit at the same roughness, and Hamilton's regression. For a figure.
reversibility  For each model design, the skewness of the true cycle and of its change over one and over
               eight quarters, on the interior quarters that every filter is scored on. Hamilton's residual
               is close to the change of output over two years, so the last column says how much skewness
               is left for his filter to find.

unrate         The diagnostic on the US unemployment rate to 2019Q4 with two other choices of the user: a
               smoothing parameter of 100,000 in place of 1,600, and the log of the rate in place of its
               level. The first row repeats the run of qhp.usother and is timed, which gives the cost of
               one set of p-values.

linear         A linear filter with the inputs of the learned filter of qhp.learned (the 81-quarter window
               and two numbers for the series), fitted by least squares to the same training series and
               scored on the same test series and quarters. It is the benchmark that says how much of the
               gain of the net is that of any filter fitted to the models, and how much is nonlinear.

hp_constant    The Hodrick-Prescott cycle plus a constant times its standard deviation, with the constant fitted
               on the training series of the learned filters, in the interior of the sample and at its last
               quarter, with all seven models and with the model of the test design left out. It is the
               benchmark that says how much of the gain of a fitted filter is the average level of the cycles
               of the models. With the mean error removed the estimate is the Hodrick-Prescott cycle.

hns            Why the lower-bound model without the bound has a positively skewed output: the skewness of
               log output and of log consumption over a long simulation, with and without the bound, and
               the correlation of output with the share of it that is spent on changing prices.

rwtrend        The tests of symmetry, the absolute fit and testing before repairing when the trend is a random
               walk with drift in place of the trend of the text, for the plucking model at 2 percent
               inflation and the lower-bound model. The cycles are those of the tracked series and the
               trends those of qhp.modeltrend. A wild bootstrap for every series, at 200 and 304 quarters.

    python -m qhp.extras example
    python -m qhp.extras rwtrend [series per design] [B] [workers]
    python -m qhp.extras hns
    python -m qhp.extras reversibility [series per design] [workers]
    python -m qhp.extras unrate [B]
    python -m qhp.extras linear [n_train per family] [n_test per design] [workers]
    python -m qhp.extras linear_end [n_train per family] [n_test per design] [workers]
    python -m qhp.extras hp_constant [n_train per family] [n_test per design] [n_test at the end] [workers]

Writes results/repairs/example_series.csv, results/repairs/hns_skewness.csv, results/repairs/reversibility.csv,
results/asymtest/us_unrate_robust.csv, results/asymtest/rwtrend_raw.csv.gz and rwtrend_summary.csv, and
results/learned/linear.csv, linear_end.csv and hp_constant.csv.
"""
from __future__ import annotations

import sys
import warnings
from multiprocessing import Pool

import numpy as np
import pandas as pd
from scipy.stats import skew

from . import modelsection as M
from .filters import hp_filter, match_roughness
from .hamilton import hamilton_filter
from .modelrepairs import OUT, designs
from .simsection import K, _single_thread


def example(design_id="dns_pi2", rep=0):
    d = next(x for x in designs() if x["id"] == design_id)
    sim = M.draw(d, rep)
    y = sim["y"]
    c = sim["natural"] + sim["gap"]
    out = pd.DataFrame(dict(quarter=np.arange(y.size), y=y, true=c, hp=hp_filter(y, 1600.0)[1],
                            median=match_roughness(y, 0.5)[2], hamilton=hamilton_filter(y, 8, 4, None)[1]))
    out.insert(0, "design", design_id)
    OUT.mkdir(parents=True, exist_ok=True)
    out.to_csv(OUT / "example_series.csv", index=False, float_format="%.5f")
    return out


def _rev(args):
    design, rep = args
    warnings.filterwarnings("ignore")
    sim = M.draw(design, rep)
    c = sim["natural"] + sim["gap"]
    s = slice(K, c.size - K)
    d1, d8 = c[1:] - c[:-1], c[8:] - c[:-8]
    return dict(design=design["id"], rep=rep, skew_cycle=skew(c[s]), skew_d1=skew(d1[K - 1:c.size - K - 1]),
                skew_d8=skew(d8[K - 8:c.size - K - 8]))


def reversibility(n_rep=300, workers=2):
    rows = []
    for d in designs():
        with Pool(workers, initializer=_single_thread) as p:
            rows += p.map(_rev, [(d, r) for r in range(n_rep)], chunksize=10)
        print(d["id"], "done", flush=True)
    df = pd.DataFrame(rows)
    g = df.groupby("design", sort=False)
    out = g[["skew_cycle", "skew_d1", "skew_d8"]].mean()
    for col in ("skew_cycle", "skew_d1", "skew_d8"):
        out[col + "_se"] = g[col].std(ddof=1) / np.sqrt(g[col].count())
    out.insert(0, "n", g["rep"].count())
    out.reset_index().to_csv(OUT / "reversibility.csv", index=False, float_format="%.4f")
    return out


RW_DESIGNS = ("dns_pi2", "hns_elb")


def _rw_one(args):
    from . import asymtest as A
    from . import fullboot as FB
    from .modeltrend import new_trend
    did, rep, B = args
    warnings.filterwarnings("ignore")
    d = next(x for x in designs() if x["id"] == did)
    sim = M.draw(d, rep)
    c = sim["natural"] + sim["gap"]
    y = new_trend("rw", c.size, rep) + c
    sl = slice(K, c.size - K)
    rm = lambda e: float(np.sqrt(((e[sl] - c[sl]) ** 2).mean()))
    hp = hp_filter(y, 1600.0)[1]
    base = dict(design=did, rep=rep, true_skew=skew(c), true_mean=c.mean(), skew_hp=skew(hp), rmse_hp=rm(hp),
                rmse_med=rm(match_roughness(y, 0.5)[2]), rmse_q80=rm(match_roughness(y, 0.8)[2]), mean_err_hp=float((hp[sl] - c[sl]).mean()))
    rows = []
    for L in (200, 304):
        yl = y[-L:]
        rng = np.random.default_rng([20261214, 12, RW_DESIGNS.index(did), rep, L])
        a = FB.four(yl)
        fit = A.sieve_fit(yl)
        g = a["lam"] if np.isfinite(a["lam"]) else None
        b = pd.DataFrame([FB.four(A.sieve_null_wild(yl, rng, fit), g) for _ in range(B)])
        for k in FB.KEEP:
            x = b[k].to_numpy()
            x = x[np.isfinite(x)]
            v = a[k]
            ok = np.isfinite(v) and x.size >= B // 2
            rows.append(dict(base, T=L, stat=k, value=v,
                             p_two=(1 + (np.abs(x - x.mean()) >= abs(v - x.mean())).sum()) / (x.size + 1) if ok else np.nan,
                             p_low=(1 + (x <= v).sum()) / (x.size + 1) if ok else np.nan))
    return rows


def rwtrend(n=125, B=399, workers=6):
    from . import asymtest as A
    with Pool(workers, initializer=_single_thread) as p:
        out = p.map(_rw_one, [(d, r, B) for d in RW_DESIGNS for r in range(n)], chunksize=1)
    raw = pd.DataFrame([r for x in out for r in x])
    raw.to_csv(A.OUT / "rwtrend_raw.csv.gz", index=False, float_format="%.6f")
    rows = []
    for (did, T, stat), g in raw.groupby(["design", "T", "stat"], sort=False):
        g = g[g["p_two"].notna()]
        hp, q80, med = g["rmse_hp"].to_numpy(), g["rmse_q80"].to_numpy(), g["rmse_med"].to_numpy()
        rej = (g["p_low"] <= 0.05).to_numpy()
        tested = np.where(rej, q80, hp)
        r2 = float((g["p_two"] <= 0.05).mean())
        rows.append(dict(design=did, T=T, stat=stat, n=len(g), B=B, true_skew=g["true_skew"].mean(), skew_hp=g["skew_hp"].mean(),
                         mean_err_hp=g["mean_err_hp"].mean(), mean_true=g["true_mean"].mean(), mean_stat=g["value"].mean(),
                         reject_two_05=r2, se_two_05=float(np.sqrt(r2 * (1 - r2) / len(g))), reject_low_05=float(rej.mean()),
                         med_always=med.mean() / hp.mean(), med_always_se=(med - hp).std(ddof=1) / np.sqrt(len(g)) / hp.mean(),
                         q80_always=q80.mean() / hp.mean(), q80_if=tested.mean() / hp.mean(),
                         q80_gain=(tested - q80).mean() / hp.mean(), q80_gain_se=(tested - q80).std(ddof=1) / np.sqrt(len(g)) / hp.mean()))
    res = pd.DataFrame(rows)
    res.to_csv(A.OUT / "rwtrend_summary.csv", index=False, float_format="%.4f")
    return res


def hns(T=400_000):
    """Output is consumption plus the cost of changing prices, Y = C + phi / 2 (Pi - 1)^2 Y. With a target of
    2 percent the cost rises with inflation, so it is high in booms."""
    from . import hns as H
    rows = []
    for design, p in (("hns_free", H.HNSParams().without_bound()), ("hns_elb", H.HNSParams())):
        sol = H.solution(p)
        m = H.simulate_paths(T, np.random.default_rng([20261214, 7]), sol, p)
        C = H._interp(m["delta"], sol.grid, sol.C)
        cost = 1.0 - C / m["Y"]
        rows.append(dict(design=design, T=T, skew_y=skew(np.log(m["Y"])), skew_c=skew(np.log(C)), cost_share=100 * cost.mean(),
                         corr_cost_y=np.corrcoef(cost, np.log(m["Y"]))[0, 1]))
    r = pd.DataFrame(rows)
    r.to_csv(OUT / "hns_skewness.csv", index=False, float_format="%.4f")
    return r


def _stats(y, lam):
    """The three statistics of the text at a smoothing parameter lam (qhp.asymtest.statistics has 1,600)."""
    from . import asymtest as A
    c = hp_filter(y, lam)[1]
    return {"l1l2": match_roughness(y, 0.5, lam_hp=lam)[2].mean() / c.std(), "triples_hp": A.triples(c),
            "skew_hp": skew(c)}


def unrate(B=999):
    """The unemployment rate, 1948Q1 to 2019Q4, sign changed: level at 1,600 (as qhp.usother), level at
    100,000, and 100 times the log at 1,600. Wild bootstrap, the seed and the draws of qhp.usother."""
    import time
    from . import asymtest as A
    from .usother import DATA
    u = pd.read_csv(DATA, index_col="quarter").loc["1948Q1":"2019Q4", "unrate"]
    rows = []
    for variant, y, lam in (("level_1600", -u.to_numpy(), 1600.0), ("level_100000", -u.to_numpy(), 1e5),
                            ("log_1600", -100 * np.log(u.to_numpy()), 1600.0)):
        t0 = time.perf_counter()
        rng = np.random.default_rng([A.SEED, 2, 0])
        a = _stats(y, lam)
        fit = A.sieve_fit(y)
        b = pd.DataFrame([_stats(A.sieve_null_wild(y, rng, fit), lam) for _ in range(B)])
        secs = time.perf_counter() - t0
        for k, v in a.items():
            x = b[k].to_numpy()
            rows.append(dict(variant=variant, stat=k, value=v, n=y.size, B=B, seconds=secs,
                             p_two_sided=(1 + (np.abs(x - x.mean()) >= abs(v - x.mean())).sum()) / (B + 1),
                             p_deep_slumps=(1 + (x <= v).sum()) / (B + 1)))
        print(variant, round(secs), {k: round(v, 3) for k, v in a.items()}, flush=True)
    r = pd.DataFrame(rows)
    r.to_csv(A.OUT / "us_unrate_robust.csv", index=False, float_format="%.4f")
    return r


def _lin_test(args):
    """One tracked test series of the learned run: inputs, scale, truth and the Hodrick-Prescott cycle."""
    from . import learned as L
    did, rep = args
    sim = M.draw(L._D[did], rep)
    y, dev = sim["y"], sim["natural"] + sim["gap"]
    X, s = L.features(y)
    sl = slice(L.K, y.size - L.K)
    return did, X, s, dev[sl], hp_filter(y, 1600.0)[1][sl]


def linear(n_train=800, n_test=200, workers=3):
    """Least squares on the training series of qhp.learned, for its four training mixes."""
    from . import learned as L
    L._init()
    with Pool(workers, initializer=L._init) as pool:
        train = {f: pool.map(L.train_series, [(f, i) for i in range(n_train)], chunksize=10) for f in L.FAMILIES}
        tests = pool.map(_lin_test, [(d, r) for d in L._D for r in range(n_test)], chunksize=5)
    skewed = [d for d in L._D if d not in L.SYMMETRIC]
    mixes = [("all", None, None), ("symmetric", list(L.SYMMETRIC), None), ("skewed", skewed, None)] + \
            [(f"without {f}", None, f) for f in L.FAMILIES]
    coef = {}
    for name, only, without in mixes:
        rows = [(X, t) for fam in L.FAMILIES if fam != without for did, X, t in train[fam] if only is None or did in only]
        X = np.vstack([a for a, _ in rows]).astype(float)
        Y = np.concatenate([b for _, b in rows]).astype(float)
        mu, sd = X.mean(0), X.std(0)
        Z = np.column_stack([np.ones(len(Y)), (X - mu) / sd])
        b = np.linalg.solve(Z.T @ Z + 1e-6 * len(Y) * np.eye(Z.shape[1]), Z.T @ Y)     # a ridge of 1e-6: the window has rank 79
        coef[name] = (mu, sd, b)
        print(name, len(Y), flush=True)

    def predict(name, X):
        mu, sd, b = coef[name]
        return b[0] + ((X.astype(float) - mu) / sd) @ b[1:]

    rows = []
    for did, X, s, c, hp in tests:
        fam = L._D[did]["model"]
        est = {"HP": hp, "linear, all": predict("all", X) * s, "linear, family left out": predict(f"without {fam}", X) * s,
               "linear, symmetric designs": predict("symmetric", X) * s, "linear, skewed designs": predict("skewed", X) * s}
        for name, e in est.items():
            err = e - c
            rows.append(dict(design=did, estimate=name, rmse=np.sqrt((err ** 2).mean()), mean_err=err.mean(), sd_err=err.std()))
    raw = pd.DataFrame(rows)
    out = []
    for did, g in raw.groupby("design", sort=False):
        base = g[g["estimate"] == "HP"]["rmse"].to_numpy()
        base_c = g[g["estimate"] == "HP"]["sd_err"].to_numpy()
        for name, x in g.groupby("estimate", sort=False):
            diff = x["rmse"].to_numpy() - base
            out.append(dict(design=did, estimate=name, n=len(x), rmse=x["rmse"].mean(), vs_hp=x["rmse"].mean() / base.mean(),
                            vs_hp_se=diff.std(ddof=1) / np.sqrt(len(x)) / base.mean(), mean_err=x["mean_err"].mean(),
                            vs_hp_c=x["sd_err"].mean() / base_c.mean()))     # the ratio with the mean error of each series removed
    out = pd.DataFrame(out)
    out.to_csv(L.OUT / "linear.csv", index=False, float_format="%.4f")
    return out


def linear_end(n_train=800, n_test=300, workers=3):
    """Least squares on the training windows of the one-sided network of qhp.learnedrealtime, on all models and
    with the model of the test design left out, scored at the last quarter of the four cut samples."""
    from . import learned as L
    from . import learnedrealtime as E
    L._init()
    with Pool(workers, initializer=L._init) as pool:
        train = {f: pool.map(E.train_series, [(f, i) for i in range(n_train)], chunksize=10) for f in L.FAMILIES}
        tests = [r for x in pool.map(E.test_series, [(d, r) for d in L._D for r in range(n_test)], chunksize=5) for r in x]
    coef = {}
    for without in (None,) + tuple(L.FAMILIES):
        rows = [(X, t) for fam in L.FAMILIES if fam != without for _, X, t in train[fam]]
        X = np.vstack([a for a, _ in rows]).astype(float)
        Y = np.concatenate([b for _, b in rows]).astype(float)
        mu, sd = X.mean(0), X.std(0)
        Z = np.column_stack([np.ones(len(Y)), (X - mu) / sd])
        coef[without] = (mu, sd, np.linalg.solve(Z.T @ Z + 1e-6 * len(Y) * np.eye(Z.shape[1]), Z.T @ Y))
        print(without, len(Y), flush=True)

    def predict(key, x):
        mu, sd, b = coef[key]
        return float(b[0] + ((x.astype(float) - mu) / sd) @ b[1:])

    rows = []
    for did, r, n, x, sc, hp, c, _ in tests:
        fam = L._D[did]["model"]
        for name, e in (("HP", hp), ("linear, all", predict(None, x) * sc), ("linear, family left out", predict(fam, x) * sc)):
            rows.append(dict(design=did, rep=r, end=n, estimate=name, err=e - c))
    raw = pd.DataFrame(rows)
    out = []
    for did, g in raw.groupby("design", sort=False):
        hp = g[g["estimate"] == "HP"].set_index(["rep", "end"])["err"]
        for name, x in g.groupby("estimate", sort=False):
            e = x.set_index(["rep", "end"])["err"]
            ratio, se = E._ratio(e, hp.reindex(e.index))
            out.append(dict(design=did, scope="four dates", estimate=name, n=len(x), rmse=np.sqrt((e ** 2).mean()), vs_hp=ratio,
                            vs_hp_se=se, mean_err=e.mean()))
    out = pd.DataFrame(out)
    out.to_csv(L.OUT / "linear_end.csv", index=False, float_format="%.4f")
    return out


def _const_train(args):
    """One training series of qhp.learned: the error of the Hodrick-Prescott cycle in units of its standard
    deviation, summed over the quarters with a full window and over the end dates of qhp.learnedrealtime."""
    from . import learned as L
    from . import learnedrealtime as E
    fam, i = args
    _, y, dev, _ = L.train_draw(fam, i)
    c = hp_filter(y, 1600.0)[1]
    a = ((dev - c) / c.std())[L.K:y.size - L.K]
    rng = np.random.default_rng([L.SEED, 7, L.FAMILIES.index(fam), i])      # the end dates of E.train_series
    b = []
    for n in range(E.FIRST + int(rng.integers(E.STEP)), y.size + 1, E.STEP):
        _, s, hp = E.features_end(y, n)
        b.append((dev[n - 1] - hp) / s)
    return fam, a.sum(), a.size, float(np.sum(b)), len(b)


def _const_test(args):
    """One tracked test series: what is needed to score HP plus a constant times its standard deviation."""
    from . import learned as L
    from . import learnedrealtime as E
    did, rep, interior = args
    sim = M.draw(L._D[did], rep)
    y, dev = sim["y"], sim["natural"] + sim["gap"]
    out = dict(design=did, rep=rep)
    if interior:
        c = hp_filter(y, 1600.0)[1]
        e = (c - dev)[L.K:y.size - L.K]
        out.update(s=c.std(), m=e.mean(), q=(e ** 2).mean())
    for n in E.ENDS:
        _, s, hp = E.features_end(y, n)
        out[f"s{n}"], out[f"e{n}"] = s, hp - dev[n - 1]
    return out


def hp_constant(n_train=800, n_test=200, n_end=300, workers=3):
    """The Hodrick-Prescott cycle plus a constant, as a benchmark for the trained filters of qhp.learned and
    qhp.learnedrealtime. The constant is in units of the standard deviation of the Hodrick-Prescott cycle of the
    series, the unit of the target of the networks, and is the mean error of the Hodrick-Prescott cycle with the
    sign changed over the training series: over the quarters with a full window for the interior, over the end
    dates of the one-sided network for the last quarter. It is fitted on all seven models and with the model of
    the test design left out, and scored on the test series of the two runs. With the mean error of each series
    removed the estimate is the Hodrick-Prescott cycle, so that ratio is one by construction."""
    from . import learned as L
    from . import learnedrealtime as E
    L._init()
    with Pool(workers, initializer=L._init) as pool:
        train = pool.map(_const_train, [(f, i) for f in L.FAMILIES for i in range(n_train)], chunksize=10)
        tests = pd.DataFrame(pool.map(_const_test, [(d, r, r < n_test) for d in L._D for r in range(max(n_test, n_end))], chunksize=5))
    tr = pd.DataFrame(train, columns=["fam", "a", "na", "b", "nb"]).groupby("fam").sum()

    def const(part, without):
        x = tr.drop(index=without) if without else tr
        return float(x["a"].sum() / x["na"].sum()) if part == "interior" else float(x["b"].sum() / x["nb"].sum())

    out = []
    for did, g in tests.groupby("design", sort=False):
        fam = L._D[did]["model"]
        g = g.set_index("rep")
        gi = g[g["q"].notna()]
        base = np.sqrt(gi["q"])
        for name, k in (("HP", 0.0), ("HP plus constant, all", const("interior", None)), ("HP plus constant, family left out", const("interior", fam))):
            rmse = np.sqrt(gi["q"] + 2 * k * gi["s"] * gi["m"] + (k * gi["s"]) ** 2)
            diff = rmse - base
            out.append(dict(design=did, part="interior", estimate=name, n=len(gi), constant=k, rmse=rmse.mean(), vs_hp=rmse.mean() / base.mean(),
                            vs_hp_se=diff.std(ddof=1) / np.sqrt(len(gi)) / base.mean(), mean_err=(gi["m"] + k * gi["s"]).mean()))
        ge = g[g.index < n_end]
        hp = pd.concat({n: ge[f"e{n}"] for n in E.ENDS}, names=["end", "rep"]).swaplevel()
        sc = pd.concat({n: ge[f"s{n}"] for n in E.ENDS}, names=["end", "rep"]).swaplevel()
        for name, k in (("HP", 0.0), ("HP plus constant, all", const("end", None)), ("HP plus constant, family left out", const("end", fam))):
            e = hp + k * sc
            ratio, se = E._ratio(e, hp)
            out.append(dict(design=did, part="end", estimate=name, n=len(e), constant=k, rmse=np.sqrt((e ** 2).mean()), vs_hp=ratio, vs_hp_se=se,
                            mean_err=e.mean()))
    out = pd.DataFrame(out)
    out.to_csv(L.OUT / "hp_constant.csv", index=False, float_format="%.4f")
    return out


if __name__ == "__main__":
    if sys.argv[1:2] == ["hp_constant"]:
        r = hp_constant(*[int(x) for x in sys.argv[2:]])
        for part in ("interior", "end"):
            print(part)
            print(r[r["part"] == part].pivot(index="design", columns="estimate", values="vs_hp").round(3).to_string())
    elif sys.argv[1:2] == ["linear_end"]:
        r = linear_end(*[int(x) for x in sys.argv[2:]])
        print(r.pivot(index="design", columns="estimate", values="vs_hp").round(3).to_string())
    elif sys.argv[1:2] == ["example"]:
        print(example().describe().round(2).to_string())
    elif sys.argv[1:2] == ["reversibility"]:
        a = [int(x) for x in sys.argv[2:]]
        print(reversibility(*a).round(3).to_string())
    elif sys.argv[1:2] == ["rwtrend"]:
        r = rwtrend(*[int(x) for x in sys.argv[2:]])
        print(r.drop(columns=["B", "med_always_se", "se_two_05"]).round(3).to_string())
    elif sys.argv[1:2] == ["hns"]:
        print(hns().round(3).to_string())
    elif sys.argv[1:2] == ["linear"]:
        r = linear(*[int(x) for x in sys.argv[2:]])
        print(r.pivot(index="design", columns="estimate", values="vs_hp").round(2).to_string())
        print(r.pivot(index="design", columns="estimate", values="mean_err").round(2).to_string())
    elif sys.argv[1:2] == ["unrate"]:
        print(unrate(*[int(x) for x in sys.argv[2:]]).round(3).to_string())
    else:
        print(__doc__)
