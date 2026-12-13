"""A diagnostic for asymmetry in one series: candidate statistics, a null with symmetry imposed, and the
size and power of each candidate on the simulated and published designs.

The question the diagnostic answers is whether a user of a trend-cycle filter should worry that the cycle
is asymmetric. It is a test of a shape. It cannot say where the level of the cycle is, which one series does
not identify.

Statistics, each computed from the series alone (c is the Hodrick-Prescott cycle at 1600):

    skew_hp      skewness of c (deepness, Sichel 1993)
    triples_hp   triples statistic of c (Randles, Fligner, Policello and Wolfe 1980)
    medgap_hp    (mean - median) / s.d. of c (Cabilio and Masaro 1996)
    pos_hp       share of quarters with c above zero, minus one half (sign test)
    mode_hp      (mean - mode) / s.d. of c, mode from a kernel density
    l1l2         mean of the median-trend cycle over the s.d. of c: the trend with an absolute fit against
                 the trend with a squared fit, both as rough as the HP trend. The HP cycle has mean zero,
                 so this is the average distance between the two trends
    trev_hp      time reversibility of c: sum over lags 1 to 4 of mean(c_t^2 c_{t-k}) - mean(c_t c_{t-k}^2),
                 over the cubed s.d. (Ramsey and Rothman 1996)
    skew_ham     skewness of Hamilton's residual (h = 8, p = 4)
    skew_d1      skewness of the quarterly change of the series (steepness; DeLong and Summers 1986)
    skew_d8      skewness of the eight-quarter change of the series

All are signed so that deep slumps (a cycle with negative skewness) give a negative value.

Null: an autoregressive sieve in first differences with symmetrised residuals, in the manner of Psaradakis
and Vavra (2018) for stationary series. The change of the series is fitted by an autoregression whose
order is chosen by AIC; its centred residuals are resampled with a random sign; the changes are rebuilt
and cumulated from the first observation. The bootstrap series is a linear process with symmetric
innovations and the estimated linear dynamics of the data, so every statistic above has a distribution
centred on zero in it, whatever the data.

Monte Carlo: one bootstrap series per simulated series (the "warp-speed" method of Giacomini, Politis and
White 2013). Critical values for a design and sample length are the quantiles of the statistic over the
bootstrap series of that design; the rejection rate is the share of the actual series beyond them.
`check_warp` compares this with a full bootstrap for each series on a few designs.

    python -m qhp.asymtest [n sim] [n published] [workers]       (from letter/; OMP_NUM_THREADS=1)

Writes results/asymtest/raw_<design>.csv.gz (one row per series, length and statistic: actual and
bootstrap value) and results/asymtest/summary.csv. Resumable by design.
"""
from __future__ import annotations

import sys
import warnings
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.signal import lfilter
from scipy.stats import skew

from . import modelsection as M
from . import simsection as S
from .filters import FilterError, hp_filter, match_roughness
from .hamilton import hamilton_filter
from .modelrepairs import designs as published_designs
from .modelrepairs import kde_mode

OUT = Path(__file__).resolve().parent.parent / "results" / "asymtest"
LENGTHS = (120, 200, None)          # None: the whole series
STATS = ("skew_hp", "triples_hp", "medgap_hp", "pos_hp", "mode_hp", "l1l2", "trev_hp", "skew_ham", "skew_d1", "skew_d8")
SEED = 20261217


def triples(x):
    """Triples statistic: the mean over triples of sign(x_i + x_j - 2 x_k), each member taken as k in turn."""
    n = x.size
    i, j = np.triu_indices(n, 1)
    s = np.sort(x[i] + x[j])
    hi = s.size - np.searchsorted(s, 2.0 * x, side="right")
    lo = np.searchsorted(s, 2.0 * x, side="left")
    xs = np.sort(x)
    gt = n - np.searchsorted(xs, x, side="right")          # pairs that contain k itself
    lt = np.searchsorted(xs, x, side="left")
    return float(((hi - gt) - (lo - lt)).sum() / (n * (n - 1) * (n - 2) / 2.0))


def time_reversibility(c, lags=4):
    g = sum(np.mean(c[k:] ** 2 * c[:-k]) - np.mean(c[k:] * c[:-k] ** 2) for k in range(1, lags + 1))
    return g / c.std() ** 3


def statistics(y, heavy=True):
    """All statistics for one series."""
    c = hp_filter(y, 1600.0)[1]
    sd = c.std()
    out = {"skew_hp": skew(c), "triples_hp": triples(c), "medgap_hp": (c.mean() - np.median(c)) / sd,
           "pos_hp": 0.5 - (c > 0).mean(), "mode_hp": (c.mean() - kde_mode(c)) / sd, "trev_hp": time_reversibility(c)}
    if heavy:
        try:
            out["l1l2"] = match_roughness(y, 0.5)[2].mean() / sd
        except FilterError:                      # the roughness of the median trend moves in steps; rare
            out["l1l2"] = np.nan
    h = hamilton_filter(y, 8, 4)[1]
    out["skew_ham"] = skew(h[np.isfinite(h)])
    out["skew_d1"] = skew(np.diff(y))
    out["skew_d8"] = skew(y[8:] - y[:-8])
    return out


def rule_statistics(y):
    """Statistics of a second run. Two need quantile trends (slower): the gain of the likelihood rule on the
    two-sided grid, signed (negative when the chosen quantile is above one half), and the quantile-band
    asymmetry [(x80 - x50) - (x50 - x20)] / (x80 - x20) of the trends at 0.2, 0.5 and 0.8, averaged over
    time. The others are the skewness of the HP cycle at smoothing parameters of 6400, 25600 and 102400."""
    from .diagnostics import ald_criterion
    from .modelrepairs import TAUS
    q, crit = {}, {}
    try:
        for t in TAUS:
            _, x, c = match_roughness(y, t)
            q[t], crit[t] = x, ald_criterion(c, t)
    except FilterError:
        return {k: np.nan for k in ("ald", "skew_hp_6400", "skew_hp_25600", "skew_hp_102400", "band")}
    best = max(TAUS, key=lambda t: crit[t])
    out = {"ald": float(np.sign(0.5 - best) * (crit[best] - crit[0.5]))}
    for lam in (6400, 25600, 102400):                      # skewness of the HP cycle at a larger smoothing parameter
        out[f"skew_hp_{lam}"] = float(skew(hp_filter(y, float(lam))[1]))
    lo, hi = min(TAUS, key=lambda t: abs(t - 0.2)), min(TAUS, key=lambda t: abs(t - 0.8))
    out["band"] = float(np.mean((q[hi] - q[0.5]) - (q[0.5] - q[lo])) / np.mean(q[hi] - q[lo]))
    return out


def sieve_fit(y, hmax=12):
    """Autoregression for the change of the series, order by AIC. Returns (mean change, coefficients,
    centred residuals)."""
    d = np.diff(y)
    mu = d.mean()
    z = d - mu
    n = z.size
    X = np.column_stack([z[hmax - k - 1:n - k - 1] for k in range(hmax)])
    t = z[hmax:]
    best = None
    for h in range(1, hmax + 1):
        b = np.linalg.lstsq(X[:, :h], t, rcond=None)[0]
        e = t - X[:, :h] @ b
        aic = t.size * np.log(e.var()) + 2 * h
        if best is None or aic < best[0]:
            best = (aic, b, e)
    _, b, e = best
    while np.abs(np.roots(np.concatenate([[1.0], -b]))).max() >= 0.999:      # keep the bootstrap changes stationary
        b = b * 0.98 ** np.arange(1, b.size + 1)
    return mu, b, e - e.mean()


def sieve_null(y, rng, fit=None):
    """One series with the linear dynamics of y and symmetry imposed."""
    mu, b, e = fit if fit is not None else sieve_fit(y)
    n = y.size - 1
    eps = e[rng.integers(e.size, size=n + 100)] * rng.choice([-1.0, 1.0], size=n + 100)
    z = lfilter([1.0], np.concatenate([[1.0], -b]), eps)[100:]
    return np.concatenate([[y[0]], y[0] + np.cumsum(mu + z)])


def sieve_null_wild(y, rng, fit=None, hmax=12):
    """As sieve_null, with each residual kept at its own date and given a random sign. Symmetry is imposed
    and a variance that changes over time is kept (a wild bootstrap with Rademacher weights). The first
    hmax changes are the observed ones with one common random sign."""
    mu, b, e = fit if fit is not None else sieve_fit(y, hmax)
    z = np.diff(y) - mu
    eps = e * rng.choice([-1.0, 1.0], size=e.size)
    out = np.empty(z.size)
    out[:hmax] = z[:hmax] * rng.choice([-1.0, 1.0])
    h = b.size
    for t in range(hmax, z.size):
        out[t] = out[t - h:t][::-1] @ b + eps[t - hmax]
    return np.concatenate([[y[0]], y[0] + np.cumsum(mu + out)])


ROBUST = ("vol_break_k000", "vol_garch_k000", "fat_tails_k000", "vol_break_k100", "vol_garch_k100", "fat_tails_k100",
          "plain_k000", "plain_k100")


def robust_series(design, rep, T=304):
    """The simulated process of qhp/dgp.py (I(2) trend) with innovations of the cycle that are symmetric and
    not identically normal: a standard deviation that halves at mid-sample (vol_break), GARCH(1,1) with
    coefficients 0.15 and 0.80 (vol_garch), Student t with four degrees of freedom (fat_tails), or the
    normal innovations of the base design (plain). The suffix gives kappa (k000 symmetric, k100 plucking)."""
    from .dgp import Calibration
    cal = Calibration()
    rng = np.random.default_rng([SEED, 4, rep])
    kind, kappa = design.rsplit("_k", 1)[0], int(design[-3:]) / 100
    u = rng.normal(size=T + 200)
    shocks = rng.normal(size=T)
    if kind == "vol_break":
        sd = np.where(np.arange(T + 200) < 200 + T // 2, 4 / 3, 2 / 3)
        eps = u * sd / np.sqrt((16 / 9 + 4 / 9) / 2)
    elif kind == "vol_garch":
        a, bb = 0.15, 0.80
        eps, hv = np.empty(T + 200), 1.0
        for t in range(T + 200):
            eps[t] = np.sqrt(hv) * u[t]
            hv = (1 - a - bb) + a * eps[t] ** 2 + bb * hv
    elif kind == "fat_tails":
        eps = rng.standard_t(4, size=T + 200) / np.sqrt(2.0)
    elif kind == "plain":
        eps = u
    else:
        raise ValueError(design)
    z = lfilter([1.0], [1.0, -cal.rho], cal.sigma_eps * eps)[200:]
    c = np.where(z > 0.0, (1.0 - kappa) * z, z)
    tr = np.cumsum(cal.g0 + np.cumsum(cal.sigma_zeta * shocks))
    return tr + c, c


def _robust_one(args):
    design, rep = args
    warnings.filterwarnings("ignore")
    y, c = robust_series(design, rep)
    rng = np.random.default_rng([SEED, 5, rep])
    fit = sieve_fit(y)
    a, b, w = statistics(y), statistics(sieve_null(y, rng, fit)), statistics(sieve_null_wild(y, rng, fit))
    return [dict(design=design, rep=rep, stat=k, actual=a[k], boot=b[k], wild=w[k]) for k in a] + \
           [dict(design=design, rep=rep, stat="true_skew", actual=skew(c), boot=np.nan, wild=np.nan)]


def robust(n=500, workers=4, level=0.05):
    """Size and power when the innovations are symmetric but not identically distributed, with the null of
    `sieve_null` (residuals resampled) and of `sieve_null_wild` (residuals kept at their dates). Writes
    results/asymtest/robust_raw.csv.gz and robust_summary.csv."""
    with Pool(workers, initializer=_single_thread) as p:
        out = p.map(_robust_one, [(d, r) for d in ROBUST for r in range(n)], chunksize=5)
    df = pd.DataFrame([r for x in out for r in x])
    df.to_csv(OUT / "robust_raw.csv.gz", index=False, float_format="%.6f")
    return robust_summary(level)


def robust_summary(level=0.05):
    df = pd.read_csv(OUT / "robust_raw.csv.gz")
    rows = []
    for (d, stat), x in df[df["stat"] != "true_skew"].groupby(["design", "stat"], sort=False):
        a = x["actual"].dropna().to_numpy()
        row = dict(design=d, stat=stat, n=len(a), true_skew=df[(df["design"] == d) & (df["stat"] == "true_skew")]["actual"].mean(),
                   mean_stat=a.mean(), sd_stat=a.std())
        for null in ("boot", "wild"):
            b = x[null].dropna().to_numpy()
            lo, hi, lo1 = np.quantile(b, [level / 2, 1 - level / 2, level])
            row.update({f"sd_{null}": b.std(), f"reject_{null}": ((a < lo) | (a > hi)).mean(), f"reject_low_{null}": (a < lo1).mean()})
        rows.append(row)
    s = pd.DataFrame(rows)
    s.to_csv(OUT / "robust_summary.csv", index=False, float_format="%.4f")
    return s


def _series(kind, design, rep):
    if kind == "sim":
        y, _, c = S.draw(design, rep)
        return y, c
    sim = M.draw(design, rep)
    return sim["y"], sim["natural"] + sim["gap"]


def one(args):
    kind, design, rep, which = args
    warnings.filterwarnings("ignore")
    y, c = _series(kind, design, rep)
    if which == "wild":
        b = statistics(sieve_null_wild(y, np.random.default_rng([SEED, 6, rep])))
        return [dict(design=design["id"], rep=rep, T=y.size, stat=k, wild=b[k]) for k in b]
    if which == "wildshort":
        rows = []
        for L in LENGTHS[:-1]:
            if L < y.size:
                b = statistics(sieve_null_wild(y[-L:], np.random.default_rng([SEED, 7, rep, L])))
                rows += [dict(design=design["id"], rep=rep, T=L, stat=k, wild=b[k]) for k in b]
        return rows
    rng = np.random.default_rng([SEED, rep])
    f = statistics if which == "raw" else rule_statistics
    rows = []
    for L in (LENGTHS if which == "raw" else (None,)):
        yl, cl = (y, c) if L is None else (y[-L:], c[-L:])
        if L is not None and L >= y.size:
            continue
        a = f(yl)
        b = f(sieve_null(yl, rng))
        for k in a:
            rows.append(dict(design=design["id"], rep=rep, T=yl.size, stat=k, actual=a[k], boot=b[k]))
        rows.append(dict(design=design["id"], rep=rep, T=yl.size, stat="true_skew", actual=skew(cl), boot=np.nan))
        rows.append(dict(design=design["id"], rep=rep, T=yl.size, stat="true_mean", actual=cl.mean(), boot=np.nan))
    return rows


def _single_thread():
    import os
    for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[k] = "1"
    warnings.filterwarnings("ignore")


def all_designs():
    return [("sim", d) for d in S.designs()] + [("pub", d) for d in published_designs()]


def run(n_sim=500, n_pub=300, workers=4, only=None, which="raw"):
    """which="raw": the ten statistics at three lengths. which="rules": the statistics of rule_statistics
    at full length (files rules_<design>.csv.gz), on the same series. which="wild": one series from
    sieve_null_wild for each series at full length (files wild_<design>.csv.gz); which="wildshort": the
    same at 120 and 200 quarters (files wildshort_<design>.csv.gz)."""
    OUT.mkdir(parents=True, exist_ok=True)
    for kind, d in all_designs():
        if only and not any(d["id"].startswith(o) for o in only):
            continue
        n = n_sim if kind == "sim" else n_pub
        f = OUT / f"{which}_{d['id']}.csv.gz"
        if f.exists() and pd.read_csv(f)["rep"].nunique() == n:
            continue
        with Pool(workers, initializer=_single_thread) as p:
            out = p.map(one, [(kind, d, r, which) for r in range(n)], chunksize=5)
        pd.DataFrame([r for x in out for r in x]).to_csv(f, index=False, float_format="%.6f")
        print(d["id"], "done", flush=True)


def summarise(level=0.05):
    """Rejection rates by design, sample length and statistic: two-sided at `level`, and one-sided against
    deep slumps (the lower tail) at `level`."""
    rows = []
    for kind, d in all_designs():
        f = OUT / f"raw_{d['id']}.csv.gz"
        if not f.exists():
            continue
        df = pd.read_csv(f)
        f2 = OUT / f"rules_{d['id']}.csv.gz"
        if f2.exists():
            r2 = pd.read_csv(f2)
            df = pd.concat([df, r2[~r2["stat"].isin(["true_skew", "true_mean"])]])
        f3 = OUT / f"wild_{d['id']}.csv.gz"
        wild = pd.read_csv(f3) if f3.exists() else None
        f4 = OUT / f"wildshort_{d['id']}.csv.gz"
        if wild is not None and f4.exists():
            wild = pd.concat([wild, pd.read_csv(f4)])
        for T, g in df.groupby("T"):
            truth = g[g["stat"].isin(["true_skew", "true_mean"])].groupby("stat")["actual"].mean()
            for stat, x in g[~g["stat"].isin(["true_skew", "true_mean"])].groupby("stat", sort=False):
                a, b = x["actual"].to_numpy(), x["boot"].to_numpy()
                failed = float(np.isnan(a).mean() + np.isnan(b).mean()) / 2
                a, b = a[~np.isnan(a)], b[~np.isnan(b)]
                lo, hi, lo1 = np.quantile(b, [level / 2, 1 - level / 2, level])
                row = dict(design=d["id"], kind=kind, T=T, stat=stat, n=len(a), failed=failed, true_skew=truth["true_skew"],
                           true_mean=truth["true_mean"], mean_stat=a.mean(), sd_stat=a.std(), sd_boot=b.std(), mean_boot=b.mean(),
                           reject=((a < lo) | (a > hi)).mean(), reject_low=(a < lo1).mean(),
                           reject_boot=((b < lo) | (b > hi)).mean())
                w = wild[(wild["T"] == T) & (wild["stat"] == stat)]["wild"].dropna().to_numpy() if wild is not None else np.array([])
                if w.size:                             # the null that keeps each residual at its date
                    lo, hi, lo1 = np.quantile(w, [level / 2, 1 - level / 2, level])
                    row.update(sd_wild=w.std(), reject_wild=((a < lo) | (a > hi)).mean(), reject_low_wild=(a < lo1).mean())
                rows.append(row)
    s = pd.DataFrame(rows)
    s.to_csv(OUT / "summary.csv", index=False, float_format="%.4f")
    return s


def apply(y, B=999, seed=0, wild=False):
    """The diagnostic on one series: each statistic, the bootstrap p-value against symmetry (two-sided) and
    against deep slumps (lower tail), from B series with symmetry imposed. wild=True keeps each residual at
    its date (sieve_null_wild)."""
    rng = np.random.default_rng([SEED, 2, seed])
    a = statistics(y)
    fit = sieve_fit(y)
    null = sieve_null_wild if wild else sieve_null
    b = pd.DataFrame([statistics(null(y, rng, fit)) for _ in range(B)])
    rows = []
    for k, v in a.items():
        x = b[k].to_numpy()
        rows.append(dict(stat=k, null="wild" if wild else "resampled", value=v, boot_mean=x.mean(), boot_sd=x.std(),
                         p_two_sided=(1 + (np.abs(x - x.mean()) >= abs(v - x.mean())).sum()) / (B + 1),
                         p_deep_slumps=(1 + (x <= v).sum()) / (B + 1)))
    return pd.DataFrame(rows), fit[1].size


def us(B=999):
    """U.S. real GDP, samples to 2019Q4 and to 2024Q4."""
    from .us import load
    d = load()
    out = []
    for end in ("2019-12-31", "2024-12-31"):
        y = d.loc[:end, "y"].to_numpy()
        for wild in (False, True):
            t, order = apply(y, B, wild=wild)
            out.append(t.assign(sample_end=end[:4] + "Q4", n=y.size, ar_order=order))
    r = pd.concat(out)
    OUT.mkdir(parents=True, exist_ok=True)
    r.to_csv(OUT / "us.csv", index=False, float_format="%.4f")
    return r


def check_warp(ids=("kappa_k000", "kappa_k050", "kappa_k100", "trend_rw_k000"), n=200, B=199, workers=4, name="check_full_bootstrap"):
    """A full bootstrap for each series (B series with symmetry imposed, statistics without the median
    trend) beside the warp-speed rate on the same series, whose critical values come from all the
    bootstrap series of the design in the main run. Two-sided, 5 percent, full length."""
    jobs = [(i, r, B) for i in ids for r in range(n)]
    with Pool(workers, initializer=_single_thread) as p:
        out = p.map(_full, jobs, chunksize=5)
    df = pd.DataFrame(out)
    rows = []
    for did, g in df.groupby("design", sort=False):
        raw = pd.read_csv(OUT / f"raw_{did}.csv.gz")
        raw = raw[raw["T"] == raw["T"].max()]
        for k in [c for c in g.columns if c not in ("design", "rep")]:
            x = raw[raw["stat"] == k]
            lo, hi = np.quantile(x["boot"].dropna(), [0.025, 0.975])
            a = x[x["rep"] < n]["actual"].to_numpy()
            rows.append(dict(design=did, stat=k, n=len(g), B=B, full=g[k].mean(), warp=((a < lo) | (a > hi)).mean()))
    res = pd.DataFrame(rows)
    res.to_csv(OUT / f"{name}.csv", index=False, float_format="%.4f")
    return res


def _full(args):
    did, rep, B = args
    kind, d = {x["id"]: (k, x) for k, x in all_designs()}[did]
    y, _ = _series(kind, d, rep)
    rng = np.random.default_rng([SEED, 1, rep])
    a = statistics(y, heavy=False)
    fit = sieve_fit(y)
    b = pd.DataFrame([statistics(sieve_null(y, rng, fit), heavy=False) for _ in range(B)])
    row = dict(design=did, rep=rep)
    for k, v in a.items():
        lo, hi = np.quantile(b[k].to_numpy(), [0.025, 0.975])
        row[k] = float(v < lo or v > hi)
    return row


if __name__ == "__main__":
    a = sys.argv[1:]
    n_sim = int(a[0]) if len(a) > 0 else 500
    n_pub = int(a[1]) if len(a) > 1 else 300
    w = int(a[2]) if len(a) > 2 else 4
    only = a[3].split(",") if len(a) > 3 and a[3] != "all" else None
    run(n_sim, n_pub, w, only, a[4] if len(a) > 4 else "raw")
    s = summarise()
    full = s[s["T"] == s.groupby("design")["T"].transform("max")]
    print(full.pivot(index="design", columns="stat", values="reject_wild" if a[4:5] in (["wild"], ["wildshort"]) else "reject").round(2).to_string())
