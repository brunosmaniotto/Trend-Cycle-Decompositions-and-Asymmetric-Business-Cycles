"""The diagnostic with a full bootstrap for every simulated series, at four sample lengths.

The main run (asymtest.run) uses the warp-speed method: one bootstrap series for each simulated series,
with critical values from the bootstrap series of the whole design. This run does what a user does. For
each simulated series it draws B series from the wild null (asymtest.sieve_null_wild), computes the
p-value of each statistic, and rejects when the p-value is at or below the level. Rejection rates are then
plain binomial frequencies with a standard error of sqrt(p (1 - p) / n).

Designs: four in which the cycle is symmetric (size) and four in which it is not (power); a second run
(`broad`) covers the fourteen other published designs. Lengths: the
last 120, 200 and 240 quarters and the whole series of 304. Statistics: the gap between the trend with an
absolute fit and the Hodrick-Prescott trend (l1l2), the triples statistic, the skewness of the
Hodrick-Prescott cycle, and the mean-minus-median statistic.

The series are those of the main run (same seeds), so the two sets of rates are comparable. The run is
cut in blocks of series and goes round the designs block by block, so that it can be stopped and resumed
and every design has the same number of series at any time.

    python -m qhp.fullboot [series per design] [B] [workers] [block]
    python -m qhp.fullboot broad [series per design] [B] [workers] [block]     the fourteen other published designs
    python -m qhp.fullboot extra [series per design] [B] [workers] [block]     eleven other simulated designs (EXTRA)
    python -m qhp.fullboot summary
"""
from __future__ import annotations

import sys
import warnings
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import skew

from . import asymtest as A
from . import permanent as PM
from .filters import FilterError, hp_filter, match_roughness, match_roughness_near

OUT = A.OUT / "full"
SIZE = ("kappa_k000", "trend_rw_k000", "kn_clark", "vol_garch_k000")
POWER = ("kappa_k050", "kappa_k100", "dns_pi2", "hns_elb")
FIRST = SIZE + POWER
# the other published designs, for a second run (python -m qhp.fullboot broad ...)
BROAD = ("dns_pi3", "dns_pi4", "af_base", "af_av", "sgu_g99", "sgu_g98", "sgu_g96", "hns_free", "gi_occ", "gi_lin",
         "gs_elb", "gs_free", "gs_high", "kn_pluck")
# a third run: symmetric cycles on which the null of the bootstrap is not true by construction or the trend
# is of another kind (straight line, broken line, a cycle with persistence 0.97, fat tails, a variance that
# breaks, a symmetric Markov-switching process, an asymmetric trend, one outlying quarter), and two designs
# with a fully asymmetric cycle behind a volatile trend
EXTRA = ("trend_linear_k000", "trend_breaks_k000", "length_r97_k000", "fat_tails_k000", "vol_break_k000", "ms_T200_p9_t00",
         "ms_k000", "skew_k000", "outlier_k000", "trend_rw_k100", "ms_k100")
# a fourth run: an asymmetric cycle and one quarter 8 percent lower in the same series, the case in which the
# three statistics are expected to part (python -m qhp.fullboot outlier ...)
OUTLIER = PM.WITH_OUTLIER
DESIGNS = FIRST + BROAD + EXTRA + OUTLIER  # the position in this list is part of the seed of a series: append only
LENGTHS = (120, 200, 240, 304)
KEEP = ("l1l2", "triples_hp", "skew_hp", "medgap_hp")
LEVELS = (0.05, 0.10)


def four(y, guess=None):
    """The four statistics of one series, and the smoothing parameter of the trend with an absolute fit.
    Without a guess the parameter is found as in asymtest.statistics. With one (the parameter of the series
    that the bootstrap draw comes from) the search starts there, which takes a third of the time; the gap
    then differs from that of the first search by 0.0001 on average and by 0.002 at most (on 216 draws),
    where its standard deviation across draws is about 0.07."""
    c = hp_filter(y, 1600.0)[1]
    sd = c.std()
    try:
        lam, _, cy = match_roughness(y, 0.5) if guess is None else match_roughness_near(y, 0.5, guess)
        gap = cy.mean() / sd
    except FilterError:
        gap, lam = np.nan, np.nan
    return dict(l1l2=gap, triples_hp=A.triples(c), skew_hp=skew(c), medgap_hp=(c.mean() - np.median(c)) / sd, lam=lam)


def series(design, rep):
    """(y, true cycle) of a design of the main run or of the robustness run of asymtest."""
    if design in A.ROBUST:
        out = A.robust_series(design, rep)
        return out[0], out[1]
    if design in PM.DESIGNS + PM.WITH_OUTLIER:
        out = PM.series(design, rep)
        return out[0], out[1]
    kind, d = {x["id"]: (k, x) for k, x in A.all_designs()}[design]
    return A._series(kind, d, rep)


def _one(args):
    design, rep, B = args
    warnings.filterwarnings("ignore")
    y, c = series(design, rep)
    rows = []
    for L in LENGTHS:
        if L > y.size:
            continue
        yl, cl = y[-L:], c[-L:]
        rng = np.random.default_rng([A.SEED, 11, DESIGNS.index(design), rep, L])
        a = four(yl)
        fit = A.sieve_fit(yl)
        g = a["lam"] if np.isfinite(a["lam"]) else None
        b = pd.DataFrame([four(A.sieve_null_wild(yl, rng, fit), g) for _ in range(B)])
        for k in KEEP:
            x = b[k].to_numpy()
            x = x[np.isfinite(x)]
            v = a[k]
            if not np.isfinite(v) or x.size < B // 2:
                p2 = pl = np.nan
            else:
                p2 = (1 + (np.abs(x - x.mean()) >= abs(v - x.mean())).sum()) / (x.size + 1)
                pl = (1 + (x <= v).sum()) / (x.size + 1)
            rows.append(dict(design=design, rep=rep, T=L, stat=k, value=v, p_two=p2, p_low=pl,
                             true_skew=skew(cl), true_mean=cl.mean()))
    return rows


def run(n=1000, B=399, workers=6, block=125, designs=FIRST):
    OUT.mkdir(parents=True, exist_ok=True)
    for start in range(0, n, block):
        for design in designs:
            f = OUT / f"full_{design}_B{B}_{start:04d}.csv.gz"
            if f.exists():
                continue
            jobs = [(design, r, B) for r in range(start, min(start + block, n))]
            with Pool(workers, initializer=A._single_thread) as p:
                out = p.map(_one, jobs, chunksize=1)
            pd.DataFrame([r for x in out for r in x]).to_csv(f, index=False, float_format="%.6f")
            print(design, start, "done", flush=True)
        summarise(B)


def summarise(B=399):
    """Rejection rates by design, length and statistic, with binomial standard errors. A round of blocks that
    some design of its run has not finished is left out, so that the designs of a run have the same series."""
    files = []
    for group in (FIRST, BROAD, EXTRA, OUTLIER):  # only the rounds that every design of the run has finished
        have = {d: {f.name.rsplit("_", 1)[1] for f in OUT.glob(f"full_{d}_B{B}_*.csv.gz")} for d in group}
        for tag in sorted(set.intersection(*have.values())):
            files += [OUT / f"full_{d}_B{B}_{tag}" for d in group]
    if not files:
        return None
    df = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
    rows = []
    for (design, T, stat), g in df.groupby(["design", "T", "stat"], sort=False):
        ok = g["p_two"].notna()
        n = int(ok.sum())
        row = dict(design=design, group="size" if design in SIZE else "power" if design in POWER else "extra" if design in EXTRA else "outlier" if design in OUTLIER else "broad", T=T, stat=stat, n=n, B=B,
                   true_skew=g["true_skew"].mean(), true_mean=g["true_mean"].mean(), mean_stat=g["value"].mean())
        for lv in LEVELS:
            tag = f"{int(round(100 * lv)):02d}"
            for side, col in (("two", "p_two"), ("low", "p_low")):
                r = float((g.loc[ok, col] <= lv).mean())
                row[f"reject_{side}_{tag}"] = r
                row[f"se_{side}_{tag}"] = float(np.sqrt(r * (1 - r) / n))
        rows.append(row)
    res = pd.DataFrame(rows)
    res["design"] = pd.Categorical(res["design"], DESIGNS, ordered=True)
    res = res.sort_values(["design", "T", "stat"]).reset_index(drop=True)
    res.to_csv(A.OUT / "full_summary.csv", index=False, float_format="%.4f")
    return res


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[:1] == ["summary"]:
        s = summarise(int(a[1]) if len(a) > 1 else 399)
        print(s.pivot_table(index=["design", "T"], columns="stat", values="reject_two_05", observed=True).round(3).to_string())
    else:
        designs = FIRST
        if a[:1] == ["broad"]:
            designs, a = BROAD, a[1:]
        elif a[:1] == ["extra"]:
            designs, a = EXTRA, a[1:]
        elif a[:1] == ["outlier"]:
            designs, a = OUTLIER, a[1:]
        run(int(a[0]) if len(a) > 0 else 1000, int(a[1]) if len(a) > 1 else 399,
            int(a[2]) if len(a) > 2 else 6, int(a[3]) if len(a) > 3 else 125, designs)
