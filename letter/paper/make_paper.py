"""Tables, figures and in-text numbers of the paper, all from tracked result files.

No number in paper.tex is typed by hand. The text writes \\N{key}; this script reads every key used in
paper.tex, looks the value up in the result files, and writes numbers.tex. An unknown key stops the run.

    sim:<design>:<filter>:<column>[:format]            results/sim/summary.csv
    mod:<design>:<target>:<filter>:<column>[:format]   results/models/summary.csv
    rep:<design>:<target>:<estimate>:<column>[:format] results/repairs/summary.csv
    rule:<design>:<rule>:<column>[:format]             results/repairs/rules.csv   (column: mean, off, or a quantile)
    us:<sample>:<gap>:<column>[:format]                results/us/us_repairs.csv
    feas:<kappa>:<filter>:<column>[:format]            results/feasible_i2_T304.csv
    loc:<name>[:format]                                results/local_centring.csv (built here)
    joint:<design>:<name>[:format]                     joint choices of the two rules, results/repairs/rules_<design>.csv
    kn:<model>:<name>[:format]                         moments implied by the Kim-Nelson parameters
    rtsplit:<estimate>:<below|above>:<n|rms|ratio>     results/us/us_realtime_gaps.csv, by the sign of the final HP cycle
    chk:<id>[:paper][:format]                          results/replication/checks.csv (ids in CHK; paper = the paper's number)
    rt:<estimate>:<column>[:format]                    results/us/us_realtime.csv
    rtrule:<rule>:<column>[:format]                    results/us/us_realtime_rules.csv
    end:<design>:<target>:<estimate>:<column>[:format] results/realtime/summary.csv (estimates at the last quarter)
    lrn:<design>:<estimate>:<column>[:format]          results/learned/summary.csv (estimates: HP, med, lik, mode, best, all, out, sym, skw)
    lrnrange:<estimate>:<group>:<min|max>[:column]     the same over a group of designs (skewed, other, high, all)
    lus:<estimate>:<column>[:format]                   results/learned/us.csv (CBO, HP, all, sym, skw, or a family left out)
    lend:<design>:<four|last>:<estimate>:<column>      results/learned/end_summary.csv, first training run (estimates: HP, all, out,
                                                       and at the last quarter UC, med, q80, lik, mode)
    lendrange:<scope>:<estimate>:<group>:<min|max>[:column]   the same over a group of designs
    lendcount:<scope>:<estimate>:below:<estimate or number>   designs where the ratio to HP is below another
    lendseed:<below|spread>:<scope>:<estimate>[:min|max]      across training runs
    lendse:<scope>                                     largest standard error of a ratio of the learned filter
    lendus:<estimate>:<column>[:format]                results/learned/end_us.csv, first training run (HP, all, or a family left out)
    lendusrange:<column>:<min|max>                     the same over the nets with one family left out
    lendusseed:<column>:<min|max>                      the net trained on all models, across training runs

    asy:<design>:<statistic>:<column>                  results/asymtest/summary.csv at full length (statistics of
                                                       qhp/asymtest.py; columns reject, reject_wild, mean_stat, ...)
    asyT:<T>:<design>:<statistic>:<column>             the same at 120 or 200 quarters
    asygrp:<group>:<statistic>:<column>:<mean|min|max> over a group of the 49 designs at full length: sym (true skewness
                                                       below 0.1 in absolute value, af_base aside), skw (0.25 or more),
                                                       pubskw (the eleven skewed published designs), ms (Markov switching
                                                       with a recession intercept of -2); asygrpT:<T>:... at 120 or 200
    asyn:<group>                                       number of designs in the group
    asycorr:<skew|mean>                                correlation across the 49 designs of the mean skewness of the HP
                                                       cycle with the true skewness or the true mean of the cycle
    rob:<design>:<statistic>:<column>                  results/asymtest/robust_summary.csv
    perm:<design>:<statistic>:<column>                 results/asymtest/permanent_summary.csv (asymmetry in the trend)
    asyse:<group>:<statistic>:<median|max>             standard error of the rejection rate of one design (second bootstrap,
                                                       full length), from resampling the series and the bootstrap series
    asypair:<statistic>:<median|min|max>               correlation across series of the gap with another statistic,
                                                       by design at full length (results/asymtest/raw_*.csv.gz)
    asyus:<sample>:<null>:<statistic>:<column>         results/asymtest/us.csv (null: resampled, wild)
    uso:<series>:<start>:<end>:<null>:<statistic>:<column>  results/asymtest/us_other.csv (unrate, indpro)
    bench:<k000..k100>:<hp|lin|oracle|lik|sym|full|q80>:<rmse|mean_err|vs_hp>, bench:<k>:pick, bench:<k>:n, bench:minpick   results/benchmark_*.csv
    rwt:<design>:<T>:<statistic>:<column>              results/asymtest/rwtrend_summary.csv (qhp/extras.py rwtrend)
    full:<design>:<statistic>:<T>:<column>, fullrange:<size|power>:<statistic|all>:<T|all>:<column>:<min|max>,
    fullwarp:<statistic>:<meandiff|maxabs>             results/asymtest/full_summary.csv (and summary.csv)
    gapvar:<design>:<version>:<column>, gapvar:range:<version>:<column>:<min|max>     results/asymtest/gap_variants.csv
    shape:<statistic>:<all|models>:<item>              the statistic against the shape and the level of the true cycle, across designs
    pre:<design>:<statistic>:<column>, prerange:<statistic>:<column>:<skewed|other|all>:<min|max>   results/repairs/pretest.csv
    tail:<normal|t4|t6>:<resampled|inplace>, tailacf:<design>:<lag>   results/asymtest/tail_check.csv
    zero:<design>                                      results/sim/raw_<design>.csv: RMSE of an estimate of zero
    asychk:<sim|pub>:<design>:<statistic>:<full|warp>  results/asymtest/check_full_bootstrap_<sim|pub>.csv
    asylrn:<all|out>:<group>:<column>:<mean|min|max>   results/asymtest/learn_calibrated.csv over the test designs of a
                                                       group (sym, here with af_base aside; skw; k100 = simulated designs
                                                       with kappa = 1); asylrnd:<design>:<all|out>:<column> for one design
    asygroups:<inputs>                                 results/asymtest/learn_groups.csv, mean rejection rate over the skewed
                                                       test designs (inputs: skewness only, ten statistics, all, boot skew)
    asyfeat:n                                          number of inputs of the classifier
    asyrule:<group>:<statistic>:<mean|min|max|n>         rejection rate of the statistics of the second run (ald, band,
                                                       skew_hp_6400, ...) and of skew_hp over the designs of that run

Formats: 0, 1, 2 (default), 3 decimals; pct (x 100, no decimals); gain (100 (1 - v)); loss (100 (v - 1));
abs (absolute value, 2 decimals); abs1.

Run from letter/:  PYTHONPATH=. python paper/make_paper.py
"""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pandas as pd

from qhp import modelrepairs as R
from qhp import modelsection as M
from qhp.dgp import simulate
from qhp.filters import hp_filter
from qhp.kn import KNParams, moments

HERE = Path(__file__).resolve().parent
RES = HERE.parent / "results"
TAB = HERE / "tables"
FIG = HERE / "figures"

FOUR = {"HP": "HP", "BK": "Baxter-King", "Ham": "Hamilton", "UC": "UC"}
EST = {"HP": "HP", "q35": "qHP35", "q50": "qHP50", "q65": "qHP65", "q80": "qHP80", "q90": "qHP90", "q95": "qHP95",
       "e65": "eHP65", "e80": "eHP80", "e90": "eHP90", "hub": "Huber", "l1": "sq-abs", "absabs": "abs-abs",
       "absabs300": "abs-abs 300", "enet": "elastic net", "sh65": "HP+shift65", "sh80": "HP+shift80",
       "sh90": "HP+shift90", "sh95": "HP+shift95", "lik": "likelihood rule, upper", "mode": "mode rule, upper",
       "likfull": "likelihood rule, full", "modefull": "mode rule, full", "orc": "oracle, upper",
       "orcfull": "oracle, full"}
RULES = {"lik": "tau_fit_upper", "mode": "tau_mode_upper", "likfull": "tau_fit_full", "modefull": "tau_mode_full",
         "best": "tau_best_upper_trend", "bestgap": "tau_best_upper_gap"}
LABEL = {"dns_pi2": "Plucking, inflation 2", "dns_pi3": "Plucking, inflation 3", "dns_pi4": "Plucking, inflation 4",
         "af_base": "Wage rigidity, paper's shocks", "af_av": "Wage rigidity, demand shocks",
         "hns_elb": "Lower bound", "hns_free": "Lower bound, no bound",
         "sgu_g99": "Wage floor, $\\gamma=0.99$", "sgu_g98": "Wage floor, $\\gamma=0.98$",
         "sgu_g96": "Wage floor, $\\gamma=0.96$", "gi_occ": "Collateral constraint",
         "gi_lin": "Collateral, linear", "gs_elb": "Hysteresis", "gs_free": "Hysteresis, no bound",
         "gs_high": "Hysteresis, strong", "kn_pluck": "Statistical plucking", "kn_clark": "Statistical, linear"}
A, E = "as in the authors' code", "from the paper's equations"
CHK = {"dns_ss": ("dns", "steady-state unemployment, flexible wages at the wage-floor parameters"),
       "dns_u": ("dns", f"unemployment, mean ({A})"), "dns_sd": ("dns", f"unemployment, s.d. ({A})"),
       "dns_exit": ("dns", f"exit rate from employment ({A})"), "dns_slope": ("dns", f"expansion on contraction, slope ({A})"),
       "dns_dur_exp": ("dns", f"duration of expansions ({A})"), "dns_dur_con": ("dns", f"duration of contractions ({A})"),
       "dns_u_eq": ("dns", f"unemployment, mean ({E})"), "dns_sd_eq": ("dns", f"unemployment, s.d. ({E})"),
       "dns_slope_eq": ("dns", f"expansion on contraction, slope ({E})"),
       "dns_flex_u": ("dns", "flexible-wage version: unemployment, mean"),
       "dns_flex_slope": ("dns", "flexible-wage version: expansion on contraction, slope"),
       "af_y": ("af", "s.d. of filtered output (asymmetric costs)"), "af_u": ("af", "s.d. of filtered unemployment (asymmetric costs)"),
       "af_i": ("af", "s.d. of filtered investment (asymmetric costs)"),
       "af_sk": ("af", "skewness of annual output growth (asymmetric costs)"),
       "af_y_sym": ("af", "s.d. of filtered output (symmetric costs)"),
       "af_sk_sym": ("af", "skewness of annual output growth (symmetric costs)"),
       "af_y_j": ("af", "s.d. of filtered output (asymmetric costs), journal version"),
       "af_u_j": ("af", "s.d. of filtered unemployment (asymmetric costs), journal version"),
       "af_i_j": ("af", "s.d. of filtered investment (asymmetric costs), journal version"),
       "af_sk_j": ("af", "skewness of annual output growth (asymmetric costs), journal version"),
       "sgu_99_art": ("sgu", "mean unemployment, gamma 0.99, wage on the grid of the article"),
       **{f"sgu_{t}_{k}": ("sgu", f"mean unemployment, gamma {g}, wage {w}")
          for t, g in (("995", "0.995"), ("99", "0.99"), ("98", "0.98"), ("97", "0.97"), ("96", "0.96"))
          for k, w in (("grid", "on their grid"), ("exact", "as a number"))},
       "hns_pi": ("hns", "risky steady state with the bound: inflation"), "hns_y": ("hns", "risky steady state with the bound: output"),
       "hns_r": ("hns", "risky steady state with the bound: policy rate"), "hns_share": ("hns", "share of quarters at the bound"),
       "hns_pi_free": ("hns", "risky steady state without the bound: inflation"),
       "hns_r_free": ("hns", "risky steady state without the bound: policy rate"),
       "gi_c": ("gi", "s.d. of consumption, linear model"), "gi_q": ("gi", "s.d. of house prices, linear model"),
       "gi_trough": ("gi", "Figure 3, fall: consumption trough"), "gi_hours": ("gi", "Figure 3, fall: hours trough"),
       "gi_peak": ("gi", "Figure 3, rise: consumption peak"),
       **{f"gs_{a}_{b}{c}": ("gs", f"Figure 2, {x}: {y} ({z})")
          for a, x in (("liq", "liquidity demand"), ("mon", "monetary"))
          for b, y in (("y", "output"), ("w", "wage inflation"), ("r", "real rate"), ("g", "growth rate"))
          for c, z in (("", "coefficient 0.25"), ("_text", "coefficient 0.5 as in the text"))}}
LRN = {"HP": "HP", "med": "median trend", "lik": "likelihood rule", "mode": "mode rule", "best": "best quantile", "all": "learned, all",
       "out": "learned, family left out", "sym": "learned, symmetric designs", "skw": "learned, skewed designs"}
SCOPE = {"four": "four dates", "last": "last"}
HPC = {"all": "HP plus constant, all", "out": "HP plus constant, family left out"}
OWN7 = ("dns_pi2", "af_base", "hns_elb", "sgu_g99", "gi_occ", "gs_elb", "kn_pluck")    # one design for each model: the calibration of its paper
OWN4 = ("dns_pi2", "af_base", "sgu_g99", "kn_pluck")   # the models whose numbers are reproduced with no parameter that departs from the paper
LIN = {"HP": "HP", "all": "linear, all", "out": "linear, family left out", "sym": "linear, symmetric designs", "skw": "linear, skewed designs"}
LEND = {"HP": "HP", "all": "learned, all", "out": "learned, family left out", "UC": "UC", "med": "qHP50", "q80": "qHP80",
        "lik": "likelihood rule, upper", "mode": "mode rule, upper"}
LUS = {"CBO": "CBO", "HP": "HP", "all": "learned, all", "sym": "learned, symmetric", "skw": "learned, skewed",
       **{f: f"learned, without {f}" for f in ("dns", "af", "sgu", "hns", "gi", "gs", "kn")}}
SKEWED = ("dns_pi2", "dns_pi3", "dns_pi4", "af_av", "hns_elb", "sgu_g99", "sgu_g98", "sgu_g96", "gs_elb", "gs_high",
          "kn_pluck")
OTHER = ("af_base", "hns_free", "gi_occ", "gi_lin", "gs_free", "kn_clark")
MTGROUP = {"skewed": tuple(d for d in SKEWED if not d.startswith("kn")), "other": tuple(d for d in OTHER if not d.startswith("kn"))}
MTGROUP["all"] = MTGROUP["skewed"] + MTGROUP["other"]
G7LAB = dict(USA="United States", JPN="Japan", DEU="Germany", FRA="France", GBR="United Kingdom", ITA="Italy", CAN="Canada")
HIGH = ("dns_pi2", "dns_pi3", "dns_pi4", "sgu_g99", "sgu_g98", "sgu_g96", "gs_high", "kn_pluck")   # best fixed quantile 0.8 or more


def local_centring(n=200):
    """Mean of the HP cycle and of the true cycle over every window of 40 quarters, plucking design
    (kappa = 1) of the simulated section, same seeds: largest absolute window mean per series."""
    f = RES / "local_centring.csv"
    if f.exists() and len(pd.read_csv(f)) == n:
        return pd.read_csv(f)
    rows = []
    for rep in range(n):
        y, tr, c = simulate(304, 1.0, "i2", np.random.default_rng([20261212, rep]))
        e = hp_filter(y, 1600.0)[1]
        k = np.ones(40) / 40.0
        s = slice(12, 304 - 12)
        me, mc = np.convolve(e[s], k, "valid"), np.convolve(c[s], k, "valid")
        rows.append(dict(rep=rep, hp_max_abs=np.abs(me).max(), hp_sd=me.std(), true_min=mc.min(), true_max=mc.max(),
                         true_sd=mc.std(), true_mean=c[s].mean()))
    d = pd.DataFrame(rows)
    d.to_csv(f, index=False, float_format="%.5f")
    return d


def centred_ratio(df, level):
    """RMSE with the mean error removed, sqrt(rmse^2 - mean_err^2), relative to the same for HP."""
    c = np.sqrt((df["rmse"] ** 2 - df["mean_err"] ** 2).clip(lower=0.0))
    return c / c.xs("HP", level=level).reindex(df.index.droplevel(level)).to_numpy()


class Data:
    def __init__(self):
        self.sim = pd.read_csv(RES / "sim" / "summary.csv").set_index(["design", "filter"]).sort_index()
        self.mod = pd.read_csv(RES / "models" / "summary.csv").set_index(["design", "target", "filter"]).sort_index()
        self.rep = pd.read_csv(RES / "repairs" / "summary.csv").set_index(["design", "target", "filter"]).sort_index()
        # the same ratio with the mean error of each estimate removed: s.d. of the error relative to that of HP
        hp = self.rep.xs("HP", level="filter")["sd_err"]
        self.rep["vs_hp_c"] = self.rep["sd_err"] / hp.reindex(self.rep.index.droplevel("filter")).to_numpy()
        self.rules = pd.read_csv(RES / "repairs" / "rules.csv").set_index(["design", "rule"]).sort_index()
        self.us = pd.read_csv(RES / "us" / "us_repairs.csv").set_index(["sample", "gap"]).sort_index()
        feas = pd.read_csv(RES / "feasible_i2_T304.csv")
        feas["kappa"] = feas["kappa"].round(2)
        self.feas = feas.set_index(["kappa", "filter"]).sort_index()
        self.loc = local_centring().mean()
        self.chk = pd.read_csv(RES / "replication" / "checks.csv").set_index(["model", "check"])
        self.rt = pd.read_csv(RES / "us" / "us_realtime.csv").set_index("estimate")
        self.rtrule = pd.read_csv(RES / "us" / "us_realtime_rules.csv").set_index("rule")
        f = RES / "learned" / "summary.csv"
        self.lrn = pd.read_csv(f).set_index(["design", "estimate"]).sort_index() if f.exists() else None
        if self.lrn is not None:      # per series, the s.d. of the error is sqrt(rmse^2 - mean error^2)
            raw = pd.read_csv(RES / "learned" / "raw.csv.gz")
            raw["sd_err"] = np.sqrt((raw["rmse"] ** 2 - raw["mean_err"] ** 2).clip(lower=0.0))
            sd = raw.groupby(["design", "estimate"])["sd_err"].mean()
            self.lrn["vs_hp_c"] = (sd / sd.xs("HP", level="estimate").reindex(sd.index.droplevel("estimate")).to_numpy()).reindex(self.lrn.index)
        self.lus = pd.read_csv(RES / "learned" / "us.csv").set_index("estimate") if f.exists() else None
        f = RES / "learned" / "end_summary.csv"
        self.lend_all = pd.read_csv(f) if f.exists() else None
        self.lend = self.lend_all[self.lend_all["seed"] == 0].set_index(["scope", "design", "estimate"]).sort_index() if f.exists() else None
        if self.lend is not None:
            self.lend["vs_hp_c"] = centred_ratio(self.lend, "estimate")
        self.lendus_all = pd.read_csv(RES / "learned" / "end_us.csv") if f.exists() else None
        self.lendus = self.lendus_all[self.lendus_all["seed"] == 0].set_index("estimate") if f.exists() else None
        f = RES / "realtime" / "summary.csv"
        self.end = pd.read_csv(f).set_index(["design", "target", "filter"]).sort_index() if f.exists() else None
        if self.end is not None:      # at the last quarter the level is the mean error across series
            self.end["vs_hp_c"] = centred_ratio(self.end, "filter")
        self.kn = {"m1": moments(KNParams()), "m4": moments(KNParams.model4())}
        a = pd.read_csv(RES / "asymtest" / "summary.csv")
        self.asy_all = a.set_index(["T", "design", "stat"]).sort_index()
        self.asy = a[a["T"] == a.groupby("design")["T"].transform("max")].set_index(["design", "stat"]).sort_index()
        sk = self.asy.xs("skew_hp", level="stat")
        self.asy_groups = {"sym": [d for d in sk.index if abs(sk.loc[d, "true_skew"]) < 0.1 and d != "af_base"],
                           "skw": [d for d in sk.index if abs(sk.loc[d, "true_skew"]) >= 0.25],
                           "pubskw": list(SKEWED), "ms": [d for d in sk.index if d.startswith("ms_") and d.endswith("t20")],
                           "k100": [d for d in sk.index if d.endswith("_k100")]}
        self.rob = pd.read_csv(RES / "asymtest" / "robust_summary.csv").set_index(["design", "stat"])
        self.perm = pd.read_csv(RES / "asymtest" / "permanent_summary.csv").set_index(["design", "stat"])
        self._pair, self._se = {}, {}
        self.asyus = pd.read_csv(RES / "asymtest" / "us.csv").set_index(["sample_end", "null", "stat"])
        self.full = pd.read_csv(RES / "asymtest" / "full_summary.csv").set_index(["design", "stat", "T"]).sort_index()
        f = RES / "asymtest" / "cycle_summary.csv"      # the sieve bootstrap of the filtered cycle on the same series (qhp/cycleboot.py)
        self.cyc = pd.read_csv(f).set_index(["design", "stat", "T"]).sort_index() if f.exists() else None
        self.pre = pd.read_csv(RES / "repairs" / "pretest.csv").set_index(["design", "stat"])
        f = RES / "repairs" / "pretest_full.csv"
        self.pref = pd.read_csv(f).set_index(["design", "stat"]) if f.exists() else None
        self._sestat = {}
        self._split = {}
        f = RES / "learned" / "seeds.csv"
        self.seeds = pd.read_csv(f).groupby(["design", "estimate"])[["vs_hp", "mean_err"]].mean() if f.exists() else None
        f = RES / "repairs" / "reversibility.csv"
        self.rev = pd.read_csv(f).set_index("design") if f.exists() else None
        f = RES / "learned" / "linear.csv"
        self.lin = pd.read_csv(f).set_index(["design", "estimate"]) if f.exists() else None
        self.linend = pd.read_csv(RES / "learned" / "linear_end.csv").set_index(["design", "estimate"])   # qhp.extras linear_end
        self.linend["vs_hp_c"] = centred_ratio(self.linend, "estimate")
        a = self.lend_all       # the same for every training run of the one-sided network: the level is the mean error across series
        c = np.sqrt((a["rmse"] ** 2 - a["mean_err"] ** 2).clip(lower=0.0))
        hp = c[a["estimate"] == "HP"].groupby([a["scope"], a["design"]]).first()
        a["vs_hp_c"] = c.to_numpy() / hp.reindex(pd.MultiIndex.from_arrays([a["scope"], a["design"]])).to_numpy()
        self.hpc = pd.read_csv(RES / "learned" / "hp_constant.csv").set_index(["design", "part", "estimate"])   # qhp.extras hp_constant
        f = RES / "asymtest" / "rwtrend_summary.csv"
        self.rwt = pd.read_csv(f).set_index(["design", "T", "stat"]) if f.exists() else None
        self.hamfit = pd.read_csv(RES / "repairs" / "hamilton_summary.csv")
        self.hamfit = self.hamfit[self.hamfit["target"] == "trend"].set_index(["design", "filter"])
        self.tail = pd.read_csv(RES / "asymtest" / "tail_check.csv").set_index(["check", "design", "item"])
        self.bench = pd.read_csv(RES / "benchmark_summary.csv").set_index(["kappa", "method"])
        _br = pd.read_csv(RES / "benchmark_raw.csv")
        _br = _br[_br["method"] == "particle, likelihood-chosen"]
        self.benchpick = (_br["chosen"] == _br["kappa"]).groupby(_br["kappa"]).mean()
        self.uso = pd.read_csv(RES / "asymtest" / "us_other.csv").set_index(["series", "start", "end", "null", "stat"]).sort_index()
        self.asychk = {k: pd.read_csv(RES / "asymtest" / f"check_full_bootstrap_{k}.csv").set_index(["design", "stat"]) for k in ("sim", "pub")}
        self.asylrn = pd.read_csv(RES / "asymtest" / "learn_calibrated.csv").set_index(["mix", "design"])
        self.asygroups = pd.read_csv(RES / "asymtest" / "learn_groups.csv", index_col=0)
        self.mt = pd.read_csv(RES / "modeltrend" / "summary.csv").set_index(["design", "trend_kind", "target", "filter"]).sort_index()
        self.mf = pd.read_csv(RES / "morefilters" / "summary.csv").set_index(["design", "target", "filter"]).sort_index()
        self.mfus = pd.read_csv(RES / "morefilters" / "us_check.csv").set_index("sample_end")
        self.vt = pd.read_csv(RES / "us" / "us_vintages.csv").set_index("estimate")
        g = pd.read_csv(RES / "asymtest" / "countries.csv")
        self.g7_last = sorted(g["sample_end"].unique())[-1]
        self.g7 = g.set_index(["sample_end", "country", "null", "stat"]).sort_index()

    def levelsplit(self, design, target="trend"):
        """The level share of the Hodrick-Prescott error in two parts: the squared mean of the mean errors of the series
        (systematic, what one constant would remove) and their variance across series (the level of each sample)."""
        if (design, target) not in self._split:
            r = pd.read_csv(RES / "repairs" / f"raw_{design}.csv.gz")
            x = r[(r["filter"] == "HP") & (r["target"] == target)]
            mse = (x["rmse"] ** 2).mean()
            self._split[(design, target)] = dict(sys=x["mean_err"].mean() ** 2 / mse, sam=x["mean_err"].var(ddof=0) / mse,
                                                 rmse=np.sqrt(mse), mean_err=x["mean_err"].mean(), mean_true=x["mean_true"].mean())
        return self._split[(design, target)]

    def pair(self, stat):
        """Correlation across series of the gap with another statistic, one number for each of the 49 designs."""
        if stat not in self._pair:
            out = []
            for d in sorted(set(self.asy.index.get_level_values("design"))):
                r = pd.read_csv(RES / "asymtest" / f"raw_{d}.csv.gz")
                r = r[(r["T"] == r["T"].max()) & r["stat"].isin(["l1l2", stat])].pivot(index="rep", columns="stat", values="actual").dropna()
                out.append(np.corrcoef(r["l1l2"], r[stat])[0, 1])
            self._pair[stat] = out
        return self._pair[stat]

    def se(self, design, stat, B=400, level=0.05):
        """Standard error of the two-sided rejection rate of one design with the second bootstrap at full length. The
        series and the bootstrap series behind the critical values are both resampled."""
        if (design, stat) not in self._se:
            a = pd.read_csv(RES / "asymtest" / f"raw_{design}.csv.gz")
            a = a[(a["T"] == a["T"].max()) & (a["stat"] == stat)]["actual"].dropna().to_numpy()
            w = pd.read_csv(RES / "asymtest" / f"wild_{design}.csv.gz")
            w = w[(w["T"] == w["T"].max()) & (w["stat"] == stat)]["wild"].dropna().to_numpy()
            rng = np.random.default_rng([20261213, sorted(set(self.asy.index.get_level_values("design"))).index(design), THREE.index(stat)])
            out = []
            for _ in range(B):
                lo, hi = np.quantile(w[rng.integers(w.size, size=w.size)], [level / 2, 1 - level / 2])
                x = a[rng.integers(a.size, size=a.size)]
                out.append(((x < lo) | (x > hi)).mean())
            self._se[(design, stat)] = float(np.std(out))
        return self._se[(design, stat)]

    def mfgroup(self, name):
        sim = sorted({d for d, s in zip(self.mf.index.get_level_values("design"), self.mf["source"]) if s == "sim"})
        return {"skewed": SKEWED, "other": OTHER, "all": SKEWED + OTHER, "sim": sim,
                "everything": sim + list(SKEWED + OTHER)}[name]

    def joint(self, design, name):
        r = pd.read_csv(RES / "repairs" / f"rules_{design}.csv")
        lo = 0.9 if name == "lik90mode50" else 0.8
        if name in ("lik80mode50", "lik90mode50"):
            return ((r["tau_fit_upper"] >= lo) & (r["tau_mode_upper"] == 0.5)).mean()
        raise KeyError(name)

    def shape(self, stat, group):
        """Across designs: the average of a statistic against the skewness of the true cycle and against its mean,
        raw and divided by the standard deviation of the true cycle, with the partial correlations of each given the
        other. `group` is `all` (49 designs) or `models` (the 17 of the published models)."""
        from scipy.stats import spearmanr
        x = self.asy.xs(stat, level="stat")
        true = {}
        for d in x.index:
            if d in SKEWED + OTHER:
                r = self.mod.loc[(d, "trend", "HP")]
                true[d] = (r["mean_true"], r["sd_true"])
            elif group == "all":
                r = pd.read_csv(RES / "sim" / f"raw_{d}.csv")
                r = r[r["filter"] == "HP"]
                true[d] = (r["mean_true"].mean(), r["sd_true"].mean())
        ds = list(true)
        g, sk = x.loc[ds, "mean_stat"].to_numpy(), x.loc[ds, "true_skew"].to_numpy()
        mu = np.array([true[d][0] for d in ds])
        st = np.array([true[d][0] / true[d][1] for d in ds])
        c = lambda a, b: float(np.corrcoef(a, b)[0, 1])                                   # noqa: E731
        res = lambda a, z: a - np.polyval(np.polyfit(z, a, 1), z)                         # noqa: E731
        return dict(skew=c(g, sk), rawmean=c(g, mu), stdmean=c(g, st), rankstd=float(spearmanr(g, st)[0]),
                    partial_mean=c(res(g, sk), res(st, sk)), partial_skew=c(res(g, st), res(sk, st)),
                    skew_stdmean=c(sk, st), n=len(ds), sd_min=min(v[1] for v in true.values()),
                    sd_max=max(v[1] for v in true.values()))

    def cycle_key(self, kind, p):
        """Numbers on the sieve bootstrap of the filtered cycle (results/asymtest/cycle_summary.csv), beside ours (full_summary.csv).
        cyc:<design>:<statistic>:<T>:<column>
        cycset:<set>:<statistic or all>:<T or all>:<column>:<min|max|mean>
        cyccount:<set>:<statistic>:<T>:<gt|lt|eq>: designs in which it rejects more often (less, as often) than our bootstrap, at two decimals
        cycabove2se:<set>: rates of the triples and the skewness test over the four lengths that are more than two standard errors
                           of a true rate of 0.05 above 0.05
        cycpair:<set>:<statistic>:<T>:<gt|lt>: designs in which it rejects more often (less often) than our bootstrap by more than
                           two standard errors of the difference, which is paired since both run on the same series"""
        from qhp.fullboot import SIZE, POWER
        sets = dict(FULLSETS, size=SIZE, power=POWER, skewedpaper=self.skewedpaper(),
                    inside=SIZE + ("trend_linear_k000", "length_r97_k000", "fat_tails_k000", "vol_break_k000"),
                    outside=("trend_breaks_k000", "ms_T200_p9_t00", "ms_k000", "skew_k000", "outlier_k000"))
        sets["all"] = tuple(self.cyc.index.get_level_values("design").unique())
        two = ("triples_hp", "skew_hp")
        if kind == "cyc":
            return self.cyc.loc[(p[1], p[2], int(p[3])), p[4]]
        if kind == "cycpair":
            g = self.cycle_pairs()
            g = g[g.index.get_level_values("design").isin(sets[p[1]]) & (g.index.get_level_values("stat") == p[2])
                  & (g.index.get_level_values("T") == int(p[3]))]
            assert len(g) == len(sets[p[1]]), (p, len(g))
            t = (g["d"] / g["se"]).where(g["se"] > 0, 0.0)
            return int((t > 2).sum() if p[4] == "gt" else (t < -2).sum())
        x = self.cyc[self.cyc.index.get_level_values("design").isin(sets[p[1]])]
        if kind == "cycabove2se":
            x = x[x.index.get_level_values("stat").isin(two)]
            return int((x["reject_two_05"] > 0.05 + 2 * np.sqrt(0.05 * 0.95 / x["n"])).sum())
        x = x[x.index.get_level_values("stat").isin(two if p[2] == "all" else [p[2]])]
        if p[3] != "all":
            x = x[x.index.get_level_values("T") == int(p[3])]
        if kind == "cycset":
            return {"min": np.min, "max": np.max, "mean": np.mean}[p[5]](x[p[4]])
        a = x["reject_two_05"].round(2)
        b = self.full.loc[a.index, "reject_two_05"].round(2)
        return int({"gt": a > b, "lt": a < b, "eq": a == b}[p[4]].sum())

    def cycle_pairs(self):
        """Mean and standard error, by design, length and statistic, of the difference between the two bootstraps in whether
        a series is rejected (two-sided, 5 percent): that of the cycle minus ours, on the same series."""
        if getattr(self, "_cycpairs", None) is None:
            rd = lambda sub: pd.concat([pd.read_csv(f) for f in sorted((RES / "asymtest" / sub).glob("*.csv.gz"))])   # noqa: E731
            m = rd("full").merge(rd("cycle"), on=["design", "rep", "T", "stat"], suffixes=("_o", "_c"))
            assert np.allclose(m["value_o"], m["value_c"])
            m = m.dropna(subset=["p_two_o", "p_two_c"])
            m["d"] = (m["p_two_c"] <= 0.05).astype(float) - (m["p_two_o"] <= 0.05).astype(float)
            g = m.groupby(["design", "T", "stat"])["d"].agg(["size", "mean", "std"])
            self._cycpairs = pd.DataFrame({"d": g["mean"], "se": g["std"] / np.sqrt(g["size"]), "n": g["size"]})
        return self._cycpairs

    def zero_rmse(self, design):
        """RMSE of an estimate of zero in every quarter for a published design (deviation from trend)."""
        r = pd.read_csv(RES / "models" / f"raw_{design}.csv")
        r = r[(r["target"] == "trend") & (r["filter"] == "HP")]
        return float(np.sqrt(r["sd_true"] ** 2 + r["mean_true"] ** 2).mean())

    def fullwarp(self, stat, group="power"):
        """Rejection rate of the fast method minus that of the full bootstrap, two-sided at 5 percent, residuals at
        their dates, in the designs of one group of the full-bootstrap run that the main run has, at 120, 200 and
        304 quarters. `stat` may be `all` for the three statistics."""
        w = pd.read_csv(RES / "asymtest" / "summary.csv").set_index(["design", "stat", "T"])["reject_wild"]
        f = self.full[self.full["group"] == group]["reject_two_05"]
        if stat == "all":
            idx = [i for i in f.index if i[1] in FULLSTATS and i in w.index]
            return (w.loc[idx] - f.loc[idx]).dropna()
        idx = [i for i in f.index if i[1] == stat and i in w.index]
        return (w.loc[idx] - f.loc[idx]).dropna()

    def skewedpaper(self):
        """The skewed designs that are a paper's own calibration (not a variant of ours)."""
        st = design_table(self)
        return tuple(d for d in SKEWED if st[d].lower().startswith("paper"))

    def trained(self, what, part, scope, centred=False):
        """Ratio to HP by model design of a fitted filter: what is net (mean over the training runs), lin or hpc (HP plus a
        constant); part is interior or end (four end dates); scope is all or out (the model of the design left out).
        centred gives the ratio with the mean error removed: in the interior that of each series (the first training run
        for the network), at the last quarter that across series."""
        ds = list(SKEWED + OTHER)
        col = "vs_hp_c" if centred else "vs_hp"
        if what == "hpc":
            if centred:
                return pd.Series(1.0, index=ds)
            return pd.Series({d: self.hpc.loc[(d, part, HPC[scope]), "vs_hp"] for d in ds})
        if what == "lin":
            src = self.lin if part == "interior" else self.linend
            return pd.Series({d: src.loc[(d, LIN[scope]), col] for d in ds})
        if part == "interior":
            if centred:
                return pd.Series({d: self.lrn.loc[(d, LRN[scope]), "vs_hp_c"] for d in ds})
            return pd.Series({d: self.seeds.loc[(d, LRN[scope]), "vs_hp"] for d in ds})
        a = self.lend_all[(self.lend_all["scope"] == "four dates") & (self.lend_all["estimate"] == LEND[scope])]
        return a.groupby("design")[col].mean().loc[ds]

    def second(self, group):
        """The designs of a group whose model defines a gap that is not the first target (deviation from the path without shocks)."""
        a = lambda d, t: self.rep.loc[(d, t, "HP"), ["rmse", "mean_true", "sd_true"]].to_numpy(float)
        return tuple(d for d in group if (d, "gap", "HP") in self.rep.index and not np.allclose(a(d, "gap"), a(d, "trend")))

    def modzero(self, design, target):
        """RMSE of an estimate of zero in every quarter: the mean over series of the root mean square of the true cycle."""
        if not hasattr(self, "_modzero"):
            self._modzero = {}
        if (design, target) not in self._modzero:
            r = pd.read_csv(RES / "models" / f"raw_{design}.csv")
            r = r[(r["filter"] == "HP") & (r["target"] == target)]
            self._modzero[(design, target)] = float(np.sqrt(r["sd_true"] ** 2 + r["mean_true"] ** 2).mean())
        return self._modzero[(design, target)]

    def value(self, key):
        p = key.split(":")
        kind = p[0]
        fmt = "2"
        known = ("0", "1", "2", "3", "4", "pct", "gain", "loss", "abs", "abs1", "raw")
        if p[-1] in known:
            fmt, p = p[-1], p[:-1]
        if kind == "sim":
            v = self.sim.loc[(p[1], FOUR[p[2]]), p[3]]
        elif kind == "mod":
            v = self.mod.loc[(p[1], p[2], FOUR[p[3]]), p[4]]
        elif kind == "rep":
            v = self.rep.loc[(p[1], p[2], EST[p[3]]), p[4]]
        elif kind == "rule":
            row = self.rules.loc[(p[1], RULES[p[2]])]
            v = 1.0 - row["0.5"] if p[3] == "off" else row[p[3]]
        elif kind == "us":
            gap = {"CBO": "CBO", "BK": "Baxter-King", "Ham": "Hamilton", "UC": "UC"}.get(p[2], EST.get(p[2], p[2]))
            gap = {"likelihood rule, upper": "likelihood rule, upper", "mode rule, upper": "mode rule, upper"}.get(gap, gap)
            v = self.us.loc[(p[1], gap), p[3]]
        elif kind == "feas":
            v = self.feas.loc[(float(p[1]), p[2]), p[3]]
        elif kind == "loc":
            v = self.loc[p[1]]
        elif kind == "joint":
            v = self.joint(p[1], p[2])
        elif kind == "kn":
            v = self.kn[p[1]][p[2]]
        elif kind == "asy":
            v = self.asy.loc[(p[1], p[2]), p[3]]
        elif kind == "asyT":
            v = self.asy_all.loc[(int(p[1]), p[2], p[3]), p[4]]
        elif kind in ("asygrp", "asygrpT"):
            if kind == "asygrpT":
                T, p = int(p[1]), [p[0]] + p[2:]
                x = [self.asy_all.loc[(T, d, p[2]), p[3]] for d in self.asy_groups[p[1]] if (T, d, p[2]) in self.asy_all.index]
            else:
                x = [self.asy.loc[(d, p[2]), p[3]] for d in self.asy_groups[p[1]]]
            v = {"mean": np.mean, "min": np.min, "max": np.max}[p[4]](x)
        elif kind == "asyn":
            v = len(self.asy_groups[p[1]])
        elif kind == "asycorr":
            sk = self.asy.xs(p[2] if len(p) > 2 else "skew_hp", level="stat")      # asycorr:<skew|mean>[:statistic]
            v = np.corrcoef(sk["mean_stat"], sk["true_skew" if p[1] == "skew" else "true_mean"])[0, 1]
        elif kind == "shape":      # shape:<statistic>:<all|models>:<skew|rawmean|stdmean|rankstd|partial_mean|partial_skew|skew_stdmean|n>
            v = self.shape(p[1], p[2])[p[3]]
        elif kind == "rob":
            v = self.rob.loc[(p[1], p[2]), p[3]]
        elif kind == "asyse":
            x = [self.se(d, p[2]) for d in self.asy_groups[p[1]]]
            v = {"median": np.median, "max": np.max}[p[3]](x)
        elif kind == "perm":
            v = self.perm.loc[(p[1], p[2]), p[3]]
        elif kind == "asypair":
            x = self.pair(p[1])
            v = {"median": np.median, "min": np.min, "max": np.max}[p[2]](x)
        elif kind == "full":       # full:<design>:<statistic>:<T>:<column>
            v = self.full.loc[(p[1], p[2], int(p[3])), p[4]]
        elif kind == "fullrange":  # fullrange:<size|power>:<statistic or all>:<T or all>:<column>:<min|max>
            x = self.full[self.full["group"] == p[1]]
            x = x[x.index.get_level_values("stat").isin(FULLSTATS if p[2] == "all" else [p[2]])]
            if p[3] != "all":
                x = x[x.index.get_level_values("T") == int(p[3])]
            v = x[p[4]].min() if p[5] == "min" else x[p[4]].max()
        elif kind == "fullcount":  # fullcount:<statistic>:<other statistic>: cells (power designs by length) where the first rejects less
            x = self.full[self.full["group"] == "power"]["reject_two_05"].unstack("stat")
            v = int((x[p[1]] < x[p[2]]).sum())
        elif kind == "fulldiff":   # fulldiff:<statistic>:<other statistic>:<mean|max>: the second minus the first, same cells
            x = self.full[self.full["group"] == "power"]["reject_two_05"].unstack("stat")
            v = (x[p[2]] - x[p[1]]).mean() if p[3] == "mean" else (x[p[2]] - x[p[1]]).max()
        elif kind == "fullset":    # fullset:<skewed|skewedpaper|skewed9|symm|models>:<statistic or all>:<T or all>:<column>:<min|max>: over model designs
            x = self.full[self.full.index.get_level_values("design").isin(self.skewedpaper() if p[1] == "skewedpaper" else FULLSETS[p[1]])]
            x = x[x.index.get_level_values("stat").isin(FULLSTATS if p[2] == "all" else [p[2]])]
            if p[3] != "all":
                x = x[x.index.get_level_values("T") == int(p[3])]
            v = x[p[4]].min() if p[5] == "min" else x[p[4]].max()
        elif kind in ("fullsetmean", "fullsetabove", "fullsetcells"):
            # fullsetmean:<set>:<statistic or all>:<T or all>:<column>; fullsetabove:<set>:<column>:<number>: cells of the three
            # statistics and the lengths with a rate above the number; fullsetcells:<set>: the number of such cells
            x = self.full[self.full.index.get_level_values("design").isin(FULLSETS[p[1]])]
            if kind == "fullsetmean":
                x = x[x.index.get_level_values("stat").isin(FULLSTATS if p[2] == "all" else [p[2]])]
                if p[3] != "all":
                    x = x[x.index.get_level_values("T") == int(p[3])]
                v = x[p[4]].mean()
            else:
                x = x[x.index.get_level_values("stat").isin(FULLSTATS)]
                v = int((x[p[2]] > float(p[3])).sum()) if kind == "fullsetabove" else len(x)
        elif kind == "fullsetabove2se":  # fullsetabove2se:<set>: cells of the three statistics and the lengths with a rate more than two
            #                              binomial standard errors above 0.05, with the standard error of a true rate of 0.05
            x = self.full[self.full.index.get_level_values("design").isin(FULLSETS[p[1]])]
            x = x[x.index.get_level_values("stat").isin(("triples_hp", "skew_hp") if len(p) > 2 and p[2] == "two" else FULLSTATS)]
            v = int((x["reject_two_05"] > 0.05 + 2 * np.sqrt(0.05 * 0.95 / x["n"])).sum())
        elif kind == "fullsetprint2se":  # fullsetprint2se:<set>: cells that print, at two decimals, as the smallest rate that is two
            #                              standard errors above 0.05 or more, and are not themselves that far above it
            x = self.full[self.full.index.get_level_values("design").isin(FULLSETS[p[1]])]
            x = x[x.index.get_level_values("stat").isin(FULLSTATS)]
            thr = 0.05 + 2 * np.sqrt(0.05 * 0.95 / x["n"])
            v = int(((x["reject_two_05"].round(2) >= np.ceil(100 * thr) / 100) & ~(x["reject_two_05"] > thr)).sum())
        elif kind == "fullsetcount":  # fullsetcount:<set>:<statistic>:<other statistic>:<T>: designs where the first rejects less than the second
            x = self.full[self.full.index.get_level_values("design").isin(self.skewedpaper() if p[1] == "skewedpaper" else FULLSETS[p[1]])]
            x = x[x.index.get_level_values("T") == int(p[4])]["reject_two_05"].unstack("stat")
            x = x.round(2)                 # at the two decimals that the tables print; a trailing "eq" counts the ties
            v = int((x[p[2]] == x[p[3]]).sum()) if len(p) > 5 and p[5] == "eq" else int((x[p[2]] < x[p[3]]).sum())
        elif kind == "fulljoint":  # fulljoint:<design>:<T>:<either|gap_only>: the gap and the triples statistic together, own p-values
            n = int(self.full.loc[(p[1], "l1l2", int(p[2])), "n"])
            files = sorted((RES / "asymtest" / "full").glob(f"full_{p[1]}_B*.csv.gz"))
            g = pd.concat([pd.read_csv(f) for f in files])
            g = g[(g["T"] == int(p[2])) & (g["rep"] < n)].pivot(index="rep", columns="stat", values="p_two").dropna()
            v = {"either": ((g["l1l2"] <= 0.025) | (g["triples_hp"] <= 0.025)).mean(),
                 "gap_only": ((g["l1l2"] <= 0.05) & (g["triples_hp"] > 0.05)).mean()}[p[3]]
        elif kind == "fullwarp":   # fullwarp:<statistic>:<meandiff|maxabs|size_maxabs>, or fullwarp:<statistic>:<design>:<T>:<fast|full>
            if len(p) > 4:
                v = (pd.read_csv(RES / "asymtest" / "summary.csv").set_index(["design", "stat", "T"])["reject_wild"]
                     if p[4] == "fast" else self.full["reject_two_05"]).loc[(p[2], p[1], int(p[3]))]
            else:
                x = self.fullwarp(p[1], "size" if p[2].startswith("size") else "power")
                v = x.mean() if p[2] == "meandiff" else x.abs().max()
        elif kind == "warpsd":     # warpsd:<design>:<statistic>:<low|mid|high>: s.d. of the one artificial series of the fast method, by
            w = pd.read_csv(RES / "asymtest" / f"wild_{p[1]}.csv.gz")          # third of the absolute value of the statistic
            r = pd.read_csv(RES / "asymtest" / f"raw_{p[1]}.csv.gz")
            m = r.merge(w, on=["design", "rep", "T", "stat"])
            m = m[(m["stat"] == p[2]) & (m["T"] == m["T"].max())]
            a = m["actual"].abs().to_numpy()
            g = np.digitize(a, np.quantile(a, [1 / 3, 2 / 3]))
            v = m["wild"].to_numpy()[g == ("low", "mid", "high").index(p[3])].std()
        elif kind == "gapvar":     # gapvar:<design>:<search|slope|value>:<column>, or gapvar:range:<version>:<column>:<min|max>
            g = pd.read_csv(RES / "asymtest" / "gap_variants.csv").set_index(["design", "version"])
            if p[1] == "range":
                x = g.xs(p[2], level="version")[p[3]]
                v = x.min() if p[4] == "min" else x.max()
            else:
                v = g.loc[(p[1], p[2]), p[3]]
        elif kind == "pre":        # pre:<design>:<statistic>:<column>
            v = self.pre.loc[(p[1], p[2]), p[3]]
        elif kind == "prerange":   # prerange:<statistic>:<column>:<skewed|other|all>:<min|max>
            group = {"skewed": SKEWED, "other": OTHER, "all": SKEWED + OTHER}[p[3]]
            x = [self.pre.loc[(d, p[1]), p[2]] for d in group]
            v = min(x) if p[4] == "min" else max(x)
        elif kind == "tail":       # tail:<normal|t4|t6>:<resampled|inplace>: skewness test on independent draws
            v = self.tail.loc[("independent draws", p[1], {"resampled": "resampled", "inplace": "in place"}[p[2]]), "value"]
        elif kind == "tailacf":    # tailacf:<design>:<lag>: autocorrelation of the squared residuals of the sieve
            v = self.tail.loc[("squared residuals", p[1], f"lag {p[2]}"), "value"]
        elif kind == "modzero":    # modzero:<design>:<trend|gap>: RMSE of an estimate of zero in a model design
            v = self.modzero(p[1], p[2])
        elif kind == "modzerocount":  # modzerocount:<trend|gap>:<HP|BK|Ham|UC>:<skewed|other|all>: designs where the filter has a larger RMSE than zero
            group = {"skewed": SKEWED, "other": OTHER, "all": SKEWED + OTHER}[p[3]]
            v = int(sum(self.mod.loc[(d, p[1], FOUR[p[2]]), "rmse"] > self.modzero(d, p[1]) for d in group))
        elif kind == "zero":       # zero:<design>: RMSE of an estimate of zero in every quarter, the root mean square of the true cycle
            r = pd.read_csv(RES / "sim" / f"raw_{p[1]}.csv")
            r = r[r["filter"] == "HP"]
            v = float(np.sqrt(r["sd_true"] ** 2 + r["mean_true"] ** 2).mean())
        elif kind == "bench":
            if p[1] == "minpick":
                v = self.benchpick.min()
            else:
                k = int(p[1][1:]) / 100
                if p[2] == "pick":
                    v = self.benchpick.loc[k]
                elif p[2] == "n":
                    v = self.bench.loc[(k, "HP"), "n"]
                else:
                    m = BENCH[p[2]] if p[2] != "oracle" else f"particle, assumed {k:g}"
                    col = p[3]
                    if col == "mean_err":      # the file has the error of the trend; the paper reports the error of the cycle
                        v = -self.bench.loc[(k, m), "bias"]
                    elif col == "vs_hp":
                        v = self.bench.loc[(k, m), "rmse"] / self.bench.loc[(k, "HP"), "rmse"]
                    else:
                        v = self.bench.loc[(k, m), col]
        elif kind == "uso":
            v = self.uso.loc[(p[1], p[2], p[3], p[4], p[5]), p[6]]
        elif kind == "asyus":
            v = self.asyus.loc[(p[1], p[2], p[3]), p[4]]
        elif kind == "asychk":
            v = self.asychk[p[1]].loc[(p[2], p[3]), p[4]]
        elif kind == "asylrnd":
            v = self.asylrn.loc[({"all": "all", "out": "family left out"}[p[2]], p[1]), p[3]]
        elif kind == "asylrn":
            x = self.asylrn.loc[{"all": "all", "out": "family left out"}[p[1]]]
            x = x.loc[[d for d in self.asy_groups[p[2]] if d in x.index], p[3]]
            v = {"mean": x.mean(), "min": x.min(), "max": x.max(), "n": len(x)}[p[4]]
        elif kind == "asygroups":
            g = self.asygroups
            v = g.loc[g["true skew"].abs() >= 0.25, p[1]].mean()
        elif kind == "asyfeat":      # number of inputs of the classifier
            v = sum(1 for c in pd.read_csv(RES / "asymtest" / "learn_features.csv.gz", nrows=1).columns if re.fullmatch(r"f\d+", c))
        elif kind == "asyrule":
            ds = [d for d in self.asy_groups[p[1]] if (d, "ald") in self.asy.index]
            x = [self.asy.loc[(d, p[2]), "reject"] for d in ds]
            v = {"mean": np.mean, "min": np.min, "max": np.max, "n": len}[p[3]](x)
        elif kind == "mt":         # mt:<design>:<trend>:<target>:<filter>:<column>
            v = self.mt.loc[(p[1], p[2], p[3], FOUR[p[4]]), p[5]]
        elif kind == "mtrange":    # mtrange:<trend>:<filter>:<skewed|other|all>:<min|max>:<column>, deviation from trend
            x = [self.mt.loc[(d, p[1], "trend", FOUR[p[2]]), p[5]] for d in MTGROUP[p[3]]]
            v = min(x) if p[4] == "min" else max(x)
        elif kind == "mtstat":     # counts and checks over the fifteen designs of the trend experiment
            m = self.mt.xs("trend", level="target")
            if p[1] == "n":
                v = m.index.get_level_values("design").nunique()
            elif p[1] == "reps":
                v = m["n"].max()
            elif p[1] == "meanerr_disc":      # largest distance of a mean error from minus the mean of the cycle, all trends and filters
                v = (m["mean_err"] + m["mean_true"]).abs().max()
            elif p[1] == "repro":             # largest difference from the main run on the same series (trend i2), HP RMSE
                raw = pd.concat([pd.read_csv(RES / "modeltrend" / f"raw_{d}.csv.gz").query("trend_kind == 'i2' and target == 'trend'")
                                 for d in MTGROUP["all"]])
                old = pd.concat([pd.read_csv(RES / "models" / f"raw_{d}.csv").query("target == 'trend'") for d in MTGROUP["all"]])
                j = raw.merge(old, on=["design", "rep", "filter"], suffixes=("", "_old"))
                v = (j["rmse"] - j["rmse_old"]).abs().max()
            elif p[1] == "fresh_maxdiff":     # largest change of a ratio to HP (Hamilton, UC) or of the skewness of the HP cycle with fresh trend draws
                a, b = m.xs("i2", level="trend_kind"), m.xs("i2s", level="trend_kind")
                d = [(a["rel_rmse"] - b["rel_rmse"]).abs()[lambda z: z.index.get_level_values("filter").isin(["Hamilton", "UC"])].max(),
                     (a["skew_est"] - b["skew_est"]).abs().xs("HP", level="filter").max()]
                v = max(d)
            elif p[1] == "rw_less_skewed":    # skewed structural designs in which the HP cycle is less skewed on a random walk than on the trend of the text
                a, b = m.xs("i2", level="trend_kind").xs("HP", level="filter")["skew_est"], m.xs("rw", level="trend_kind").xs("HP", level="filter")["skew_est"]
                v = int(sum(abs(b[d]) < abs(a[d]) for d in MTGROUP["skewed"]))
            else:                             # mtstat:<hp_best|ham_worst|uc_best>:<trend>: number of designs
                r = m["rmse"].unstack("filter").xs(p[2], level="trend_kind")
                v = {"hp_best": (r.idxmin(axis=1) == "HP").sum(), "ham_worst": (r.idxmax(axis=1) == "Hamilton").sum(),
                     "uc_best": (r.idxmin(axis=1) == "UC").sum()}[p[1]]
        elif kind == "mf":         # mf:<design>:<target>:<filter>:<column>
            v = self.mf.loc[(p[1], p[2], p[3]), p[4]]
        elif kind == "mfrange":    # mfrange:<filter>:<skewed|other|all|sim|simskw>:<min|max>:<column>, deviation from trend
            x = [self.mf.loc[(d, "trend", p[1]), p[4]] for d in self.mfgroup(p[2])]
            v = min(x) if p[3] == "min" else max(x)
        elif kind == "mfstat":
            m = self.mf.xs("trend", level="target")
            if p[1] == "meanerr_disc":        # the three new filters, all designs
                x = m[m.index.get_level_values("filter").isin(["BN", "bHP", "QW"])]
                v = (x["mean_err"] + x["mean_true"]).abs().max()
            elif p[1] == "n":
                v = m.index.get_level_values("design").nunique()
            elif p[1] == "reps":
                v = m["n"].max()
            elif p[1] == "below_hp":          # mfstat:below_hp:<filter>:<column>: designs in which the filter is below HP on that column
                x = m[p[3]].unstack("filter")
                v = (x[p[2]] < x["HP"]).sum()
            elif p[1] == "skew_kept":         # mfstat:skew_kept:<filter>:<min|max>: estimated over true skewness, designs with true skewness below -0.25
                x = m[m["skew_true"] <= -0.25]
                x = (x["skew_est"] / x["skew_true"]).xs(p[2], level="filter")
                v = x.min() if p[3] == "min" else x.max() if p[3] == "max" else x.mean()
            else:
                raise KeyError(key)
        elif kind == "mfus":
            v = self.mfus.loc[p[1], p[2]]
        elif kind == "vt":         # vt:<estimate>:<column>, US real GDP on first-release vintages
            v = self.vt.loc[{"Ham": "Hamilton", "UC": "UC"}.get(p[1], EST.get(p[1], p[1])), p[2]]
        elif kind == "g7":         # g7:<sample 2019Q4|last>:<country>:<null>:<stat>:<column>
            v = self.g7.loc[(self.g7_last if p[1] == "last" else p[1], p[2], p[3], p[4]), p[5]]
        elif kind == "g7count":    # g7count:<sample>:<null>:<stat or all>:<column>:<threshold>: countries with a p-value at or below it
            x = self.g7.loc[self.g7_last if p[1] == "last" else p[1]].xs(p[2], level="null")
            x = (x[x.index.get_level_values("stat").isin(("l1l2", "triples_hp", "skew_hp"))] if p[3] == "all" else x.xs(p[3], level="stat"))[p[4]]
            v = (x <= float(p[5])).sum() if p[5] != "neg" else (x < 0).sum()
        elif kind == "g7n":
            v = self.g7.loc[(self.g7_last if p[1] == "last" else p[1], "USA", "wild", "l1l2"), "n"]
        elif kind == "cal":        # cal:<g0|sigma_zeta|growth_sd_end>: the trend of the calibrated process (qhp.dgp.Calibration)
            from qhp.dgp import Calibration
            c = Calibration()
            v = {"g0": c.g0, "sigma_zeta": c.sigma_zeta, "growth_sd_end": c.sigma_zeta * np.sqrt(304)}[p[1]]
        elif kind == "range":      # range:<target>:<estimate>:<skewed|skewedpaper|other|all>:<min|max>
            group = {"skewed": SKEWED, "skewedpaper": self.skewedpaper(), "other": OTHER, "all": SKEWED + OTHER}[p[3]]
            x = [self.rep.loc[(d, p[1], EST[p[2]]), p[5] if len(p) > 5 else "vs_hp"] for d in group]
            v = min(x) if p[4] == "min" else max(x)
        elif kind == "meancut":    # meancut:<estimate>:<min|max|median>: share of the mean error of HP that an estimate removes,
            ten = [d for d in SKEWED if self.rep.loc[(d, "trend", "HP"), "mean_true"] < 0]      # designs with a negative mean
            x = [1 - abs(self.rep.loc[(d, "trend", EST[p[1]]), "mean_err"]) / abs(self.rep.loc[(d, "trend", "HP"), "mean_err"]) for d in ten]
            v = {"min": np.min, "max": np.max, "median": np.median}[p[2]](x)
        elif kind == "example":    # example:<column>:<mean|min|max|sd>: the series of the figure, results/repairs/example_series.csv
            e = pd.read_csv(RES / "repairs" / "example_series.csv")[p[1]].dropna()
            v = {"mean": e.mean(), "min": e.min(), "max": e.max(), "sd": e.std()}[p[2]]
        elif kind == "levelsplit":  # levelsplit:<target>:<sys|sam|rmse|mean_err|mean_true>:<design>, or ...:<skewed|other|all>:<min|max|median>
            groups = {"skewed": SKEWED, "other": OTHER, "all": SKEWED + OTHER, "skewed2": self.second(SKEWED),
                      "skewed_nohyst": tuple(d for d in SKEWED if not d.startswith("gs_")),
                      "skewed2_nohyst": tuple(d for d in self.second(SKEWED) if not d.startswith("gs_"))}
            if p[3] in groups:
                x = [self.levelsplit(d, p[1])[p[2]] for d in groups[p[3]]]
                v = {"min": np.min, "max": np.max, "median": np.median}[p[4]](x)
            else:
                v = self.levelsplit(p[3], p[1])[p[2]]
        elif kind == "hnsskew":    # hnsskew:<hns_free|hns_elb>:<column>: results/repairs/hns_skewness.csv
            v = pd.read_csv(RES / "repairs" / "hns_skewness.csv").set_index("design").loc[p[1], p[2]]
        elif kind == "usrob":      # usrob:<variant>:<seconds|n>, or usrob:<variant>:<statistic>:<column>: results/asymtest/us_unrate_robust.csv
            u = pd.read_csv(RES / "asymtest" / "us_unrate_robust.csv")
            u = u[u["variant"] == p[1]]
            v = u[p[2]].iloc[0] if len(p) == 3 else u.set_index("stat").loc[p[2], p[3]]
        elif kind == "usrobrange":  # usrobrange:<column>:<min|max>: over the three statistics and the three ways of filtering
            u = pd.read_csv(RES / "asymtest" / "us_unrate_robust.csv")[p[1]]
            v = u.min() if p[2] == "min" else u.max()
        elif kind == "lendmean":   # lendmean:<design>:<scope>:<estimate>:<column>: mean over the training runs of the one-sided network
            a = self.lend_all[(self.lend_all["scope"] == SCOPE[p[2]]) & (self.lend_all["estimate"] == LEND[p[3]]) & (self.lend_all["design"] == p[1])]
            v = a[p[4]].mean()
        elif kind == "lendmeancount":  # lendmeancount:<scope>:<estimate>:below:<number>: designs whose mean ratio over the training runs is below it
            a = self.lend_all[(self.lend_all["scope"] == SCOPE[p[1]]) & (self.lend_all["estimate"] == LEND[p[2]])]
            v = int((a.groupby("design")["vs_hp"].mean().loc[list(SKEWED + OTHER)] < float(p[4])).sum())
        elif kind == "rwt":        # rwt:<design>:<T>:<statistic>:<column>: two model cycles on a random-walk trend, results/asymtest/rwtrend_summary.csv
            v = self.rwt.loc[(p[1], int(p[2]), p[3]), p[4]]
        elif kind == "lin":        # lin:<design>:<all|out|sym|skw>:<column>: the linear filter fitted to the training series, results/learned/linear.csv
            v = self.lin.loc[(p[1], LIN[p[2]]), p[3]]
        elif kind == "linend":     # linend:<design>:<all|out>:<column>: the linear filter for the last quarter, results/learned/linear_end.csv
            v = self.linend.loc[(p[1], LIN[p[2]]), p[3]]
        elif kind == "linendcount":  # linendcount:<all|out>:below:<number>, or linendcount:<all|out>:net: designs where the one-sided
            #                          network (mean of runs, four end dates) is below the linear filter; linendcount:<all|out>:semax
            x = pd.Series({d: self.linend.loc[(d, LIN[p[1]]), "vs_hp"] for d in SKEWED + OTHER})
            if p[2] == "below":
                v = int((x < float(p[3])).sum())
            elif p[2] == "semax":
                v = float(self.linend[self.linend.index.get_level_values("estimate") != "HP"]["vs_hp_se"].max())
            else:
                a = self.lend_all[(self.lend_all["scope"] == "four dates") & (self.lend_all["estimate"] == LEND[p[1]])]
                v = int((a.groupby("design")["vs_hp"].mean().loc[list(SKEWED + OTHER)] < x).sum())
        elif kind == "hpc":        # hpc:<design>:<interior|end>:<all|out>:<column>: HP plus a constant fitted on the training series
            v = self.hpc.loc[(p[1], p[2], HPC[p[3]]), p[4]]
        elif kind == "tr":         # tr:<net|lin|hpc>:<interior|end>:<all|out>:<design>[:c]: ratio to HP of a fitted filter in one design
            v = self.trained(p[1], p[2], p[3], centred=p[-1] == "c").loc[p[4]]
        elif kind == "trmean":     # trmean:<net|lin|hpc>:<interior|end>:<all|out>:<skewed|other|all|own>[:c]: mean over designs of the ratio to HP
            group = {"skewed": SKEWED, "other": OTHER, "all": SKEWED + OTHER, "own": OWN7}[p[4]]
            v = self.trained(p[1], p[2], p[3], centred=p[-1] == "c").loc[list(group)].mean()
        elif kind == "hpcse":      # hpcse:<interior|end>: largest standard error of the ratio to HP of HP plus a constant
            x = self.hpc.xs(p[1], level="part")
            v = x[x.index.get_level_values("estimate") != "HP"]["vs_hp_se"].max()
        elif kind in ("trcount", "trrange", "trown", "trprinted"):
            # trcount:<net|lin|hpc>:<interior|end>:<all|out>:<below|belowc|lin|hpc>: designs where the filter is below HP (below), below
            #   HP with the mean error removed (belowc), below the linear filter (lin) or below HP plus a constant (hpc)
            # trown: the same count over the seven models at the calibration of their papers
            # trrange:<net|lin|hpc>:<interior|end>:<all|out>:<skewed|other|all|own>:<min|max>[:c]
            x = self.trained(p[1], p[2], p[3], centred=(kind != "trrange" and p[4] == "belowc") or (kind == "trrange" and p[-1] == "c"))
            if kind == "trrange":
                group = {"skewed": SKEWED, "other": OTHER, "all": SKEWED + OTHER, "own": OWN7}[p[4]]
                v = x.loc[list(group)].min() if p[5] == "min" else x.loc[list(group)].max()
            else:
                # counts are taken at the two decimals that the table prints, so that a reader can check them; a tie is on neither side
                y = 1.0 if p[4] in ("below", "belowc", "above") else self.trained(p[4], p[2], p[3]).round(2)
                x = x.round(2)
                z = (x > y) if (p[4] == "above" or p[-1] == "gt") else (x < y)
                v = int(z.loc[list(OWN7)].sum()) if kind == "trown" else int(z.loc[list(OWN4)].sum()) if kind == "trprinted" else int(z.sum())
        elif kind == "linrange":   # linrange:<estimate>:<skewed|other|all>:<min|max>[:column]
            group = {"skewed": SKEWED, "other": OTHER, "all": SKEWED + OTHER}[p[2]]
            x = [self.lin.loc[(d, LIN[p[1]]), p[4] if len(p) > 4 else "vs_hp"] for d in group]
            v = min(x) if p[3] == "min" else max(x)
        elif kind == "lincount":   # lincount:<estimate>:below:<number>, or lincount:<estimate>:net:<skewed|other|all>: designs where the net (mean of runs) is below the linear filter
            if p[2] == "below":
                v = int(sum(self.lin.loc[(d, LIN[p[1]]), "vs_hp"] < float(p[3]) for d in SKEWED + OTHER))
            else:
                group = {"skewed": SKEWED, "other": OTHER, "all": SKEWED + OTHER}[p[3]]
                v = int(sum(self.seeds.loc[(d, LRN[p[1]]), "vs_hp"] < self.lin.loc[(d, LIN[p[1]]), "vs_hp"] for d in group))
        elif kind == "netlin":     # netlin:<estimate>:<skewed|other|all>:<min|max>: RMSE of the network (mean of runs) over that of the linear filter
            group = {"skewed": SKEWED, "other": OTHER, "all": SKEWED + OTHER}[p[2]]
            x = [self.seeds.loc[(d, LRN[p[1]]), "vs_hp"] / self.lin.loc[(d, LIN[p[1]]), "vs_hp"] for d in group]
            v = min(x) if p[3] == "min" else max(x)
        elif kind == "seedmean":   # seedmean:<design>:<all|out|sym|skw>:<vs_hp|mean_err>: mean over the training runs
            v = self.seeds.loc[(p[1], LRN[p[2]]), p[3]]
        elif kind == "seedmeanrange":  # seedmeanrange:<estimate>:<skewed|other|all>:<min|max>[:column]
            group = {"skewed": SKEWED, "other": OTHER, "all": SKEWED + OTHER}[p[2]]
            x = [self.seeds.loc[(d, LRN[p[1]]), p[4] if len(p) > 4 else "vs_hp"] for d in group]
            v = min(x) if p[3] == "min" else max(x)
        elif kind == "seedmeancount":  # seedmeancount:<estimate>:below:<number>: designs where the mean ratio to HP is below a number
            v = int(sum(self.seeds.loc[(d, LRN[p[1]]), "vs_hp"] < float(p[3]) for d in SKEWED + OTHER))
        elif kind == "rev":        # rev:<design>:<column>: skewness of the model cycle and of its changes, results/repairs/reversibility.csv
            v = self.rev.loc[p[1], p[2]]
        elif kind == "revrange":   # revrange:<column>:<skewed|other|all>:<min|max>, or revrange:<column>:<group>:maxabs
            group = {"skewed": SKEWED, "other": OTHER, "all": SKEWED + OTHER}[p[2]]
            x = self.rev.loc[list(group), p[1]]
            v = {"min": x.min(), "max": x.max(), "maxabs": x.abs().max()}[p[3]]
        elif kind == "revcount":   # revcount:<number>: skewed designs where the eight-quarter change keeps less than that share of the skewness
            x = self.rev.loc[list(SKEWED)]
            v = int(((x["skew_d8"] / x["skew_cycle"]).abs() < float(p[1])).sum())
        elif kind == "levelshare":  # levelshare:<skewed|other|all>:<min|max|median>: squared mean error over MSE of HP, by design
            group = {"skewed": SKEWED, "other": OTHER, "all": SKEWED + OTHER, "own": OWN7}[p[1]]
            x = [self.rep.loc[(d, "trend", "HP"), "level_share"] for d in group]
            v = int(sum(z > 0.5 for z in x)) if p[2] == "abovehalf" else {"min": np.min, "max": np.max, "median": np.median}[p[2]](x)
        elif kind == "q50skew":    # q50skew:<skewed|all>:more: designs in which the cycle of the absolute fit is more skewed than the true cycle
            group = {"skewed": SKEWED, "all": SKEWED + OTHER}[p[1]]
            v = int(sum(round(self.rep.loc[(d, "trend", "qHP50"), "skew_est"], 2) < round(self.rep.loc[(d, "trend", "HP"), "skew_true"], 2) for d in group))
        elif kind == "trbeyond":   # trbeyond:<below|above>: designs in which the network, with the model left out, differs from HP by more
            #                        than two standard errors (first training run, standard error across test series)
            r = [self.lrn.loc[(d, "learned, family left out")] for d in SKEWED + OTHER]
            z = [(1 - x["vs_hp"]) / x["vs_hp_se"] for x in r]
            if len(p) > 2 and p[2] == "own":      # at the calibration of the seven papers
                z = [a for a, d in zip(z, SKEWED + OTHER) if d in OWN7]
            v = int(sum(a > 2 for a in z)) if p[1] == "below" else int(sum(a < -2 for a in z))
        elif kind in ("cyc", "cycset", "cyccount", "cycabove2se", "cycpair"):
            v = self.cycle_key(kind, p)
        elif kind == "resamp":     # resamp:<design or normal|t4>:<resampled|wild>:<statistic or skew>[:column]: results/asymtest/resample_check.csv
            x = pd.read_csv(RES / "asymtest" / "resample_check.csv").set_index(["design", "bootstrap", "stat"])
            v = x.loc[(p[1], p[2], p[3]), p[4] if len(p) > 4 else "reject_two_05"]
        elif kind == "resampdiff":  # resampdiff:max: largest distance, over the six designs and three statistics of resample_check.csv, between
            #                         the rate of the wild bootstrap there and in full_summary.csv at 304 quarters (other artificial series)
            x = pd.read_csv(RES / "asymtest" / "resample_check.csv")
            x = x[(x["check"] == "series") & (x["bootstrap"] == "wild")]
            v = max(abs(r["reject_two_05"] - self.full.loc[(r["design"], r["stat"], 304), "reject_two_05"]) for _, r in x.iterrows())
        elif kind == "ucdiscard":  # ucdiscard:<n|fits>: fits of the unobserved-components model that are discarded because the
            #                        autoregressive coefficients sum to 0.9999 or more, over the 17 model designs, and the number of fits
            raw = pd.concat([pd.read_csv(RES / "models" / f"raw_{d}.csv").query("target == 'trend' and filter == 'UC'") for d in SKEWED + OTHER])
            assert int(raw["rmse"].isna().sum()) == int((raw["uc_arsum"] >= 0.9999).sum())
            v = int(raw["rmse"].isna().sum()) if p[1] == "n" else len(raw)
        elif kind == "mtdiff":     # mtdiff:<design>:<se>: standard error of the difference between the mean RMSE of HP over the first
            #                        series of a design (the column Text of the table by trend) and over all of them (the table of models)
            raw = pd.read_csv(RES / "models" / f"raw_{p[1]}.csv").query("target == 'trend' and filter == 'HP'")
            n = int(self.mt.loc[(p[1], "i2", "trend", "HP"), "n"])
            assert abs(raw[raw["rep"] < n]["rmse"].mean() - self.mt.loc[(p[1], "i2", "trend", "HP"), "rmse"]) < 1e-3
            col = p[3] if len(p) > 3 else "rmse"      # mtdiff:<design>:se:<column> for another column, the skewness of the cycle
            assert abs(raw[raw["rep"] < n][col].mean() - self.mt.loc[(p[1], "i2", "trend", "HP"), col]) < 1e-3
            v = raw[col].std(ddof=1) * np.sqrt(1.0 / n - 1.0 / len(raw))
        elif kind == "usocyc":     # usocyc:<series>:<start>:<end>:<variant>:<statistic>[:column]: results/asymtest/us_other_cycle_bootstrap.csv
            x = pd.read_csv(RES / "asymtest" / "us_other_cycle_bootstrap.csv").set_index(["series", "start", "end", "variant", "stat"])
            v = x.loc[(p[1], p[2], p[3], p[4], p[5]), p[6] if len(p) > 6 else "p_two_sided"]
        elif kind == "notrend":    # notrend:<design>:<column>: results/asymtest/cycle_without_trend.csv (qhp/draft16.py)
            v = pd.read_csv(RES / "asymtest" / "cycle_without_trend.csv").set_index("design").loc[p[1], p[2]]
        elif kind == "shrink":     # shrink:<design>:<T>:<column>, or shrink:<table5|all>:<T or any>:<column>:<min|max|mean|positive>:
            #                        results/asymtest/wild_shrink.csv (qhp/draft16.py); positive counts the designs with a share above zero
            x = pd.read_csv(RES / "asymtest" / "wild_shrink.csv")
            if p[1] in ("table5", "all"):
                from qhp.fullboot import FIRST as _F1, BROAD as _F2
                x = x[x["design"].isin(_F1 + _F2)] if p[1] == "table5" else x
                x = x if p[2] == "any" else x[x["T"] == int(p[2])]
                v = int((x.groupby("design")[p[3]].max() > 0).sum()) if p[4] == "positive" else {"min": np.min, "max": np.max, "mean": np.mean}[p[4]](x[p[3]])
            else:
                v = x.set_index(["design", "T"]).loc[(p[1], int(p[2])), p[3]]
        elif kind == "usparts":    # usparts:<sample>:<column>: results/asymtest/us_fit_difference_parts.csv (qhp/usparts.py)
            v = pd.read_csv(RES / "asymtest" / "us_fit_difference_parts.csv").set_index("sample").loc[p[1], p[2]]
        elif kind == "uscyc":      # uscyc:<sample>:<statistic>:<column>: results/asymtest/us_cycle_bootstrap.csv (qhp/usparts.py)
            v = pd.read_csv(RES / "asymtest" / "us_cycle_bootstrap.csv").set_index(["sample", "stat"]).loc[(p[1], p[2]), p[3]]
        elif kind == "modzero":    # modzero:<design>:<target>: RMSE of an estimate of zero in every quarter
            v = self.modzero(p[1], p[2])
        elif kind == "minabove2se":  # minabove2se:<design>: the smallest rejection rate, with the series of that design, that is more than
            #                          two standard errors of a true rate of 0.05 above 0.05
            n = int(self.full.loc[(p[1], "l1l2", 304), "n"])
            v = (np.floor((0.05 + 2 * np.sqrt(0.05 * 0.95 / n)) * n) + 1) / n
        elif kind == "hpresid":    # hpresid:<skewed|other|all|symm>:<min|max>, or hpresid:<design>: s.d. of the error of HP with the mean error
            #                        of each series removed, over the s.d. of the true cycle (deviation from trend)
            groups = {"skewed": SKEWED, "other": OTHER, "all": SKEWED + OTHER, "symm": ("gi_occ", "gi_lin", "gs_free", "kn_clark")}
            f = lambda d: self.rep.loc[(d, "trend", "HP"), "sd_err"] / self.rep.loc[(d, "trend", "HP"), "sd_true"]
            v = f(p[1]) if p[1] not in groups else {"min": min, "max": max}[p[2]](f(d) for d in groups[p[1]])
        elif kind == "secondtarget":  # secondtarget:<skewed|all>: designs whose model defines a gap that differs from the first target
            v = len(self.second(SKEWED if p[1] == "skewed" else SKEWED + OTHER))
        elif kind == "trlevel":    # trlevel:<interior|end>:<all|out>: designs where the mean error of the network is larger in absolute
            #                        value than that of HP, at the two decimals of the table
            n = 0
            for d in SKEWED + OTHER:
                if p[1] == "interior":
                    hp, net = self.lrn.loc[(d, "HP"), "mean_err"], self.seeds.loc[(d, LRN[p[2]]), "mean_err"]
                else:
                    a = self.lend_all[(self.lend_all["scope"] == "four dates") & (self.lend_all["design"] == d)].groupby("estimate")["mean_err"].mean()
                    hp, net = a.loc["HP"], a.loc[LEND[p[2]]]
                n += abs(round(net, 2)) > abs(round(hp, 2))
            v = int(n)
        elif kind == "designstatus":  # designstatus:<paper|variant|no>: number of model designs of each kind
            st = design_table(self)
            v = sum(x.lower().startswith(p[1]) for x in st.values())
        elif kind == "stylised":   # stylised:<n|meanerr_disc|ham_worst>: the designs of our own stylised models, not in the paper
            m = self.mod.xs("trend", level="target")
            m = m[~m.index.get_level_values("design").isin(SKEWED + OTHER)]
            r = m["rmse"].unstack()
            v = {"n": len(r), "meanerr_disc": (m["mean_err"] + m["mean_true"]).abs().max(),
                 "ham_worst": (r.idxmax(axis=1) == "Hamilton").sum()}[p[1]]
        elif kind == "sestat":     # sestat:<models|sim>:<column>: largest standard error of a column of the four filters over the designs
            if (p[1], p[2]) not in self._sestat:
                out = []
                files = ([RES / "models" / f"raw_{d}.csv" for d in SKEWED + OTHER] if p[1] == "models"
                         else sorted((RES / "sim").glob("raw_*.csv")))
                for f in files:
                    r = pd.read_csv(f)
                    if p[1] == "models":
                        r = r[r["target"] == "trend"]
                    g = r[r["filter"].isin(list(FOUR.values()))].groupby("filter")[p[2]]
                    out.append((g.std(ddof=1) / np.sqrt(g.count())).max())
                self._sestat[(p[1], p[2])] = max(out)
            v = self._sestat[(p[1], p[2])]
        elif kind == "pref":       # pref:<design>:<statistic>:<column>: testing before repairing with the p-value of each series
            v = self.pref.loc[(p[1], p[2]), p[3]]
        elif kind == "prefrange":  # prefrange:<statistic>:<column>:<skewed|other|all>:<min|max>
            group = {"skewed": SKEWED, "other": OTHER, "all": SKEWED + OTHER}[p[3]]
            x = [self.pref.loc[(d, p[1]), p[2]] for d in group]
            v = min(x) if p[4] == "min" else max(x)
        elif kind == "ham":        # ham:<kappa>:<OLS|LAD|Q80|HP>:<column>: Hamilton's regression with other fits, calibrated design
            h = pd.read_csv(RES / "hamilton_i2_T304.csv")
            h = h[(h["kappa"].round(2) == float(p[1])) & (h["filter"] == ("HP" if p[2] == "HP" else f"Ham-{p[2]}"))]
            v = h[p[3]].iloc[0]
        elif kind == "hamfit":     # hamfit:<design>:<OLS|LAD|Q80>:<column>, or hamfit:se_max: the same on the model designs
            h = pd.read_csv(RES / "repairs" / "hamilton_summary.csv")
            h = h[h["target"] == "trend"].set_index(["design", "filter"])
            if p[1] in ("se_max", "se_lad", "se_q80"):
                v = h["vs_ols_se"].max() if p[1] == "se_max" else h.xs({"se_lad": "Ham-LAD", "se_q80": "Ham-Q80"}[p[1]], level="filter")["vs_ols_se"].max()
            else:
                v = h.loc[(p[1], f"Ham-{p[2]}"), p[3]]
        elif kind == "hamratio":   # hamratio:<kappa>:<LAD|Q80>: RMSE over that of least squares, calibrated design
            h = pd.read_csv(RES / "hamilton_i2_T304.csv")
            h = h[h["kappa"].round(2) == float(p[1])].set_index("filter")["rmse"]
            v = h[f"Ham-{p[2]}"] / h["Ham-OLS"]
        elif kind == "hamfitcount":  # hamfitcount:<LAD|Q80>:<below|above>: designs whose ratio to least squares is two standard errors from one
            h = pd.read_csv(RES / "repairs" / "hamilton_summary.csv")
            h = h[(h["target"] == "trend") & (h["filter"] == f"Ham-{p[1]}")]
            z = (h["vs_ols"] - 1.0) / h["vs_ols_se"]
            v = int((z < -2).sum() if p[2] == "below" else (z > 2).sum())
        elif kind == "hamfitdiff":   # hamfitdiff:<LAD|Q80>:<column>:<max|n_below_010>: largest distance from least squares in a column
            h = pd.read_csv(RES / "repairs" / "hamilton_summary.csv")
            h = h[h["target"] == "trend"].pivot(index="design", columns="filter", values=p[2])
            x = (h[f"Ham-{p[1]}"] - h["Ham-OLS"]).abs()
            v = x.max() if p[3] == "max" else int((x < 0.10).sum())
        elif kind == "hamfitrange":  # hamfitrange:<LAD|Q80>:<skewed|other|all>:<min|max>[:column]
            h = pd.read_csv(RES / "repairs" / "hamilton_summary.csv")
            h = h[h["target"] == "trend"].set_index(["design", "filter"])
            group = {"skewed": SKEWED, "other": OTHER, "all": SKEWED + OTHER}[p[2]]
            x = [h.loc[(d, f"Ham-{p[1]}"), p[4] if len(p) > 4 else "vs_ols"] for d in group]
            v = min(x) if p[3] == "min" else max(x)
        elif kind == "simstat":    # counts over the 32 simulated designs
            r = self.sim["rmse"].unstack()
            v = {"n": len(r), "hp_best": (r.idxmin(axis=1) == "HP").sum(), "ham_worst": (r.idxmax(axis=1) == "Hamilton").sum(),
                 "hp_within3": (r["HP"] <= 1.03 * r.min(axis=1)).sum()}[p[1]]
        elif kind == "modstat":    # counts over the published designs, deviation from trend
            r = self.mod["rmse"].unstack().xs("trend", level="target").loc[list(SKEWED + OTHER)]
            if p[1] in ("ham_worst", "n"):
                v = {"ham_worst": (r.idxmax(axis=1) == "Hamilton").sum(), "n": len(r)}[p[1]]
            else:                  # an estimate of zero: its RMSE is the root mean square of the true cycle, by series
                zero = pd.Series({d: self.zero_rmse(d) for d in r.index})
                t = self.mod.xs("trend", level="target")
                corr, sdr = t["corr"].unstack().loc[r.index], t["sd_ratio"].unstack().loc[r.index]
                v = {"ham_above_zero": (r["Hamilton"] > zero).sum(), "others_above_zero": (r[["HP", "Baxter-King", "UC"]].gt(zero, axis=0)).sum().sum(),
                     "ham_corr_below_hp": (corr["Hamilton"] < corr["HP"]).sum(), "ham_corr_min": corr["Hamilton"].min(),
                     "ham_corr_max": corr["Hamilton"].max(), "hp_corr_min": corr["HP"].min(), "hp_corr_max": corr["HP"].max(),
                     "ham_sd_min": sdr["Hamilton"].min(), "ham_sd_max": sdr["Hamilton"].max()}[p[1]]
        elif kind == "repse":      # largest standard error of a ratio to HP among the estimates reported
            x = self.rep.xs("trend", level="target")
            shown = [EST[k] for k in ("q50", "q65", "q80", "q90", "q95", "hub", "l1", "enet", "absabs", "absabs300", "sh65", "sh80",
                                      "sh90", "sh95", "lik", "mode", "orc")]
            v = x[x.index.get_level_values("filter").isin(shown)]["vs_hp_se"].max()
        elif kind == "chk":
            v = self.chk.loc[CHK[p[1]], "paper" if p[-1] == "paper" else "here"]
        elif kind == "rt":
            v = self.rt.loc[{"Ham": "Hamilton", "UC": "UC"}.get(p[1], EST.get(p[1], p[1])), p[2]]
        elif kind == "rtsplit":    # rtsplit:<estimate>:<below|above>:<n|rms|ratio>: revisions on US GDP by the sign of the final HP cycle
            g = pd.read_csv(RES / "us" / "us_realtime_gaps.csv").iloc[:int(self.rt.loc["HP", "n"])]
            m = (g["final: HP"] < 0) if p[2] == "below" else (g["final: HP"] > 0)
            name = EST.get(p[1], p[1])
            rms = lambda e: float(np.sqrt(((g[f"final: {e}"] - g[f"rt: {e}"])[m] ** 2).mean()))     # noqa: E731
            v = {"n": int(m.sum()), "rms": rms(name), "ratio": rms(name) / rms("HP")}[p[3]]
        elif kind == "rtrule":
            v = self.rtrule.loc[RULES[p[1]], p[2]]
        elif kind == "end":
            v = self.end.loc[(p[1], p[2], {"Ham": "Hamilton", "UC": "UC"}.get(p[3], EST.get(p[3], p[3]))), p[4]]
        elif kind == "endrange":   # endrange:<estimate>:<skewed|other|high|all>:<min|max>[:column], last quarter, deviation from trend
            group = {"skewed": SKEWED, "other": OTHER, "high": HIGH, "all": SKEWED + OTHER}[p[2]]
            name = {"Ham": "Hamilton", "UC": "UC"}.get(p[1], EST.get(p[1], p[1]))
            x = [self.end.loc[(d, "trend", name), p[4] if len(p) > 4 else "vs_hp"] for d in group]
            v = min(x) if p[3] == "min" else max(x)
        elif kind == "endse":      # endse:<min|max>: standard error of the mean error of HP at the last quarter over the designs;
            #                        endse:<design>:t: the mean error of HP there over its standard error
            if not hasattr(self, "_endse"):
                self._endse = {}
                for d in SKEWED + OTHER:
                    r = pd.read_csv(RES / "realtime" / f"raw_{d}.csv.gz")
                    r = r[(r["target"] == "trend") & (r["filter"] == "HP")]
                    e = r["est"] - r["true"]
                    self._endse[d] = (e.mean(), e.std(ddof=1) / np.sqrt(len(e)))
            if p[1] in ("min", "max"):
                x = [b for _, b in self._endse.values()]
                v = min(x) if p[1] == "min" else max(x)
            else:
                v = abs(self._endse[p[1]][0]) / self._endse[p[1]][1]
        elif kind == "endstat":
            e = self.end.xs("trend", level="target")
            hp = e.xs("HP", level="filter")["rmse"]
            inner = pd.Series({d: self.rep.loc[(d, "trend", "HP"), "rmse"] for d in SKEWED + OTHER})
            ham = e.xs("Hamilton", level="filter")["vs_hp"]
            shown = e[e.index.get_level_values("filter").isin(["Hamilton", "UC", "qHP50", "qHP80", "likelihood rule, upper", "mode rule, upper"])]
            v = {"hp_ratio_min": (hp / inner).min(), "hp_ratio_max": (hp / inner).max(), "ham_above110": (ham > 1.10).sum(),
                 "ham_min": ham.min(), "ham_max": ham.max(), "se_max": shown["vs_hp_se"].max(), "n": e["n"].max(),
                 "se_max_two_sided": shown[shown.index.get_level_values("filter") != "Hamilton"]["vs_hp_se"].max()}[p[1]]
        elif kind == "lrn":
            v = self.lrn.loc[(p[1], LRN[p[2]]), p[3]]
        elif kind == "lrnrange":
            group = {"skewed": SKEWED, "other": OTHER, "high": HIGH, "all": SKEWED + OTHER}[p[2]]
            x = [self.lrn.loc[(d, LRN[p[1]]), p[4] if len(p) > 4 else "vs_hp"] for d in group]
            v = min(x) if p[3] == "min" else max(x)
        elif kind == "lrncount":   # lrncount:<estimate>:<below|above>:<other estimate or a number>: designs where vs_hp is below / above
            x = self.lrn.xs(LRN[p[1]], level="estimate")["vs_hp"].loc[list(SKEWED + OTHER)]
            y = float(p[3]) if p[3][0].isdigit() else self.lrn.xs(LRN[p[3]], level="estimate")["vs_hp"].loc[list(SKEWED + OTHER)]
            v = (x < y).sum() if p[2] == "below" else (x > y).sum()
        elif kind == "lrnse":
            v = self.lrn[self.lrn.index.get_level_values("estimate") != "HP"]["vs_hp_se"].max()
        elif kind == "lusrange":   # mean of the US cycle over the seven nets with one family left out
            x = [self.lus.loc[f"learned, without {f}", "mean"] for f in ("dns", "af", "sgu", "hns", "gi", "gs", "kn")]
            v = min(x) if p[1] == "min" else max(x)
        elif kind == "lrnseed":    # variation across training runs, results/learned/seeds.csv and us_seeds.csv
            sd = pd.read_csv(RES / "learned" / "seeds.csv")
            us = pd.read_csv(RES / "learned" / "us_seeds.csv")
            if p[1] == "n":
                v = sd["seed"].nunique()
            elif p[1] == "spread":         # lrnseed:spread:<estimate>: largest range of the ratio to HP across runs, over designs
                x = sd[sd["estimate"] == LRN[p[2]]].groupby("design")["vs_hp"]
                v = (x.max() - x.min()).max()
            elif p[1] == "below":          # lrnseed:below:<estimate>:<min|max>: designs with a ratio below one, fewest and most across runs
                x = sd[sd["estimate"] == LRN[p[2]]].groupby("seed")["vs_hp"].apply(lambda r: (r < 1).sum())
                v = x.min() if p[3] == "min" else x.max()
            elif p[1] == "us":             # lrnseed:us:<mix>:<min|max>: mean of the U.S. cycle across runs
                x = us[us["estimate"] == LUS[p[2]]]["mean"]
                v = x.min() if p[3] == "min" else x.max()
            else:
                raise KeyError(key)
        elif kind == "lus":
            v = self.lus.loc[LUS[p[1]], p[2]]
        elif kind == "lend":
            v = self.lend.loc[(SCOPE[p[2]], p[1], LEND[p[3]]), p[4]]
        elif kind == "lendrange":
            group = {"skewed": SKEWED, "other": OTHER, "high": HIGH, "all": SKEWED + OTHER}[p[3]]
            x = [self.lend.loc[(SCOPE[p[1]], d, LEND[p[2]]), p[5] if len(p) > 5 else "vs_hp"] for d in group]
            v = min(x) if p[4] == "min" else max(x)
        elif kind == "lendcount":
            x = self.lend.loc[SCOPE[p[1]]].xs(LEND[p[2]], level="estimate")["vs_hp"].loc[list(SKEWED + OTHER)]
            y = float(p[4]) if p[4][0].isdigit() else self.lend.loc[SCOPE[p[1]]].xs(LEND[p[4]], level="estimate")["vs_hp"].loc[list(SKEWED + OTHER)]
            v = (x < y).sum() if p[3] == "below" else (x > y).sum()
        elif kind == "lendseed":
            a = self.lend_all
            a = a[(a["scope"] == SCOPE[p[2]]) & (a["estimate"] == LEND[p[3]])]
            if p[1] == "spread":
                x = a.groupby("design")["vs_hp"]
                v = (x.max() - x.min()).max()
            else:
                x = a.groupby("seed")["vs_hp"].apply(lambda r: (r < 1).sum())
                v = x.min() if p[4] == "min" else x.max()
        elif kind == "lendse":
            x = self.lend.loc[SCOPE[p[1]]]
            v = x[x.index.get_level_values("estimate").str.startswith("learned")]["vs_hp_se"].max()
        elif kind == "lendus":
            v = self.lendus.loc[LUS[p[1]], p[2]]
        elif kind == "lendusrange":
            x = [self.lendus.loc[f"learned, without {f}", p[1]] for f in ("dns", "af", "sgu", "hns", "gi", "gs", "kn")]
            v = min(x) if p[2] == "min" else max(x)
        elif kind == "lendusseed":
            x = self.lendus_all[self.lendus_all["estimate"] == "learned, all"][p[1]]
            v = x.min() if p[2] == "min" else x.max()
        elif kind == "stat":
            four = list(FOUR.values())
            pub = self.mod.xs("trend", level="target").loc[list(SKEWED + OTHER)]
            both = pd.concat([pub.reset_index(), self.sim.reset_index()])
            both = both[both["filter"].isin(four)]
            if p[1] == "meanerr_disc":            # largest distance of a mean error from minus the mean of the cycle
                v = (both["mean_err"] + both["mean_true"]).abs().max()
            elif p[1] == "meanerr_spread_sim":    # largest spread of the mean error across the four filters, simulated designs
                x = self.sim.reset_index()
                x = x[x["filter"].isin(four)].groupby("design")["mean_err"]
                v = (x.max() - x.min()).max()
            elif p[1] == "median_skew_other":     # median trend against HP: largest difference in skewness, six other designs
                v = max(abs(self.rep.loc[(d, "trend", "qHP50"), "skew_est"] - self.rep.loc[(d, "trend", "HP"), "skew_est"])
                        for d in OTHER)
            else:
                raise KeyError(key)
        elif kind == "choice":     # choice:<rule>:<quantile or n>: number of series over all published designs
            r = pd.concat([pd.read_csv(RES / "repairs" / f"rules_{d}.csv") for d in SKEWED + OTHER])
            v = len(r) if p[2] == "n" else (r[RULES[p[1]]].round(2) == float(p[2])).sum() if p[2] != "above65" else (r[RULES[p[1]]] > 0.66).sum()
        else:
            raise KeyError(key)
        v = float(v)
        if np.isnan(v):
            raise KeyError(f"{key}: no value in the result files")
        if fmt == "pct":
            return f"{100 * v:.0f}"
        if fmt == "gain":
            return f"{100 * (1 - v):.0f}"
        if fmt == "loss":
            return f"{100 * (v - 1):.0f}"
        if fmt == "abs":
            return f"{abs(v):.2f}"
        if fmt == "abs1":
            return f"{abs(v):.1f}"
        if fmt == "raw":
            return f"{v:,.0f}" if v == int(v) and abs(v) >= 1000 else f"{v:g}"
        return minus(f"{v:.{int(fmt)}f}")


def minus(s):
    """-0.00 is printed as 0.00; the minus sign is set in math mode."""
    if s.startswith("-") and float(s) == 0:
        s = s[1:]
    return "$-$" + s[1:] if s.startswith("-") else s


FULLSTATS = ["l1l2", "triples_hp", "skew_hp"]
FULLLAB = {"kappa_k000": "$\\kappa=0$", "trend_rw_k000": "$\\kappa=0$, random-walk trend", "vol_garch_k000": "$\\kappa=0$, GARCH shocks",
           "kappa_k050": "$\\kappa=0.5$", "kappa_k100": "$\\kappa=1$"}
# sets of model designs for the statements on the bootstrap for every series
FULLSETS = {"outlier": ("outlier_k050", "outlier_k100"), "skewed": SKEWED, "skewed9": tuple(d for d in SKEWED if d not in ("dns_pi2", "hns_elb")),
            "symm": ("gi_occ", "gi_lin", "gs_free"), "models": SKEWED + OTHER,
            "extrasym": ("trend_linear_k000", "trend_breaks_k000", "length_r97_k000", "fat_tails_k000", "vol_break_k000",
                         "ms_T200_p9_t00", "ms_k000", "skew_k000", "outlier_k000"),
            "extrapow": ("trend_rw_k100", "ms_k100"), "fattails": ("fat_tails_k000",), "r97": ("length_r97_k000",), "volbreak": ("vol_break_k000",), "outlier0": ("outlier_k000",),
            "asymtrend": ("ms_k000", "skew_k000"), "garch": ("vol_garch_k000",), "giocc": ("gi_occ",)}
FULLSETS["sym13"] = ("kappa_k000", "trend_rw_k000", "kn_clark", "vol_garch_k000") + FULLSETS["extrasym"]   # every design with a symmetric cycle
# The null of the tests: the filtered cycle and its negative have one distribution. It holds where trend and cycle are linear in
# shocks whose distribution is unchanged by a change of all signs (normal, Student, GARCH, a break in variance, slope changes
# that are normal), and it is false where the changes of the trend are skewed or one quarter is an outlier.
FULLSETS["nullsim"] = tuple(d for d in FULLSETS["sym13"] if d not in ("ms_k000", "skew_k000", "outlier_k000"))
FULLSETS["nullfalse"] = ("ms_k000", "skew_k000", "outlier_k000")
FULLSETS["nullmod"] = ("gi_lin", "gs_free")           # the two model designs that are linear
NULLHOLDS = FULLSETS["nullsim"] + FULLSETS["nullmod"]
# Where the null is false the true cycle is either symmetric or close to it (a skewness below 0.25 in absolute value) or skewed.
FULLSETS["nullsym"] = FULLSETS["nullfalse"] + ("af_base", "gi_occ")
NULLCUT = 0.25
EXTRALAB = {"trend_linear_k000": "Straight-line trend", "trend_breaks_k000": "Broken-line trend",
            "length_r97_k000": "Persistence of the cycle 0.97", "fat_tails_k000": "Student $t$ shocks, four degrees of freedom",
            "vol_break_k000": "Standard deviation of the shocks halves at mid-sample", "ms_T200_p9_t00": "Markov-switching cycle, symmetric, 200 quarters",
            "ms_k000": "Trend growth switches between two states", "skew_k000": "Trend with rare permanent losses",
            "outlier_k000": "One quarter with output 8 percent lower", "trend_rw_k100": "$\\kappa=1$, random-walk trend",
            "ms_k100": "$\\kappa=1$, trend growth switches between two states"}


OUTLIERLAB = {"outlier_k050": "$\\kappa=0.5$", "outlier_k100": "$\\kappa=1$"}


def FULLBLOCKS(order, have):
    """The blocks of the tables with a bootstrap for every series: title and designs, those that the run has reached."""
    size = [d for d in order[:4] if d in have]
    blocks = [("Symmetric cycle, calibrated process and linear statistical model", size), ("Calibrated process, skewed cycle", [d for d in ("kappa_k050", "kappa_k100") if d in have]),
              ("Skewed model designs", [d for d in SKEWED if d in have]),
              ("Other model designs", [d for d in OTHER if d in have and d not in size])]
    return [b for b in blocks if b[1]]


BENCH = {"hp": "HP", "lin": "linear smoother", "lik": "particle, likelihood-chosen", "sym": "particle, assumed 0",
         "full": "particle, assumed 1", "q80": "qHP80"}


def f2(v, d=2):
    return "" if pd.isna(v) else minus(f"{v:.{d}f}")


def write_table(name, header, rows, align):
    body = "\\begin{tabular}{" + align + "}\n\\toprule\n" + header + "\\\\\n\\midrule\n"
    for r in rows:
        body += r if isinstance(r, str) else " & ".join(r) + " \\\\\n"
    body += "\\bottomrule\n\\end{tabular}\n"
    (TAB / f"{name}.tex").write_text(body)


def tables(D):
    # simulated series: the calibrated design by asymmetry
    rows = []
    for k, lab in (("kappa_k000", "0"), ("kappa_k050", "0.5"), ("kappa_k100", "1")):
        for i, (a, name) in enumerate(FOUR.items()):
            x = D.sim.loc[(k, name)]
            rows.append([lab if i == 0 else "", name, f2(x["mean_true"]) if i == 0 else "", f2(x["skew_true"]) if i == 0 else "",
                         f2(x["rmse"]), f2(x["mean_err"]), f2(x["corr"]), f2(x["sd_ratio"]), f2(x["skew_est"]),
                         f"{100 * x['pos_est']:.0f}", f2(x["end_rmse"])])
        rows.append("\\addlinespace\n")
    write_table("sim_kappa", "$\\kappa$ & Filter & Mean & Skew. & RMSE & Mean error & Corr. & S.d. ratio & Skew. & Positive & End RMSE",
                rows[:-1], "llrrrrrrrrr")
    # simulated series: other designs at full asymmetry
    rows = []
    for d, lab in (("length_r50_k100", "Short cycles (persistence 0.5)"), ("length_r97_k100", "Long cycles (persistence 0.97)"),
                   ("trend_rw_k100", "Random-walk trend"), ("trend_breaks_k100", "Broken-line trend"),
                   ("trend_linear_k100", "Straight-line trend"), ("ms_T200_p5_t20", "Markov switching, persistence 0.5"),
                   ("ms_T200_p9_t20", "Markov switching, persistence 0.9")):
        x = D.sim.loc[d]
        rows.append([lab, f2(x.loc["HP", "mean_true"]), f2(x.loc["HP", "skew_true"])] + [f2(x.loc[n, "rmse"]) for n in FOUR.values()]
                    + [f2(x.loc["HP", "mean_err"])] + [f2(x.loc[n, "skew_est"]) for n in FOUR.values()])
    write_table("sim_other", "Design & Mean & Skew. & \\multicolumn{4}{c}{RMSE: HP, BK, Hamilton, UC} & HP mean error & \\multicolumn{4}{c}{Skewness: HP, BK, Hamilton, UC}",
                rows, "lrrrrrrrrrrr")
    for target in ("trend", "gap"):
        order = [d["id"] for d in R.designs()]
        # models: the cycle and the four filters
        rows = []
        for d in order:
            hp = D.rep.loc[(d, target, "HP")]
            sp = D.levelsplit(d, target)
            rows.append([LABEL[d], f2(hp["mean_true"]), f2(hp["sd_true"]), f2(hp["skew_true"]), f"{100 * hp['pos_true']:.0f}"]
                        + [f2(D.mod.loc[(d, target, n), "rmse"]) for n in FOUR.values()]
                        + [f2(hp["mean_err"]), f"{100 * hp['level_share']:.0f}", f"{100 * sp['sys']:.0f}"])
        write_table(f"models_{target}", " & \\multicolumn{4}{c}{True cycle} & \\multicolumn{4}{c}{RMSE} & \\multicolumn{3}{c}{Hodrick-Prescott} \\\\\n"
                    "\\cmidrule(lr){2-5}\\cmidrule(lr){6-9}\\cmidrule(lr){10-12}\n"
                    "Design & Mean & S.d. & Skew. & Positive & HP & BK & Hamilton & UC & Mean error & Level share & Systematic",
                    rows, "lrrrrrrrrrrr")
        if target == "trend":     # the table of the text: the cycle against the path without shocks, and the model gap beside it
            rows = []
            for group in (SKEWED, OTHER):
                for d in group:
                    hp, g = D.rep.loc[(d, "trend", "HP")], D.rep.loc[(d, "gap", "HP")]
                    a, b = D.levelsplit(d, "trend"), D.levelsplit(d, "gap")
                    rows.append([LABEL[d], f2(hp["mean_true"]), f2(hp["sd_true"]), f2(hp["skew_true"])]
                                + [f2(D.mod.loc[(d, "trend", n), "rmse"]) for n in FOUR.values()] + [f2(D.modzero(d, "trend"))]
                                + [f2(hp["mean_err"]), f"{100 * hp['level_share']:.0f}", f"{100 * a['sys']:.0f}",
                                   f2(g["mean_true"]), f2(g["rmse"]), f2(D.modzero(d, "gap")), f"{100 * g['level_share']:.0f}", f"{100 * b['sys']:.0f}"])
                rows.append("\\addlinespace\n")
            write_table("models_text", " & \\multicolumn{3}{c}{True cycle} & \\multicolumn{5}{c}{RMSE} & \\multicolumn{3}{c}{Hodrick-Prescott} & \\multicolumn{5}{c}{Against the model gap: HP} \\\\\n"
                        "\\cmidrule(lr){2-4}\\cmidrule(lr){5-9}\\cmidrule(lr){10-12}\\cmidrule(lr){13-17}\n"
                        "Design & Mean & S.d. & Skew. & HP & BK & Hamilton & UC & Zero & Mean error & Level share & Systematic & Mean of gap & RMSE & Zero & Level share & Systematic",
                        rows[:-1], "lrrrrrrrrrrrrrrrr")
            # the absolute fit in the Hodrick-Prescott filter and in Hamilton's regression
            rows = []
            for group in (SKEWED, OTHER):
                for d in group:
                    x, h = D.rep.loc[(d, "trend")], D.hamfit.loc[d]
                    rows.append([LABEL[d], f2(x.loc["HP", "mean_true"]), f2(x.loc["HP", "skew_true"]),
                                 f2(x.loc["qHP50", "vs_hp"]), f2(x.loc["HP", "mean_err"]), f2(x.loc["qHP50", "mean_err"]),
                                 f2(x.loc["HP", "skew_est"]), f2(x.loc["qHP50", "skew_est"]),
                                 f2(h.loc["Ham-LAD", "rmse"] / h.loc["Ham-OLS", "rmse"]), f2(h.loc["Ham-OLS", "mean_err"]), f2(h.loc["Ham-LAD", "mean_err"]),
                                 f2(h.loc["Ham-OLS", "skew_est"]), f2(h.loc["Ham-LAD", "skew_est"])])
                rows.append("\\addlinespace\n")
            write_table("fits", " & \\multicolumn{2}{c}{True cycle} & \\multicolumn{5}{c}{Hodrick-Prescott penalty} & \\multicolumn{5}{c}{Hamilton's regression} \\\\\n"
                        "\\cmidrule(lr){2-3}\\cmidrule(lr){4-8}\\cmidrule(lr){9-13}\n"
                        " & & & RMSE & \\multicolumn{2}{c}{Mean error} & \\multicolumn{2}{c}{Skewness} & RMSE & \\multicolumn{2}{c}{Mean error} & \\multicolumn{2}{c}{Skewness} \\\\\n"
                        "Design & Mean & Skew. & Abs./sq. & Sq. & Abs. & Sq. & Abs. & Abs./sq. & Sq. & Abs. & Sq. & Abs.",
                        rows[:-1], "lrrrrrrrrrrrr")
        # models: skewness and the quarters at the constraint
        rows = []
        for d in order:
            x = D.mod.loc[(d, target)]
            rows.append([LABEL[d], f2(x.loc["HP", "skew_true"])] + [f2(x.loc[n, "skew_est"]) for n in FOUR.values()]
                        + [f"{100 * x.loc['HP', 'pos_true']:.0f}"] + [f"{100 * x.loc[n, 'pos_est']:.0f}" for n in FOUR.values()]
                        + [f2(x.loc["HP", "corr"]), f2(x.loc["Hamilton", "corr"]), f2(D.rev.loc[d, "skew_d8"])])
        write_table(f"models_shape_{target}", " & \\multicolumn{5}{c}{Skewness} & \\multicolumn{5}{c}{Positive} & \\multicolumn{2}{c}{Correlation} & Change \\\\\n\\cmidrule(lr){2-6}\\cmidrule(lr){7-11}\\cmidrule(lr){12-13}\nDesign & True & HP & BK & Ham. & UC & True & HP & BK & Ham. & UC & HP & Ham. & Skew.",
                    rows, "lrrrrrrrrrrrrr")
        # repairs
        rows = []
        for d in order:
            x = D.rep.loc[(d, target)]
            rows.append([LABEL[d]] + [f2(x.loc[n, "vs_hp"]) for n in ("qHP50", "sq-abs", "abs-abs")]
                        + [f2(x.loc[n, "vs_hp_c"]) for n in ("qHP50", "sq-abs", "abs-abs")])
        write_table(f"repairs_{target}", " & \\multicolumn{3}{c}{RMSE relative to HP} & \\multicolumn{3}{c}{Mean error removed} \\\\\n"
                    "\\cmidrule(lr){2-4}\\cmidrule(lr){5-7}\n"
                    "Design & Abs. fit & Abs. penalty & Both & Abs. fit & Abs. penalty & Both", rows, "lrrrrrr")
        # rules
        rows = []
        for d in order:
            x = D.rep.loc[(d, target)]
            rows.append([LABEL[d], f2(x.loc["likelihood rule, upper", "vs_hp"]), f2(x.loc["mode rule, upper", "vs_hp"]),
                         f2(x.loc["oracle, upper", "vs_hp"]),
                         f2(x.loc["likelihood rule, upper", "vs_hp_c"]), f2(x.loc["mode rule, upper", "vs_hp_c"]),
                         f2(x.loc["oracle, upper", "vs_hp_c"]),
                         f"{100 * x.loc['likelihood rule, upper', 'better_than_hp']:.0f}", f"{100 * x.loc['mode rule, upper', 'better_than_hp']:.0f}",
                         f"{100 * (1 - D.rules.loc[(d, 'tau_fit_upper'), '0.5']):.0f}", f"{100 * (1 - D.rules.loc[(d, 'tau_mode_upper'), '0.5']):.0f}",
                         f2(D.rules.loc[(d, "tau_fit_upper"), "mean"]), f2(D.rules.loc[(d, "tau_mode_upper"), "mean"]),
                         f2(D.rules.loc[(d, f"tau_best_upper_{target}"), "mean"])])
        write_table(f"rules_{target}", " & \\multicolumn{3}{c}{RMSE relative to HP} & \\multicolumn{3}{c}{Mean error removed} & \\multicolumn{2}{c}{Better than HP} & \\multicolumn{2}{c}{Off the median} & \\multicolumn{3}{c}{Mean quantile} \\\\\n\\cmidrule(lr){2-4}\\cmidrule(lr){5-7}\\cmidrule(lr){8-9}\\cmidrule(lr){10-11}\\cmidrule(lr){12-14}\nDesign & Likelihood & Mode & Best & Likelihood & Mode & Best & Likelihood & Mode & Likelihood & Mode & Likelihood & Mode & Best",
                    rows, "lrrrrrrrrrrrrr")
    # US GDP
    rows = []
    for sample in ("2019Q4", "2024Q4"):
        rows.append(f"\\multicolumn{{9}}{{l}}{{\\textit{{Sample 1949Q1 to {sample}}}}} \\\\\n")
        for lab, g in (("CBO gap", "CBO"), ("HP", "HP"), ("Baxter-King", "Baxter-King"), ("Hamilton", "Hamilton"),
                       ("Unobserved components", "UC"), ("HP with an absolute fit", "qHP50"),
                       ("HP with an absolute penalty", "sq-abs")):
            x = D.us.loc[(sample, g)]
            rows.append([lab, f2(x["mean"]), f2(x["sd"]), f2(x["skew"]), f"{100 * x['positive']:.0f}", f2(x["min"]),
                         f2(x["mean_in_recessions"]), "" if g == "CBO" else f2(x["corr_cbo"]), "" if g == "CBO" else f2(x["rmse_cbo"])])
        if sample == "2019Q4":
            rows.append("\\addlinespace\n")
    write_table("us", "Estimate & Mean & S.d. & Skew. & Positive & Minimum & In recessions & Corr. with CBO & RMSE to CBO", rows, "lrrrrrrrr")


def more_tables(D):
    # replication: each model against numbers printed in its paper
    def row(lab, key, dec=2, paper_dec=None):         # paper_dec: the decimals the paper prints
        m, c = CHK[key]
        x = D.chk.loc[(m, c)]
        return [lab, f2(x["paper"], dec if paper_dec is None else paper_dec), f2(x["here"], dec)]
    groups = (
        ("Dupraz, Nakamura and Steinsson (2025)",
         [("Unemployment, mean", "dns_u", 2, 1), ("Unemployment, s.d.", "dns_sd", 2, 1), ("Exit rate from employment, percent a month", "dns_exit", 2, 1),
          ("Slope of expansions on contractions", "dns_slope"), ("Duration of expansions, months", "dns_dur_exp", 1),
          ("Duration of contractions, months", "dns_dur_con", 1), ("Slope with flexible wages", "dns_flex_slope")]),
        ("Abbritti and Fahr (2013), working paper",
         [("S.d. of filtered output", "af_y"), ("S.d. of filtered unemployment", "af_u"), ("S.d. of filtered investment", "af_i"),
          ("Skewness of annual output growth", "af_sk"), ("S.d. of filtered output, symmetric costs", "af_y_sym")]),
        ("Abbritti and Fahr (2013), journal",
         [("S.d. of filtered output", "af_y_j"), ("S.d. of filtered unemployment", "af_u_j"), ("S.d. of filtered investment", "af_i_j"),
          ("Skewness of annual output growth", "af_sk_j")]),
        ("Schmitt-Groh\\'e and Uribe (2016)",
         [("Mean unemployment, $\\gamma=0.99$, article", "sgu_99_art", 1)] +
         [(f"Mean unemployment, $\\gamma={g}$, book", f"sgu_{t}_grid", 1) for t, g in (("995", "0.995"), ("99", "0.99"), ("98", "0.98"),
                                                                                    ("97", "0.97"), ("96", "0.96"))]),
        ("Hills, Nakata and Schmidt (2019)",
         [("Risky steady state: inflation", "hns_pi"), ("Risky steady state: output", "hns_y"), ("Risky steady state: policy rate", "hns_r"),
          ("Quarters at the bound, percent", "hns_share", 0), ("Inflation without the bound", "hns_pi_free")]),
        ("Guerrieri and Iacoviello (2017)",
         [("S.d. of consumption", "gi_c", 2, 1), ("S.d. of house prices", "gi_q", 2, 1), ("Consumption trough after house prices fall", "gi_trough", 2, 1),
          ("Hours trough after house prices fall", "gi_hours", 2, 1), ("Consumption peak after house prices rise", "gi_peak", 2, 1)]),
        ("Garga and Singh (2021)",
         [("Liquidity shock: output", "gs_liq_y"), ("Liquidity shock: wage inflation", "gs_liq_w"), ("Liquidity shock: real rate", "gs_liq_r"),
          ("Monetary shock: output", "gs_mon_y"), ("Monetary shock: wage inflation", "gs_mon_w"), ("Monetary shock: real rate", "gs_mon_r")]))
    rows = []
    for g, items in groups:
        for i, it in enumerate(items):
            rows.append([g if i == 0 else ""] + row(*it))
        rows.append("\\addlinespace\n")
    write_table("replication", "Model & Number & Paper & Here", rows[:-1], "llrr")
    # US GDP at the end of the sample
    rows = []
    for lab, g in (("HP", "HP"), ("Hamilton", "Hamilton"), ("Unobserved components", "UC"), ("Median trend", "qHP50"), ("Huber", "Huber"),
                   ("$\\ell_1$ penalty", "sq-abs"), ("Elastic net", "elastic net"), ("Quantile 0.65", "qHP65"), ("Quantile 0.80", "qHP80"),
                   ("Quantile 0.90", "qHP90"), ("HP shifted, 0.80", "HP+shift80"), ("Likelihood rule", "likelihood rule, upper"),
                   ("Mode rule", "mode rule, upper")):
        x = D.rt.loc[g]
        rows.append([lab, f2(x["mean_realtime"]), f2(x["mean_final"]), f2(x["rms_revision"]), f2(x["sd_final"]), f2(x["noise_to_signal"]),
                     f2(x["corr"]), f"{100 * x['same_sign']:.0f}", f2(x["mean_realtime_in_recessions"]), f2(x["mean_final_in_recessions"])])
    write_table("us_realtime", " & \\multicolumn{2}{c}{Mean} & \\multicolumn{5}{c}{Revision} & \\multicolumn{2}{c}{In recessions} \\\\\n"
                "\\cmidrule(lr){2-3}\\cmidrule(lr){4-8}\\cmidrule(lr){9-10}\n"
                "Estimate & Real time & Final & RMS & S.d. of final & Ratio & Corr. & Same sign & Real time & Final", rows, "lrrrrrrrrr")
    if D.end is None:
        return
    # published models at the last quarter of the sample
    rows = []
    for d in [x["id"] for x in R.designs()]:
        e = D.end.loc[(d, "trend")]
        rows.append([LABEL[d], f2(D.rep.loc[(d, "trend", "HP"), "rmse"]), f2(e.loc["HP", "rmse"]), f2(e.loc["HP", "mean_err"])]
                    + [f2(e.loc[n, "vs_hp"]) for n in ("Hamilton", "UC", "qHP50")])
    write_table("realtime_trend", " & \\multicolumn{3}{c}{HP} & \\multicolumn{3}{c}{RMSE at the last quarter relative to HP} \\\\\n"
                "\\cmidrule(lr){2-4}\\cmidrule(lr){5-7}\n"
                "Design & Interior & Last quarter & Mean error & Hamilton & UC & HP, abs. fit", rows, "lrrrrrr")


def design_table(D):
    """The 17 designs of the published models: what each is, and whether it is the paper's or ours. The
    parameter values are read from the code that draws the series."""
    import inspect

    from qhp.gs import GSParams
    from qhp.hns import HNSParams
    gs, hns = GSParams(), HNSParams()
    src = inspect.getsource(M.draw)
    strong = float(re.search(r"high=GSParams\(varrho=([0-9.]+)\)", src).group(1))
    des = {d["id"]: d for d in R.designs()}
    share = lambda d: f"{100 * D.mod.loc[(d, 'trend', 'HP'), 'bound_share']:.0f}"       # noqa: E731
    infl = lambda d: f"{100 * (des[d]['infl'] - 1):.0f}"                                # noqa: E731
    P, V, T, Q = "Paper", "Variant", "No constraint", "Paper, not as printed"
    what = {
        "dns_pi2": (f"Printed parameters, inflation of {infl('dns_pi2')} percent a year", P),
        "dns_pi3": (f"The same with inflation of {infl('dns_pi3')} percent", V),
        "dns_pi4": (f"The same with inflation of {infl('dns_pi4')} percent", V),
        "af_base": ("Calibration of the working paper; technology, preference and monetary shocks", P),
        "af_av": ("The same model with a risk-premium shock and small technology shocks, after Aiyar and Voigts (2019)", V),
        "hns_elb": (f"Printed parameters with a coefficient on inflation of {hns.phi_pi:g}; at the bound in {share('hns_elb')} percent of quarters", Q),
        "hns_free": ("The same parameters and shocks without the bound", T),
        "sgu_g99": (f"Baseline: wages can fall by at most {100 * (1 - des['sgu_g99']['gamma']):.0f} percent a quarter", P),
        "sgu_g98": (f"The same with a fall of at most {100 * (1 - des['sgu_g98']['gamma']):.0f} percent", V),
        "sgu_g96": (f"The same with a fall of at most {100 * (1 - des['sgu_g96']['gamma']):.0f} percent", V),
        "gi_occ": (f"Posterior modes from the authors' files; the borrowing limit is slack in {share('gi_occ')} percent of quarters", Q),
        "gi_lin": ("The same shocks with the limit always binding and no lower bound", T),
        "gs_elb": (f"Paper's parameters; liquidity-demand shocks with persistence {gs.rho_xi:g} and a standard deviation of "
                   f"{100 * gs.sd_xi:.2f} percent, which is ours; at the bound in {share('gs_elb')} percent of quarters", Q + "; shock size ours"),
        "gs_free": ("The same parameters and shocks without the bound", T),
        "gs_high": (f"Inverse elasticity of innovation of {strong:g} in place of {gs.varrho:g}, so that a slump lowers the level of "
                    f"productivity by more", V),
        "kn_pluck": ("Their Model 1 at the estimates of their Table 1", P),
        "kn_clark": ("Their Model 4, the linear model of Clark (1987), same table", P),
    }
    paper = {"dns": "Dupraz, Nakamura and Steinsson (2025). Wage floor in a search model, unemployment is plucked up",
             "af": "Abbritti and Fahr (2013). Asymmetric wage adjustment costs",
             "hns": "Hills, Nakata and Schmidt (2019). Lower bound on the interest rate",
             "sgu": "Schmitt-Groh\\'e and Uribe (2016). Wage floor under a currency peg",
             "gi": "Guerrieri and Iacoviello (2017). Housing collateral constraint",
             "gs": "Garga and Singh (2021). Endogenous growth and a lower bound, hysteresis",
             "kn": "Kim and Nelson (1999). Markov-switching pluck in a statistical model"}
    rows, last = [], None
    for d in des:
        m = des[d]["model"]
        if last is not None and m != last:
            rows.append("\\addlinespace\n")
        rows.append([paper[m] if m != last else "", LABEL[d], what[d][0], what[d][1]])
        last = m
    write_table("model_designs", "Model and source of asymmetry & Design & Parameters and shocks & Status", rows, r">{\raggedright\arraybackslash}p{4.4cm}>{\raggedright\arraybackslash}p{3.5cm}>{\raggedright\arraybackslash}p{7.2cm}>{\raggedright\arraybackslash}p{1.9cm}")
    return {k: v[1] for k, v in what.items()}


def learned_tables(D):
    if D.lrn is None:
        return
    rows = []
    for d in [x["id"] for x in R.designs()]:
        x = D.lrn.loc[d]
        rows.append([LABEL[d]] + [f2(x.loc[LRN[k], "vs_hp"]) for k in ("lik", "mode", "best", "all", "out", "sym", "skw")]
                    + [f2(x.loc[LRN[k], "mean_err"]) for k in ("HP", "all", "out", "sym", "skw")])
    rows = ["\\multicolumn{13}{l}{\\textit{A. RMSE relative to Hodrick-Prescott, and mean error}} \\\\\n"] + rows + ["\\addlinespace\n",
            "\\multicolumn{13}{l}{\\textit{B. RMSE relative to Hodrick-Prescott with the mean error of each estimate removed}} \\\\\n"]
    for d in [x["id"] for x in R.designs()]:
        x = D.lrn.loc[d]
        rows.append([LABEL[d]] + [f2(x.loc[LRN[k], "vs_hp_c"]) for k in ("lik", "mode", "best", "all", "out", "sym", "skw")] + [""] * 5)
    write_table("learned", " & \\multicolumn{3}{c}{Quantile trends} & \\multicolumn{4}{c}{Learned filter, trained on} & \\multicolumn{5}{c}{Mean error} \\\\\n"
                "\\cmidrule(lr){2-4}\\cmidrule(lr){5-8}\\cmidrule(lr){9-13}\n"
                "Design & Likelihood & Mode & Best & All & Others & Symmetric & Skewed & HP & All & Others & Symmetric & Skewed", rows, "lrrrrrrrrrrrr")
    rows = []
    for lab, k in (("CBO gap", "CBO"), ("HP", "HP"), ("Network, all models", "all"), ("Network, the other six designs", "sym"),
                   ("Network, the eleven skewed designs", "skw"), ("Network, without plucking", "dns"), ("Network, without wage rigidity", "af"),
                   ("Network, without wage floor", "sgu"), ("Network, without lower bound", "hns"), ("Network, without collateral", "gi"),
                   ("Network, without hysteresis", "gs"), ("Network, without statistical", "kn")):
        x = D.lus.loc[LUS[k]]
        rows.append([lab, f2(x["mean"]), f2(x["sd"]), f2(x["skew"]), f"{100 * x['positive']:.0f}", f2(x["min"]), f2(x["mean_in_recessions"]),
                     "" if k == "CBO" else f2(x["corr_cbo"])])
    write_table("learned_us", "Estimate & Mean & S.d. & Skew. & Positive & Minimum & In recessions & Corr. with CBO", rows, "lrrrrrrr")
    if D.lend is None:
        return
    rows = []
    for d in [x["id"] for x in R.designs()]:
        a, b = D.lend.loc[("four dates", d)], D.lend.loc[("last", d)]
        rows.append([LABEL[d]] + [f2(a.loc[LEND[k], "vs_hp"]) for k in ("all", "out")] + [f2(a.loc[LEND[k], "mean_err"]) for k in ("HP", "all", "out")]
                    + [f2(b.loc[LEND[k], "vs_hp"]) for k in ("all", "out", "lik", "q80", "UC")])
    rows = ["\\multicolumn{11}{l}{\\textit{A. RMSE relative to Hodrick-Prescott, and mean error}} \\\\\n"] + rows + ["\\addlinespace\n",
            "\\multicolumn{11}{l}{\\textit{B. RMSE relative to Hodrick-Prescott with the mean error of each estimate removed}} \\\\\n"]
    for d in [x["id"] for x in R.designs()]:
        a, b = D.lend.loc[("four dates", d)], D.lend.loc[("last", d)]
        rows.append([LABEL[d]] + [f2(a.loc[LEND[k], "vs_hp_c"]) for k in ("all", "out")] + [""] * 3
                    + [f2(b.loc[LEND[k], "vs_hp_c"]) for k in ("all", "out", "lik", "q80", "UC")])
    # the table of the text: the two networks, a linear filter and HP plus a constant, all fitted to the same training series
    trows = []
    for part, title in (("interior", "A. Interior of the sample"), ("end", "B. Last quarter of the sample, four end dates")):
        trows.append(f"\\multicolumn{{16}}{{l}}{{\\textit{{{title}}}}} \\\\\n")
        t = {(w, sc, c): D.trained(w, part, sc, centred=c) for w in ("net", "lin", "hpc") for sc in ("all", "out") for c in (False, True)}
        for group in (SKEWED, OTHER):
            for d in group:
                if part == "interior":
                    mix = [f2(D.seeds.loc[(d, LRN[k]), "vs_hp"]) for k in ("sym", "skw")]
                    me = [f2(D.lrn.loc[(d, "HP"), "mean_err"])] + [f2(D.seeds.loc[(d, LRN[k]), "mean_err"]) for k in ("all", "out")]
                else:
                    mix = ["", ""]
                    a = D.lend_all[(D.lend_all["scope"] == "four dates") & (D.lend_all["design"] == d)].groupby("estimate")["mean_err"].mean()
                    me = [f2(a.loc["HP"])] + [f2(a.loc[LEND[k]]) for k in ("all", "out")]
                trows.append([LABEL[d]] + [f2(t[("net", sc, False)][d]) for sc in ("all", "out")] + mix
                             + [f2(t[(w, sc, False)][d]) for w in ("lin", "hpc") for sc in ("all", "out")]
                             + [f2(t[(w, sc, True)][d]) for w in ("net", "lin") for sc in ("all", "out")] + me)
            trows.append("\\addlinespace\n")
    write_table("learned_text", " & \\multicolumn{8}{c}{RMSE relative to HP} & \\multicolumn{4}{c}{Same, mean error removed} & \\multicolumn{3}{c}{Mean error} \\\\\n"
                "\\cmidrule(lr){2-9}\\cmidrule(lr){10-13}\\cmidrule(lr){14-16}\n"
                " & \\multicolumn{4}{c}{Network, trained on} & \\multicolumn{2}{c}{Linear} & \\multicolumn{2}{c}{HP plus constant} & \\multicolumn{2}{c}{Network} & \\multicolumn{2}{c}{Linear} & & \\multicolumn{2}{c}{Network} \\\\\n"
                "\\cmidrule(lr){2-5}\\cmidrule(lr){6-7}\\cmidrule(lr){8-9}\\cmidrule(lr){10-11}\\cmidrule(lr){12-13}\\cmidrule(lr){15-16}\n"
                "Design & All & Others & Symm. & Skewed & All & Others & All & Others & All & Others & All & Others & HP & All & Others", trows[:-1], "l" + "r" * 15)
    write_table("learned_end", " & \\multicolumn{5}{c}{Four end dates} & \\multicolumn{5}{c}{Last quarter of the full sample, RMSE relative to HP} \\\\\n"
                "\\cmidrule(lr){2-6}\\cmidrule(lr){7-11}\n"
                " & \\multicolumn{2}{c}{RMSE relative to HP} & \\multicolumn{3}{c}{Mean error} & \\multicolumn{2}{c}{Learned} & & & \\\\\n"
                "Design & All & Others & HP & All & Others & All & Others & Likelihood & Quantile 0.8 & UC", rows, "lrrrrrrrrrr")
    rows = []
    for lab, k in (("HP", "HP"), ("Learned, all models", "all"), ("Learned, without plucking", "dns"), ("Learned, without wage rigidity", "af"),
                   ("Learned, without wage floor", "sgu"), ("Learned, without lower bound", "hns"), ("Learned, without collateral", "gi"),
                   ("Learned, without hysteresis", "gs"), ("Learned, without statistical", "kn")):
        x = D.lendus.loc[LUS[k]]
        rows.append([lab, f2(x["mean"]), f2(x["sd"]), f2(x["mean_in_recessions"]), f2(x["rmse_cbo"]), f2(x["noise_to_signal"]), f2(x["corr_final"]),
                     f2(x["mean_final_in_recessions"])])
    write_table("learned_end_us", " & \\multicolumn{4}{c}{End dates 1978Q4 to 2019Q4} & \\multicolumn{3}{c}{End dates to 2009Q4, against the final estimate} \\\\\n"
                "\\cmidrule(lr){2-5}\\cmidrule(lr){6-8}\n"
                "Estimate & Mean & S.d. & In recessions & RMSE to CBO & Revision / s.d. & Corr. & Final, in recessions", rows, "lrrrrrrr")


SIMLAB = {"kappa_k000": "$\\kappa=0$", "kappa_k025": "$\\kappa=0.25$", "kappa_k050": "$\\kappa=0.5$",
          "kappa_k075": "$\\kappa=0.75$", "kappa_k100": "$\\kappa=1$", "length_r97_k000": "$\\kappa=0$, persistence 0.97",
          "length_r97_k100": "$\\kappa=1$, persistence 0.97", "trend_rw_k000": "$\\kappa=0$, random-walk trend",
          "trend_rw_k100": "$\\kappa=1$, random-walk trend", "ms_T200_p9_t00": "Markov switching, symmetric",
          "ms_T200_p9_t20": "Markov switching, recessions at $-2$"}
ROBLAB = {"plain": "Normal", "vol_break": "S.d. halves at mid-sample", "vol_garch": "GARCH(1,1)", "fat_tails": "Student $t$, 4 d.f."}
PERMLAB = {"ms": "Growth switches between two states", "skew": "Random walk with rare permanent losses",
           "outlier": "Trend of the text, one quarter 8 percent lower"}
THREE = ("l1l2", "triples_hp", "skew_hp")


def diag_tables(D):
    """Tables of the diagnostic section, from results/asymtest/."""
    def cells(d, col, T=None):
        out = []
        for st in THREE:
            key = (d, st) if T is None else (T, d, st)
            src = D.asy if T is None else D.asy_all
            out.append(f2(src.loc[key, col]) if key in src.index and col in src.columns else "")
        return out

    head = (" & & \\multicolumn{3}{c}{Resampling} & \\multicolumn{3}{c}{Wild bootstrap} & "
            "\\multicolumn{3}{c}{Wild bootstrap, 120 quarters} \\\\\n\\cmidrule(lr){3-5}\\cmidrule(lr){6-8}\\cmidrule(lr){9-11}\n"
            "Design & Skewness & Fit diff. & Triples & Skew. & Fit diff. & Triples & Skew. & Fit diff. & Triples & Skew.")
    rows = []
    for d, lab in list(SIMLAB.items()) + [(d, LABEL[d]) for d in SKEWED + OTHER]:
        rows.append([lab, f2(D.asy.loc[(d, "skew_hp"), "true_skew"])] + cells(d, "reject") + cells(d, "reject_wild")
                    + cells(d, "reject_wild", 120))
        if d in ("ms_T200_p9_t20", SKEWED[-1]):
            rows.append("\\addlinespace\n")
    write_table("diag", head, rows, "lrrrrrrrrrr")

    head = (" & & \\multicolumn{3}{c}{Resampling} & \\multicolumn{3}{c}{Wild bootstrap} \\\\\n"
            "\\cmidrule(lr){3-5}\\cmidrule(lr){6-8}\nInnovations of the cycle & $\\kappa$ & Fit diff. & Triples & Skew. & Fit diff. & Triples & Skew.")
    rows = []
    for k in ("k000", "k100"):
        for kind, lab in ROBLAB.items():
            d = f"{kind}_{k}"
            rows.append([lab, "0" if k == "k000" else "1"] + [f2(D.rob.loc[(d, st), "reject_boot"]) for st in THREE]
                        + [f2(D.rob.loc[(d, st), "reject_wild"]) for st in THREE])
        if k == "k000":
            rows.append("\\addlinespace\n")
    write_table("diag_robust", head, rows, "lrrrrrrr")

    head = (" & & & \\multicolumn{3}{c}{Resampling} & \\multicolumn{3}{c}{Wild bootstrap} \\\\\n"
            "\\cmidrule(lr){4-6}\\cmidrule(lr){7-9}\nTrend & $\\kappa$ & Skewness of growth & Fit diff. & Triples & Skew. & Fit diff. & Triples & Skew.")
    rows = []
    for k in ("k000", "k100"):
        for kind, lab in PERMLAB.items():
            d = f"{kind}_{k}"
            if (d, "l1l2") not in D.perm.index:
                continue
            rows.append([lab, "0" if k == "k000" else "1", f2(D.perm.loc[(d, "l1l2"), "skew_trend_growth"])]
                        + [f2(D.perm.loc[(d, st), "reject_boot"]) for st in THREE] + [f2(D.perm.loc[(d, st), "reject_wild"]) for st in THREE])
        if k == "k000":
            rows.append("\\addlinespace\n")
    write_table("diag_permanent", head, rows, "lrrrrrrrr")

    head = (" & & \\multicolumn{2}{c}{Resampling} & \\multicolumn{2}{c}{Wild bootstrap} \\\\\n"
            "\\cmidrule(lr){3-4}\\cmidrule(lr){5-6}\nStatistic & Value & Two-sided & Deep slumps & Two-sided & Deep slumps")
    rows = []
    for smp in ("2019Q4", "2024Q4"):
        rows.append(f"\\multicolumn{{6}}{{l}}{{\\textit{{Sample to {smp}}}}} \\\\\n")
        for st, lab in (("l1l2", "Difference between absolute and squared fit"), ("triples_hp", "Triples statistic of the HP cycle"),
                        ("skew_hp", "Skewness of the HP cycle")):
            a, b = D.asyus.loc[(smp, "resampled", st)], D.asyus.loc[(smp, "wild", st)]
            rows.append([lab, f2(a["value"], 3), f2(a["p_two_sided"], 3), f2(a["p_deep_slumps"], 3), f2(b["p_two_sided"], 3),
                         f2(b["p_deep_slumps"], 3)])
        if smp == "2019Q4":
            rows.append("\\addlinespace\n")
    write_table("diag_us", head, rows, "lrrrrr")

    head = (" & & \\multicolumn{3}{c}{Fit difference} & \\multicolumn{3}{c}{Triples} & \\multicolumn{3}{c}{Skewness} \\\\\n"
            "\\cmidrule(lr){3-5}\\cmidrule(lr){6-8}\\cmidrule(lr){9-11}\nSeries and sample & Quarters & Value & Two-sided & Deep & "
            "Value & Two-sided & Deep & Value & Two-sided & Deep")
    rows = []
    names = {("unrate", "1948Q1"): "Unemployment rate, sign changed, 1948Q1", ("indpro", "1948Q1"): "Industrial production, 1948Q1",
             ("indpro", "1919Q1"): "Industrial production, 1919Q1"}
    for (ser, start), lab in names.items():
        for end in ("2019Q4", "2024Q4"):
            r = [f"{lab} to {end}", str(int(D.uso.loc[(ser, start, end, "wild", "l1l2"), "n"]))]
            for st in ("l1l2", "triples_hp", "skew_hp"):
                x = D.uso.loc[(ser, start, end, "wild", st)]
                r += [f2(x["value"], 3), f2(x["p_two_sided"], 3), f2(x["p_deep_slumps"], 3)]
            rows.append(r)
        rows.append("\\addlinespace\n")
    write_table("diag_us_other", head, rows[:-1], "lrrrrrrrrrr")
    # the table of the text: GDP, unemployment (with two other ways of filtering it) and industrial production, wild bootstrap
    f_rob = RES / "asymtest" / "us_unrate_robust.csv"
    rob = pd.read_csv(f_rob).set_index(["variant", "stat"]) if f_rob.exists() else None
    trows = []
    for end in ("2019Q4", "2024Q4"):
        r = [f"Real GDP, 1949Q1 to {end}", str(int(D.asyus.loc[(end, "wild", "l1l2"), "n"]))]
        for st in ("l1l2", "triples_hp", "skew_hp"):
            x = D.asyus.loc[(end, "wild", st)]
            r += [f2(x["value"], 3), f2(x["p_two_sided"], 3), f2(x["p_deep_slumps"], 3)]
        trows.append(r)
    trows.append("\\addlinespace\n")
    k = 0
    for (ser, start), lab in names.items():
        trows += rows[k:k + 2]
        k += 3
        if ser == "unrate" and rob is not None:
            for var, vlab in (("level_100000", "\\quad to 2019Q4, smoothing parameter 100,000"), ("log_1600", "\\quad to 2019Q4, log of the rate")):
                r = [vlab, str(int(rob.loc[(var, "l1l2"), "n"]))]
                for st in ("l1l2", "triples_hp", "skew_hp"):
                    x = rob.loc[(var, st)]
                    r += [f2(x["value"], 3), f2(x["p_two_sided"], 3), f2(x["p_deep_slumps"], 3)]
                trows.append(r)
        trows.append("\\addlinespace\n")
    gc = pd.read_csv(RES / "asymtest" / "us_cycle_bootstrap.csv").set_index(["sample", "stat"])["p_two_sided"]
    oc = pd.read_csv(RES / "asymtest" / "us_other_cycle_bootstrap.csv").set_index(["series", "start", "end", "variant", "stat"])["p_two_sided"]
    cyc = {f"Real GDP, 1949Q1 to {end}": [f2(gc[(end, st)], 3) for st in ("triples_hp", "skew_hp")] for end in ("2019Q4", "2024Q4")}
    for (ser, start), lab in names.items():
        for end in ("2019Q4", "2024Q4"):
            cyc[f"{lab} to {end}"] = [f2(oc[(ser, start, end, "level_1600", st)], 3) for st in ("triples_hp", "skew_hp")]
    for var, vlab in (("level_100000", "\\quad to 2019Q4, smoothing parameter 100,000"), ("log_1600", "\\quad to 2019Q4, log of the rate")):
        cyc[vlab] = [f2(oc[("unrate", "1948Q1", "2019Q4", var, st)], 3) for st in ("triples_hp", "skew_hp")]
    head_all = (" & & \\multicolumn{3}{c}{Fit difference} & \\multicolumn{3}{c}{Triples} & \\multicolumn{3}{c}{Skewness} & \\multicolumn{2}{c}{Bootstrap of the cycle} \\\\\n"
                "\\cmidrule(lr){3-5}\\cmidrule(lr){6-8}\\cmidrule(lr){9-11}\\cmidrule(lr){12-13}\nSeries and sample & Quarters & Value & Two-sided & Deep & "
                "Value & Two-sided & Deep & Value & Two-sided & Deep & Triples & Skewness")
    write_table("diag_us_all", head_all, [r if isinstance(r, str) else r + cyc[r[0]] for r in trows[:-1]], "lrrrrrrrrrrrr")

    # the simulated designs and their parameters, from the code that draws them
    import inspect
    from qhp import simsection as S
    from qhp.dgp import Calibration, simulate_ms
    cal, ds = Calibration(), pd.DataFrame(S.designs())
    ms = {k: v.default for k, v in inspect.signature(simulate_ms).parameters.items() if v.default is not inspect.Parameter.empty}
    lst = lambda x: ", ".join(f"{v:g}" for v in sorted(set(x)))                       # noqa: E731
    fam = {f: ds[ds["family"] == f] for f in ("kappa", "length", "trend", "ms")}
    rows = [
        ["Calibrated", str(len(fam["kappa"])), f"Second differences $N(0, {cal.sigma_zeta:.3f}^2)$, mean growth {cal.g0:.2f}",
         f"Persistence {cal.rho:.2f}, innovation s.d. {cal.sigma_eps:.2f}", lst(fam["kappa"]["kappa"]), lst(fam["kappa"]["T"])],
        ["Cycle length", str(len(fam["length"])), "As calibrated",
         f"Persistence {lst(fam['length']['rho'])}, at the variance of the calibrated cycle", lst(fam["length"]["kappa"]), lst(fam["length"]["T"])],
        ["Other trends", str(len(fam["trend"])),
         f"Random walk with drift (s.d. {cal.sigma_eta:.2f}); line whose slope changes by $N(0, {cal.sigma_break:.2f}^2)$ with probability 1/{round(1 / cal.break_prob)} a quarter; straight line",
         "As calibrated", lst(fam["trend"]["kappa"]), lst(fam["trend"]["T"])],
        ["Markov switching", str(len(fam["ms"])), f"Random walk with drift {ms['mu']:g} (s.d. {ms['sigma_v']:g})",
         f"Persistence {lst(fam['ms']['phi'])}; intercept in recessions {lst(fam['ms']['tau1'])}".replace("-", "$-$")
         + f"; probabilities of staying {ms['p']:g} (recession) and {ms['q']:g}; innovation s.d. {ms['sigma_e']:g}", "", lst(fam["ms"]["T"])]]
    write_table("sim_designs", "Family & Designs & Trend & Cycle: first-order autoregression & $\\kappa$ & Quarters", rows,
                "llp{5.2cm}p{5.2cm}ll")

    # the sieve bootstrap of the filtered cycle on the same series, two-sided at 304 quarters (blank until its run has the design)
    null = lambda d: "Yes" if d in NULLHOLDS else ("No, sym." if d in FULLSETS["nullsym"] else "No, skew.")    # noqa: E731
    for d in set(D.full.index.get_level_values("design")):       # the three kinds agree with the skewness of the true cycle
        ts = abs(D.full.xs(d, level="design")["true_skew"].iloc[-1])
        assert (ts < NULLCUT) == (d in NULLHOLDS + FULLSETS["nullsym"]), (d, ts)
    hpskew = lambda d: f2(D.full.xs((d, "skew_hp"), level=("design", "stat"))["mean_stat"].iloc[-1])         # noqa: E731
    cyc2 = lambda d: [f2(D.cyc.loc[(d, st, 304), "reject_two_05"]) if D.cyc is not None and (d, st, 304) in D.cyc.index else ""   # noqa: E731
                      for st in ("triples_hp", "skew_hp")]
    Ts = (120, 200, 240, 304)
    head = (" & " + " & ".join(f"\\multicolumn{{3}}{{c}}{{{T} quarters}}" for T in Ts) + " \\\\\n"
            + "".join(f"\\cmidrule(lr){{{2 + 3 * i}-{4 + 3 * i}}}" for i in range(4)) + "\nDesign" + " & Fit diff. & Triples & Skew." * 4)
    rows = []
    for col in ("reject_two_05",):
        from qhp.fullboot import DESIGNS as _FD
        have = set(D.full.index.get_level_values("design"))
        for ds in FULLBLOCKS(_FD, have):
            for d in ds[1]:
                rows.append([FULLLAB.get(d) or LABEL[d]] + [f2(D.full.loc[(d, st, T), col]) for T in Ts for st in FULLSTATS])
            rows.append("\\addlinespace\n")
    write_table("diag_full_lengths", head, rows[:-1], "l" + "rrr" * 4)

    # the designs of the extra run (qhp/fullboot.py extra), with the wild bootstrap (panel A), and the bootstrap of the cycle at
    # the four lengths on these designs and on the first block of the table of the text (panel B)
    if set(FULLSETS["extrasym"] + FULLSETS["extrapow"]) <= have:
        rows = ["\\multicolumn{15}{l}{\\textit{A. Wild bootstrap}} \\\\\n"]
        blocks = [("Symmetric cycle", FULLSETS["extrasym"]), ("Fully asymmetric cycle", FULLSETS["extrapow"])]
        if set(OUTLIERLAB) <= have:      # the run of 18 December 2026 (qhp/fullboot.py outlier)
            blocks.append(("Asymmetric cycle and one quarter with output 8 percent lower", tuple(OUTLIERLAB)))
        out2 = {d: v + ", one quarter with output 8 percent lower" for d, v in OUTLIERLAB.items()}
        lab2 = lambda d: FULLLAB.get(d) or EXTRALAB.get(d) or out2.get(d) or LABEL[d]          # noqa: E731
        for title, ds in blocks:
            for d in ds:
                rows.append([lab2(d), null(d), hpskew(d)] + [f2(D.full.loc[(d, st, T), "reject_two_05"]) if (d, st, T) in D.full.index else ""
                                                             for T in Ts for st in FULLSTATS])
            rows.append("\\addlinespace\n")
        rows.append("\\multicolumn{15}{l}{\\textit{B. Bootstrap of the cycle}} \\\\\n")
        for ds in [FULLSETS["sym13"][:4]] + [b_[1] for b_ in blocks]:
            for d in ds:
                rows.append([lab2(d), null(d), ""] + [x for T in Ts for x in
                                                      [""] + [f2(D.cyc.loc[(d, st, T), "reject_two_05"]) if (d, st, T) in D.cyc.index else ""
                                                              for st in ("triples_hp", "skew_hp")]])
            rows.append("\\addlinespace\n")
        h2 = (" & & & " + " & ".join(f"\\multicolumn{{3}}{{c}}{{{T} quarters}}" for T in Ts) + " \\\\\n"
              + "".join(f"\\cmidrule(lr){{{4 + 3 * i}-{6 + 3 * i}}}" for i in range(4)) + "\nDesign & Null & HP skew. & "
              + " & ".join("Fit diff. & Triples & Skew." for _ in Ts))
        write_table("diag_full_extra", h2, rows[:-1], "llr" + "rrr" * 4)

    # the table of the text: the gap by length, and the other statistics beside it at full length
    head = (" & & & \\multicolumn{2}{c}{Skewness} & \\multicolumn{10}{c}{Wild bootstrap} & \\multicolumn{2}{c}{Bootstrap of the cycle} \\\\\n"
            "\\cmidrule(lr){4-5}\\cmidrule(lr){6-15}\\cmidrule(lr){16-17}\n"
            " & & & & & \\multicolumn{4}{c}{Fit difference} & \\multicolumn{3}{c}{Triples} & \\multicolumn{3}{c}{Skewness} & Triples & Skew. \\\\\n"
            "\\cmidrule(lr){6-9}\\cmidrule(lr){10-12}\\cmidrule(lr){13-15}\nDesign & Null & Series & True & HP cycle & 120 & 200 & 304 & One-sided & 120 & 200 & 304 & 120 & 200 & 304 & 304 & 304")
    rows = []
    for title, ds in FULLBLOCKS(_FD, have):
        rows.append(f"\\multicolumn{{17}}{{l}}{{\\textit{{{title}}}}} \\\\\n")
        for d in ds:
            g = lambda st, T, col="reject_two_05": f2(D.full.loc[(d, st, T), col])                  # noqa: E731
            rows.append([FULLLAB.get(d) or LABEL[d], null(d), str(int(D.full.loc[(d, "l1l2", 304), "n"])), f2(D.full.loc[(d, "l1l2", 304), "true_skew"]),
                         hpskew(d), g("l1l2", 120), g("l1l2", 200), g("l1l2", 304),
                         g("l1l2", 304, "reject_low_05"), g("triples_hp", 120), g("triples_hp", 200), g("triples_hp", 304),
                         g("skew_hp", 120), g("skew_hp", 200), g("skew_hp", 304)] + cyc2(d))
        rows.append("\\addlinespace\n")
    write_table("diag_full", head, rows[:-1], "llr" + "r" * 14)

    head = (" & & \\multicolumn{2}{c}{Median trend} & \\multicolumn{2}{c}{Quantile 0.8} & \\multicolumn{2}{c}{Rules} \\\\\n"
            "\\cmidrule(lr){3-4}\\cmidrule(lr){5-6}\\cmidrule(lr){7-8}\nDesign & Rejections & Always & On rejection & Always & On rejection & Likelihood & Mode")
    rows = []
    for group in (SKEWED, OTHER):
        for d in group:
            x = D.pre.loc[(d, "l1l2")]
            rows.append([LABEL[d], f"{100 * x['reject']:.0f}", f2(x["med_always"]), f2(x["med_if"]), f2(x["q80_always"]), f2(x["q80_if"]),
                         f2(x["lik_always"]), f2(x["mode_always"])])
        rows.append("\\addlinespace\n")
    write_table("pretest", head, rows[:-1], "lrrrrrrr")

    # the same table with the p-value of each series, once the full bootstrap has reached the 17 model designs
    if D.pref is not None and all((d, "l1l2") in D.pref.index for d in SKEWED + OTHER):
        rows = []
        for group in (SKEWED, OTHER):
            for d in group:
                x = D.pref.loc[(d, "l1l2")]
                rows.append([LABEL[d], f"{100 * x['reject']:.0f}", f2(x["med_always"]), f2(x["med_if"]), f2(x["q80_always"]), f2(x["q80_if"]),
                             f2(x["lik_always"]), f2(x["mode_always"])])
            rows.append("\\addlinespace\n")
        write_table("pretest_full", head, rows[:-1], "lrrrrrrr")
        rows = []
        for group in (SKEWED, OTHER):
            for d in group:
                r = [LABEL[d], f2(D.pref.loc[(d, "l1l2"), "q80_always"])]
                for st in ("l1l2", "triples_hp", "skew_hp"):
                    x = D.pref.loc[(d, st)]
                    r += [f"{100 * x['reject']:.0f}", f2(x["q80_if"]), f"{x['q80_gain']:.2f} ({x['q80_gain_se']:.2f})".replace("-", "$-$")]
                rows.append(r)
            rows.append("\\addlinespace\n")
        write_table("pretest_stats", " & & \\multicolumn{3}{c}{Fit difference} & \\multicolumn{3}{c}{Triples} & \\multicolumn{3}{c}{Skewness} \\\\\n"
                    "\\cmidrule(lr){3-5}\\cmidrule(lr){6-8}\\cmidrule(lr){9-11}\n"
                    "Design & Always & Rej. & On rej. & Against always & Rej. & On rej. & Against always & Rej. & On rej. & Against always",
                    rows[:-1], "lrrrrrrrrrr")

    ks = (0.0, 0.25, 0.5, 0.75, 1.0)
    head = "Estimate & " + " & ".join(f"$\\kappa={k:g}$" for k in ks)
    rows = []
    for lab, m in (("Hodrick-Prescott filter", "HP"), ("Best linear smoother, true parameters", "linear smoother"),
                   ("Nonlinear smoother, true asymmetry", None), ("Nonlinear smoother, asymmetry chosen by the likelihood", "particle, likelihood-chosen"),
                   ("Nonlinear smoother, symmetry assumed", "particle, assumed 0"),
                   ("Nonlinear smoother, $\\kappa=1$ assumed", "particle, assumed 1")):
        rows.append([lab] + [f2(D.bench.loc[(k, m if m else f"particle, assumed {k:g}"), "rmse"]) for k in ks])
        if lab.startswith("Best linear"):
            rows.append("\\addlinespace\n")
    rows = [r for r in rows if r is not None]
    rows.append("\\addlinespace\n")
    rows.append(["Share of series in which the likelihood chooses the true $\\kappa$"] + [f2(D.benchpick.loc[k]) for k in ks])
    write_table("bench", head, rows, "lrrrrr")

    head = (" & & \\multicolumn{2}{c}{Fixed threshold} & \\multicolumn{2}{c}{Bootstrap critical value} & "
            "\\multicolumn{2}{c}{Symmetry imposed} \\\\\n\\cmidrule(lr){3-4}\\cmidrule(lr){5-6}\\cmidrule(lr){7-8}\n"
            "Test designs & Skewness & All & Left out & All & Left out & All & Left out")
    rows = []
    L = D.asylrn
    sets = [("Symmetric, mean of %d", [d for d in D.asy_groups["sym"] if d in L.loc["all"].index]),
            ("Skewed, mean of %d", [d for d in D.asy_groups["skw"] if d in L.loc["all"].index]), None,
            ("$\\kappa=0$", ["kappa_k000"]), ("$\\kappa=0$, persistence 0.5", ["length_r50_k000"]),
            (LABEL["af_base"], ["af_base"]), ("$\\kappa=1$", ["kappa_k100"]), (LABEL["dns_pi2"], ["dns_pi2"]),
            (LABEL["sgu_g99"], ["sgu_g99"]), (LABEL["hns_elb"], ["hns_elb"])]
    for item in sets:
        if item is None:
            rows.append("\\addlinespace\n")
            continue
        lab, ds = item
        r = [lab % len(ds) if "%d" in lab else lab, f2(np.mean([D.asy.loc[(d, "skew_hp"), "reject"] for d in ds]))]
        for col in ("reject_fixed", "reject_bootstrap", "false_alarm_of_fixed_on_bootstrap"):
            r += [f2(L.loc["all"].loc[ds, col].mean()), f2(L.loc["family left out"].loc[ds, col].mean())]
        rows.append(r)
    write_table("diag_classifier", head, rows, "lrrrrrrr")


def extension_tables(D):
    order = [d["id"] for d in R.designs()]
    # the published designs on other trends
    kinds = ("i2", "i2s", "rw", "linear")
    rows = []
    for d in order:
        if d not in MTGROUP["all"]:
            continue
        x = D.mt.loc[d].xs("trend", level="target")
        rows.append([LABEL[d]] + [f2(x.loc[(k, "HP"), "rmse"]) for k in kinds] + [f2(x.loc[(k, "Hamilton"), "rel_rmse"]) for k in kinds]
                    + [f2(x.loc[(k, "UC"), "rel_rmse"]) for k in kinds] + [f2(x.loc[(k, "HP"), "skew_est"]) for k in kinds])
    trows = []
    for d in order:
        if d in MTGROUP["all"]:
            x = D.mt.loc[d].xs("trend", level="target")
            k3 = ("i2", "rw", "linear")
            trows.append([LABEL[d]] + [f2(x.loc[(k, "HP"), "rmse"]) for k in k3] + [f2(x.loc[(k, "Hamilton"), "rel_rmse"]) for k in k3]
                         + [f2(x.loc[(k, "UC"), "rel_rmse"]) for k in k3] + [f2(x.loc[(k, "HP"), "skew_est"]) for k in k3])
    sub3 = "Text & R.w. & Line"
    write_table("trends_text", " & \\multicolumn{3}{c}{RMSE of HP} & \\multicolumn{3}{c}{Hamilton relative to HP} & \\multicolumn{3}{c}{UC relative to HP}"
                " & \\multicolumn{3}{c}{Skewness of the HP cycle} \\\\\n\\cmidrule(lr){2-4}\\cmidrule(lr){5-7}\\cmidrule(lr){8-10}\\cmidrule(lr){11-13}\n"
                f"Design & {sub3} & {sub3} & {sub3} & {sub3}", trows, "l" + "r" * 12)
    sub = "Paper & Fresh & R.w. & Line"
    write_table("trends", " & \\multicolumn{4}{c}{RMSE of HP} & \\multicolumn{4}{c}{Hamilton relative to HP} & \\multicolumn{4}{c}{UC relative to HP}"
                " & \\multicolumn{4}{c}{Skewness of the HP cycle} \\\\\n\\cmidrule(lr){2-5}\\cmidrule(lr){6-9}\\cmidrule(lr){10-13}\\cmidrule(lr){14-17}\n"
                f"Design & {sub} & {sub} & {sub} & {sub}", rows, "l" + "r" * 16)
    # three more filters
    new = ("Hamilton", "BN", "bHP", "QW")
    rows = []
    sim = (("kappa_k000", "Calibrated, $\\kappa=0$"), ("kappa_k050", "Calibrated, $\\kappa=0.5$"), ("kappa_k100", "Calibrated, $\\kappa=1$"),
           ("trend_rw_k100", "Random-walk trend, $\\kappa=1$"), ("ms_T200_p9_t20", "Markov switching, persistence 0.9"))
    for d, lab in sim + tuple((d, LABEL[d]) for d in order):
        x = D.mf.loc[(d, "trend")]
        rows.append([lab, f2(x.loc["HP", "mean_true"])] + [f2(x.loc[n, "rel_rmse"]) for n in new] + [f2(x.loc[n, "rel_centred"]) for n in new[1:]]
                    + [f2(x.loc["HP", "skew_true"])] + [f2(x.loc[n, "skew_est"]) for n in ("HP",) + new]
                    + [f2(x.loc[n, "rel_end"]) for n in new])
        if d == sim[-1][0]:
            rows.append("\\addlinespace\n")
    write_table("morefilters", " & & \\multicolumn{4}{c}{RMSE relative to HP} & \\multicolumn{3}{c}{Mean error removed} & \\multicolumn{6}{c}{Skewness}"
                " & \\multicolumn{4}{c}{Last quarter, relative to HP} \\\\\n\\cmidrule(lr){3-6}\\cmidrule(lr){7-9}\\cmidrule(lr){10-15}\\cmidrule(lr){16-19}\n"
                "Design & Mean & Ham. & BN & bHP & QW & BN & bHP & QW & True & HP & Ham. & BN & bHP & QW & Ham. & BN & bHP & QW",
                rows, "l" + "r" * 18)
    # US GDP on the data of the time
    rows = []
    for lab, g in (("HP", "HP"), ("Hamilton", "Hamilton"), ("Unobserved components", "UC"), ("Median trend", "qHP50"),
                   ("Quantile 0.65", "qHP65"), ("Quantile 0.80", "qHP80"), ("Likelihood rule", "likelihood rule, upper"),
                   ("Mode rule", "mode rule, upper")):
        x = D.vt.loc[g]
        rows.append([lab, f2(x["mean_realtime"]), f2(x["mean_final"]), f2(x["rms_total"]), f2(x["rms_filter"]), f2(x["rms_data"]),
                     f2(x["ratio_total"]), f2(x["corr_realtime"]), f2(x["corr_quasi"]), f2(x["mean_realtime_in_recessions"]),
                     f2(x["mean_quasi_in_recessions"]), f2(x["mean_final_in_recessions"])])
    write_table("us_vintages", " & \\multicolumn{2}{c}{Mean} & \\multicolumn{4}{c}{Revision, root mean square} & \\multicolumn{2}{c}{Corr. with final}"
                " & \\multicolumn{3}{c}{In recessions} \\\\\n\\cmidrule(lr){2-3}\\cmidrule(lr){4-7}\\cmidrule(lr){8-9}\\cmidrule(lr){10-12}\n"
                "Estimate & Real time & Final & All & Filter & Data & Ratio & Real time & Final data & Real time & Final data & Final",
                rows, "l" + "r" * 11)
    # the diagnostic on the G7
    rows = []
    for c, lab in G7LAB.items():
        r = [lab]
        for smp in ("2019Q4", D.g7_last):
            for st in THREE:
                x = D.g7.loc[(smp, c, "wild", st)]
                r += [f2(x["value"], 3 if st != "skew_hp" else 2), f2(x["p_two_sided"]), f2(x["p_deep_slumps"])]
        rows.append(r)
    sub = "Value & $p$ & $p^-$"
    write_table("countries", f" & \\multicolumn{{9}}{{c}}{{1961Q1 to 2019Q4}} & \\multicolumn{{9}}{{c}}{{1961Q1 to {D.g7_last}}} \\\\\n"
                "\\cmidrule(lr){2-10}\\cmidrule(lr){11-19}\n"
                " & \\multicolumn{3}{c}{Fit difference} & \\multicolumn{3}{c}{Triples} & \\multicolumn{3}{c}{Skewness}"
                " & \\multicolumn{3}{c}{Fit difference} & \\multicolumn{3}{c}{Triples} & \\multicolumn{3}{c}{Skewness} \\\\\n"
                "\\cmidrule(lr){2-4}\\cmidrule(lr){5-7}\\cmidrule(lr){8-10}\\cmidrule(lr){11-13}\\cmidrule(lr){14-16}\\cmidrule(lr){17-19}\n"
                f"Country & {sub} & {sub} & {sub} & {sub} & {sub} & {sub}", rows, "l" + "r" * 18)


def numbers(D):
    text = (HERE / "paper.tex").read_text()
    keys = sorted(set(re.findall(r"\\N\{([^}]*)\}", text)))
    out = "% generated by make_paper.py; do not edit\n"
    for k in keys:
        out += f"\\expandafter\\def\\csname num@{k}\\endcsname{{{D.value(k)}}}\n"
    (HERE / "numbers.tex").write_text(out)
    return len(keys)


def figures(D):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family": "serif", "font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6})
    ink, c1, c2, c3 = "#1a1a1a", "#257de0", "#f47230", "#00b894"  # validated with the chart skill's palette check, white surface
    # Figure 1: US gaps
    g = pd.read_csv(RES / "us" / "us_repairs_gaps.csv", index_col=0, parse_dates=True)
    g = g[g["sample"] == "2019Q4"]
    fig, ax = plt.subplots(figsize=(6.5, 3.0))
    rec = g["usrec"].to_numpy() == 1
    start = None
    for i, r in enumerate(rec):
        if r and start is None:
            start = g.index[i]
        if start is not None and (not r or i == len(rec) - 1):
            ax.axvspan(start, g.index[i], color="#e6e6e6", lw=0)
            start = None
    ax.axhline(0, color=ink, lw=0.5)
    ax.plot(g.index, g["cbo_gap"], color=ink, lw=1.0, ls=(0, (4, 2)), label="CBO gap")
    ax.plot(g.index, g["HP"], color=c1, lw=1.3, label="HP")
    ax.plot(g.index, g["qHP50"], color=c2, lw=1.3, label="HP with an absolute fit")
    ax.set_ylabel("Percent of trend")
    ax.legend(frameon=False, ncol=3, loc="lower center", bbox_to_anchor=(0.5, 1.0), handlelength=2.2, columnspacing=1.4)
    fig.tight_layout()
    fig.savefig(FIG / "us_gaps.pdf")
    plt.close(fig)
    # Figure 2: repairs and rules across the published designs, ordered by the mean of the cycle
    order = sorted([d["id"] for d in R.designs()], key=lambda d: D.rep.loc[(d, "trend", "HP"), "mean_true"])
    fig, ax = plt.subplots(figsize=(6.5, 4.2))
    y = np.arange(len(order))[::-1]
    ax.axvline(1.0, color=ink, lw=0.6)
    for name, col, mk, lab in (("oracle, upper", "#9a9a9a", "|", "Best quantile per series"), ("qHP50", c3, "o", "Median trend"),
                               ("mode rule, upper", c1, "s", "Mode rule"), ("likelihood rule, upper", c2, "D", "Likelihood rule")):
        ax.scatter([D.rep.loc[(d, "trend", name), "vs_hp"] for d in order], y, s=60 if mk == "|" else 30, color=col, marker=mk,
                   label=lab, zorder=3, linewidths=1.4 if mk == "|" else 0.6, edgecolors="white" if mk != "|" else None)
    ax.set_yticks(y)
    ax.set_yticklabels([f"{LABEL[d].replace('$', '').replace(chr(92) + 'gamma', 'γ')}  ({D.rep.loc[(d, 'trend', 'HP'), 'mean_true']:.2f})".replace('-', chr(8722)) + f"" for d in order])
    ax.set_xlabel("RMSE relative to HP")
    ax.grid(axis="y", color="#ececec", lw=0.5)
    ax.set_axisbelow(True)
    fig.legend(*ax.get_legend_handles_labels(), frameon=False, ncol=4, loc="upper center", handletextpad=0.3, columnspacing=1.2)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(FIG / "repairs_by_design.pdf")
    plt.close(fig)
    # Figure: one series of the plucking model, the true cycle and three estimates
    f = RES / "repairs" / "example_series.csv"
    if f.exists():
        e = pd.read_csv(f)
        fig, axes = plt.subplots(2, 1, figsize=(6.5, 4.4), sharex=True, sharey=True)
        yr = e["quarter"] / 4
        for ax, cols in zip(axes, ((("hp", c1, "Hodrick-Prescott"), ("median", c3, "Absolute fit")), (("hamilton", c2, "Hamilton"),))):
            ax.axhline(0, color=ink, lw=0.5)
            ax.plot(yr, e["true"], color=ink, lw=1.0, ls=(0, (4, 2)), label="True cycle")
            for col, colr, lab in cols:
                ax.plot(yr, e[col], color=colr, lw=1.2, label=lab)
            ax.set_ylabel("Percent")
            ax.legend(frameon=False, ncol=3, loc="upper right", handlelength=2.2, columnspacing=1.4)
        axes[1].set_xlabel("Years")
        fig.tight_layout()
        fig.savefig(FIG / "example_series.pdf")
        plt.close(fig)
    # Figure: rejection rates by sample length, the four designs with 500 series
    Ts = sorted(set(D.full.index.get_level_values("T")))
    fig, axes = plt.subplots(1, 4, figsize=(6.5, 2.5), sharey=True)
    for ax, (d, title) in zip(axes, (("kappa_k050", "Calibrated, $\\kappa=0.5$"), ("kappa_k100", "Calibrated, $\\kappa=1$"),
                                     ("dns_pi2", "Plucking model"), ("hns_elb", "Lower bound"))):
        for st, colr, mk, lab in (("skew_hp", c3, "^", "Skewness"), ("triples_hp", c2, "s", "Triples"), ("l1l2", c1, "o", "Fit difference"),
                                  ("medgap_hp", "#9a9a9a", "D", "Mean minus median")):
            ax.plot(Ts, [D.full.loc[(d, st, T), "reject_two_05"] for T in Ts], color=colr, marker=mk, ms=3.5, lw=1.1, label=lab)
        ax.axhline(0.05, color=ink, lw=0.5, ls=(0, (2, 2)))
        ax.set_title(title, fontsize=9)
        ax.set_xticks([T for T in Ts if T != 240])
        ax.set_ylim(0, 1)
        ax.set_xlabel("Quarters")
    axes[0].set_ylabel("Rejection rate")
    fig.legend(*axes[0].get_legend_handles_labels(), frameon=False, ncol=4, loc="upper center", handlelength=2.0, columnspacing=1.4)
    fig.tight_layout(rect=(0, 0, 1, 0.9))
    fig.savefig(FIG / "power_length.pdf")
    plt.close(fig)


def main():
    TAB.mkdir(exist_ok=True)
    FIG.mkdir(exist_ok=True)
    D = Data()
    tables(D)
    more_tables(D)
    design_table(D)
    learned_tables(D)
    diag_tables(D)
    extension_tables(D)
    figures(D)
    n = numbers(D)
    print(f"{n} numbers, tables and figures written")


if __name__ == "__main__":
    main()
