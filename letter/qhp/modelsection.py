"""Structural-models section: the four filters of simsection.py on output simulated
from structural models, where the true gap is known.

Models so far
    nk    three-equation New Keynesian model, linear: symmetric gap (qhp/nk.py)
    zlb   the same model with the zero lower bound, solved globally: skewed gap, mean near zero
    dnwr  the same demand side and rule with flexible prices and a floor on nominal wage
          growth, solved globally: the gap is never positive (qhp/dnwr.py)
    pluck search and matching with downward nominal wage rigidity (Dupraz, Nakamura and
          Steinsson 2025, without match heterogeneity), monthly, averaged to quarters: natural
          output moves with productivity and the gap to it is never positive (qhp/plucking.py)
    dns   the same paper's model as published: match-specific productivity, endogenous
          separations, wage floor on ongoing and hiring wages; printed parameters; checked
          against the paper's Table 3 and calibration targets (qhp/dns.py)
    hns   Hills, Nakata and Schmidt (2019), stylised model: nonlinear New Keynesian model with a
          discount-factor shock and an effective lower bound, solved globally on the authors'
          grid; its twin has no bound and the same shocks; risky steady state checked against
          their Table 2 (qhp/hns.py)
    sgu   Schmitt-Grohe and Uribe (2016): small open economy with a currency peg and a floor on
          nominal wage growth, calibrated to Argentina, solved globally with the authors' method;
          natural output is output with full employment (the optimal exchange-rate policy), which
          moves with traded output; mean unemployment under the peg checked against the authors'
          printed 11.7 percent (qhp/sgu.py)
    af    Abbritti and Fahr (2013): New Keynesian model with search frictions and an asymmetric
          cost of adjusting nominal wages, second-order perturbation as in the paper; natural
          output is output with flexible prices and wages and the same shocks; checked against
          the paper's Tables 5 and 6 (qhp/abbritti_fahr.py)
    gi    Guerrieri and Iacoviello (2017): estimated model with housing as collateral, a borrowing
          limit that binds only occasionally and a lower bound on the interest rate, solved by the
          piecewise-linear method of the paper (qhp/occbin.py, qhp/gi.py); posterior modes from the
          authors' files (four entries of the printed Table 1 are 5th percentiles); checked against
          their Figure 3 and the two standard deviations they report. The paper defines no natural
          output: the gap is the deviation of output from its steady state
    gs    Garga and Singh (2021), benchmark model: New Keynesian model with staggered wages and
          endogenous growth through research, so that weak demand lowers the level of output for
          good, with a lower bound on the interest rate; piecewise linear, solved with
          qhp/occbin.py (qhp/gs.py); checked against their Figure 2, which needs a coefficient on
          employment of 0.25 in the rule and not the 0.5 of the text. Natural output is the level
          of productivity (potential output in the paper's sense), which the model's own shocks
          move for good; the deviation from trend is then output against the path without shocks

    kn    Kim and Nelson (1999): their unobserved-components model of US GDP with a Markov-switching
          pluck (qhp/kn.py), at the estimates of their Table 1. A statistical model, with its own
          stochastic trend (a random walk with regime-dependent variance and a random walk in growth),
          so the gap is its transitory component and there is no natural output apart from the trend

Each model with the bound has a twin without it that uses the same parameters and the
same shocks (same seed), so the two differ only in the constraint. Without its floor the
dnwr model has a gap of zero in every quarter, so it has no twin.

Designs
    base     rho = 0.80, sigma_eps = 0.50: the bound binds in about 8 percent of quarters
    severe   rho = 0.85, sigma_eps = 0.35: about 15 percent, close to the largest shock
             variance for which an equilibrium exists
    tech     base, with a quarter of the variance of the natural rate coming from stationary
             technology, so that natural output moves around the trend
    d20, d10, d05   dnwr with delta = 2, 1 and 0.5 percent a quarter (the rate at which the
             full-employment wage rises above the floor), rho = 0.80, sigma_eps = 1: the floor
             binds in about 27, 46 and 57 percent of quarters
    pi2, pi3, pi4   pluck and dns with inflation of 2, 3 and 4 percent a year (2 is the paper's)
    hns_elb, hns_free   the published calibration (with an inflation coefficient of 2, see
             qhp/hns.py) with and without the bound; at the bound in 21 percent of quarters
    g99, g98, g96   sgu with gamma = 0.99 (the paper's baseline), 0.98 and 0.96: wages can fall by
             at most 1, 2 and 4 percent a quarter
    gi_occ, gi_lin   the published model, and the same model on the same shocks with the borrowing
             limit always binding and no lower bound (its linear version); the limit is slack in
             about 35 percent of quarters
    gs_elb, gs_free   the paper's parameters with and without the lower bound, liquidity-demand
             shocks with persistence 0.9 as in its Figure 2; the paper gives no shock variance, and
             ours (0.33 percent a quarter) puts the economy at the bound in 9 percent of quarters
    gs_high  gs_elb with an inverse innovation elasticity of 1.09 instead of 1.47 (inside the range
             of the paper's Table 3; the research share is kept at 25 percent, which is ours):
             hysteresis about two and a half times as strong
    kn_pluck, kn_clark   their Model 1 (the plucking model) and their Model 4 (Clark's linear model,
             which they estimate on the same data as the symmetric alternative), on the same seeds
    af_base  the paper's calibration (technology, preference and monetary shocks)
    af_av    shocks in the manner of Aiyar and Voigts (2019): a risk-premium shock and small
             technology shocks, gap sd 1.77 and autocorrelation 0.61; their mean gap of -1.02
             is not reproduced (-0.6 here), so this design is ours, not theirs

Output is 100 x log: trend (the I(2) trend of dgp.py, same calibration) + natural-output
deviation + gap. Every filter is scored against two targets:
    trend   y - trend, the deviation of output from its trend
    gap     the model's output gap, the deviation of output from natural output
The two are the same series unless technology moves natural output (tech designs).

Statistics are those of simsection.py on the same interior sample (12 quarters dropped at
each end), plus the share of quarters in which the constraint binds (the bound on the
interest rate, or the wage floor; in af, quarters in which the nominal wage grows by less
than in the steady state) and the mean error in those quarters.

Replication r uses default_rng([20261214, r]) in every design.

Usage (from letter/):  python -m qhp.modelsection [n_rep] [workers] [design prefix list]
Writes results/models/raw_<design>.csv and results/models/summary.csv.
"""
from __future__ import annotations

import sys
import warnings
from functools import lru_cache
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

from .abbritti_fahr import AV_SHOCKS, AFParams, simulate_af
from .dnwr import DNWRParams, simulate_dnwr
from .hns import HNSParams, simulate_hns
from .dns import DNSParams, simulate_dns
from .gi import simulate_gi
from .gs import GSParams, simulate_gs
from .kn import KNParams, simulate_kn
from .dns import solve as solve_dns
from .dnwr import solve as solve_dnwr
from .nk import NKParams, simulate_nk, solve
from .plucking import PluckParams, simulate_pluck
from .plucking import solve as solve_pluck
from .sgu import SGUParams, simulate_sgu
from .simsection import FILTERS, K, _single_thread, apply_filters, score

HERE = Path(__file__).resolve().parent.parent
OUT = HERE / "results" / "models"
TARGETS = ("trend", "gap")
N_GRID = 201


def designs():
    d = []
    for tag, rho, sig, tech in (("base", 0.80, 0.50, 0.0), ("severe", 0.85, 0.35, 0.0), ("tech", 0.80, 0.50, 0.25)):
        for model, zlb in (("nk", False), ("zlb", True)):
            d.append(dict(id=f"{model}_{tag}", model=model, tag=tag, zlb=zlb, rho=rho, sigma_eps=sig,
                          tech_share=tech, T=304))
    for tag, delta in (("d20", 2.0), ("d10", 1.0), ("d05", 0.5)):
        d.append(dict(id=f"dnwr_{tag}", model="dnwr", tag=tag, delta=delta, rho=0.80, sigma_eps=1.0, T=304))
    for tag, infl in (("pi2", 1.02), ("pi3", 1.03), ("pi4", 1.04)):
        d.append(dict(id=f"pluck_{tag}", model="pluck", tag=tag, infl=infl, T=304))
    for tag, infl in (("pi2", 1.02), ("pi3", 1.03), ("pi4", 1.04)):
        d.append(dict(id=f"dns_{tag}", model="dns", tag=tag, infl=infl, T=304))
    for tag in ("base", "av"):
        d.append(dict(id=f"af_{tag}", model="af", tag=tag, T=304))
    for tag in ("elb", "free"):
        d.append(dict(id=f"hns_{tag}", model="hns", tag=tag, T=304))
    for tag, gamma in (("g99", 0.99), ("g98", 0.98), ("g96", 0.96)):
        d.append(dict(id=f"sgu_{tag}", model="sgu", tag=tag, gamma=gamma, T=304))
    for tag in ("occ", "lin"):
        d.append(dict(id=f"gi_{tag}", model="gi", tag=tag, T=304))
    for tag in ("elb", "free", "high"):
        d.append(dict(id=f"gs_{tag}", model="gs", tag=tag, T=304))
    for tag in ("pluck", "clark"):
        d.append(dict(id=f"kn_{tag}", model="kn", tag=tag, T=304))
    return d


@lru_cache(maxsize=None)
def _solution(rho, sigma_eps, zlb):
    p = NKParams(rho=rho, sigma_eps=sigma_eps, n_grid=N_GRID)
    return p, solve(p, zlb=zlb)


@lru_cache(maxsize=None)
def _dnwr_solution(delta, rho, sigma_eps):
    p = DNWRParams(delta=delta, rho=rho, sigma_eps=sigma_eps)
    return p, solve_dnwr(p)


@lru_cache(maxsize=None)
def _pluck_solution(infl):
    p = PluckParams(infl=infl ** (1.0 / 12.0))
    return p, solve_pluck(p)


@lru_cache(maxsize=None)
def _dns_solution(infl):
    p = DNSParams(infl=infl ** (1.0 / 12.0))
    return p, solve_dns(p, tol=1e-8)


def draw(design, rep):
    if design["model"] == "kn":
        p = KNParams() if design["tag"] == "pluck" else KNParams.model4()
        return simulate_kn(design["T"], np.random.default_rng([20261214, rep]), p)
    if design["model"] == "gs":
        p = dict(elb=GSParams(), free=GSParams().without_bound(), high=GSParams(varrho=1.09))[design["tag"]]
        return simulate_gs(design["T"], np.random.default_rng([20261214, rep]), p)
    if design["model"] == "gi":
        return simulate_gi(design["T"], np.random.default_rng([20261214, rep]), constrained=design["tag"] == "occ")
    if design["model"] == "hns":
        p = HNSParams() if design["tag"] == "elb" else HNSParams().without_bound()
        return simulate_hns(design["T"], np.random.default_rng([20261214, rep]), p)
    if design["model"] == "sgu":
        return simulate_sgu(design["T"], np.random.default_rng([20261214, rep]), SGUParams(gamma=design["gamma"]))
    if design["model"] == "af":
        p = AFParams(**AV_SHOCKS) if design["tag"] == "av" else AFParams()
        return simulate_af(design["T"], np.random.default_rng([20261214, rep]), p)
    if design["model"] == "dns":
        p, sol = _dns_solution(design["infl"])
        return simulate_dns(design["T"], np.random.default_rng([20261214, rep]), sol, p)
    if design["model"] == "pluck":
        p, sol = _pluck_solution(design["infl"])
        return simulate_pluck(design["T"], np.random.default_rng([20261214, rep]), sol, p)
    if design["model"] == "dnwr":
        p, sol = _dnwr_solution(design["delta"], design["rho"], design["sigma_eps"])
        return simulate_dnwr(design["T"], np.random.default_rng([20261214, rep]), sol, p)
    p, sol = _solution(design["rho"], design["sigma_eps"], design["zlb"])
    return simulate_nk(design["T"], np.random.default_rng([20261214, rep]), sol, p,
                       tech_share=design["tech_share"])


def one(args):
    design, rep = args
    warnings.filterwarnings("ignore")
    sim = draw(design, rep)
    T = sim["y"].size
    s = slice(K, T - K)
    est, info = apply_filters(sim["y"])
    truth = dict(trend=sim["natural"] + sim["gap"], gap=sim["gap"])
    b = sim["at_bound"][s]
    rows = []
    for target in TARGETS:
        c = truth[target]
        for name in FILTERS:
            e = est[name]
            rows.append(dict(design=design["id"], rep=rep, target=target, filter=name, **score(e, c, s),
                             bound_share=b.mean(),
                             bound_err=(e[s] - c[s])[b].mean() if b.any() else np.nan,
                             bound_true=c[s][b].mean() if b.any() else np.nan,
                             min_true=c[s].min(), min_est=np.nanmin(e[s]) if np.isfinite(e[s]).any() else np.nan,
                             **(info if name == "UC" else {})))
    return rows


def run(n_rep: int = 1000, workers: int = 4, only=None):
    OUT.mkdir(parents=True, exist_ok=True)
    for d in designs():
        if only and not any(d["id"].startswith(o) for o in only):
            continue
        f = OUT / f"raw_{d['id']}.csv"
        if f.exists() and len(pd.read_csv(f)) == n_rep * len(FILTERS) * len(TARGETS):
            continue
        with Pool(workers, initializer=_single_thread) as p:
            out = p.map(one, [(d, r) for r in range(n_rep)], chunksize=10)
        pd.DataFrame([r for x in out for r in x]).to_csv(f, index=False, float_format="%.6f")
        print(d["id"], "done", flush=True)


def summarise():
    rows = []
    for d in designs():
        f = OUT / f"raw_{d['id']}.csv"
        if not f.exists():
            continue
        df = pd.read_csv(f)
        for (target, name), g in df.groupby(["target", "filter"], sort=False):
            rows.append(dict(design=d["id"], model=d["model"], tag=d["tag"], target=target, filter=name,
                             n=len(g), failed=int(g["rmse"].isna().sum()),
                             mean_true=g["mean_true"].mean(), mean_err=g["mean_err"].mean(),
                             rmse=g["rmse"].mean(),
                             rmse_se=g["rmse"].std(ddof=1) / np.sqrt(g["rmse"].notna().sum()),
                             corr=g["corr"].mean(), sd_true=g["sd_true"].mean(),
                             sd_ratio=(g["sd_est"] / g["sd_true"]).mean(),
                             skew_est=g["skew_est"].mean(), skew_true=g["skew_true"].mean(),
                             pos_est=g["pos_est"].mean(), pos_true=g["pos_true"].mean(),
                             end_rmse=np.sqrt((g["end_err"] ** 2).mean()),
                             bound_share=g["bound_share"].mean(), bound_true=g["bound_true"].mean(),
                             bound_err=g["bound_err"].mean(),
                             min_true=g["min_true"].mean(), min_est=g["min_est"].mean()))
    s = pd.DataFrame(rows)
    s.to_csv(OUT / "summary.csv", index=False, float_format="%.4f")
    return s


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
    w = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    only = sys.argv[3].split(",") if len(sys.argv) > 3 else None
    run(n, w, only)
    summarise()
