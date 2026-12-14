"""Each published model against numbers printed in its own paper: one tracked run.

    python -m qhp.replication [models]        (from letter/; models: dns af sgu hns gi gs, default all)

Writes results/replication/checks.csv with one row per number: model, check, paper, here, unit, note.
The run is resumable by model: rows of the models named are replaced, the others are kept. The paper's
replication table (paper/make_paper.py) is built from this file. The same comparisons, with tolerances,
are asserted in tests/test_filters.py on smaller samples.

Seeds and sample sizes are fixed here. Numbers "read off a figure" are the paper's figures as read by eye.
"""
from __future__ import annotations

import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import skew

from .filters import hp_filter

OUT = Path(__file__).resolve().parent.parent / "results" / "replication"
SEED = 20261213


def _rows(model, items):
    return [dict(model=model, check=c, paper=p, here=h, unit=u, note=n) for c, p, h, u, n in items]


def dns():
    """Dupraz, Nakamura and Steinsson (2025): calibration targets and Table 3, wage-floor model, with the
    authors' statistics (median over samples of 866 months) and their valuation of a stuck wage."""
    from .dns import DNSParams, cycle_statistics, floor_path, nash_path, nash_steady_output, productivity_path, solve
    p = DNSParams()
    sol = solve(p, tol=1e-8)
    S = 200
    la = productivity_path(866 * S, np.random.default_rng([SEED, 1]), sol, p, 300)
    out = [("steady-state unemployment, flexible wages at the wage-floor parameters", 3.1,
            100 * nash_steady_output(sol, p)[1], "percent", "")]
    for label, coded in (("as in the authors' code", True), ("from the paper's equations", False)):
        m = floor_path(la, sol, p, as_coded=coded)
        u = 100 * m["u"][300:].reshape(S, 866)
        sbar = 100 * ((1 - m["f"]) * m["s"])[300:].reshape(S, 866)
        whole = [cycle_statistics(a, max_size=np.inf, extra=dict(sbar=b)) for a, b in zip(u, sbar)]
        table = [cycle_statistics(a) for a in u]
        med = lambda st, k: float(np.nanmedian([s[k] for s in st]))  # noqa: E731
        out += [(f"unemployment, mean ({label})", 5.7, med(whole, "mean"), "percent", "calibration target"),
                (f"unemployment, s.d. ({label})", 1.6, med(whole, "sd"), "percent", "calibration target"),
                (f"exit rate from employment ({label})", 2.0, med(whole, "sbar"), "percent a month", "calibration target"),
                (f"expansion on contraction, slope ({label})", 0.64, med(table, "b_exp_on_con"), "", "their Table 3"),
                (f"expansion on contraction, R2 ({label})", 0.42, med(table, "r2_exp_on_con"), "", "their Table 3"),
                (f"contraction on expansion, slope ({label})", -0.05, med(table, "b_con_on_exp"), "", "their Table 3"),
                (f"duration of expansions ({label})", 27.4, med(table, "dur_exp"), "months", "their Table 3"),
                (f"duration of contractions ({label})", 18.3, med(table, "dur_con"), "months", "their Table 3")]
    pn = replace(p, gamma=0.57, sd_a=0.016, sd_x=0.021)
    soln = solve(pn, wage_floor=False)
    la = productivity_path(866 * S, np.random.default_rng([SEED, 2]), soln, pn, 300)
    m = nash_path(la, soln, pn)
    u = 100 * m["u"][300:].reshape(S, 866)
    sbar = 100 * ((1 - m["f"]) * m["s"])[300:].reshape(S, 866)
    whole = [cycle_statistics(a, max_size=np.inf, extra=dict(sbar=b)) for a, b in zip(u, sbar)]
    table = [cycle_statistics(a) for a in u]
    med = lambda st, k: float(np.nanmedian([s[k] for s in st]))  # noqa: E731
    out += [("flexible-wage version: unemployment, mean", 5.7, med(whole, "mean"), "percent", "calibration target"),
            ("flexible-wage version: unemployment, s.d.", 1.6, med(whole, "sd"), "percent", "calibration target"),
            ("flexible-wage version: exit rate from employment", 2.0, med(whole, "sbar"), "percent a month", "calibration target"),
            ("flexible-wage version: expansion on contraction, slope", 0.35, med(table, "b_exp_on_con"), "", "their Table 3")]
    return _rows("dns", out)


def af(T=100_000, block=4000):
    """Abbritti and Fahr (2013), working-paper Tables 5 and 6: HP-filtered standard deviations and the
    skewness of annual log changes, asymmetric and symmetric wage adjustment costs. The model is built at
    the calibration of the working paper (ECB Working Paper 1321). The journal version (Tables 3 and 4 of
    the article in press) has other numbers for the same moments, and they are listed next to ours."""
    from .abbritti_fahr import AFParams, paths, solve
    e = np.random.default_rng([SEED, 3]).standard_normal((T + 200, 4))
    out = []
    paper = {"asymmetric costs": dict(y=1.26, u=4.59, i=3.81, sk_y=-0.36, sk_n=-0.56),
             "symmetric costs": dict(y=1.17, u=3.94, i=3.60, sk_y=0.0, sk_n=0.0)}
    journal = {"asymmetric costs": dict(y=1.19, u=6.63, i=3.06, sk_y=-0.21, sk_n=-0.42),
               "symmetric costs": dict(y=1.10, u=5.35, i=2.76, sk_y=0.06, sk_n=0.09)}
    for label, p in (("asymmetric costs", AFParams()), ("symmetric costs", AFParams(psi=0.0))):
        a = {k: v[200:] for k, v in paths(solve(p), e, p).items()}
        sd = lambda s: float(np.concatenate([hp_filter(100 * s[b:b + block], 1600.0)[1] for b in range(0, T, block)]).std())  # noqa: E731
        ly, lu, li, ln = np.log(a["y"]), np.log(a["u"] / 100), np.log(a["i"]), np.log(a["n"])
        q = paper[label]
        out += [(f"s.d. of filtered output ({label})", q["y"], sd(ly), "percent", "their Table 5"),
                (f"s.d. of filtered unemployment ({label})", q["u"], sd(lu), "percent", "their Table 5"),
                (f"s.d. of filtered investment ({label})", q["i"], sd(li), "percent", "their Table 5"),
                (f"skewness of annual output growth ({label})", q["sk_y"], float(skew(ly[4:] - ly[:-4])), "",
                 "their Table 6" if label.startswith("asym") else "their Table 6: about zero"),
                (f"skewness of annual employment growth ({label})", q["sk_n"], float(skew(ln[4:] - ln[:-4])), "",
                 "their Table 6" if label.startswith("asym") else "their Table 6: about zero")]
        j = journal[label]
        out += [(f"s.d. of filtered output ({label}), journal version", j["y"], sd(ly), "percent", "journal Table 3"),
                (f"s.d. of filtered unemployment ({label}), journal version", j["u"], sd(lu), "percent", "journal Table 3"),
                (f"s.d. of filtered investment ({label}), journal version", j["i"], sd(li), "percent", "journal Table 3"),
                (f"skewness of annual output growth ({label}), journal version", j["sk_y"], float(skew(ly[4:] - ly[:-4])), "",
                 "journal Table 4"),
                (f"skewness of annual employment growth ({label}), journal version", j["sk_n"], float(skew(ln[4:] - ln[:-4])),
                 "", "journal Table 4")]
    return _rows("af", out)


def sgu(T=400_000):
    """Schmitt-Grohe and Uribe (2016): mean unemployment under the peg by gamma (their Table 9.4 in the
    book slides), with the wage on their grid (nearest point) and with the wage as a number. The article
    (JPE 124(5), p. 1498) has a grid of 500 points in logs between 0.5 and 5.3 and a baseline of 13.5
    percent in its Table 4; the book slides have a grid between 0.25 and 6."""
    from .sgu import SGUParams, simulate_quarters, solve, unconditional_cov
    p = SGUParams()
    V = unconditional_cov(p)
    out = [("s.d. of traded output", 12.0, 100 * float(np.sqrt(V[0, 0])), "percent", "their summary of the driving process"),
           ("s.d. of the interest rate", 6.0, 400 * float(np.sqrt(V[1, 1])), "percent a year", "their summary of the driving process"),
           ("correlation of the two", -0.86, float(V[0, 1] / np.sqrt(V[0, 0] * V[1, 1])), "", "their summary of the driving process")]
    sol = solve(p)
    for g, theirs in ((0.995, 19.5), (0.99, 11.7), (0.98, 8.9), (0.97, 5.6), (0.96, 4.6)):
        on = simulate_quarters(T, np.random.default_rng([SEED, 4]), sol, p, gamma=g, wage_grid=(0.25, 6.0, 500))
        ex = simulate_quarters(T, np.random.default_rng([SEED, 4]), sol, p, gamma=g)
        out += [(f"mean unemployment, gamma {g:g}, wage on their grid", theirs, 100 * float((1 - on["h"]).mean()), "percent", "their Table 9.4"),
                (f"mean unemployment, gamma {g:g}, wage as a number", theirs, 100 * float((1 - ex["h"]).mean()), "percent", "their Table 9.4")]
    art = simulate_quarters(T, np.random.default_rng([SEED, 4]), sol, p, gamma=0.99, wage_grid=(0.5, 5.3, 500))
    out.append(("mean unemployment, gamma 0.99, wage on the grid of the article", 13.5, 100 * float((1 - art["h"]).mean()),
                "percent", "article, Table 4, baseline"))
    return _rows("sgu", out)


def hns(T=400_000):
    """Hills, Nakata and Schmidt (2019), their Table 2: risky steady state with and without the bound, at a
    coefficient on inflation of 2 (the printed 1.5 gives no equilibrium with positive rates here)."""
    from .hns import HNSParams, deterministic_steady_state, risky_steady_state, simulate_paths, solve
    p = HNSParams()
    out = [("deterministic steady state: policy rate", 3.75, 400 * (deterministic_steady_state(p)["R"] - 1), "percent a year", "their Table 2")]
    for label, q, theirs in (("with the bound", p, (1.59, 0.15, 2.93)), ("without the bound", p.without_bound(), (1.98, -0.04, 3.71))):
        sol = solve(q)
        r = risky_steady_state(sol, q)
        out += [(f"risky steady state {label}: inflation", theirs[0], r["inflation"], "percent a year", "their Table 2"),
                (f"risky steady state {label}: output", theirs[1], r["output"], "percent", "their Table 2"),
                (f"risky steady state {label}: policy rate", theirs[2], r["rate"], "percent a year", "their Table 2")]
        if label == "with the bound":
            m = simulate_paths(T, np.random.default_rng([SEED, 5]), sol, q)
            out += [("share of quarters at the bound", 20.0, 100 * float((m["R"] <= 1 + 1e-12).mean()), "percent", "their text"),
                    ("mean inflation with the bound", 1.45, float((400 * (m["Pi"] - 1)).mean()), "percent a year", "their text")]
    return _rows("hns", out)


def gi():
    """Guerrieri and Iacoviello (2017): steady-state ratios, the standard deviations in their text, and
    their Figure 3 (house prices up and down by 20 percent), at the parameter values of the authors' files."""
    from scipy.linalg import solve_discrete_lyapunov

    from .gi import IX, GIParams, measures, solution, steady_state
    p = GIParams()
    ss = dict(zip(IX, steady_state(p)))
    sol = solution(p)
    V = solve_discrete_lyapunov(sol.P, sol.Q @ np.diag(p.sds ** 2) @ sol.Q.T)
    w = np.zeros(sol.n)
    w[IX["c"]] = w[IX["c2"]] = 1 / (ss["c"] + ss["c2"])
    out = [("capital to annual output", 2.1, float(ss["k"] / (4 * ss["y"])), "", "their text"),
           ("investment to output", 0.21, float(ss["i"] / ss["y"]), "", "their text"),
           ("housing wealth to annual output", 1.5, float(ss["q"] / (4 * ss["y"])), "", "their text"),
           ("s.d. of consumption, linear model", 2.2, 100 * float(np.sqrt(w @ V @ w)), "percent", "their text"),
           ("s.d. of house prices, linear model", 11.3, 100 * float(np.sqrt(V[IX["q"], IX["q"]])) / float(ss["q"]), "percent", "their text")]
    res = {}
    for name, size in (("rise", 0.8420 / 7), ("fall", -0.8067 / 7)):     # the innovations in the authors' script
        sh = np.zeros((40, 6))
        sh[1:8, 0] = size
        Y, reg = sol.simulate(sh)
        res[name] = (measures(Y, p, sol.ybar), reg)
    up, down = res["rise"][0], res["fall"][0]
    out += [("Figure 3, house prices after the rise", 20.0, float(up["q"][7]), "percent", "by construction of the two innovation sizes"),
            ("Figure 3, house prices after the fall", -20.0, float(down["q"][7]), "percent", "by construction of the two innovation sizes"),
            ("Figure 3, fall: consumption trough", -2.6, float(down["c"].min()), "percent", "read off the figure"),
            ("Figure 3, fall: hours trough", -1.7, float(down["hours"].min()), "percent", "read off the figure"),
            ("Figure 3, rise: consumption peak", 0.8, float(up["c"].max()), "percent", "read off the figure"),
            ("Figure 3, rise: last quarter with a slack limit", 29.0, float(np.flatnonzero(res["rise"][1][:, 0])[-1] + 1), "quarter", "read off the figure")]
    return _rows("gi", out)


def gs():
    """Garga and Singh (2021), their Figure 2: impact responses to a liquidity-demand shock and to a monetary
    shock, at a coefficient on employment of 0.25 and at the 0.5 of the text."""
    from .gs import IX, GSParams, solution
    p = GSParams()

    def impact(sol, e):
        sh = np.zeros((26, 2))
        sh[0] = e
        Y = sol.simulate_linear(sh)
        real = Y[0, IX["i"]] - (Y[1, IX["pw"]] - Y[0, IX["g"]])
        return 100 * Y[0, IX["y"]], 400 * Y[0, IX["pw"]], 400 * real, 400 * Y[0, IX["g"]]

    names = ("output", "wage inflation", "real rate", "growth rate")
    theirs = {"liquidity demand": (-0.65, -0.25, -0.83, -0.0155), "monetary": (-0.45, -0.21, 0.10, -0.0105)}
    shock = {"liquidity demand": [0.0025, 0], "monetary": [0, 0.0068 / 4]}
    out = []
    for label, q in (("coefficient 0.25", p), ("coefficient 0.5 as in the text", replace(p, phi_y=0.5))):
        sol = solution(q)
        for s in theirs:
            for n, a, b in zip(names, theirs[s], impact(sol, shock[s])):
                out.append((f"Figure 2, {s}: {n} ({label})", a, float(b), "percent", "read off the figure"))
    return _rows("gs", out)


MODELS = dict(dns=dns, af=af, sgu=sgu, hns=hns, gi=gi, gs=gs)


def main(which=None):
    OUT.mkdir(parents=True, exist_ok=True)
    f = OUT / "checks.csv"
    old = pd.read_csv(f, keep_default_na=False) if f.exists() else pd.DataFrame(columns=["model", "check", "paper", "here", "unit", "note"])
    for name in which or list(MODELS):
        rows = pd.DataFrame(MODELS[name]())
        old = pd.concat([old[old["model"] != name], rows], ignore_index=True)
        old["model"] = pd.Categorical(old["model"], list(MODELS))
        old = old.sort_values("model", kind="stable").astype({"model": str})
        old.to_csv(f, index=False, float_format="%.4f")
        print(rows.to_string(index=False, float_format=lambda v: f"{v:.3f}"), flush=True)


if __name__ == "__main__":
    main(sys.argv[1:] or None)
