"""Verification of the rebuilt filters. Run from letter/: python -m pytest tests -q"""
import re
import sys
from pathlib import Path

import cvxpy as cp
import numpy as np
import pandas as pd
import pytest
from statsmodels.tsa.filters.hp_filter import hpfilter

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from qhp.dgp import Calibration, simulate  # noqa: E402
from qhp.filters import (elastic_net_filter, hp_filter, huber_hp_filter, match_cycle_sd,  # noqa: E402
                         match_roughness, ols_line, qhp_filter, roughness, trend_filter)


@pytest.fixture(scope="module")
def series():
    rng = np.random.default_rng(1)
    return simulate(200, 0.75, "i2", rng)[0]


@pytest.fixture(scope="module")
def us():
    d = pd.read_csv(ROOT / "data" / "us_gdp_cbo.csv", index_col=0)
    return 100.0 * np.log(d["gdpc1"].to_numpy())


def test_hp_matches_statsmodels(series):
    for lam in (1.0, 1600.0, 1e6):
        cyc, tr = hpfilter(series, lam)
        assert np.max(np.abs(hp_filter(series, lam)[0] - tr)) < 1e-9 * np.abs(series).max()


def _cvx(y, lam, fit, pen, tau):
    x = cp.Variable(len(y))
    u = y - x
    f = cp.sum_squares(u) if fit == "square" else cp.sum(cp.maximum(tau * u, (tau - 1) * u))
    d = cp.diff(x, 2)
    p = cp.sum_squares(d) if pen == "square" else cp.norm1(d)
    prob = cp.Problem(cp.Minimize(f + lam * p))
    prob.solve(solver=cp.CLARABEL)
    return prob.value


def _objective(y, x, lam, fit, pen, tau):
    u = y - x
    f = u @ u if fit == "square" else np.sum(np.maximum(tau * u, (tau - 1) * u))
    d = np.diff(x, 2)
    return f + lam * (d @ d if pen == "square" else np.abs(d).sum())


@pytest.mark.parametrize("fit,pen,tau,lam", [
    ("check", "square", 0.5, 50.0), ("check", "square", 0.8, 200.0), ("check", "square", 0.1, 5.0),
    ("check", "abs", 0.5, 30.0), ("check", "abs", 0.9, 300.0), ("square", "abs", 0.5, 100.0),
])
def test_conic_filters_reach_the_cvxpy_optimum(series, fit, pen, tau, lam):
    x = trend_filter(series, lam, fit, pen, tau)[0]
    ours = _objective(series, x, lam, fit, pen, tau)
    ref = _cvx(series, lam, fit, pen, tau)
    assert ours <= ref * (1 + 1e-6)


def test_absabs_reproduces_dissertation_filter(us):
    """Old objective: sum|y-x| + 600 sum|D2 x|. New parametrisation: tau=0.5, lam=300."""
    sys.path.insert(0, str(ROOT.parent / "code"))
    from filters.hp import l1_hp_filter
    old = l1_hp_filter(us, lamb=600)[0]
    new = trend_filter(us, 300.0, "check", "abs", 0.5)[0]
    assert np.max(np.abs(old - new)) < 1e-3


def test_square_fit_cycles_sum_to_zero_and_are_orthogonal_to_time(series):
    t = np.arange(len(series))
    for cyc in (hp_filter(series, 1600.0)[1], hp_filter(series, 10.0)[1], ols_line(series)[1],
                trend_filter(series, 50.0, "square", "abs")[1]):
        assert abs(cyc.sum()) < 1e-5
        assert abs(cyc @ (t - t.mean())) < 1e-3


@pytest.mark.parametrize("tau", [0.2, 0.5, 0.8, 0.9])
@pytest.mark.parametrize("pen", ["square", "abs"])
def test_check_fit_pins_the_share_of_negative_gaps(series, tau, pen):
    cyc = trend_filter(series, 100.0, "check", pen, tau)[1]
    T, tol = len(cyc), 1e-6
    below, above = (cyc < -tol).sum() / T, (cyc > tol).sum() / T
    assert below <= tau + 1e-12
    assert above <= 1 - tau + 1e-12


def test_roughness_matching_and_scale_equivariance(series):
    lam, tr, _ = match_roughness(series, 0.8)
    assert abs(roughness(tr) / roughness(hp_filter(series)[0]) - 1) < 1e-3
    lam10, tr10, _ = match_roughness(10 * series, 0.8)
    assert abs(lam10 * 10 / lam - 1) < 0.02
    assert np.max(np.abs(tr10 / 10 - tr)) < 0.02 * np.std(series - tr)


def test_dgp_moments():
    cal = Calibration()
    rng = np.random.default_rng(0)
    c = np.concatenate([simulate(304, 1.0, "linear", np.random.default_rng(i))[2] for i in range(400)])
    assert abs(c.mean() - cal.mean_gap(1.0)) < 0.05
    assert c.max() <= 0
    y0, tr0, c0 = simulate(304, 0.0, "i2", np.random.default_rng(5))
    y1, tr1, c1 = simulate(304, 1.0, "i2", np.random.default_rng(5))
    assert np.allclose(tr0, tr1) and np.allclose(np.minimum(c0, 0), c1)


def test_expectile_hp(series):
    from qhp.filters import expectile_hp_filter
    # tau = 0.5 is HP with twice the smoothing parameter
    assert np.max(np.abs(expectile_hp_filter(series, 800.0, 0.5)[0] - hp_filter(series, 1600.0)[0])) < 1e-8
    # first-order condition: weighted cycle sums to zero
    x, c = expectile_hp_filter(series, 100.0, 0.9)
    w = np.where(c > 0, 0.9, 0.1)
    assert abs((w * c).sum()) < 1e-8
    x2 = cp.Variable(len(series)); u = series - x2
    prob = cp.Problem(cp.Minimize(cp.sum(0.9 * cp.square(cp.pos(u)) + 0.1 * cp.square(cp.neg(u)))
                                  + 100.0 * cp.sum_squares(cp.diff(x2, 2))))
    prob.solve(solver=cp.CLARABEL)
    assert np.max(np.abs(x - x2.value)) < 1e-4


def test_dgp_defaults_match_the_calibration_run():
    import json
    cal = json.loads((ROOT / "results" / "calibration.json").read_text())
    d = Calibration()
    for k in ("rho", "sigma_eps", "sigma_zeta", "g0", "sigma_eta"):
        assert abs(getattr(d, k) / cal[k] - 1) < 2e-3, k


def test_qhp_is_stable_at_extreme_smoothing(series):
    """lam = 1e7 must solve and give (nearly) the tau-quantile regression line."""
    import statsmodels.api as sm
    x = qhp_filter(series, 1e7, 0.8)[0]
    X = sm.add_constant(np.arange(len(series), dtype=float))
    line = sm.QuantReg(series, X).fit(q=0.8).predict(X)
    assert np.max(np.abs(np.diff(x, 2))) < 1e-4
    assert np.max(np.abs(x - line)) < 0.05 * np.std(series - line)
    assert np.isfinite(qhp_filter(series, 1e-3, 0.8)[0]).all()


def test_hamilton_filter_matches_legacy_and_is_centred(series):
    """Least-squares Hamilton cycle equals the legacy one, sums to zero and is orthogonal
    to the lags. The quantile version has at most a share tau of negative residuals."""
    import sys
    sys.path.insert(0, str(ROOT.parent / "code"))
    from filters.hamilton import l1_hamilton_filter, l2_hamilton_filter
    from qhp.hamilton import design, hamilton_filter
    c = hamilton_filter(series)[1]
    assert np.nanmax(np.abs(c - l2_hamilton_filter(series)[1])) < 1e-9
    v = c[~np.isnan(c)]
    assert abs(v.sum()) < 1e-6
    X, _ = design(series)
    assert np.max(np.abs(X.T @ v)) < 1e-5 * np.abs(X).max() * len(v)
    lad = hamilton_filter(series, tau=0.5)[1]
    old = l1_hamilton_filter(series)[1]
    assert abs(np.nansum(np.abs(lad)) / np.nansum(np.abs(old)) - 1) < 1e-6
    for tau in (0.5, 0.8):
        r = hamilton_filter(series, tau=tau)[1]
        r = r[~np.isnan(r)]
        assert (r < -1e-7).mean() <= tau + 1e-12
        assert (r > 1e-7).mean() <= 1 - tau + 1e-12


def test_markov_switching_process_has_donayres_mean():
    from qhp.dgp import simulate_ms
    # mean of the cycle is tau1 * P(S=1) / (1 - phi) with P(S=1) = 0.25 at his defaults
    for phi, tau1, want in ((0.5, -2.0, -1.0), (0.9, -0.4, -1.0), (0.5, 0.0, 0.0)):
        c = np.concatenate([simulate_ms(2000, phi, tau1, np.random.default_rng([7, r]))[2] for r in range(40)])
        assert abs(c.mean() - want) < 0.12
    y, tr, c = simulate_ms(200, 0.9, -2.0, np.random.default_rng(3))
    assert np.allclose(y, tr + c)
    assert abs(np.diff(tr).mean() - 0.812) < 0.2


def test_unobserved_components_filter_adds_up_and_rejects_unit_root_cycles(series):
    from qhp.uc import UNIT_ROOT, clark_uc
    out = clark_uc(series)
    assert np.allclose(out["trend"] + out["cycle"], series, atol=1e-6)
    assert out["params"]["ar.L1"] + out["params"]["ar.L2"] < UNIT_ROOT
    assert out["start"] in ("default", "cycle")


def test_simulated_section_designs_and_one_replication():
    from qhp import simsection as S
    ds = S.designs()
    assert len(ds) == 32 and len({d["id"] for d in ds}) == 32
    d = next(x for x in ds if x["id"] == "kappa_k100")
    rows = S.one((d, 0))
    assert [r["filter"] for r in rows] == list(S.FILTERS)
    assert all(r["pos_true"] == 0.0 and r["mean_true"] < 0 for r in rows)
    # same replication, different kappa: the driver is the same, so kappa = 0 has the larger cycle
    r0 = S.one((next(x for x in ds if x["id"] == "kappa_k000"), 0))
    assert r0[0]["sd_true"] > rows[0]["sd_true"]


def test_new_keynesian_grid_solution_equals_the_textbook_one():
    from qhp.nk import NKParams, linear_coefficient, residuals, rouwenhorst, solve
    p = NKParams(n_grid=101)
    g, P = rouwenhorst(p.n_grid, p.rho, p.sigma_eps)
    assert np.allclose(P.sum(axis=1), 1.0) and np.allclose(P @ g, p.rho * g)
    assert np.allclose(P @ g ** 2 - (P @ g) ** 2, p.sigma_eps ** 2)
    sol = solve(p, zlb=False)
    assert np.allclose(sol["x"], linear_coefficient(p) * g)
    # the two equilibrium conditions hold on the grid and for the continuous shock
    x, pi = sol["x"], sol["pi"]
    assert np.abs(x - P @ x + (p.phi_pi * pi + p.phi_x * x - P @ pi - g) / p.sigma).max() < 1e-10
    assert np.abs(pi - p.beta * P @ pi - p.kappa * x).max() < 1e-10
    assert max(residuals(sol, p, zlb=False)) < 1e-10


def test_zero_lower_bound_solution():
    from qhp.nk import NKParams, residuals, solve
    p = NKParams(n_grid=201)
    sol = solve(p, zlb=True)
    g, P, x, pi, b = sol["grid"], sol["P"], sol["x"], sol["pi"], sol["binds"]
    # equilibrium conditions on the grid, with the rate at max(rule, bound)
    i = np.maximum(p.phi_pi * pi + p.phi_x * x, -p.i_ss)
    assert np.abs(x - P @ x + (i - P @ pi - g) / p.sigma).max() < 1e-8
    assert np.abs(pi - p.beta * P @ pi - p.kappa * x).max() < 1e-8
    assert np.array_equal(b, p.phi_pi * pi + p.phi_x * x < -p.i_ss)
    # the bound binds for low natural rates only, and the continuous-shock errors are small
    assert b.any() and not b.all() and np.all(np.diff(b.astype(int)) <= 0)
    assert residuals(sol, p)[0] < 0.02 and residuals(sol, p)[1] < 0.001
    # risk of the bound: below-target inflation and a positive gap when the shock is zero
    mid = g.size // 2
    assert abs(g[mid]) < 1e-12 and pi[mid] < 0 < x[mid]
    # the Phillips curve ties the mean gap to mean inflation: E x = (1 - beta) E pi / kappa
    w = np.full(g.size, 1.0 / g.size)
    for _ in range(3000):
        w = w @ P
    assert abs(w @ x - (1 - p.beta) * (w @ pi) / p.kappa) < 1e-8
    assert -0.1 < w @ x < 0
    lin = solve(p, zlb=False)
    assert np.all(x[b] < lin["x"][b])


def test_no_equilibrium_is_reported_not_returned():
    from qhp.nk import NKParams, solve
    with pytest.raises(RuntimeError):
        solve(NKParams(rho=0.9, n_grid=41), zlb=True)       # fails sigma(1-rho)(1-beta rho) > rho kappa
    with pytest.raises(RuntimeError):
        solve(NKParams(sigma_eps=0.7, n_grid=41), zlb=True)  # shock variance too large


def test_model_section_twins_share_shocks_and_targets_differ_only_with_technology():
    from qhp import modelsection as M
    ds = {d["id"]: d for d in M.designs()}
    assert len(ds) == 29 and sum(d["model"] == "kn" for d in ds.values()) == 2 and sum(d["model"] == "gs" for d in ds.values()) == 3 and sum(d["model"] == "gi" for d in ds.values()) == 2 and sum(d["model"] == "hns" for d in ds.values()) == 2 and sum(d["model"] == "sgu" for d in ds.values()) == 3 and sum(d["model"] == "dnwr" for d in ds.values()) == 3 and sum(d["model"] == "dns" for d in ds.values()) == 3
    assert sum(d["model"] == "af" for d in ds.values()) == 2
    a, b = M.draw(ds["nk_base"], 3), M.draw(ds["zlb_base"], 3)
    assert np.array_equal(a["r"], b["r"]) and np.array_equal(a["trend"], b["trend"])
    assert not a["natural"].any() and np.allclose(b["y"], b["trend"] + b["gap"])
    assert np.all(b["gap"][b["at_bound"]] < a["gap"][b["at_bound"]])
    t = M.draw(ds["zlb_tech"], 3)
    assert np.allclose(t["y"], t["trend"] + t["natural"] + t["gap"]) and t["natural"].std() > 0.5
    rows = M.one((ds["zlb_tech"], 0))
    assert len(rows) == 8 and [r["target"] for r in rows] == ["trend"] * 4 + ["gap"] * 4
    assert rows[0]["rmse"] != rows[4]["rmse"] and rows[0]["sd_est"] == rows[4]["sd_est"]


def test_wage_floor_model_solution_and_simulation():
    from dataclasses import replace
    from qhp.dnwr import DNWRParams, policy, residuals, simulate_dnwr, solve
    p = DNWRParams(n_s=161, n_r=31)
    sol = solve(p)
    # solving the period again at the grid points returns the stored policy functions
    S1, R = np.meshgrid(sol["sg"], sol["r"], indexing="ij")
    s, pi = policy(sol, S1, R, p)
    assert np.abs(s - sol["s"]).max() < 1e-8 and np.abs(pi - sol["pi"]).max() < 1e-8
    assert residuals(sol, p) < 0.03
    # the wage is never below its floor, and employment is full whenever it is above it
    floor = s - (S1 - p.delta - pi)
    assert floor.min() > -1e-9 and np.abs(s * floor).max() < 1e-9 and s.min() >= 0
    # overhang rises with the inherited overhang and falls with the natural rate
    assert np.all(np.diff(s, axis=0) >= -1e-9) and np.all(np.diff(s, axis=1) <= 1e-9)
    out = simulate_dnwr(304, np.random.default_rng([20261214, 0]), sol, p)
    assert np.allclose(out["y"], out["trend"] + out["gap"]) and out["gap"].max() <= 0 and out["gap"].min() < -1
    assert np.array_equal(out["at_bound"], out["gap"] < 0)
    # degree-one homogeneity in (delta, sigma_eps): the same draws give twice the gap
    p2 = replace(p, delta=2 * p.delta, sigma_eps=2 * p.sigma_eps)
    out2 = simulate_dnwr(304, np.random.default_rng([20261214, 0]), solve(p2), p2)
    assert np.allclose(out2["gap"], 2 * out["gap"], atol=1e-6)
    # a higher delta (more inflation, or wages that can fall) means less slack
    p3 = replace(p, delta=2.0)
    out3 = simulate_dnwr(304, np.random.default_rng([20261214, 0]), solve(p3), p3)
    assert out3["gap"].mean() > out["gap"].mean() and out3["at_bound"].mean() < out["at_bound"].mean()


def test_plucking_model_solution_and_calibration():
    from dataclasses import replace
    from qhp.plucking import PluckParams, finding_rate, simulate_months, simulate_pluck, solve, steady_state
    p = PluckParams()
    ss, sol = steady_state(p), solve(p)
    bd = p.beta * (1 - p.delta)
    # steady state solves the Nash recursion and the flow equation
    assert abs(ss["J"] - ((1 - p.gamma) * (1 - p.z) + bd * (1 - p.gamma * ss["f"]) * ss["J"])) < 1e-12
    assert abs(ss["u"] - (1 - ss["f"]) * (ss["u"] + p.delta * (1 - ss["u"]))) < 1e-12
    # the value under the wage floor solves its recursion and is never above the Nash value
    w = np.maximum(sol["wN"][:, None], sol["wg"][None, :] / p.infl)
    G = sol["P"] @ sol["J"]
    rhs = sol["A"][:, None] - w + bd * np.vstack([np.interp(w[i], sol["wg"], G[i]) for i in range(p.n_a)])
    assert np.abs(rhs - sol["J"]).max() < 1e-10
    assert (sol["J"] - sol["JN"][:, None]).max() < 1e-10
    # with inflation so high that the floor never binds, the model is the Nash model
    free = replace(p, infl=1.5)
    assert np.abs(solve(free)["J"] - solve(free)["JN"][:, None]).max() < 1e-9
    # calibration targets of Dupraz, Nakamura and Steinsson: mean unemployment 5.7, sd 1.6, exit rate 2.0
    m = simulate_months(240000, np.random.default_rng(20261213), sol, p)
    assert abs(100 * m["u"].mean() - 5.7) < 0.25 and abs(100 * m["u"].std() - 1.6) < 0.25
    assert abs(100 * ((1 - m["f"]) * p.delta).mean() - 2.0) < 0.1
    assert np.all(m["u"] >= m["uN"] - 1e-12) and np.all(m["f"] <= m["fN"] + 1e-12)
    out = simulate_pluck(304, np.random.default_rng([20261214, 0]), sol, p)
    assert np.allclose(out["y"], out["trend"] + out["natural"] + out["gap"]) and out["gap"].max() < 0
    assert out["natural"].std() > 1.0 and 3.0 < out["u"].mean() < 9.0


def test_published_plucking_model_against_the_paper():
    """Dupraz, Nakamura and Steinsson (2025) as published (qhp/dns.py), against numbers printed
    in the paper: steady-state unemployment 3.1 percent with the wage-floor parameters, and
    the calibration targets of the flexible-wage version (5.7, 1.6, 2.0)."""
    from dataclasses import replace

    from qhp.dns import (DNSParams, cycle_statistics, floor_path, nash_path, nash_steady_output,
                         productivity_path, solve, turning_points)

    p = DNSParams()
    sol = solve(p, wage_floor=False)
    assert abs(100 * nash_steady_output(sol, p)[1] - 3.1) < 0.05
    assert abs(100 * sol["fN"][p.n_a // 2] - 45.6) < 0.5          # steady-state finding rate in their Fig. 5

    pn = replace(p, gamma=0.57, sd_a=0.016, sd_x=0.021)
    soln = solve(pn, wage_floor=False)
    S = 150
    la = productivity_path(866 * S, np.random.default_rng(3), soln, pn, 300)
    m = nash_path(la, soln, pn)
    u = 100 * m["u"][300:].reshape(S, 866)
    sbar = 100 * ((1 - m["f"]) * m["s"])[300:].reshape(S, 866)
    st = [cycle_statistics(a, max_size=np.inf, extra=dict(sbar=b)) for a, b in zip(u, sbar)]
    med = lambda k: np.nanmedian([s[k] for s in st])
    assert abs(med("mean") - 5.7) < 0.15 and abs(med("sd") - 1.6) < 0.15 and abs(med("sbar") - 2.0) < 0.05

    # the dating rule on a series worked out by hand
    hand = np.array([4, 3.5, 3.6, 4, 5.2, 6, 5.8, 6.3, 5, 4.6, 4.9, 4.2, 4.0, 4.4, 6.0])
    pk, tr = turning_points(hand)
    assert pk.tolist() == [1, 12] and tr.tolist() == [7, 14]

    # wage floor on a small grid: the firm's value is below the Nash value and falls with the
    # wage, employment is below the flexible-wage economy, and the authors' valuation of a
    # stuck wage (one more month of erosion) lowers unemployment
    ps = replace(p, n_x=81, n_w=161)
    sols = solve(ps, tol=1e-7)
    assert (sols["J"] <= sols["JN"][:, :, None] + 1e-9).all()
    assert (np.diff(sols["J"], axis=2) <= 1e-12).all()
    la = productivity_path(1500, np.random.default_rng(5), sols, ps, 300)
    nash, paper, coded = nash_path(la, sols, ps), floor_path(la, sols, ps), floor_path(la, sols, ps, as_coded=True)
    assert (paper["u"][300:] > nash["u"][300:]).all() and (paper["y"][300:] < nash["y"][300:]).all()
    assert coded["u"][300:].mean() < paper["u"][300:].mean()


def test_second_order_perturbation_on_a_model_with_a_known_solution():
    # Growth model with log utility and full depreciation: c = (1 - a b) z k^a, k' = a b z k^a exactly.
    from qhp.perturb import derivatives, exp, log, simulate, solve_second_order
    a, b, rho, sd = 0.36, 0.95, 0.9, 0.02

    def f(yp, y, xp, x):
        return [1.0 / y[0] - b * a * exp(xp[1]) * xp[0] ** (a - 1.0) / yp[0],
                y[0] + xp[0] - exp(x[1]) * x[0] ** a,
                xp[1] - rho * x[1]]

    k = (a * b) ** (1.0 / (1.0 - a))
    sol = solve_second_order(f, [(1.0 - a * b) * k ** a], [k, 0.0], [[0.0], [sd]])
    val, jac, hes = derivatives(lambda v: [a * b * exp(v[1]) * v[0] ** a, a * b * exp(rho * v[1]) + log(v[0]) / v[0]], [k, 0.0])
    assert np.allclose(sol.hx[0], jac[0]) and np.allclose(sol.hxx[0], hes[0])           # capital rule
    assert np.allclose(sol.gx[0], jac[0] * (1 - a * b) / (a * b)) and np.allclose(sol.gxx[0], hes[0] * (1 - a * b) / (a * b))
    assert np.allclose(sol.hx[1], [0.0, rho]) and np.abs(sol.hxx[1]).max() < 1e-12
    assert np.abs(sol.gss).max() < 1e-10 and np.abs(sol.hss).max() < 1e-10            # the exact rules do not depend on risk
    # hand-checked derivatives of the second test function at (k, 0)
    assert np.isclose(jac[1][0], (1.0 - np.log(k)) / k ** 2) and np.isclose(hes[1][1, 1], a * b * rho ** 2)
    assert np.isclose(hes[1][0, 0], (2.0 * np.log(k) - 3.0) / k ** 3)
    x, y = simulate(sol, np.random.default_rng(0).standard_normal((500, 1)))
    exact = (1.0 - a * b) * np.exp(x[:, 1]) * x[:, 0] ** a
    x1, y1 = simulate(sol, np.random.default_rng(0).standard_normal((500, 1)), order=1)
    exact1 = (1.0 - a * b) * np.exp(x1[:, 1]) * x1[:, 0] ** a
    assert np.abs(y[:, 0] - exact).max() < 1e-3 and np.abs(y[:, 0] - exact).max() < 0.2 * np.abs(y1[:, 0] - exact1).max()
    assert np.abs(x[0] - [k, sd * np.random.default_rng(0).standard_normal()]).max() < 1e-12
    with pytest.raises(ValueError):
        solve_second_order(f, [1.0], [k, 0.0], [[0.0], [sd]])                           # not a steady state
    explosive = lambda yp, y, xp, x: [yp[0] - 0.5 * y[0] - x[0], xp[0] - 1.2 * x[0]]    # noqa: E731
    with pytest.raises(ValueError):
        solve_second_order(explosive, [0.0], [0.0], [[1.0]])


def test_abbritti_fahr_against_dynare_and_the_paper():
    from qhp.abbritti_fahr import AV_SHOCKS, AFParams, IY, paths, simulate_af, solve, steady_state
    p = AFParams()
    ys, xs, k3 = steady_state(p)
    # numbers stated in the paper: separation rate 0.053, matching efficiency 0.62, replacement ratio 0.66,
    # and steady-state output "around 2" (Aiyar and Voigts)
    assert abs(k3.rho - 0.053) < 5e-4 and abs(k3.mbar - 0.62) < 5e-3 and abs(k3.b_ratio - 0.66) < 0.01 and abs(k3.y - 2.07) < 0.01
    sol = solve(p)
    assert (sol.eigenvalues < 1).sum() == len(xs)
    # the same shocks through Dynare 6.0 (order 2, pruning), scratch/abbritti_fahr.mod
    ref = pd.read_csv(ROOT / "tests" / "data" / "abbritti_fahr_dynare.csv")
    e = np.column_stack([ref["ez"] / p.sd_z, ref["eF"] / p.sd_f, ref["em"] / p.sd_m, np.zeros(len(ref))])
    out = paths(sol, e, p)
    for k in ("c", "h", "w", "Pi", "y", "n", "tau"):
        assert np.abs(out[k] - ref[k].to_numpy()).max() < 1e-9, k
    # moments: Table 5 has an output sd of 1.26 (1.17 symmetric); Table 6 a skewness of annual growth of
    # -0.36 for output and 1.06 for wage inflation, and about zero with symmetric costs
    from scipy.stats import skew
    e = np.random.default_rng(5).standard_normal((40200, 4))
    stats = {}
    for name, q in (("dnwr", p), ("sym", AFParams(psi=0.0))):
        a = {k: v[200:] for k, v in paths(solve(q), e, q).items()}
        ly = 100.0 * np.log(a["y"])
        sd = np.concatenate([hp_filter(ly[j:j + 4000])[1] for j in range(0, 40000, 4000)]).std()
        stats[name] = (sd, skew(ly[4:] - ly[:-4]), skew(np.convolve(np.log(a["Om"]), np.ones(4), "valid")))
    assert 1.15 < stats["dnwr"][0] < 1.30 and 1.07 < stats["sym"][0] < 1.20 and stats["dnwr"][0] > stats["sym"][0]
    assert -0.50 < stats["dnwr"][1] < -0.25 and 0.8 < stats["dnwr"][2] < 1.5
    assert abs(stats["sym"][1]) < 0.08 and abs(stats["sym"][2]) < 0.15
    # the flexible economy has no nominal side in its real variables: the monetary shock does not move output
    flex = solve(p.flexible())
    assert np.abs(flex.gx[IY["y"], -2]).max() < 1e-10 and np.abs(flex.gx[IY["h"], -2]) < 1e-10
    for q, lo, hi in ((p, -0.6, -0.1), (AFParams(**AV_SHOCKS), -1.0, -0.3)):
        g = np.concatenate([simulate_af(304, np.random.default_rng([7, r]), q)["gap"] for r in range(40)])
        assert lo < g.mean() < hi and skew(g) < -0.5
    s = simulate_af(304, np.random.default_rng(1), p)
    assert np.allclose(s["y"], s["trend"] + s["natural"] + s["gap"]) and s["at_bound"].dtype == bool and 6 < s["u"].mean() < 12


def test_schmitt_grohe_uribe_peg_against_the_authors_numbers():
    from qhp.sgu import SGUParams, full_employment_wage, simulate_quarters, simulate_sgu, solve, unconditional_cov
    p = SGUParams()
    V = unconditional_cov(p)
    # the authors' summary of the driving process: sd of traded output 12 percent, of the interest rate
    # 6 percent a year, correlation -0.86
    assert abs(np.sqrt(V[0, 0]) - 0.12) < 0.005 and abs(400 * np.sqrt(V[1, 1]) - 6.0) < 0.7 and abs(V[0, 1] / np.sqrt(V[0, 0] * V[1, 1]) + 0.86) < 0.02
    sol = solve(p)
    assert np.allclose(sol.P.sum(axis=1), 1.0) and sol.cT.min() > 0
    m = simulate_quarters(300_000, np.random.default_rng(1), sol, p)
    assert abs(np.log(m["yT"]).std() - 0.12) < 0.01 and m["at_limit"].mean() < 0.01
    assert np.all(m["h"] <= 1.0) and np.all(m["h"][~m["binds"]] == 1.0) and np.all(m["w"] >= full_employment_wage(m["cT"], p) * (1 - 1e-12))
    assert np.all(m["w"][1:] >= p.gamma * m["w"][:-1] * (1 - 1e-12))
    exact = 100 * (1 - m["h"]).mean()
    # their Table 9.4: mean unemployment 11.7 percent. They carry the wage on a grid with steps of 0.64 percent;
    # on that grid the number here is 11.3, with the wage as a number it is 13.0.
    on_grid = 100 * (1 - simulate_quarters(300_000, np.random.default_rng(1), sol, p, wage_grid=(0.25, 6.0, 500))["h"]).mean()
    assert abs(on_grid - 11.7) < 0.8 and 12.3 < exact < 13.7
    looser = 100 * (1 - simulate_quarters(300_000, np.random.default_rng(1), sol, p, gamma=0.96)["h"]).mean()
    assert 3.5 < looser < 4.7                                   # their 4.6
    s = simulate_sgu(304, np.random.default_rng(2), p)
    assert np.all(s["gap"] <= 1e-9) and np.allclose(s["y"], s["trend"] + s["natural"] + s["gap"]) and s["gap"].mean() < -2.0
    assert np.all(s["gap"][~s["at_bound"]] > -1e-9)


def test_hills_nakata_schmidt_lower_bound_model_against_their_table_2():
    from dataclasses import replace
    from qhp.hns import (HNSParams, deterministic_steady_state, flexible_price_output, risky_steady_state,
                         simulate_hns, simulate_paths, solve)
    p = HNSParams()
    ss = deterministic_steady_state(p)
    assert abs(400 * (ss["R"] - 1) - 3.75) < 0.01 and flexible_price_output(p) == 1.0     # their Table 2, first row
    free = solve(p.without_bound())
    r = risky_steady_state(free, p.without_bound())
    assert abs(r["inflation"] - 1.98) < 0.015 and abs(r["output"] + 0.04) < 0.015 and abs(r["rate"] - 3.71) < 0.02
    sol = solve(p)
    r = risky_steady_state(sol, p)                                   # theirs: 1.59, 0.15, 2.93
    assert abs(r["inflation"] - 1.59) < 0.05 and abs(r["output"] - 0.15) < 0.04 and abs(r["rate"] - 2.93) < 0.08
    m = simulate_paths(400_000, np.random.default_rng(1), sol, p)
    pi = 400 * (m["Pi"] - 1)
    assert abs((m["R"] <= 1 + 1e-12).mean() - 0.20) < 0.03 and abs(pi.mean() - 1.45) < 0.08     # theirs: 20 percent, 1.45
    assert pi.mean() < np.median(pi) and abs(np.median(pi) - r["inflation"]) < 0.03
    # the equilibrium conditions hold at the grid points: Euler equation residual, by quadrature
    nodes, wts = np.polynomial.hermite_e.hermegauss(p.n_quad)
    nxt = 1 + p.rho * (sol.grid[:, None] - 1) + p.sd * nodes[None, :]
    from qhp.hns import _interp
    e1 = (1 / _interp(nxt, sol.grid, sol.C) / _interp(nxt, sol.grid, sol.Pi)) @ (wts / wts.sum())
    assert np.abs(1 / sol.C - p.beta * sol.grid * sol.R * e1).max() < 1e-8
    # with the printed coefficient of 1.5 the iteration finds no equilibrium with positive rates
    printed = solve(replace(p, phi_pi=1.5))
    assert 400 * (printed.Pi.max() - 1) < -10
    s = simulate_hns(304, np.random.default_rng(3), p)
    t = simulate_hns(304, np.random.default_rng(3), p.without_bound())
    assert np.allclose(s["trend"], t["trend"]) and not t["at_bound"].any() and s["at_bound"].any()
    assert np.all(s["gap"][~s["at_bound"]] > -6) and np.allclose(s["y"], s["trend"] + s["gap"])


def test_piecewise_linear_solver_on_a_model_that_is_piecewise_linear():
    # the asset-price example of Guerrieri and Iacoviello (2015): q = b(1-r) E q' + r q_last - s i + u, i = max(floor, f q)
    from qhp.occbin import Constraint, PiecewiseLinear
    b, r, s, f, floor, ru = 0.99, 0.5, 5.0, 0.2, -0.02, 0.5

    def model(yp, y, ym, e, regime):
        return [y[0] - (b * (1 - r) * yp[0] + r * ym[0] - s * y[1] + y[2]),
                (y[1] - floor if regime[0] else y[1] - f * y[0]),
                y[2] - (ru * ym[2] + e[0])]

    c = Constraint(relax=lambda Y, L: f * Y[:, 0] < floor - 1e-12, rebind=lambda Y, L: f * Y[:, 0] > floor + 1e-12)
    m = PiecewiseLinear(model, np.zeros(3), 1, [c], horizon=40)
    small = np.zeros((30, 1)); small[0] = -0.02
    Y, reg = m.simulate(small)
    assert not reg.any() and np.allclose(Y, m.simulate_linear(small))
    big = np.zeros((30, 1)); big[0] = -0.5
    Y, reg = m.simulate(big)
    assert 2 < reg.sum() < 15 and reg[0, 0] and not reg[-1, 0] and m.unconfirmed == 0
    q, i, u = Y.T
    assert np.allclose(i, np.maximum(floor, f * q), atol=1e-10)
    resid = q[1:-1] - (b * (1 - r) * q[2:] + r * q[:-2] - s * i[1:-1] + u[1:-1])
    assert np.abs(resid).max() < 1e-10
    lin = m.simulate_linear(big)
    assert Y[:, 0].min() < lin[:, 0].min() - 0.01                      # the floor on the rate deepens the fall


def test_guerrieri_iacoviello_collateral_model_against_their_figure_3():
    from dataclasses import replace
    from scipy.linalg import solve_discrete_lyapunov
    from qhp.gi import IX, GIParams, measures, simulate_gi, solution, steady_state
    p = GIParams()
    ss = dict(zip(IX, steady_state(p)))
    # the ratios the paper states: capital to annual output 2.1, investment to output 0.21, housing wealth 1.5
    assert abs(ss["k"] / (4 * ss["y"]) - 2.1) < 0.03 and abs(ss["i"] / ss["y"] - 0.21) < 0.003
    assert abs(ss["q"] / (4 * ss["y"]) - 1.5) < 0.06 and ss["lam"] > 0
    sol = solution(p)
    out = {}
    for name, size in (("rise", 0.8420 / 7), ("fall", -0.8067 / 7)):   # the innovations in the authors' script
        sh = np.zeros((40, 6)); sh[1:8, 0] = size
        Y, reg = sol.simulate(sh)
        out[name] = (measures(Y, p, sol.ybar), reg, Y)
    assert sol.unconfirmed == 0
    up, down = out["rise"][0], out["fall"][0]
    assert abs(up["q"][7] - 20) < 0.1 and abs(down["q"][7] + 20) < 0.1           # what the two sizes were chosen for
    # read off their Figure 3: consumption trough about -2.6 in quarter 9 or 10, hours about -1.7, multiplier
    # about 0.065; after the rise consumption peaks near 0.8 and the limit is slack until about quarter 29
    assert abs(down["c"].min() + 2.6) < 0.15 and down["c"].argmin() in (8, 9) and abs(down["hours"].min() + 1.7) < 0.1
    assert abs(down["lam"].max() - 0.065) < 0.004 and not out["fall"][1].any()
    assert abs(up["c"].max() - 0.8) < 0.1 and up["c"].max() < -down["c"].min() / 3
    slack = np.flatnonzero(out["rise"][1][:, 0])
    assert slack[0] == 1 and abs(slack[-1] - 28) <= 2 and np.abs(up["lam"][slack]).max() < 1e-12
    # once the innovations stop the path is a perfect-foresight path of the piecewise-linear system
    Y, reg = out["rise"][2] - sol.ybar, out["rise"][1]
    for t in range(9, 38):
        L = sol.lin[tuple(bool(v) for v in reg[t])]
        assert np.abs(L.A @ Y[t + 1] + L.B @ Y[t] + L.C @ Y[t - 1] + L.k).max() < 1e-9
    # their text: standard deviation of consumption 2.2 percent, of house prices 11.3 percent
    V = solve_discrete_lyapunov(sol.P, sol.Q @ np.diag(p.sds ** 2) @ sol.Q.T)
    w = np.zeros(sol.n); w[IX["c"]] = w[IX["c2"]] = 1 / (ss["c"] + ss["c2"])
    assert abs(100 * np.sqrt(w @ V @ w) - 2.2) < 0.05 and abs(100 * np.sqrt(V[IX["q"], IX["q"]]) / ss["q"] - 11.3) < 0.05
    # the printed Table 1 (5th percentiles in four rows) gives nearly the same figure
    alt = solution(replace(p, r_pi=1.5379, theta_pi=0.8913, sd_j=0.0513, sd_r=0.0012))
    sh = np.zeros((40, 6)); sh[1:8, 0] = -0.8067 / 7
    assert abs(measures(alt.simulate(sh)[0], p, alt.ybar)["c"].min() + 2.53) < 0.05
    # the simulated design and its linear twin: same trend and shocks; the constraints only lower output
    a = simulate_gi(304, np.random.default_rng(3), p)
    b = simulate_gi(304, np.random.default_rng(3), p, constrained=False)
    assert np.allclose(a["trend"], b["trend"]) and a["at_bound"].any() and not b["at_bound"].any()
    assert np.allclose(a["y"], a["trend"] + a["gap"]) and (a["gap"] - b["gap"]).mean() < 0
    assert (a["gap"] - b["gap"]).max() < 0.5


def test_garga_singh_hysteresis_model_against_their_figure_2():
    from dataclasses import replace
    from qhp.gs import IX, GSParams, low_state, simulate_gs, solution
    p = GSParams()
    sol = solution(p)

    def impact(sol, e):
        sh = np.zeros((26, 2)); sh[0] = e
        Y = sol.simulate_linear(sh)
        real = Y[0, IX["i"]] - (Y[1, IX["pw"]] - Y[0, IX["g"]])
        return 100 * Y[0, IX["y"]], 400 * Y[0, IX["pw"]], 400 * real, 400 * Y[0, IX["g"]]

    # read off their Figure 2. Liquidity demand (natural rate down one point a year): output -0.65, wage inflation
    # -0.25, real rate -0.83, growth -0.0155. Monetary (68 basis points): -0.45, -0.21, +0.10, -0.0105
    liq, mon = impact(sol, [0.0025, 0]), impact(sol, [0, 0.0068 / 4])
    assert np.allclose(liq, (-0.65, -0.25, -0.83, -0.0155), atol=0.012)
    assert np.allclose(mon, (-0.45, -0.21, 0.10, -0.0105), atol=0.012)
    # with the coefficient on employment of 0.5 that the text gives, output falls by 0.40 and not 0.65
    assert abs(impact(solution(replace(p, phi_y=0.5)), [0.0025, 0])[0] + 0.40) < 0.01
    # their lower-bound experiment: the text's calibration (4.6 quarters, -3 percent) gives -6.4, -1.15 and
    # -1.11, not the -5, -1 and -0.88 they report; a persistence of 0.80 and -2 percent give those
    L = low_state(p, 1 - 1 / 4.6, -0.0075)
    assert abs(100 * L["y"] + 6.43) < 0.01 and abs(400 * L["pw"] + 1.15) < 0.01 and abs(2700 * L["g"] + 1.11) < 0.01
    L = low_state(p, 0.80, -0.0203 / 4)
    assert abs(100 * L["y"] + 5.0) < 0.02 and abs(400 * L["pw"] + 0.98) < 0.02 and abs(2700 * L["g"] + 0.88) < 0.03
    # a shock large enough for the bound: the path is a perfect-foresight path of the piecewise-linear system,
    # the rate is at its floor exactly when the rule asks for less, and productivity never recovers its path
    sh = np.zeros((80, 2)); sh[0, 0] = 0.02
    Y, reg = sol.simulate(sh)
    floor = -(1 - p.beta)
    rule = p.phi_pi * Y[:, IX["pw"]] + p.phi_y * Y[:, IX["y"]]
    assert 3 < reg.sum() < 40 and sol.unconfirmed == 0 and np.allclose(Y[:, IX["i"]], np.maximum(floor, rule), atol=1e-12)
    for k in range(1, 78):
        L = sol.lin[(bool(reg[k, 0]),)]
        assert np.abs(L.A @ Y[k + 1] + L.B @ Y[k] + L.C @ Y[k - 1] + L.k).max() < 1e-10
    lin = sol.simulate_linear(sh)
    assert Y[-1, IX["a"]] < lin[-1, IX["a"]] < 0 and abs(Y[-1, IX["y"]]) < 1e-3
    # the designs: same trend and shocks with and without the bound; potential output is the sum of past growth
    a = simulate_gs(304, np.random.default_rng(5), p)
    b = simulate_gs(304, np.random.default_rng(5), p.without_bound())
    assert np.allclose(a["trend"], b["trend"]) and a["at_bound"].any() and not b["at_bound"].any()
    assert np.allclose(a["y"], a["trend"] + a["natural"] + a["gap"]) and a["natural"][0] == 0
    assert np.allclose(np.diff(a["natural"]), a["growth"][:-1] / 4) and np.all(a["rate"] > -1e-9)
    assert a["gap"].min() < b["gap"].min() and a["natural"][-1] < b["natural"][-1]


def test_huber_and_elastic_net_filters_reach_the_cvxpy_optimum(series):
    y, lam = series, 200.0
    # Huber: a threshold above every residual is the HP filter; otherwise the optimum of the stated objective
    assert np.abs(huber_hp_filter(y, lam, 1e6)[0] - hp_filter(y, lam)[0]).max() < 1e-9
    k = 0.8 * np.abs(hp_filter(y, lam)[1]).std()
    x = cp.Variable(len(y))
    prob = cp.Problem(cp.Minimize(cp.sum(cp.huber(y - x, k)) + lam * cp.sum_squares(cp.diff(x, 2))))
    prob.solve(solver=cp.CLARABEL)
    tr, cy = huber_hp_filter(y, lam, k)
    obj = np.where(np.abs(cy) <= k, cy ** 2, 2 * k * np.abs(cy) - k ** 2).sum() + lam * roughness(tr)
    assert (np.abs(cy) > k).mean() > 0.1 and obj <= prob.value * (1 + 1e-8) and np.abs(tr - x.value).max() < 1e-4
    # elastic net: no absolute-value term is the HP filter, no squared term the l1 trend filter
    assert np.abs(elastic_net_filter(y, 0.0, lam)[0] - hp_filter(y, lam)[0]).max() < 1e-12
    for la, ls in ((30.0, 0.0), (30.0, 100.0), (5.0, 800.0)):
        prob = cp.Problem(cp.Minimize(cp.sum_squares(y - x) + ls * cp.sum_squares(cp.diff(x, 2)) + la * cp.norm1(cp.diff(x, 2))))
        prob.solve(solver=cp.CLARABEL)
        tr, cy = elastic_net_filter(y, la, ls)
        d = np.diff(tr, 2)
        assert cy @ cy + ls * d @ d + la * np.abs(d).sum() <= prob.value * (1 + 1e-6)
        assert np.abs(tr - x.value).max() < 2e-3 * np.abs(cy).std()
    assert np.abs(elastic_net_filter(y, 30.0, 0.0)[0] - trend_filter(y, 30.0, "square", "abs")[0]).max() < 2e-3 * np.abs(cy).std()
    # a straight line added to the series is added to the trend
    t = np.arange(len(y))
    assert np.abs(elastic_net_filter(y + 3 + 0.7 * t, 30.0, 100.0)[1] - elastic_net_filter(y, 30.0, 100.0)[1]).max() < 1e-4


def test_cycle_size_matching(series):
    target = hp_filter(series, 1600.0)[1].std()
    lam, tr, cy = match_cycle_sd(series, lambda v, l: hp_filter(v, l), target)
    assert abs(lam / 1600.0 - 1) < 0.02 and abs(cy.std() / target - 1) < 1e-3
    for filt in (lambda v, l: trend_filter(v, l, "square", "abs"), lambda v, l: elastic_net_filter(v, l, 800.0)):
        lam, tr, cy = match_cycle_sd(series, filt, target)
        assert abs(cy.std() / target - 1) < 1e-2 and np.allclose(tr + cy, series)


def test_repairs_on_one_model_series():
    from qhp import modelrepairs as R
    from qhp import modelsection as M
    ids = [d["id"] for d in R.designs()]
    assert len(ids) == 17 and "nk_base" not in ids and {"dns_pi2", "af_av", "sgu_g99", "hns_elb", "gi_occ", "gs_elb", "kn_pluck"} <= set(ids)
    d = next(d for d in R.designs() if d["id"] == "gs_elb")
    rows, info = R.one((d, 0))
    df = pd.DataFrame(rows).set_index(["target", "filter"])
    # the same series and the same score as the four-filter run of the models section
    raw = pd.read_csv(M.OUT / "raw_gs_elb.csv")
    ref = raw[(raw["rep"] == 0) & (raw["filter"] == "HP")].set_index("target")
    for target in ("trend", "gap"):
        x = df.loc[target]
        assert abs(x.loc["HP", "rmse"] - ref.loc[target, "rmse"]) < 1e-5 and abs(x.loc["HP", "skew_true"] - ref.loc[target, "skew_true"]) < 1e-5
        # moving the cycle by a constant changes its mean and nothing else
        assert abs(x.loc["HP+shift80", "sd_err"] - x.loc["HP", "sd_err"]) < 1e-9
        # the oracle is the best quantile on its grid, and the rules pick from that grid
        grid = [x.loc[f"qHP{int(100 * t):02d}", "rmse"] for t in R.TAUS]
        assert abs(x.loc["oracle, full", "rmse"] - min(grid)) < 1e-12
        assert x.loc["oracle, full", "rmse"] <= x.loc["oracle, upper", "rmse"] <= x.loc["likelihood rule, upper", "rmse"] + 1e-12
        assert x.loc["oracle, upper", "rmse"] <= x.loc["mode rule, upper", "rmse"] + 1e-12
    assert info["tau_fit_upper"] in R.UPPER and info["tau_mode_full"] in R.TAUS
    # filters matched to the size of the HP cycle have it
    sd = df.loc["trend"]["sd_est"]
    assert abs(sd["sq-abs"] / sd["HP"] - 1) < 0.05 and abs(sd["elastic net"] / sd["HP"] - 1) < 0.05


def test_cross_model_table_is_built_from_the_two_tracked_runs():
    from qhp import modelrepairs as R
    from qhp import modelsection as M
    from qhp import modeltable as T
    four, rep = pd.read_csv(M.OUT / "summary.csv"), pd.read_csv(R.OUT / "summary.csv")
    for target in ("trend", "gap"):
        t = T.build(target).set_index("design")
        assert len(t) == 17 and (t["n"] == 1000).all()
        # the two runs filter the same series: HP has the same RMSE in both
        a = four[(four["target"] == target) & (four["filter"] == "HP")].set_index("design")["rmse"]
        b = rep[(rep["target"] == target) & (rep["filter"] == "HP")].set_index("design")["rmse"]
        assert np.abs(a.reindex(t.index) - b.reindex(t.index)).max() < 2e-4
        assert np.abs(t["rmse HP"] - a.reindex(t.index)).max() == 0
        # the level miss is the mean of the target with the sign changed; where the target is far from zero
        # on average it is most of the error
        assert np.abs(t["HP mean error"] + t["mean"]).max() < 0.01 and t["HP level share"].between(0, 1).all()
        assert t.loc["sgu_g99", "HP level share"] > 0.5 and t.loc["gi_lin", "HP level share"] < 0.2
        # at equal cycle size the norm of the penalty does not matter
        assert t["sq-abs"].between(0.99, 1.02).all() and t["elastic net"].between(0.99, 1.01).all()
        # the oracle is at least as good as each rule on its grid, and the median is on both grids
        for g in ("upper", "full"):
            assert (t[f"oracle, {g}"] <= t[[f"likelihood rule, {g}", f"mode rule, {g}", "qHP50"]].min(axis=1) + 1e-9).all()


def test_kim_nelson_plucking_model_at_the_estimates_of_their_table_1():
    from scipy.stats import skew
    from qhp.kn import KNParams, moments, simulate_kn
    p, c4 = KNParams(), KNParams.model4()
    # their Table 1, Model 1 and Model 4, and the sums of the autoregressive coefficients that the text quotes
    assert (p.phi1, p.phi2, p.pi, p.p, p.q) == (1.2565, -0.4595, -0.0111, 0.7116, 0.9326)
    assert (p.sd_u0, p.sd_u1, p.sd_v0, p.sd_v1, p.sd_w) == (0.0024, 0.0, 0.0057, 0.0098, 0.0007)
    assert abs(moments(p)["ar_sum"] - 0.7969) < 2e-4 and abs(moments(c4)["ar_sum"] - 0.9458) < 1e-4
    # implied by the parameters: pluck in 19 percent of quarters, spells of 3.5 quarters, a transitory
    # component with mean -1.04 and standard deviation 1.71 percent; the simulation has them
    m = moments(p)
    assert abs(m["share"] - 0.1894) < 1e-4 and abs(m["spell1"] - 3.467) < 1e-3 and abs(m["mean"] + 1.036) < 1e-3
    sim = simulate_kn(200000, np.random.default_rng(0), p)
    c = sim["gap"]
    assert abs(sim["at_bound"].mean() - m["share"]) < 0.005 and abs(c.mean() - m["mean"]) < 0.03 and abs(c.std() - m["sd"]) < 0.03
    assert skew(c) < -1.0 and (c > 0).mean() < 0.35
    # the deepest point a long pluck can reach is pi / (1 - phi1 - phi2) plus the overshoot of the second-order
    # dynamics: 5.7 percent, against troughs of 3.4 to 4.6 percent in the filtered estimates of their Figure 2
    assert -5.8 < np.quantile(c, 0.001) < -5.4
    # the trend is the model's own: output minus the transitory component has the growth and the level shocks
    v = np.diff(sim["trend"]) / 100 - sim["growth"][:-1] / 400
    S = sim["at_bound"][1:]
    assert np.allclose(sim["y"], sim["trend"] + sim["gap"]) and abs(sim["growth"][0] / 400 - p.g0) < 0.003
    assert abs(v[~S].std() - p.sd_v0) < 1e-4 and abs(v[S].std() - p.sd_v1) < 2e-4 and abs(np.diff(sim["growth"]).std() / 400 - p.sd_w) < 1e-5
    # Model 4 has no pluck: a symmetric transitory component
    lin = simulate_kn(200000, np.random.default_rng(0), c4)["gap"]
    assert abs(lin.std() - moments(c4)["sd"]) < 0.08 and abs(skew(lin)) < 0.05


def test_repairs_on_us_gdp():
    from qhp import usrepairs as U
    t = U.main().set_index(["sample", "gap"])
    for sample in ("2019Q4", "2024Q4"):
        x = t.loc[sample]
        # a shift moves the mean and nothing else; the median trend leaves half of the quarters above zero
        assert abs(x.loc["HP+shift80", "sd"] - x.loc["HP", "sd"]) < 1e-9 and abs(x.loc["HP+shift80", "positive"] - 0.2) < 0.01
        assert abs(x.loc["qHP50", "positive"] - 0.5) < 0.01 and abs(x.loc["qHP80", "positive"] - 0.2) < 0.01
        # the two rules disagree on US GDP: the likelihood rule goes to 0.8 or 0.9, the mode rule stays at the median
        assert x.loc["likelihood rule, upper", "chosen_quantile"] >= 0.8 and x.loc["mode rule, upper", "chosen_quantile"] == 0.5
        assert x.loc["CBO", "mean"] < 0 and x.loc["CBO", "rmse_cbo"] == 0


def test_propositions_on_the_centre_of_the_cycle(series):
    """Propositions 1 and 2 of the paper. For a fit with derivative psi and a squared penalty, psi(cycle)
    sums to zero and is orthogonal to time, and over any window its sum is lam times the difference of
    two boundary terms. Checked for the square (HP) and for Huber's function."""
    T, lam = len(series), 1600.0
    t = np.arange(1.0, T + 1)
    k = 1.0
    for filt, psi in ((lambda y: hp_filter(y, lam), lambda u: 2.0 * u),
                      (lambda y: huber_hp_filter(y, lam, k), lambda u: 2.0 * np.clip(u, -k, k))):
        x, c = filt(series)
        p = psi(c)
        scale = np.abs(p).sum()
        assert abs(p.sum()) < 1e-6 * scale and abs((t * p).sum()) < 1e-6 * scale * T
        d = x[2:] - 2 * x[1:-1] + x[:-2]                  # d[i] is the second difference d_{i+1} of the paper
        w = np.concatenate([[0.0, 0.0], 2.0 * d, [0.0, 0.0]])   # w[j] is w_{j-1}: zero outside 1..T-2
        cum = np.concatenate([[0.0], np.cumsum(p)])
        worst = 0.0
        for s in range(1, T + 1):
            for e in range(s, T + 1):
                left = cum[e] - cum[s - 1]
                right = lam * ((w[e + 1] - w[e]) - (w[s] - w[s - 1]))
                worst = max(worst, abs(left - right))
        assert worst < 1e-5 * scale, worst
    # HP: the mean of the cycle over a decade is small although the sum of squares is not
    c = hp_filter(series, lam)[1]
    means = np.convolve(c, np.ones(40) / 40.0, "valid")
    assert np.abs(means).max() < 0.5 * c.std()


def test_every_number_in_the_paper_comes_from_a_result_file():
    """paper/make_paper.py resolves every key used in paper.tex, and numbers.tex is what it writes."""
    import importlib.util
    import re
    spec = importlib.util.spec_from_file_location("make_paper", ROOT / "paper" / "make_paper.py")
    mp = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mp)
    D = mp.Data()
    text = (ROOT / "paper" / "paper.tex").read_text()
    keys = sorted(set(re.findall(r"\\N\{([^}]*)\}", text)))
    assert len(keys) > 100
    written = (ROOT / "paper" / "numbers.tex").read_text()
    for key in keys:
        assert f"num@{key}\\endcsname{{{D.value(key)}}}" in written, key
    # two keys against the file they come from
    rep = pd.read_csv(ROOT / "results" / "repairs" / "summary.csv").set_index(["design", "target", "filter"])
    assert D.value("rep:dns_pi2:trend:q95:vs_hp") == f"{rep.loc[('dns_pi2', 'trend', 'qHP95'), 'vs_hp']:.2f}"
    assert D.value("rep:dns_pi2:trend:HP:level_share:pct") == f"{100 * rep.loc[('dns_pi2', 'trend', 'HP'), 'level_share']:.0f}"
    # statements of the text that name a quantile: the best fixed quantile by design
    best = {}
    for d in mp.SKEWED + mp.OTHER:
        q = rep.loc[(d, "trend")]
        q = q[q.index.str.startswith("qHP") & q.index.str[3:].isin(["50", "65", "80", "90", "95"])]["vs_hp"]
        best[d] = q.idxmin()[3:]
    assert best["dns_pi2"] == best["sgu_g99"] == "95" and best["af_av"] == best["gs_elb"] == "65"
    assert all(best[d] == "50" for d in mp.OTHER + ("hns_elb",))
    assert sum(v == "50" for v in best.values()) == 7
    assert set(mp.HIGH) == {d for d, v in best.items() if v in ("80", "90", "95")}


def test_replication_run_is_what_the_table_of_the_paper_reads():
    """results/replication/checks.csv has every number the paper uses, and the rows of one model are
    reproduced by running it again."""
    import importlib.util
    from qhp import replication
    spec = importlib.util.spec_from_file_location("make_paper", ROOT / "paper" / "make_paper.py")
    mp = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mp)
    chk = pd.read_csv(ROOT / "results" / "replication" / "checks.csv").set_index(["model", "check"])
    assert all(v in chk.index for v in mp.CHK.values())
    again = pd.DataFrame(replication.gs()).set_index(["model", "check"])
    assert np.allclose(again["here"], chk.loc[again.index, "here"], atol=1e-4)
    assert np.allclose(again["paper"], chk.loc[again.index, "paper"], atol=1e-4)
    # the comparisons the text relies on
    here, paper = chk["here"], chk["paper"]
    k = lambda name: mp.CHK[name]                                                   # noqa: E731
    assert abs(here[k("dns_u")] - paper[k("dns_u")]) < 0.2 and here[k("dns_u_eq")] > here[k("dns_u")] + 0.15
    assert abs(here[k("gs_liq_y")] - paper[k("gs_liq_y")]) < 0.012 and abs(here[k("gs_liq_y_text")] - paper[k("gs_liq_y")]) > 0.2
    assert abs(here[k("sgu_99_grid")] - paper[k("sgu_99_grid")]) < 0.8 < abs(here[k("sgu_99_exact")] - paper[k("sgu_99_grid")])
    assert abs(here[k("hns_pi")] - paper[k("hns_pi")]) < 0.05 and abs(here[k("gi_c")] - paper[k("gi_c")]) < 0.05


def test_estimates_at_the_end_of_the_sample():
    """The quasi-real-time run on US GDP and the last-quarter run on the models: one window and one series
    of each are reproduced, and the summaries are what the raw files give."""
    from qhp import modelrealtime, usrealtime
    from qhp.us import load
    g = pd.read_csv(ROOT / "results" / "us" / "us_realtime_gaps.csv", index_col=0, parse_dates=True)
    d = load().loc[:usrealtime.END]
    y = d["y"].to_numpy()
    end = 200
    est, info = usrealtime._all(y[:end])
    row = g.loc[d.index[end - 1]]
    for name in ("HP", "Hamilton", "qHP50", "qHP80", "likelihood rule, upper", "mode rule, upper"):
        assert abs(est[name][-1] - row[f"rt: {name}"]) < 1e-3, name
    assert info["tau_fit_upper"] == row["tau_fit_upper"] and info["tau_mode_upper"] == row["tau_mode_upper"]
    assert abs(usrealtime._all(y)[0]["HP"][end - 1] - row["final: HP"]) < 1e-3
    t = pd.read_csv(ROOT / "results" / "us" / "us_realtime.csv").set_index("estimate")
    use = g.index <= d.index[len(d) - 1 - usrealtime.K]
    r = (g["final: HP"] - g["rt: HP"])[use]
    assert abs(np.sqrt((r ** 2).mean()) - t.loc["HP", "rms_revision"]) < 1e-3 and t.loc["HP", "n"] == use.sum()
    # Hamilton's filter is one-sided: its revisions are small next to those of the two-sided filters
    assert t.loc["Hamilton", "noise_to_signal"] < 0.3 < t.loc["qHP80", "noise_to_signal"] < t.loc["HP", "noise_to_signal"]

    design = next(x for x in modelrealtime.designs() if x["id"] == "kn_clark")
    rows = pd.DataFrame(modelrealtime.one((design, 3)))
    raw = pd.read_csv(ROOT / "results" / "realtime" / "raw_kn_clark.csv.gz")
    raw = raw[raw["rep"] == 3].set_index(["target", "filter"])
    rows = rows.set_index(["target", "filter"])
    assert np.allclose(rows["est"], raw.loc[rows.index, "est"], atol=1e-3) and np.allclose(rows["true"], raw.loc[rows.index, "true"], atol=1e-4)
    s = pd.read_csv(ROOT / "results" / "realtime" / "summary.csv").set_index(["design", "target", "filter"])
    assert len(s.index.get_level_values("design").unique()) == 17 and (s["n"] == 300).all()
    full = pd.read_csv(ROOT / "results" / "realtime" / "raw_kn_clark.csv.gz")
    x = full[(full["target"] == "trend") & (full["filter"] == "HP")]
    assert abs(np.sqrt(((x["est"] - x["true"]) ** 2).mean()) - s.loc[("kn_clark", "trend", "HP"), "rmse"]) < 1e-3


def test_learned_filter_run():
    """results/learned: the files have the designs and estimates the paper reads, one test series is
    reproduced, and the statements of the text hold in the summary."""
    from qhp import learned
    raw = pd.read_csv(ROOT / "results" / "learned" / "raw.csv.gz")
    s = pd.read_csv(ROOT / "results" / "learned" / "summary.csv").set_index(["design", "estimate"])
    assert raw["design"].nunique() == 17 and raw["estimate"].nunique() == 9 and len(raw) == 17 * 200 * 9
    learned._init()
    did, rep, X, scale, c, est = learned.test_series(("kn_clark", 7))
    assert X.shape == (304 - 2 * learned.K, 2 * learned.K + 3) and c.shape == (X.shape[0],)
    row = raw[(raw["design"] == "kn_clark") & (raw["rep"] == 7)].set_index("estimate")
    for name in ("HP", "median trend", "likelihood rule"):
        assert abs(np.sqrt(((est[name] - c) ** 2).mean()) - row.loc[name, "rmse"]) < 1e-3, name
    # the window has its straight line removed: a series that is a straight line has zero features
    Xl, _ = learned.features(np.arange(304.0) * 0.7 + 3.0 + 1e-3 * np.sin(np.arange(304.0)))
    assert np.abs(Xl[:, :-2] @ np.ones(2 * learned.K + 1)).max() < 1e-3
    # a training series never uses a seed of the tracked runs, and keeps every second window
    did, Xt, yt = learned.train_series(("kn", 0))
    assert Xt.shape[0] == yt.shape[0] == (304 - 2 * learned.K) // 2
    v = s["vs_hp"].unstack()
    m = s["mean_err"].unstack()
    assert (v["learned, all"] < 1).sum() >= 14 and (v["learned, family left out"] < 1).sum() >= 11
    assert v.loc[["hns_elb", "hns_free"], "learned, family left out"].min() > 1.05
    assert m.loc[["gi_lin", "kn_clark"], "learned, skewed designs"].max() < -0.8
    assert m.loc["sgu_g99", "learned, symmetric designs"] > 0.8 * m.loc["sgu_g99", "HP"]
    us = pd.read_csv(ROOT / "results" / "learned" / "us.csv").set_index("estimate")["mean"]
    assert us["learned, skewed"] < us["learned, all"] < us["learned, symmetric"] < 0.1
    # three training runs: the first is the one in summary.csv, and the mix moves the U.S. level by more than the run
    sd = pd.read_csv(ROOT / "results" / "learned" / "seeds.csv")
    first = sd[sd["seed"] == 0].set_index(["design", "estimate"])["vs_hp"]
    assert sd["seed"].nunique() == 3 and np.allclose(first, s["vs_hp"].loc[first.index], atol=2e-4)
    spread = sd[sd["estimate"] == "learned, all"].groupby("design")["vs_hp"].agg(lambda r: r.max() - r.min())
    assert spread.max() < 0.15
    u = pd.read_csv(ROOT / "results" / "learned" / "us_seeds.csv").pivot(index="estimate", columns="seed", values="mean")
    assert u.loc["learned, skewed"].max() < u.loc["learned, all"].min() and u.loc["learned, all"].max() < u.loc["learned, symmetric"].min()


def test_learned_filter_at_the_end_of_the_sample():
    """results/learned/end_*: the one-sided net uses nothing after the last quarter, the files are the ones
    the paper reads, one test series is reproduced, and the statements of the text hold in every training run."""
    from qhp import learned, learnedrealtime as E
    raw = pd.read_csv(ROOT / "results" / "learned" / "end_raw.csv.gz")
    s = pd.read_csv(ROOT / "results" / "learned" / "end_summary.csv")
    assert raw["design"].nunique() == 17 and len(raw) == 17 * 300 * 4 * (1 + 2 * 3)
    assert sorted(raw["end"].unique()) == list(E.ENDS)
    learned._init()
    # nothing after quarter n enters the inputs for quarter n
    rng = np.random.default_rng(3)
    y = np.cumsum(0.5 + rng.standard_normal(304))
    y2 = y.copy()
    y2[200:] += 5.0 * rng.standard_normal(104)
    a, b = E.features_end(y, 200), E.features_end(y2, 200)
    assert np.array_equal(a[0], b[0]) and a[1] == b[1] and a[2] == b[2]
    assert a[0].shape == (2 * learned.K + 3,)
    # the window has its straight line removed
    xl, _, _ = E.features_end(np.arange(304.0) * 0.7 + 3.0 + 1e-3 * np.sin(np.arange(304.0)), 250)
    assert abs(xl[:-2].sum()) < 1e-3
    # one tracked test series: HP at each cut is the last value of HP on the cut sample, as in the file
    from qhp import modelsection as M
    from qhp.filters import hp_filter
    out = E.test_series(("kn_clark", 7))
    sim = M.draw(learned._D["kn_clark"], 7)
    row = raw[(raw["design"] == "kn_clark") & (raw["rep"] == 7) & (raw["estimate"] == "HP")].set_index("end")
    for did, rep, n, x, scale, hp, c, bound in out:
        assert abs(hp - hp_filter(sim["y"][:n], 1600.0)[1][-1]) < 1e-9
        assert abs(hp - row.loc[n, "est"]) < 1e-4 and abs(c - row.loc[n, "true"]) < 1e-4
    # a training series is cut at about 46 dates, none before quarter 120
    did, Xt, yt = E.train_series(("kn", 0))
    assert Xt.shape[0] == yt.shape[0] and 46 <= Xt.shape[0] <= 47
    # the summary is what the raw file gives (this also checks HP against results/realtime at the full length)
    again = E.summarise(raw)
    key = ["design", "scope", "estimate", "seed"]
    m = again.merge(s, on=key, suffixes=("", "_file"))
    assert len(m) == len(s) == len(again) and np.allclose(m["vs_hp"], m["vs_hp_file"], atol=2e-4)
    # statements of the text, in every training run
    four = s[s["scope"] == "four dates"]
    for seed in range(3):
        v = four[four["seed"] == seed].pivot(index="design", columns="estimate", values="vs_hp")
        assert (v["learned, all"] < 1).sum() >= 14 and (v["learned, family left out"] < 1).sum() >= 11
        assert v.loc["hns_elb", "learned, all"] > 1
    f0 = four[four["seed"] == 0].set_index(["design", "estimate"])
    assert f0.loc[("dns_pi2", "learned, all"), "corr"] > f0.loc[("dns_pi2", "HP"), "corr"] + 0.2
    assert 0 < f0.loc[("sgu_g99", "learned, all"), "mean_err"] < f0.loc[("sgu_g99", "HP"), "mean_err"]
    u = pd.read_csv(ROOT / "results" / "learned" / "end_us.csv")
    hp = u[u["estimate"] == "HP"].iloc[0]
    net = u[u["estimate"] == "learned, all"]
    assert len(net) == 3 and net["noise_to_signal"].max() < 0.75 < hp["noise_to_signal"]
    assert net["rms_revision"].max() < hp["rms_revision"] and net["corr_cbo"].min() > hp["corr_cbo"] + 0.2


def test_asymmetry_diagnostic():
    """qhp/asymtest.py: the statistics are what they say, the bootstrap series is symmetric by construction
    and uses the series alone, and the stored run has the size and power the text reports."""
    from qhp import asymtest as A
    from scipy.stats import skew
    rng = np.random.default_rng(5)
    # triples statistic against its definition
    x = rng.gamma(2.0, size=25)
    n, tot = x.size, 0.0
    for i in range(n):
        for j in range(i + 1, n):
            for k in range(j + 1, n):
                tot += np.sign(x[i] + x[j] - 2 * x[k]) + np.sign(x[i] + x[k] - 2 * x[j]) + np.sign(x[j] + x[k] - 2 * x[i])
    assert abs(A.triples(x) - tot / (n * (n - 1) * (n - 2) / 2)) < 1e-12
    assert A.triples(x) > 0 and A.triples(-x) == -A.triples(x)
    # every statistic changes sign when the cycle is mirrored around a straight line (so deep slumps are negative)
    t = np.arange(304.0)
    c = -np.abs(np.convolve(rng.standard_normal(330), np.ones(8) / 8, "valid")[:304]) * 5
    up, down = A.statistics(0.7 * t + c), A.statistics(0.7 * t - c)
    for k in ("skew_hp", "triples_hp", "medgap_hp", "pos_hp", "l1l2", "skew_d1"):
        assert abs(up[k] + down[k]) < 1e-6 * (1 + abs(up[k])), k
    assert up["skew_hp"] < 0 and up["l1l2"] < 0 and up["triples_hp"] < 0
    # the null series: same start, same mean growth on average, symmetric innovations, reproducible
    y = np.cumsum(0.8 + rng.standard_normal(304)) + c
    fit = A.sieve_fit(y)
    b1 = A.sieve_null(y, np.random.default_rng(1), fit)
    b2 = A.sieve_null(y, np.random.default_rng(1), fit)
    assert np.array_equal(b1, b2) and b1[0] == y[0] and b1.size == y.size
    assert abs(fit[2].mean()) < 1e-12 and np.abs(np.roots(np.concatenate([[1.0], -fit[1]]))).max() < 0.999
    sk = [skew(np.diff(A.sieve_null(y, np.random.default_rng(i), fit))) for i in range(200)]
    assert abs(np.mean(sk)) < 0.1
    # the stored run
    s = pd.read_csv(ROOT / "results" / "asymtest" / "summary.csv")
    assert s["design"].nunique() == 49
    full = s[s["T"] == s.groupby("design")["T"].transform("max")]
    hp = full[full["stat"].isin(["skew_hp", "triples_hp", "l1l2", "medgap_hp", "pos_hp"])]
    sym = hp[(hp["true_skew"].abs() < 0.1) & (hp["design"] != "af_base")]
    assert sym["design"].nunique() >= 15 and sym["reject"].max() < 0.10 and 0.035 < sym["reject"].mean() < 0.065
    sk_ = full[full["stat"] == "skew_hp"].set_index("design")["reject"]
    skewed = ["dns_pi2", "dns_pi3", "dns_pi4", "af_av", "hns_elb", "sgu_g99", "sgu_g98", "sgu_g96", "gs_elb", "gs_high", "kn_pluck"]
    assert sk_[skewed].min() > 0.3 and sk_[skewed].max() > 0.99
    assert sk_["trend_rw_k100"] < 0.5 < sk_["kappa_k100"] < sk_["trend_linear_k100"]        # trend noise dilutes the skewness
    d1 = full[full["stat"] == "skew_d1"].set_index("design")["reject"]
    assert d1[[f"kappa_k{k:03d}" for k in (25, 50, 75, 100)]].max() < 0.2                    # changes do not show deepness
    # the second null keeps each residual at its date: same absolute residuals in the same order, random signs
    w = A.sieve_null_wild(y, np.random.default_rng(1), fit)
    assert w.size == y.size and w[0] == y[0]
    mu, b, e = fit
    zw = np.diff(w) - mu
    ew = zw[12:] - np.array([zw[t - b.size:t][::-1] @ b for t in range(12, zw.size)])
    assert np.allclose(np.abs(ew), np.abs(e)) and 0.3 < (np.sign(ew) != np.sign(e)).mean() < 0.7
    # symmetric innovations that are not identically normal: resampling the residuals gives too many false alarms
    # for skewness, keeping them at their dates does not
    r = pd.read_csv(ROOT / "results" / "asymtest" / "robust_summary.csv").set_index(["design", "stat"])
    odd = ["vol_break_k000", "vol_garch_k000", "fat_tails_k000"]
    assert r.loc[("vol_garch_k000", "skew_hp"), "reject_boot"] > 0.12 and r.loc[("fat_tails_k000", "skew_hp"), "reject_boot"] > 0.10
    for st in ("skew_hp", "triples_hp", "l1l2"):
        assert max(r.loc[(d, st), "reject_wild"] for d in odd + ["plain_k000"]) < 0.09, st
        assert min(r.loc[(d, st), "reject_wild"] for d in ("vol_break_k100", "vol_garch_k100", "fat_tails_k100", "plain_k100")) > 0.4, st
    symw = sym[sym["reject_wild"].notna()]
    assert symw["design"].nunique() >= 15 and symw["reject_wild"].max() < 0.10 and 0.035 < symw["reject_wild"].mean() < 0.065


def test_three_more_filters(us):
    """qhp/morefilters.py: each filter against its definition, the Kamber-Morley-Wong ratio against the value its
    authors report for US GDP, and the stored run."""
    from qhp import morefilters as F
    from qhp.hamilton import hamilton_filter
    rng = np.random.default_rng(3)
    y = np.cumsum(0.8 + np.cumsum(0.04 * rng.standard_normal(240))) + np.convolve(rng.standard_normal(250), np.ones(11) / 3, "valid")
    # Quast and Wolters: the mean of nine Hamilton residuals, first defined in quarter 15
    qw = F.quast_wolters(y)
    assert np.isnan(qw[:15]).all() and np.isfinite(qw[15:]).all()
    assert np.allclose(qw[15:], np.mean([hamilton_filter(y, h, 4)[1][15:] for h in range(4, 13)], axis=0))
    # boosted HP: the pass kept is the one before the criterion first rises; one pass is the HP filter
    IS, tr_B, tr_IS = F._bhp_setup(y.size, 1600.0, 100)
    assert np.allclose(IS @ y, hp_filter(y, 1600.0)[1], atol=1e-7) and abs(tr_B[0] - (y.size - tr_IS)) < 1e-8
    c, m = F.boosted_hp(y)
    ic = lambda r: np.linalg.matrix_power(IS, r).dot(y).var() / (IS @ y).var() + np.log(y.size) / tr_IS * tr_B[r - 1]
    assert m >= 1 and ic(m + 1) > ic(m) and all(ic(r + 1) <= ic(r) for r in range(1, m))
    assert np.allclose(c, np.linalg.matrix_power(IS, m) @ y, atol=1e-6) and abs(c.sum()) < 1e-6
    # Beveridge-Nelson filter: the restricted coefficients sum to 1 - 1/sqrt(delta), the cycle is the long-horizon
    # forecast of the fall in output, and the ratio chosen on US GDP to 2016Q2 is the 0.24 of the paper
    x = np.diff(y) - np.diff(y).mean()
    phi, cyc, v = F._bn_fit(x, 12, 0.3, 1.0)
    assert abs(phi.sum() - (1 - 1 / np.sqrt(0.3))) < 1e-10
    xp = np.concatenate([np.zeros(12), x])
    t = 100
    path, state = [], list(xp[12 + t - 11: 12 + t + 1][::-1])
    for _ in range(4000):
        nxt = float(np.dot(phi, state[:12]))
        path.append(nxt)
        state = [nxt] + state[:11]
    assert abs(cyc[t] + sum(path)) < 1e-6
    assert np.isnan(F.bn_filter(y)[0][0])
    d = pd.read_csv(ROOT / "data" / "us_gdp_cbo.csv", index_col=0, parse_dates=True)
    assert abs(F.bn_filter(100.0 * np.log(d.loc[:"2016-06-30", "gdpc1"].to_numpy()))[1] - 0.24) < 0.011
    # the stored run: 49 designs; every one of the three centres its cycle on zero and keeps less of the skewness than HP
    s = pd.read_csv(ROOT / "results" / "morefilters" / "summary.csv")
    assert s["design"].nunique() == 49 and (s["n"] == 500).all()
    tr = s[s["target"] == "trend"].set_index(["design", "filter"])
    new = tr[tr.index.get_level_values("filter").isin(["BN", "bHP", "QW"])]
    assert (new["mean_err"] + new["mean_true"]).abs().max() < 0.06
    for d_ in ("kappa_k100", "dns_pi2", "sgu_g99", "kn_pluck"):
        for f in ("BN", "bHP", "QW"):
            assert abs(tr.loc[(d_, f), "skew_est"]) < abs(tr.loc[(d_, "HP"), "skew_est"]), (d_, f)
    # statements of the text: the boosted filter is below HP only in Markov-switching designs, the other two nowhere
    x = tr["rmse"].unstack("filter")
    assert not (x["BN"] < x["HP"]).any() and not (x["QW"] < x["HP"]).any()
    assert all(d_.startswith("ms_") for d_ in x.index[x["bHP"] < x["HP"]])
    # HP and Hamilton on this sample are the filters of the main run
    old = pd.read_csv(ROOT / "results" / "sim" / "summary.csv").set_index(["design", "filter"])
    assert abs(tr.loc[("kappa_k100", "Hamilton"), "skew_est"] - old.loc[("kappa_k100", "Hamilton"), "skew_est"]) < 0.03


def test_published_designs_on_other_trends():
    """qhp/modeltrend.py: with the paper's trend the run reproduces the model section series by series; the level
    error is minus the mean of the cycle on every trend."""
    from qhp import modeltrend as T
    assert len(T.designs()) == 15
    a = T.new_trend("i2s", 304, 3)
    assert np.array_equal(a, T.new_trend("i2s", 304, 3)) and not np.allclose(np.diff(a, 2), 0)
    assert np.allclose(np.diff(T.new_trend("linear", 304, 0), 2), 0) and np.diff(T.new_trend("rw", 304, 3), 2).std() > 0.5
    for d in ("hns_elb", "sgu_g99"):
        new = pd.read_csv(ROOT / "results" / "modeltrend" / f"raw_{d}.csv.gz")
        assert len(new) == 500 * 4 * 2 * 4
        old = pd.read_csv(ROOT / "results" / "models" / f"raw_{d}.csv")
        j = new[new["trend_kind"] == "i2"].merge(old, on=["rep", "target", "filter"], suffixes=("", "_old"))
        assert len(j) == 500 * 4 * 2
        for c in ("rmse", "mean_err", "skew_est", "end_err"):
            assert np.nanmax(np.abs(j[c] - j[c + "_old"])) < 2e-5, (d, c)
    s = pd.read_csv(ROOT / "results" / "modeltrend" / "summary.csv")
    assert s["design"].nunique() == 15 and set(s["trend_kind"]) == set(T.TRENDS)
    tr = s[s["target"] == "trend"]
    assert (tr["mean_err"] + tr["mean_true"]).abs().max() < 0.12
    hp = tr[tr["filter"] == "HP"]
    assert (hp["mean_err"] + hp["mean_true"]).abs().max() < 0.02
    # statements of the text: Hamilton's filter has the highest RMSE in every design on every trend, and is not below
    # HP in any; the HP error rises on a random walk in every design
    r = tr.pivot_table(index=["design", "trend_kind"], columns="filter", values="rmse")
    assert (r.idxmax(axis=1) == "Hamilton").all() and (r["Hamilton"] > r["HP"]).all()
    h = r["HP"].unstack("trend_kind")
    assert (h["rw"] > h["i2"]).all()


def test_errors_with_the_level_removed():
    """A cycle moved by a constant has the error of the original once the mean error is removed."""
    s = pd.read_csv(ROOT / "results" / "repairs" / "summary.csv").set_index(["design", "target", "filter"])
    for d in ("dns_pi2", "sgu_g99", "gi_lin"):
        for q in ("65", "80", "90", "95"):
            assert abs(s.loc[(d, "trend", f"HP+shift{q}"), "sd_err"] - s.loc[(d, "trend", "HP"), "sd_err"]) < 1e-3
        x = s.loc[(d, "trend", "qHP80")]
        assert x["sd_err"] <= x["rmse"] + 1e-9


def test_diagnostic_on_the_g7():
    from qhp import countries as C
    d = pd.read_csv(ROOT / "data" / "g7_gdp_oecd.csv", index_col=0)
    assert list(d.columns) == list(C.G7) and d.loc["1961Q1":].notna().all().all() and (d.loc["1961Q1":] > 0).all().all()
    us_ = pd.read_csv(ROOT / "data" / "us_gdp_cbo.csv", index_col=0, parse_dates=True)
    a = np.diff(np.log(us_.loc["1961-03-31":"2019-12-31", "gdpc1"].to_numpy()))
    b = np.diff(np.log(d.loc["1961Q1":"2019Q4", "USA"].to_numpy()))
    assert np.abs(a - b).max() < 1e-6
    r = pd.read_csv(ROOT / "results" / "asymtest" / "countries.csv")
    assert len(r) == 7 * 2 * 2 * 3 and set(r["country"]) == set(C.G7) and r["sample_end"].nunique() == 2
    assert r["p_two_sided"].between(0.001, 1.0).all() and r["p_deep_slumps"].between(0.001, 1.0).all()
    # the statistic does not depend on the bootstrap
    v = r.pivot_table(index=["country", "sample_end", "stat"], columns="null", values="value")
    assert np.allclose(v["wild"], v["resampled"])
    # the US rows agree in sign with the US section, which uses a longer sample
    u = r[(r["country"] == "USA") & (r["sample_end"] == "2019Q4") & (r["null"] == "wild")].set_index("stat")["value"]
    assert u["skew_hp"] < 0 and u["l1l2"] < 0
    # statements of the text: to 2019Q4 the gap rejects in no country at 10 percent, to the last quarter only for Canada at 5
    w = r[(r["null"] == "wild") & (r["stat"] == "l1l2")].set_index(["sample_end", "country"])["p_two_sided"]
    assert (w.loc["2019Q4"] > 0.10).all()
    last = w.loc[sorted(r["sample_end"].unique())[-1]]
    assert list(last[last <= 0.05].index) == ["CAN"]
    # the skewness of the French cycle is one quarter, 1968Q2
    from scipy.stats import skew
    y = 100.0 * np.log(d.loc["1961Q1":"2019Q4", "FRA"])
    c = hp_filter(y.to_numpy(), 1600.0)[1]
    i = int(np.argmin(c))
    assert y.index[i] == "1968Q2" and skew(c) < -1.5 and abs(skew(np.delete(c, i))) < 0.2


def test_us_vintages():
    from qhp import usvintages as V
    v = V.vintages()
    assert min(v) == "1991Q4" and max(v) == "2019Q4" and len(v) == 113
    starts = pd.Series([s.index[0] for _, s in v.values()]).value_counts()
    assert starts.get("1947Q1", 0) == 101 and starts.sum() - starts.get("1947Q1", 0) == 12
    for end, (vdate, s) in v.items():
        assert s.index[-1] == end and s.notna().all() and (s > 0).all()
        q = pd.Period(end, freq="Q")
        lag = (pd.Timestamp(vdate) - q.end_time.normalize()).days
        assert 20 <= lag <= 95, (end, vdate)                   # first release: within three months of the quarter's end
    t = pd.read_csv(ROOT / "results" / "us" / "us_vintages.csv").set_index("estimate")
    assert t["n"].iloc[0] == 101
    # the three revisions add up series by series, so their means do
    assert np.allclose(t["mean_total"], t["mean_filter"] + t["mean_data"], atol=2e-4)
    # on the same end dates the filter part is what usrealtime.py measures on its own windows (which start in 1949)
    g = pd.read_csv(ROOT / "results" / "us" / "us_vintages_gaps.csv", index_col=0)
    assert np.corrcoef(g["quasi: HP"], g["rt: HP"])[0, 1] > 0.5


def test_diagnostic_when_the_trend_is_asymmetric():
    from scipy.stats import skew
    from qhp import permanent as P
    # the designs: same cycle draws for both kappa, a symmetric cycle at kappa = 0, a skewed growth of the trend
    y0, c0, tr0 = P.series("ms_k000", 3)
    y1, c1, tr1 = P.series("ms_k100", 3)
    assert np.allclose(tr0, tr1) and np.allclose(np.minimum(c0, 0.0), c1) and c1.max() <= 0.0
    assert set(np.round(np.diff(tr0), 2)) == {P.MS["expansion"], P.MS["recession"]}
    g = np.concatenate([np.diff(P.series("skew_k000", r)[2]) for r in range(40)])
    assert skew(g) < -0.4 and abs(g.std() - P.Calibration().sigma_eta) < 0.03
    s = pd.read_csv(ROOT / "results" / "asymtest" / "permanent_summary.csv").set_index(["design", "stat"])
    assert len(s) == 5 * 4 and (s["n"] == 500).all()
    sym = s.loc[["ms_k000", "skew_k000"]]
    assert (sym["true_skew"].abs() < 0.1).all() and (sym["skew_trend_growth"] < -0.5).all()
    # statements of the text: no false alarms from an asymmetric trend, and no power behind the switching trend
    assert sym.loc[(slice(None), ["l1l2", "triples_hp", "skew_hp"]), "reject_wild"].max() < 0.09
    assert s.loc[("ms_k100", "l1l2"), "reject_wild"] < 0.10 and s.loc[("skew_k100", "l1l2"), "reject_wild"] > 0.12
    # one outlying quarter: skewness with resampled residuals rejects, the gap with residuals at their dates does not
    y, c, tr = P.series("outlier_k000", 0)
    assert np.sum(np.abs(np.diff(c)) > 5.0) == 2
    assert s.loc[("outlier_k000", "skew_hp"), "reject_boot"] > 0.4 and s.loc[("outlier_k000", "l1l2"), "reject_wild"] < 0.08
    # the gap and the mean-minus-median statistic of the HP cycle are related and not the same
    from paper.make_paper import Data
    r = Data().pair("medgap_hp")
    assert len(r) == 49 and 0.4 < min(r) and max(r) < 0.9


def test_unemployment_and_industrial_production():
    """The data file, the series as the code reads them, and the statements of Section 10.5."""
    from qhp import asymtest as A
    from qhp import usother as U
    d = pd.read_csv(ROOT / "data" / "us_unrate_indpro.csv", index_col="quarter")
    assert d.index[0] == "1919Q1" and d["indpro"].notna().sum() >= 424 and d.loc["1948Q1":, "unrate"].notna().sum() >= 308
    assert abs(d.loc["2009Q4", "unrate"] - 9.93) < 0.02 and abs(d.loc["1982Q4", "unrate"] - 10.67) < 0.02
    y = U.load()
    assert np.allclose(y.loc["1948Q1":"2019Q4", "unrate"], -d.loc["1948Q1":"2019Q4", "unrate"])
    assert np.allclose(y.loc["1948Q1":"2019Q4", "indpro"], 100 * np.log(d.loc["1948Q1":"2019Q4", "indpro"]))
    r = pd.read_csv(ROOT / "results" / "asymtest" / "us_other.csv").set_index(["series", "start", "end", "null", "stat"])
    assert len(r) == 3 * 2 * 2 * 4 and (r["value"] < 0).all()
    # one statistic recomputed from the data file
    v = A.statistics(y.loc["1948Q1":"2019Q4", "unrate"].to_numpy())["triples_hp"]
    assert abs(v - r.loc[("unrate", "1948Q1", "2019Q4", "wild", "triples_hp"), "value"]) < 1e-4       # the file keeps four decimals
    w = r.xs("wild", level="null")
    # the text: symmetry rejected for unemployment by all three, weaker for industrial production, weakest from 1919
    u19 = w.loc[("unrate", "1948Q1", "2019Q4")]["p_two_sided"]
    assert (u19[["l1l2", "triples_hp", "skew_hp"]] < 0.05).all()
    i19 = w.loc[("indpro", "1948Q1", "2019Q4")]
    assert (i19.loc[["l1l2", "triples_hp", "skew_hp"], "p_deep_slumps"] < 0.05).all() and i19.loc["l1l2", "p_two_sided"] > 0.05
    assert w.loc[("indpro", "1919Q1", "2019Q4", "l1l2"), "p_two_sided"] > 0.10
    # 2020: one quarter gives skewness below -2 and its test stops rejecting; the gap and the triples statistic do not
    u24 = w.loc[("unrate", "1948Q1", "2024Q4")]
    assert u24.loc["skew_hp", "value"] < -2 and u24.loc["skew_hp", "p_two_sided"] > 0.10
    assert (u24.loc[["l1l2", "triples_hp"], "p_two_sided"] < 0.01).all()


def test_fat_tails_and_resampling():
    """Section 8.2: resampling over-rejects for skewness with fat tails in independent draws, signs in place do
    not, and the squared residuals of the sieve have no clusters in the design with fat tails."""
    from qhp import tailcheck as TC
    t = pd.read_csv(ROOT / "results" / "asymtest" / "tail_check.csv").set_index(["check", "design", "item"])
    v, se = t["value"], t["se"]
    i = "independent draws"
    assert v[(i, "t4", "resampled")] - 0.05 > 5 * se[(i, "t4", "resampled")]
    for dist in ("normal", "t4", "t6"):
        assert abs(v[(i, dist, "in place")] - 0.05) < 3 * se[(i, dist, "in place")]
    assert abs(v[(i, "normal", "resampled")] - 0.05) < 0.006
    q = "squared residuals"
    assert abs(v[(q, "fat_tails_k000", "lag 1")]) < 0.01 and v[(q, "vol_garch_k000", "lag 1")] > 0.10
    # the run is what the file has (a short one, same seeds: the first rows of the same stream)
    m, s = TC.squared_acf("fat_tails_k000", 40)
    assert m.shape == (4,) and np.all(np.abs(m) < 0.05)
    r, w = TC.iid_size("normal", N=400)
    assert 0.0 <= w <= 0.12 and 0.0 <= r <= 0.12


def test_full_bootstrap_module():
    """qhp/fullboot.py: its four statistics are those of asymtest, the series are those of the main run, and
    one small job gives p-values in (0, 1] at each of the four lengths."""
    from qhp import asymtest as A
    from qhp import fullboot as F
    y = F.series("kappa_k100", 0)[0]
    a, b = F.four(y), A.statistics(y)
    assert all(abs(a[k] - b[k]) < 1e-9 for k in F.KEEP)
    assert set(F.SIZE) | set(F.POWER) <= {d["id"] for _, d in A.all_designs()} | set(A.ROBUST)
    rows = F._one(("kappa_k000", 1, 9))
    df = pd.DataFrame(rows)
    assert sorted(df["T"].unique()) == list(F.LENGTHS) and len(df) == len(F.LENGTHS) * len(F.KEEP)
    assert ((df["p_two"] > 0) & (df["p_two"] <= 1) & (df["p_low"] > 0) & (df["p_low"] <= 1)).all()
    # the smallest p-value with B draws is 1 / (B + 1)
    assert np.allclose(df["p_two"] * 10, np.round(df["p_two"] * 10)) and df["p_two"].min() >= 0.1


def test_best_achievable_benchmark_and_journal_checks():
    """The benchmark table of Section 4 and the replication rows added for the journal versions."""
    from paper.make_paper import Data
    D = Data()
    g = lambda key: float(D.value(key).replace("$-$", "-"))                          # noqa: E731
    # the linear smoother is better than HP under symmetry and has the level error of the filters at kappa = 1
    assert g("bench:k000:lin:rmse") < g("bench:k000:hp:rmse") and abs(g("bench:k100:lin:mean_err") - g("bench:k100:hp:mean_err")) < 0.02
    assert g("bench:k100:oracle:vs_hp") < 0.3 and abs(g("bench:k100:sym:rmse") - g("bench:k100:lin:rmse")) < 0.03
    assert g("bench:k000:full:vs_hp") > 1.8 and D.benchpick.min() > 0.9
    # an estimate of zero: above HP and below Hamilton in the calibrated design under symmetry
    assert g("sim:kappa_k000:HP:rmse") < g("zero:kappa_k000") < g("sim:kappa_k000:Ham:rmse")
    chk = D.chk
    # Schmitt-Grohe and Uribe: the article's baseline with the article's grid, to one decimal
    x = chk.loc[("sgu", "mean unemployment, gamma 0.99, wage on the grid of the article")]
    assert abs(x["here"] - x["paper"]) < 0.05
    # Abbritti and Fahr: the journal's table is not the working paper's, and ours is the working paper's model
    j = chk.loc[("af", "s.d. of filtered unemployment (asymmetric costs), journal version")]
    w = chk.loc[("af", "s.d. of filtered unemployment (asymmetric costs)")]
    assert j["here"] == w["here"] and abs(w["here"] - w["paper"]) < 0.25 and abs(j["here"] - j["paper"]) > 2


def test_roughness_matching_from_a_guess():
    """match_roughness_near returns a trend of the same roughness as match_roughness, from a good and from a
    poor guess, with fewer solves."""
    from qhp import filters as FL
    y = simulate(200, 0.5, "i2", np.random.default_rng(5))[0]
    target = FL.roughness(hp_filter(y, 1600.0)[0])
    lam, tr, cy = match_roughness(y, 0.5)
    calls = []
    counted = lambda yy, l, t: (calls.append(l), FL.qhp_filter(yy, l, t))[1]          # noqa: E731
    for guess in (lam * 1.3, lam / 40, lam * 500):
        calls.clear()
        lam2, tr2, cy2 = FL.match_roughness_near(y, 0.5, guess, filt=counted)
        assert abs(FL.roughness(tr2) / target - 1) < 1e-3
        assert abs(cy2.mean() - cy.mean()) < 0.01 * cy.std() and abs(np.log(lam2 / lam)) < 0.02
        assert len(calls) <= 12
    calls.clear()
    FL.match_roughness_near(y, 0.5, lam * 1.3, filt=counted)
    assert len(calls) <= 6


def test_testing_before_repairing():
    """Section 9.4: the join of the diagnostic run and the repairs run by series, and the statements of the text."""
    from qhp import pretest as PT
    from paper.make_paper import OTHER, SKEWED
    t = pd.read_csv(ROOT / "results" / "repairs" / "pretest.csv").set_index(["design", "stat"])
    assert len(t) == 17 * 3 and (t["n"] == 300).all()
    g = t.xs("l1l2", level="stat")
    # one design recomputed from the two tracked runs
    rej = PT.decisions("sgu_g98", "l1l2")
    assert abs(rej.mean() - g.loc["sgu_g98", "reject"]) < 1e-4
    r = pd.read_csv(ROOT / "results" / "repairs" / "raw_sgu_g98.csv.gz")
    r = r[r["target"] == "trend"].pivot(index="rep", columns="filter", values="rmse").loc[rej.index]
    assert abs(np.where(rej, r["qHP80"], r["HP"]).mean() / r["HP"].mean() - g.loc["sgu_g98", "q80_if"]) < 1e-4
    # the same series in the two runs: the diagnostic's rejection rate here is the one of its own summary
    s = pd.read_csv(ROOT / "results" / "asymtest" / "summary.csv")
    s = s[(s["design"] == "sgu_g98") & (s["T"] == 304) & (s["stat"] == "l1l2")]
    assert abs(float(s["reject_low_wild"].iloc[0]) - g.loc["sgu_g98", "reject"]) < 1e-3
    other, skewed = g.loc[list(OTHER)], g.loc[list(SKEWED)]
    # the median: the test changes little; the quantile: the loss without skewness falls to about 1 percent
    assert (g["med_if"] - g["med_always"]).abs().max() < 0.03 and g["med_if"].max() < 1.005
    assert other["q80_always"].max() > 1.5 and other["q80_if"].max() < 1.02
    assert other["q80_if"].max() < other["lik_always"].max()
    assert (skewed["lik_always"] < skewed["q80_if"]).sum() >= 8
    # the lower bound: the test rejects, the mean is positive, the tested quantile loses
    assert g.loc["hns_elb", "reject"] > 0.3 and g.loc["hns_elb", "q80_if"] > 1.1
    assert g.loc["sgu_g96", "reject"] > 0.9 and abs(g.loc["sgu_g96", "q80_if"] - g.loc["sgu_g96", "q80_always"]) < 0.01


def test_full_bootstrap_in_the_paper():
    """Section 8.2: the table by sample length reads the summary of the full-bootstrap run, whatever the number of
    series the run has reached, and the statements of the text hold in it."""
    from qhp import fullboot as F
    from paper.make_paper import Data
    s = pd.read_csv(ROOT / "results" / "asymtest" / "full_summary.csv")
    first = s[s["group"].isin(["size", "power"])]
    assert set(first["design"]) == set(F.FIRST) and set(first["T"]) == set(F.LENGTHS)
    assert first["n"].nunique() == 1 and first["n"].iloc[0] >= 375          # every design has the same number of series
    assert np.allclose(first["se_two_05"], np.sqrt(first["reject_two_05"] * (1 - first["reject_two_05"]) / first["n"]), atol=1e-4)
    # the summary is the blocks on disk: one cell recomputed
    blocks = pd.concat([pd.read_csv(f) for f in sorted((ROOT / "results" / "asymtest" / "full").glob("full_dns_pi2_B399_*.csv.gz"))])
    row = first[(first["design"] == "dns_pi2") & (first["T"] == 200) & (first["stat"] == "skew_hp")].iloc[0]
    cell = blocks[(blocks["T"] == 200) & (blocks["stat"] == "skew_hp") & (blocks["rep"] < row["n"])]   # a later round may be on disk
    assert len(cell) == row["n"] and abs((cell["p_two"] <= 0.05).mean() - row["reject_two_05"]) < 1e-4
    three = first[first["stat"].isin(["l1l2", "triples_hp", "skew_hp"])]
    size, power = three[three["group"] == "size"], three[three["group"] == "power"]
    # false alarms near the nominal rate at every length; power rises with the length
    assert size["reject_two_05"].between(0.02, 0.08).all()
    p = power.pivot_table(index=["design", "T"], columns="stat", values="reject_two_05")
    assert (p.xs(304, level="T") > p.xs(120, level="T")).all().all()
    # the ranking the text states: the gap is below the triples statistic in most cells, and below skewness in the two models
    assert (p["l1l2"] < p["triples_hp"]).sum() >= 14
    assert (p.loc[["dns_pi2", "hns_elb"], "skew_hp"] > p.loc[["dns_pi2", "hns_elb"], "l1l2"] + 0.08).all()
    D = Data()
    assert D.value("full:dns_pi2:skew_hp:200:reject_two_05") == f"{row['reject_two_05']:.2f}"
    assert int(D.value("fullcount:l1l2:triples_hp:raw")) == int((p["l1l2"] < p["triples_hp"]).sum())
    # the fast method against the full bootstrap: agreement under symmetry, and the case the text explains
    assert float(D.value("fullwarp:all:size_maxabs")) < 0.05
    assert float(D.value("fullwarp:skew_hp:dns_pi2:200:full")) - float(D.value("fullwarp:skew_hp:dns_pi2:200:fast")) > 0.3
    assert float(D.value("warpsd:dns_pi2:skew_hp:high")) > 1.5 * float(D.value("warpsd:dns_pi2:skew_hp:low"))
    assert abs(float(D.value("warpsd:dns_pi2:l1l2:high:3")) / float(D.value("warpsd:dns_pi2:l1l2:low:3")) - 1) < 0.2


def test_table_of_simulated_designs_and_small_additions():
    """The table of Section 3 counts the designs of the code; the split of real-time revisions; Hamilton against zero."""
    from qhp import simsection as S
    from paper.make_paper import Data, SKEWED, OTHER
    tex = (ROOT / "paper" / "tables" / "sim_designs.tex").read_text(encoding="utf-8")
    counts = [int(line.split("&")[1]) for line in tex.splitlines() if line.count("&") == 5 and "Family" not in line]
    assert len(counts) == 4 and sum(counts) == len(S.designs()) == 32
    D = Data()
    # revisions in real time on US GDP, by the sign of the final Hodrick-Prescott cycle
    n = int(D.value("rtsplit:q80:above:n:raw")) + int(D.value("rtsplit:q80:below:n:raw"))
    assert n == int(D.rt.loc["HP", "n"])
    assert float(D.value("rtsplit:q80:above:ratio")) < 0.7 and float(D.value("rtsplit:q80:below:ratio")) > 1.0
    assert abs(float(D.value("rtsplit:HP:above:ratio")) - 1) < 1e-9
    # an estimate of zero in the published designs: its RMSE from the raw run, and the counts of the text
    raw = pd.read_csv(ROOT / "results" / "models" / "raw_hns_elb.csv")
    raw = raw[(raw["target"] == "trend") & (raw["filter"] == "HP")]
    assert abs(D.zero_rmse("hns_elb") - np.sqrt(raw["sd_true"] ** 2 + raw["mean_true"] ** 2).mean()) < 1e-12
    assert D.zero_rmse("hns_elb") > float(D.mod.loc[("hns_elb", "trend", "HP"), "rmse"])
    k = int(D.value("modstat:ham_above_zero:raw"))
    assert 10 <= k <= len(SKEWED + OTHER) and int(D.value("modstat:others_above_zero:raw")) == 0
    assert int(D.value("modstat:ham_corr_below_hp:raw")) == 17
    # shape against level: the three statistics follow the skewness of the true cycle and not its mean
    for st in ("l1l2", "triples_hp", "skew_hp"):
        assert float(D.value(f"asycorr:skew:{st}")) > 0.7 and abs(float(D.value(f"asycorr:mean:{st}"))) < 0.3


def test_gap_without_the_search():
    """Section 8.1: a rule for the smoothing parameter that needs one quadratic programme, against the search."""
    from qhp import gapvariants as G
    from qhp.filters import match_roughness, qhp_filter
    g = pd.read_csv(ROOT / "results" / "asymtest" / "gap_variants.csv").set_index(["design", "version"])
    assert set(g.index.get_level_values("design")) == set(G.DESIGNS) and (g["n"] >= 295).all()
    # the function on one series: the search is the gap of the main run, the rule is one fit at the stated parameter
    y = simulate(304, 1.0, "i2", np.random.default_rng(5))[0]
    out = G.gaps(y)
    c = hp_filter(y, 1600.0)[1]
    assert abs(out["search"] - match_roughness(y, 0.5)[2].mean() / c.std()) < 1e-12
    assert abs(out["lam_slope"] - 1600.0 / (4.0 * np.abs(c).mean())) < 1e-9
    assert abs(out["slope"] - qhp_filter(y, out["lam_slope"], 0.5)[1].mean() / c.std()) < 1e-12
    # the rule is scale-free: the series times 10 gives the same statistic
    assert abs(G.gaps(10.0 * y)["slope"] - out["slope"]) < 1e-4
    slope, search = g.xs("slope", level="version"), g.xs("search", level="version")
    # what the text says: a smoother trend, a high correlation, a wider null, and no gain in power
    assert slope["lam_ratio_median"].between(1.3, 1.9).all() and slope["corr_actual"].between(0.85, 0.96).all()
    assert (slope["sd_null"] > search["sd_null"]).all()
    assert (slope["reject"] <= search["reject"] + 0.02).all()
    assert (search["reject"] - slope["reject"]).loc[["kappa_k050", "kappa_k100", "dns_pi2"]].min() > 0.05


def test_draft8_designs_table_and_stated_constants():
    """Draft 8: the table of the 17 model designs reads its parameters from the code, and the constants that the
    implementation paragraph of Appendix A states are those of the code."""
    import inspect
    from paper import make_paper as P
    from qhp import filters as FL
    from qhp import modelrepairs as R
    from qhp import modelsection as M
    from qhp import uc
    D = P.Data()
    status = P.design_table(D)
    assert len(status) == 17
    assert [sum(v.lower().startswith(k) for v in status.values()) for k in ("paper", "variant", "no")] == [8, 6, 3]
    tab = (ROOT / "paper" / "tables" / "model_designs.tex").read_text(encoding="utf-8")
    assert "1.09 in place of 1.47" in tab and "GSParams(varrho=1.09)" in inspect.getsource(M.draw)
    assert "persistence 0.9 and a standard deviation of 0.33 percent" in tab
    tex = (ROOT / "paper" / "paper.tex").read_text(encoding="utf-8")
    src = inspect.getsource(R.estimates)
    # Huber's fit, the elastic net and the mode rule are in the code and, since draft 10, not in the paper
    assert "1.345 * 1.4826" in src and "elastic_net_filter(v, lam, 800.0)" in src
    kde = inspect.getsource(R.kde_mode)
    assert "0.02" in kde and "0.98" in kde and "400" in kde
    assert uc.UNIT_ROOT == 0.9999 and "0.9999 or more" in tex
    assert inspect.signature(FL.match_roughness).parameters["tol"].default == 1e-3 and "tolerance of 0.001" in tex
    # each generated table of the learned filter is its own: the one of the appendix keeps its two panels
    end = (ROOT / "paper" / "tables" / "learned_end.tex").read_text(encoding="utf-8")
    assert "A. RMSE relative" in end and "B. RMSE relative" in end and end.count("Plucking, inflation 2") == 2
    assert (ROOT / "paper" / "tables" / "learned_text.tex").read_text(encoding="utf-8").count("Plucking, inflation 2") == 2   # two panels since draft 11
    # the stylised designs that the paper leaves out give the same two results
    assert int(D.value("stylised:n:raw")) == 12 and int(D.value("stylised:ham_worst:raw")) == 12
    assert float(D.value("stylised:meanerr_disc")) < 0.05


def test_draft8_bootstrap_as_described():
    """Section 6.1 describes the wild bootstrap in five steps. The code does what the steps say."""
    import inspect
    from qhp import asymtest as A
    from qhp import fullboot as F
    y = simulate(304, 0.5, "i2", np.random.default_rng(11))[0]
    mu, b, e = A.sieve_fit(y)
    assert 1 <= b.size <= 12 and abs(e.mean()) < 1e-12 and e.size == y.size - 1 - 12
    assert abs(mu - np.diff(y).mean()) < 1e-12
    ystar = A.sieve_null_wild(y, np.random.default_rng(3), (mu, b, e))
    assert ystar.size == y.size and ystar[0] == y[0]
    z, zs = np.diff(y) - mu, np.diff(ystar) - mu
    r = zs[:12] / z[:12]                                   # the first 12 changes: the observed ones with one common sign
    assert np.allclose(np.abs(r), 1.0) and np.allclose(r, r[0])
    h = b.size                                             # afterwards: the autoregression plus each residual at its date, with a sign
    innov = np.array([zs[t] - zs[t - h:t][::-1] @ b for t in range(12, zs.size)])
    assert np.allclose(np.abs(innov), np.abs(e), atol=1e-9)
    src = inspect.getsource(F._one)
    assert "(1 + (np.abs(x - x.mean()) >= abs(v - x.mean())).sum()) / (x.size + 1)" in src
    assert "(1 + (x <= v).sum()) / (x.size + 1)" in src
    # the designs of the run keep their positions, which are part of the seeds
    assert F.DESIGNS[:8] == F.FIRST and F.DESIGNS[8:22] == F.BROAD and F.DESIGNS[22:33] == F.EXTRA
    assert F.DESIGNS[33:] == F.OUTLIER == ("outlier_k050", "outlier_k100")     # appended on 18 December 2026
    assert F.DESIGNS.index("kn_pluck") == 21 and F.DESIGNS.index("trend_linear_k000") == 22


def test_draft8_shape_and_level():
    """Section 6.3: across designs the statistics follow the level of the cycle only through its shape."""
    from paper.make_paper import Data
    D = Data()
    for st in ("l1l2", "triples_hp", "skew_hp"):
        for group, n in (("all", 49), ("models", 17)):
            x = D.shape(st, group)
            assert x["n"] == n and x["skew"] > 0.7
            assert x["stdmean"] > x["rawmean"]                       # the raw mean is in other units than the statistic
            assert abs(x["partial_mean"]) < 0.3 < 0.6 < x["partial_skew"]
    x = D.shape("l1l2", "all")
    assert x["sd_max"] / x["sd_min"] > 5 and 0.5 < x["skew_stdmean"] < 0.8
    # the lower-bound model: deep slumps and a mean above zero
    assert float(D.mod.loc[("hns_elb", "trend", "HP"), "skew_true"]) < -0.3 < 0.1 < float(D.mod.loc[("hns_elb", "trend", "HP"), "mean_true"])


def test_draft8_test_then_repair_with_the_p_value_of_each_series():
    """Testing before repairing with the test a user can run: the decisions are those of the full bootstrap."""
    from qhp import pretest as PT
    f = pd.read_csv(ROOT / "results" / "repairs" / "pretest_full.csv").set_index(["design", "stat"])
    s = pd.read_csv(ROOT / "results" / "asymtest" / "full_summary.csv").set_index(["design", "stat", "T"])
    for d in ("dns_pi2", "hns_elb", "kn_clark"):
        row = f.loc[(d, "l1l2")]
        assert row["n"] == s.loc[(d, "l1l2", 304), "n"]
        assert abs(row["reject"] - s.loc[(d, "l1l2", 304), "reject_low_05"]) < 1e-3
        rej = PT.decisions_full(d, "l1l2")
        assert len(rej) == row["n"] and abs(rej.mean() - row["reject"]) < 1e-4
        # a repair applied on a rejection lies between the filter and the repair applied always
        lo, hi = sorted([1.0, row["q80_always"]])
        assert lo - 1e-9 <= row["q80_if"] <= hi + 1e-9
    # where the cycle is symmetric the test protects the estimate; in the lower-bound model it does not
    assert f.loc[("kn_clark", "l1l2"), "q80_if"] < 1.03 < 1.2 < f.loc[("kn_clark", "l1l2"), "q80_always"]
    assert f.loc[("hns_elb", "l1l2"), "q80_if"] > 1.05


def test_draft8_hamilton_with_another_fit():
    """Hamilton's regression with an absolute fit has a residual with median zero, and with the check function at
    0.8 about a fifth of the residual is positive."""
    from qhp.hamilton import hamilton_filter
    y = simulate(304, 1.0, "i2", np.random.default_rng(21))[0]
    ols, lad, q80 = (hamilton_filter(y, 8, 4, tau)[1] for tau in (None, 0.5, 0.8))
    ok = np.isfinite(ols)
    assert abs(ols[ok].mean()) < 1e-8
    assert abs(np.median(lad[ok])) < 1e-6 or abs((lad[ok] > 1e-7).mean() - 0.5) < 0.02
    assert abs((q80[ok] > 1e-7).mean() - 0.2) < 0.03


def test_draft8_hamilton_on_the_model_designs():
    """Section 5.2: what the text says about Hamilton's regression with an absolute and a quantile fit."""
    from scipy.stats import skew
    from paper.make_paper import SKEWED, OTHER, Data
    h = pd.read_csv(ROOT / "results" / "repairs" / "hamilton_summary.csv")
    h = h[h["target"] == "trend"].set_index(["design", "filter"])
    assert set(h.index.get_level_values("design")) == set(SKEWED + OTHER) and (h["n"] == 300).all()
    lad, ols, q80 = (h.xs(f, level="filter") for f in ("Ham-LAD", "Ham-OLS", "Ham-Q80"))
    assert lad["vs_ols"].between(0.96, 1.02).all()
    below = lad.index[(lad["vs_ols"] - 1) / lad["vs_ols_se"] < -2]
    assert sorted(below) == ["sgu_g96", "sgu_g98", "sgu_g99"]              # the text names them as the wage-floor designs
    # the level stays: the mean error is that of least squares, and is minus the mean of the cycle
    assert ((lad["mean_err"] - ols["mean_err"]).abs() < 0.10).sum() == 14
    assert (ols["mean_err"] + ols["mean_true"]).abs().max() < 0.12
    # the quantile fit gains where the level is displaced most and loses elsewhere
    gain = q80.index[(q80["vs_ols"] - 1) / q80["vs_ols_se"] < -2]
    assert sorted(gain) == ["dns_pi2", "dns_pi3", "sgu_g98", "sgu_g99"] and q80["vs_ols"].max() > 1.4
    D = Data()
    assert int(D.value("hamfitcount:LAD:below:raw")) == 3 and int(D.value("hamfitcount:Q80:below:raw")) == 4
    assert D.value("hamfit:dns_pi2:Q80:vs_ols") == f"{q80.loc['dns_pi2', 'vs_ols']:.2f}"
    # the reason given: the change of the calibrated cycle over two years is symmetric though the cycle is not
    cycles = [simulate(304, 1.0, "i2", np.random.default_rng(100 + i))[2] for i in range(200)]
    c, d = np.concatenate(cycles), np.concatenate([x[8:] - x[:-8] for x in cycles])
    assert skew(c) < -1.2 and abs(skew(d)) < 0.1


def test_draft8_diagnostic_on_all_model_designs():
    """Section 6.2 and 6.4 on the 17 model designs, each series with its own bootstrap: what the text says holds in
    the summary of the run, the tables have every design, and the open point on the second run is gone."""
    from qhp import fullboot as F
    from paper.make_paper import Data, SKEWED, OTHER, FULLSETS
    s = pd.read_csv(ROOT / "results" / "asymtest" / "full_summary.csv")
    broad = s[s["group"] == "broad"]
    assert set(broad["design"]) == set(F.BROAD) and broad["n"].nunique() == 1 and broad["n"].iloc[0] >= 125
    assert set(SKEWED + OTHER) <= set(s["design"])
    x = s.set_index(["design", "stat", "T"])
    D0 = Data()
    three = ["l1l2", "triples_hp", "skew_hp"]
    # three model designs with a symmetric cycle: no test is set off, at any length
    sym = s[s["design"].isin(FULLSETS["symm"]) & s["stat"].isin(three)]
    assert sym["true_skew"].abs().max() < 0.1 and sym["reject_two_05"].max() < 0.09      # sample skewness, 250 series
    # the eleven designs with negative skewness at 304 quarters
    p = s[s["design"].isin(SKEWED) & (s["T"] == 304)].pivot(index="design", columns="stat", values="reject_two_05")
    # with 250 series (second round, 14 December 2026): behind the skewness test in ten of eleven, the exception
    # is within one standard error; ahead of the triples test with strong hysteresis only
    assert list(p.index[p["l1l2"] >= p["skew_hp"]]) == ["sgu_g98"]
    assert p.loc["sgu_g98", "l1l2"] - p.loc["sgu_g98", "skew_hp"] < x.loc[("sgu_g98", "l1l2", 304), "se_two_05"]
    assert set(p.index[p["l1l2"] >= p["triples_hp"]]) == {"gs_high"}
    assert int(D0.value("fullsetcount:skewed:l1l2:skew_hp:304:raw")) == 10
    nine = p.loc[list(FULLSETS["skewed9"]), "l1l2"]
    assert nine.idxmin() == "dns_pi4" and nine.idxmax() == "af_av"
    D = Data()
    assert int((p["l1l2"] < p["triples_hp"]).sum()) == 10
    p2 = p.round(2)             # the text counts at the two decimals of Table 5: eight below and two ties
    assert int(D.value("fullsetcount:skewed:l1l2:triples_hp:304:raw")) == int((p2["l1l2"] < p2["triples_hp"]).sum()) == 8
    assert int(D.value("fullsetcount:skewed:l1l2:triples_hp:304:eq:raw")) == int((p2["l1l2"] == p2["triples_hp"]).sum()) == 2
    assert D.value("fullset:skewed9:l1l2:304:reject_two_05:max") == f"{nine.max():.2f}"
    # the two designs that show what the test is a test of
    assert abs(x.loc[("af_base", "l1l2", 304), "true_skew"]) < 0.05
    assert x.loc[("af_base", "skew_hp", 304), "reject_two_05"] > 0.3 and x.loc[("af_base", "l1l2", 304), "reject_two_05"] > 0.1
    assert x.loc[("hns_free", "l1l2", 304), "true_skew"] > 0.3
    assert x.loc[("hns_free", "l1l2", 304), "reject_low_05"] < 0.05 < 0.1 < x.loc[("hns_free", "l1l2", 304), "reject_two_05"]
    # testing before repairing on the same series
    f = pd.read_csv(ROOT / "results" / "repairs" / "pretest_full.csv").set_index(["design", "stat"])
    for d in SKEWED + OTHER:
        row = f.loc[(d, "l1l2")]
        # the file is from the first round of series; testing before repairing is out of the paper since draft 10
        assert row["n"] <= x.loc[(d, "l1l2", 304), "n"]
        assert row["q80_if"] <= max(1.0, row["q80_always"]) + 1e-9
    # in the two hysteresis designs the tested quantile is below both the filter and the quantile applied always
    for d in ("gs_elb", "gs_high"):
        assert f.loc[(d, "l1l2"), "q80_if"] < min(1.0, f.loc[(d, "l1l2"), "q80_always"]) - 0.02
    assert max(f.loc[(d, "l1l2"), "q80_if"] for d in OTHER) < 1.03 < 1.5 < max(f.loc[(d, "l1l2"), "q80_always"] for d in OTHER)
    assert f.loc[("af_base", "l1l2"), "reject"] > 0.2 and f.loc[("hns_elb", "l1l2"), "q80_if"] > 1.1
    # the tables and the text
    tab = (ROOT / "paper" / "tables" / "diag_full.tex").read_text(encoding="utf-8")
    assert sum(1 for line in tab.splitlines() if line.count("&") == 16 and "Design" not in line and "multicolumn" not in line) == 22   # 17 columns since draft 16
    for title in ("Symmetric cycle, calibrated process and linear statistical model", "Calibrated process, skewed cycle", "Skewed model designs", "Other model designs"):
        assert title in tab
    pre = (ROOT / "paper" / "tables" / "pretest_full.tex").read_text(encoding="utf-8")
    assert sum(1 for line in pre.splitlines() if line.count("&") == 7 and "Design" not in line and "multicolumn" not in line) == 17
    tex = (ROOT / "paper" / "paper.tex").read_text(encoding="utf-8")
    assert "\\input{tables/pretest" not in tex                  # testing before repairing is out of the paper since draft 10
    assert "The full bootstrap covers eight designs" not in tex and tex.count("\\gap{") == 0


def test_draft8_absolute_fit_and_the_level():
    """Corrections after the cold read of draft 8: the absolute fit removes part of the mean error (it was said to
    remove none), it adds to it at the lower bound, and Hamilton's level moves in the wage-floor designs."""
    from paper.make_paper import Data, SKEWED
    D = Data()
    ten = [d for d in SKEWED if D.rep.loc[(d, "trend", "HP"), "mean_true"] < 0]
    assert len(ten) == 10 and "hns_elb" not in ten
    cut = [1 - abs(D.rep.loc[(d, "trend", "qHP50"), "mean_err"]) / abs(D.rep.loc[(d, "trend", "HP"), "mean_err"]) for d in ten]
    assert 0.03 < min(cut) < 0.10 and 0.35 < max(cut) < 0.55 and np.median(cut) < 0.25
    assert D.value("meancut:q50:max:pct") == f"{100 * max(cut):.0f}"
    assert abs(D.rep.loc[("hns_elb", "trend", "qHP50"), "mean_err"]) > abs(D.rep.loc[("hns_elb", "trend", "HP"), "mean_err"])
    assert float(D.value("hamfitdiff:LAD:mean_err:max")) > 0.4
    tex = (ROOT / "paper" / "paper.tex").read_text(encoding="utf-8")
    assert "none of the level" not in tex and "leaves the level where it was" not in tex and "The level stays where it was" not in tex


def test_draft9_level_split_adds_up():
    """The level share of the Hodrick-Prescott error is a part common to the series of a design plus a part that
    differs by series, and the first is small wherever the cycle has no negative skewness."""
    from paper.make_paper import Data, SKEWED, OTHER
    D = Data()
    rep = pd.read_csv(ROOT / "results" / "repairs" / "summary.csv").set_index(["design", "target", "filter"])
    for d in SKEWED + OTHER:
        for target in ("trend", "gap"):
            s = D.levelsplit(d, target)
            assert abs(s["sys"] + s["sam"] - rep.loc[(d, target, "HP"), "level_share"]) < 2e-3, (d, target)
    assert max(D.levelsplit(d)["sys"] for d in OTHER) < 0.07
    eight = [d for d in SKEWED if d not in ("hns_elb", "gs_elb", "gs_high")]
    tex = (ROOT / "paper" / "paper.tex").read_text(encoding="utf-8")
    assert len(eight) == 8 and "In the eight skewed designs of these four models the level that is common to every sample is between" in tex
    assert "percent of its mean squared error over the nine skewed designs with a stationary cycle" in tex   # the median first, without the hysteresis designs, since draft 16
    sys9 = {d: D.levelsplit(d)["sys"] for d in eight}
    assert min(sys9, key=sys9.get) == "dns_pi4" and max(sys9, key=sys9.get) == "dns_pi2"      # the two ends named in the introduction
    assert max(D.levelsplit(d)["sys"] for d in ("hns_elb", "gs_elb", "gs_high")) < min(sys9.values())
    assert D.value("levelsplit:trend:sys:dns_pi2:pct") == f"{100 * sys9['dns_pi2']:.0f}"
    # against the model's own gap the systematic part does not go away
    assert np.median([D.levelsplit(d, "gap")["sys"] for d in SKEWED]) > 0.25


def test_draft10_structure_of_the_text():
    """The paper has three parts and no more (the usual filters against an absolute fit, the test from the two fits,
    the trained filter), and what Bruno took out on 14 December 2026 stays out. Draft 11 keeps that structure, names
    the null of the tests in the title of their section and recommends one test."""
    tex = (ROOT / "paper" / "paper.tex").read_text(encoding="utf-8")
    main, app = tex.split("\\appendix")
    assert main.count("\\begin{table}") == 8 and main.count("\\begin{figure}") == 2
    assert "tab:g7" not in tex and "\\label{tab:trends}" in main       # draft 15: the G7 table is out and its counts stay in the text
    sections = re.findall(r"\\section\{([^}]*)\}", main)
    assert sections == ["Introduction", "What each filter assumes about the centre of the cycle", "The experiments",
                        "The usual filters when the cycle is asymmetric", "The same filters with an absolute fit",
                        "Testing the symmetry of the filtered cycle", "A filter trained on the models", "Conclusion"]
    intro = main[main.index("\\section{Introduction}"):main.index("\\paragraph{What is known and what is added.}")]
    assert intro.count("\\paragraph{") == 3 and "The paper does three things." in intro
    abstract = main[main.index("\\begin{abstract}"):main.index("\\end{abstract}")]
    assert "absolute fit" in abstract and "test of symmetry" in abstract and "trained" in abstract
    assert "filtered cycle" in abstract and "linear filter" in abstract                       # the null, and what a linear filter does
    assert not re.search(r"\d", abstract.split("\\medskip")[0])                              # no numbers in the abstract
    assert len(abstract.split("\\medskip")[0].split()) < 250
    assert "hausman" not in tex and "We have no proof that the wild bootstrap is valid" in main and tex.count("valid") == 1
    assert "it is the one that we recommend" in main and "reported for what it measures" in main   # one test is recommended since draft 11
    for lab in ("tab:shape", "tab:modelsend", "tab:repairs", "tab:simdesigns", "tab:sim", "tab:us", "tab:diagextra"):
        assert f"\\label{{{lab}}}" in app and f"\\label{{{lab}}}" not in main
    for gone in ("tab:rules", "tab:pretest", "app:gap", "app:classifier", "tab:bench", "tab:usrealtime", "tab:usvintages",
                 "fig:repairs", "sec:rules"):
        assert gone + "}" not in tex, gone
    low = tex.lower()
    for gone in ("quantile trend", "huber", "expectile", "elastic net", "likelihood rule", "mode rule", "before repairing",
                 "classifier", "texttt", "tracked", "false alarm", "twin", "at their dates"):
        assert gone not in low, gone
    for name in ("diag_full", "diag_full_lengths", "diag_us_all", "countries", "diag"):
        assert "Gap" not in (ROOT / "paper" / "tables" / f"{name}.tex").read_text(encoding="utf-8"), name
    body = main[main.index("\\section{Testing the symmetry of the filtered cycle}"):main.index("\\section{A filter trained on the models}")]
    assert not re.search(r"\b[Tt]he gap\b(?! of the Congressional)", body)
    assert tex.count("\\gap{") == 0
    # the trimmed tables hold the usual filters and the versions with an absolute fit, and nothing else
    rep = (ROOT / "paper" / "tables" / "repairs_trend.tex").read_text(encoding="utf-8")
    end = (ROOT / "paper" / "tables" / "realtime_trend.tex").read_text(encoding="utf-8")
    us = (ROOT / "paper" / "tables" / "us.tex").read_text(encoding="utf-8")
    for t in (rep, end, us):
        assert "Quantile" not in t and "Likelihood" not in t and "Huber" not in t and "Mode" not in t


def test_draft9_tested_repair_against_repair_applied_always():
    """The paired column of the table on testing before repairing is the difference of its two neighbours."""
    f = pd.read_csv(ROOT / "results" / "repairs" / "pretest_full.csv").set_index(["design", "stat"])
    for k in ("med", "q80"):
        assert (f[f"{k}_gain"] - (f[f"{k}_if"] - f[f"{k}_always"])).abs().max() < 2e-4
    # the hysteresis designs: testing first beats the quantile applied to every series by more than two standard errors
    for d in ("gs_elb", "gs_high"):
        assert f.loc[(d, "l1l2"), "q80_gain"] < -2 * f.loc[(d, "l1l2"), "q80_gain_se"]
    # at the lower bound the test with more rejections sends more series to a repair that is wrong for them
    assert f.loc[("hns_elb", "skew_hp"), "reject"] > f.loc[("hns_elb", "l1l2"), "reject"]
    assert f.loc[("hns_elb", "skew_hp"), "q80_if"] > f.loc[("hns_elb", "l1l2"), "q80_if"] > 1.1


def test_draft9_unemployment_filtered_in_other_ways():
    """The first variant repeats the tracked run on the unemployment rate; the two others are what the text says."""
    r = pd.read_csv(ROOT / "results" / "asymtest" / "us_unrate_robust.csv").set_index(["variant", "stat"])
    o = pd.read_csv(ROOT / "results" / "asymtest" / "us_other.csv")
    o = o[(o["series"] == "unrate") & (o["end"] == "2019Q4") & (o["null"] == "wild")].set_index("stat")
    for st in ("l1l2", "triples_hp", "skew_hp"):
        assert abs(r.loc[("level_1600", st), "value"] - o.loc[st, "value"]) < 2e-4
        assert abs(r.loc[("level_1600", st), "p_two_sided"] - o.loc[st, "p_two_sided"]) < 1e-9
        assert (r.xs(st, level="stat")["value"] < 0).all()
        assert not (r.xs(st, level="stat")["p_two_sided"] <= 0.05).all()                    # "No statistic rejects at 5 percent in all three"
    assert r["p_deep_slumps"].max() < 0.10
    assert 30 < r["seconds"].min() and r["seconds"].max() < 600


def test_draft9_lower_bound_twin():
    """Without the bound, consumption is symmetric and output is positively skewed: the cost of changing prices."""
    h = pd.read_csv(ROOT / "results" / "repairs" / "hns_skewness.csv").set_index("design")
    assert abs(h.loc["hns_free", "skew_c"]) < 0.05 and h.loc["hns_free", "skew_y"] > 0.3 and h.loc["hns_free", "corr_cost_y"] > 0.9
    assert h.loc["hns_elb", "skew_c"] < h.loc["hns_elb", "skew_y"] < 0


def test_draft9_hamilton_in_each_design():
    """Section 4.2 says "in each of the 17 designs" twice; the two counts behind it."""
    from paper.make_paper import Data
    D = Data()
    assert D.value("modstat:ham_corr_below_hp:raw") == "17" and D.value("modstat:ham_worst:raw") == "17"


def test_draft9_extra_designs_with_a_bootstrap_for_every_series():
    """Appendix E and Section 6.3: nine symmetric designs and two with a fully asymmetric cycle (qhp/fullboot.py extra),
    125 series each in draft 9 and 250 or more since draft 11. The sentences name cells; this says which they must be."""
    from paper.make_paper import Data, FULLSETS, FULLSTATS
    D = Data()
    x = D.full[D.full.index.get_level_values("design").isin(FULLSETS["extrasym"])]
    x = x[x.index.get_level_values("stat").isin(FULLSTATS)]
    assert x["n"].nunique() == 1 and x["n"].iloc[0] >= 250 and len(x) == 102
    r = x["reject_two_05"]
    assert abs(r.mean() - 0.05) < 0.01                                    # the mean that the text gives is close to 0.05
    # the cells above two standard errors are mostly those with fat tails and with one outlying quarter, which the text names
    above = x[r > 0.05 + 2 * np.sqrt(0.05 * 0.95 / x["n"])]
    fat = above[above.index.get_level_values("design") == "fat_tails_k000"]
    out = above[above.index.get_level_values("design") == "outlier_k000"]
    assert D.value("fullsetabove2se:extrasym:raw") == str(len(above)) and D.value("fullsetabove2se:fattails:raw") == str(len(fat))
    assert D.value("fullsetabove2se:outlier0:raw") == str(len(out))
    assert len(fat) >= 3 and len(out) >= 3 and len(fat) + len(out) >= 0.8 * len(above) and r.max() < 0.10
    assert "l1l2" not in set(out.index.get_level_values("stat"))        # "the skewness and the triples test" in that design
    # resampling is worse there: the wild bootstrap reduces the effect of fat tails and does not remove it
    assert D.rob.loc[("fat_tails_k000", "skew_hp"), "reject_boot"] > D.rob.loc[("fat_tails_k000", "skew_hp"), "reject_wild"]
    # the trend hides the cycle: some power behind a random walk, none behind a switching trend
    for st in FULLSTATS:
        assert D.full.loc[("trend_rw_k100", st, 304), "reject_two_05"] > 0.15
        assert D.full.loc[("ms_k100", st, 304), "reject_two_05"] < 0.05
        assert D.perm.loc[("ms_k100", st), "reject_wild"] < 0.06          # "the faster method says the same"
    # asymmetry in the trend and one outlying quarter do not set the tests off
    assert max(D.full.loc[("ms_k000", st, 304), "reject_two_05"] for st in FULLSTATS) < 0.09
    assert D.full.loc[("outlier_k000", "skew_hp", 304), "reject_two_05"] < 0.15 < D.perm.loc[("outlier_k000", "skew_hp"), "reject_boot"]


def test_draft9_changes_of_the_model_cycles():
    """Section 5.2: the change of a model cycle over eight quarters keeps little of the skewness of its level."""
    from paper.make_paper import Data, SKEWED
    D = Data()
    x = D.rev.loc[list(SKEWED)]
    assert (x["n"] == 300).all()
    share = (x["skew_d8"] / x["skew_cycle"]).abs()
    assert (share < 0.25).sum() == 10 and share.idxmax() == "sgu_g96"     # "the exception is the wage-floor design with gamma = 0.96"
    assert x["skew_cycle"].max() < -0.4 and x["skew_d8"].abs().max() < 0.35
    # "the wage-floor designs are where the absolute fit moves Hamilton's cycle": the three largest changes of its mean error
    ham = D.hamfit
    move = {d: abs(ham.loc[(d, "Ham-LAD"), "mean_err"] - ham.loc[(d, "Ham-OLS"), "mean_err"]) for d in SKEWED}
    assert set(sorted(move, key=move.get)[-3:]) == {"sgu_g99", "sgu_g98", "sgu_g96"}


def test_draft9_network_against_a_linear_filter():
    """Section 7 and Appendix D: a linear filter fitted to the training series of the network has most of the gain
    over Hodrick-Prescott, and on a model that neither has seen the network is not ahead of it."""
    from paper.make_paper import Data, SKEWED, OTHER, LIN, LRN
    D = Data()
    designs = SKEWED + OTHER
    lin = {m: np.array([D.lin.loc[(d, LIN[m]), "vs_hp"] for d in designs]) for m in ("all", "out")}
    net = {m: np.array([D.seeds.loc[(d, LRN[m]), "vs_hp"] for d in designs]) for m in ("all", "out")}
    assert (D.lin["n"] == 200).all()
    # "most of that gain does not need a network": the linear filter is below HP in most designs, and has more than half
    # of the network's average gain
    assert (lin["all"] < 1).sum() >= 14 and (1 - lin["all"].mean()) > 0.5 * (1 - net["all"].mean())
    # seen models: the network is ahead in the skewed designs; unseen models: it is not ahead on average
    assert (net["all"][:len(SKEWED)] < lin["all"][:len(SKEWED)]).sum() >= 9
    assert abs((net["out"] / lin["out"]).mean() - 1) < 0.03 and (net["out"] < lin["out"]).sum() <= 10
    # "both fail in the lower-bound model"
    assert D.lin.loc[("hns_elb", LIN["out"]), "vs_hp"] > 1.1 and D.seeds.loc[("hns_elb", LRN["out"]), "vs_hp"] > 1.1
    assert D.lin.loc[("hns_elb", LIN["out"]), "mean_err"] < -0.5
    tex = (ROOT / "paper" / "paper.tex").read_text(encoding="utf-8")
    assert "On a model that neither has seen the two do equally well" in tex


def test_draft9_two_model_cycles_on_a_random_walk_trend():
    """Appendix F: on a random-walk trend power falls, the order of the three tests stays, and the repairs do about
    what they do on the trend of the text (qhp/extras.py rwtrend)."""
    from paper.make_paper import Data, FULLSTATS
    D = Data()
    for d in ("dns_pi2", "hns_elb"):
        assert int(D.rwt.loc[(d, 304, "l1l2"), "n"]) == 125
        rw = [D.rwt.loc[(d, 304, st), "reject_two_05"] for st in FULLSTATS]
        base = [D.full.loc[(d, st, 304), "reject_two_05"] for st in FULLSTATS]
        assert all(a < b for a, b in zip(rw, base))                       # "power falls"
        assert rw[0] < rw[1] < rw[2] and base[0] < base[1] < base[2]      # "the order of the tests stays"
        for col in ("med_always", "q80_always", "q80_if"):                # "about what they do on the trend of the text"
            assert abs(D.rwt.loc[(d, 304, "l1l2"), col] - D.pref.loc[(d, "l1l2"), col]) < 0.06
    assert D.rwt.loc[("dns_pi2", 304, "l1l2"), "q80_if"] < 0.9 and D.rwt.loc[("hns_elb", 304, "l1l2"), "q80_if"] > 1.05


def test_draft10_statements_on_the_trained_filter_and_the_three_statistics():
    """Draft 10, Sections 6.3 and 7: the sentences that name designs or rank the statistics say what the files say."""
    from paper.make_paper import Data, SKEWED, OTHER, LRN
    D = Data()
    designs = SKEWED + OTHER
    full = {d: D.seeds.loc[(d, LRN["all"]), "vs_hp"] for d in designs}
    out = {d: D.seeds.loc[(d, LRN["out"]), "vs_hp"] for d in designs}
    # "the one design in which the network is behind the Hodrick-Prescott filter is the lower-bound model"
    assert [d for d in designs if full[d] >= 1] == ["hns_elb"]
    # plucking and wage floors with their model left out: all below one, the range ends at the two designs named
    six = ["dns_pi2", "dns_pi3", "dns_pi4", "sgu_g99", "sgu_g98", "sgu_g96"]
    assert max(out[d] for d in six) < 0.85 and min(six, key=out.get) == "dns_pi2" and max(six, key=out.get) == "sgu_g99"
    # "it fails in the lower-bound model ... and it is behind by less in three other designs"
    assert {d for d in designs if out[d] >= 1} == {"hns_elb", "hns_free", "kn_pluck", "gs_free", "af_av"}
    assert min(out["hns_elb"], out["hns_free"]) > max(out["kn_pluck"], out["gs_free"], out["af_av"])
    # symmetric designs named in the text: a gain, not a loss
    assert max(full[d] for d in ("gi_occ", "gi_lin", "kn_clark")) < 0.9
    # the absolute fit in the two designs named is far behind the trained filter
    for d in ("dns_pi2", "sgu_g99"):
        assert full[d] < D.rep.loc[(d, "trend", "qHP50"), "vs_hp"] < 1
    # Section 6.3: mean rejection over the eleven skewed designs, and what 2020 does to each statistic on US GDP
    mean = {st: np.mean([D.full.loc[(d, st, 304), "reject_two_05"] for d in SKEWED]) for st in ("skew_hp", "triples_hp", "l1l2")}
    assert mean["skew_hp"] > mean["triples_hp"] > mean["l1l2"]
    move = {st: abs(D.asyus.loc[("2024Q4", "wild", st), "value"] / D.asyus.loc[("2019Q4", "wild", st), "value"] - 1)
            for st in ("skew_hp", "triples_hp", "l1l2")}
    assert move["l1l2"] < 0.15 < move["triples_hp"] < move["skew_hp"]


def test_draft10_second_pass_benchmarks_and_wording():
    """Draft 10 after the hostile pass on draft 9: the zero estimate, Hamilton's last quarter under a symmetric
    cycle, the ranges for a paper's own calibrations, and the sentences that were overstated."""
    from paper.make_paper import Data, SKEWED, OTHER, FOUR
    PAPER, RES = ROOT / "paper", ROOT / "results"
    from qhp.dgp import Calibration
    D = Data()
    designs = SKEWED + OTHER
    tex = (PAPER / "paper.tex").read_text(encoding="utf-8")
    # a zero estimate: the root mean square of the true cycle, by series
    for d in ("dns_pi2", "sgu_g99", "kn_clark"):
        r = pd.read_csv(RES / "models" / f"raw_{d}.csv")
        r = r[(r["filter"] == "HP") & (r["target"] == "trend")]
        assert abs(D.modzero(d, "trend") - np.sqrt(r["sd_true"] ** 2 + r["mean_true"] ** 2).mean()) < 1e-12
    rm = D.mod["rmse"]
    above = {(t, f): [d for d in designs if rm.loc[(d, t, FOUR[f])] > D.modzero(d, t)] for t in ("trend", "gap") for f in ("HP", "BK", "Ham", "UC")}
    assert above[("trend", "HP")] == above[("trend", "BK")] == above[("trend", "UC")] == []           # "below it in all 17 designs"
    assert set(designs) - set(above[("trend", "Ham")]) == {"sgu_g99", "sgu_g98", "sgu_g96"}            # "all but the three wage-floor designs"
    assert set(above[("gap", "HP")]) == {"dns_pi2", "dns_pi3", "dns_pi4", "af_base"}                  # "the three of the plucking model and ..."
    assert D.value("modzerocount:trend:Ham:all:raw") == "14" and D.value("modzerocount:gap:HP:all:raw") == "4"
    assert "an estimate of zero in every quarter" in tex and "Zero" in (PAPER / "tables" / "models_text.tex").read_text(encoding="utf-8")
    # the skewed designs at a paper's own calibration, and the gain of the absolute fit in them and in the variants
    assert D.skewedpaper() == ("dns_pi2", "hns_elb", "sgu_g99", "gs_elb", "kn_pluck")
    gain = {d: 1 - D.rep.loc[(d, "trend", "qHP50"), "vs_hp"] for d in SKEWED}
    assert 0.015 < min(gain[d] for d in D.skewedpaper()) and max(gain[d] for d in D.skewedpaper()) < 0.075
    assert max(gain, key=gain.get) == "af_av" and "af_av" not in D.skewedpaper()
    assert "In the five baseline designs with a skewed cycle the gain is between" in tex
    # Hamilton's mean error at the last quarter with a symmetric cycle: there on a trend whose growth moves, absent otherwise
    eb = D.sim["end_bias"]
    assert eb.loc[("kappa_k000", "Hamilton")] < -0.6 and eb.loc[("trend_breaks_k000", "Hamilton")] < -0.6
    assert abs(eb.loc[("trend_rw_k000", "Hamilton")]) < 0.1 and abs(eb.loc[("trend_linear_k000", "Hamilton")]) < 0.1
    assert abs(eb.loc[("kappa_k000", "HP")]) < 0.15
    # the trend of the calibrated process as the text states it
    c = Calibration()
    assert D.value("cal:growth_sd_end") == f"{c.sigma_zeta * np.sqrt(304):.2f}" and "\\N{cal:g0} percent a quarter" in tex
    # wording
    for gone in ("alarms are at the nominal rate", "close to symmetric whatever the truth", "symmetric whatever the cycle", "with large shocks",
                 "Six other countries", "lower by up to \\N{range:trend:q50:skewed:min:gain} percent when"):
        assert gone not in tex, gone
    for there in ("at close to the nominal rate", "above it with fat-tailed shocks", "These rejections are correct, and they are no evidence on the deviation of output from the path without shocks", "\\citet{morley_piger2012}", "\\citet{morley_panovska2020}",
                  "\\citet{beaudry_koop1993}", "\\citet{jensen_etal2020}", "gouletcoulombe2025", "a paper's own calibration"):
        assert there in tex, there
    bib = (PAPER / "references.bib").read_text(encoding="utf-8")
    for key in ("morley_panovska2020", "jensen_etal2020", "beaudry_koop1993", "gouletcoulombe2025", "guimaraes2022"):
        assert bib.count("{" + key + ",") == 1, key


def test_draft10_asymmetric_cycle_with_one_outlying_quarter():
    """Section 6.3: the run of 18 December 2026 (qhp.fullboot outlier), an asymmetric cycle with one quarter 8 percent lower."""
    from paper.make_paper import Data
    from qhp import fullboot as F, permanent as PM
    D = Data()
    r = lambda d, st: D.full.loc[(d, st, 304), "reject_two_05"]
    for k in ("k050", "k100"):
        out, base = "outlier_" + k, "kappa_" + k
        assert D.full.loc[(out, "l1l2", 304), "n"] == 250 and D.full.loc[(out, "l1l2", 304), "se_two_05"] < 0.035
        # "takes close to half of the power of the skewness test"
        assert 0.5 < r(out, "skew_hp") / r(base, "skew_hp") < 0.65
        # "it takes none from the other two", and with the quarter the skewness test has the least power of the three
        assert r(out, "triples_hp") > r(base, "triples_hp") - 0.03 and r(out, "l1l2") > r(base, "l1l2") - 0.03
        assert r(out, "skew_hp") < min(r(out, "triples_hp"), r(out, "l1l2")) - 0.1
    assert r("outlier_k050", "triples_hp") - r("kappa_k050", "triples_hp") > 0.1          # "the triples test gains"
    # the series: the calibrated cycle with one quarter lower by 8, and a skewness that the quarter adds to
    y, c = F.series("outlier_k100", 0)
    assert len(y) == len(c) == 304 and PM.WITH_OUTLIER == F.OUTLIER
    assert c.min() < -7.5 and (c < -7.5).sum() <= 3                      # the outlying quarter is in the true cycle
    assert D.full.loc[("outlier_k100", "l1l2", 304), "true_skew"] < D.full.loc[("kappa_k100", "l1l2", 304), "true_skew"] < -1
    tex = (ROOT / "paper" / "paper.tex").read_text(encoding="utf-8")
    assert "do not rank the three" not in tex and "One outlying quarter takes close to half of the power of the skewness test and none from the other two" in tex
    assert "one quarter with output 8 percent lower" in (ROOT / "paper" / "tables" / "diag_full_extra.tex").read_text(encoding="utf-8")


def test_draft10_linear_filter_at_the_last_quarter_and_slips_of_the_cold_read():
    """Section 7.2 (qhp.extras linear_end) and the small corrections after the cold read of 18 December 2026."""
    from paper.make_paper import Data, SKEWED, OTHER, LIN, LEND
    D = Data()
    designs = list(SKEWED + OTHER)
    lin = {k: pd.Series({d: D.linend.loc[(d, LIN[k]), "vs_hp"] for d in designs}) for k in ("all", "out")}
    a = D.lend_all[D.lend_all["scope"] == "four dates"]
    net = {k: a[a["estimate"] == LEND[k]].groupby("design")["vs_hp"].mean().loc[designs] for k in ("all", "out")}
    assert int((lin["all"] < 1).sum()) == 17 and int((lin["out"] < 1).sum()) == 15
    assert int((net["all"] < 1).sum()) == 15 and int((net["out"] < 1).sum()) == 13
    assert int((net["all"] < lin["all"]).sum()) == 12 and int((net["out"] < lin["out"]).sum()) == 12
    # "the network adds to it in the plucking and wage-floor designs"
    for d in ("dns_pi2", "dns_pi3", "dns_pi4", "sgu_g99", "sgu_g98", "sgu_g96"):
        assert net["out"][d] < lin["out"][d] and net["all"][d] < lin["all"][d]
    # same test series and the same HP errors as the one-sided network
    hp = D.lend_all[(D.lend_all["scope"] == "four dates") & (D.lend_all["estimate"] == "HP")].set_index("design")["rmse"]
    for d in ("dns_pi2", "hns_elb", "kn_clark"):
        assert abs(D.linend.loc[(d, "HP"), "rmse"] - hp[d]) < 1e-3
    tex = (ROOT / "paper" / "paper.tex").read_text(encoding="utf-8")
    assert "No linear filter was fitted for the last quarter" not in tex and "\\\\kappa" not in tex
    assert "helps most where the filtered cycle is most skewed" not in tex
    # the three near-ties between the fit difference and the triples test that the text names
    for d in ("dns_pi3", "dns_pi4", "gs_elb"):
        x, y = D.full.loc[(d, "l1l2", 304)], D.full.loc[(d, "triples_hp", 304)]
        assert 0 < y["reject_two_05"] - x["reject_two_05"] < x["se_two_05"]
    others = [d for d in SKEWED if d not in ("dns_pi3", "dns_pi4", "gs_elb", "gs_high")]
    assert all(D.full.loc[(d, "triples_hp", 304), "reject_two_05"] - D.full.loc[(d, "l1l2", 304), "reject_two_05"]
               > D.full.loc[(d, "l1l2", 304), "se_two_05"] for d in others)
    # US output: the absolute fit moves the mean towards the CBO gap and not the distance to it
    u = D.us.loc["2019Q4"]
    assert u.loc["CBO", "mean"] < u.loc["qHP50", "mean"] < u.loc["HP", "mean"] and abs(u.loc["qHP50", "rmse_cbo"] - u.loc["HP", "rmse_cbo"]) < 0.01
    # the column Paper of the table on other trends is the first 500 series of the main run
    assert D.mt.loc[("dns_pi2", "i2", "trend", "HP"), "n"] == 500
    r = pd.read_csv(ROOT / "results" / "models" / "raw_dns_pi2.csv")
    r = r[(r["filter"] == "HP") & (r["target"] == "trend")].sort_values("rep")
    assert abs(r["skew_est"].iloc[:500].mean() - D.mt.loc[("dns_pi2", "i2", "trend", "HP"), "skew_est"]) < 5e-4


def test_draft11_two_benchmarks_for_the_trained_filter():
    """Draft 11, Section 7: the Hodrick-Prescott cycle plus a constant fitted to the training series of the networks
    (qhp.extras hp_constant) and the ratios with the mean error removed, beside the network and the linear filter."""
    from paper.make_paper import Data, SKEWED, OTHER, OWN7, HPC
    D = Data()
    h = D.hpc
    assert len(h) == 17 * 2 * 3 and set(h.xs("interior", level="part")["n"]) == {200} and set(h.xs("end", level="part")["n"]) == {1200}
    # the test series of the linear filter and of the one-sided network: the Hodrick-Prescott errors agree
    for d in ("dns_pi2", "hns_elb", "kn_clark"):
        assert abs(h.loc[(d, "interior", "HP"), "rmse"] - D.lin.loc[(d, "HP"), "rmse"]) < 1e-3
        assert abs(h.loc[(d, "end", "HP"), "rmse"] - D.linend.loc[(d, "HP"), "rmse"]) < 1e-3
    # one constant for every design when all seven models are used; leaving a model out moves it the way its level goes
    for part in ("interior", "end"):
        x = h.xs(part, level="part")
        c = x.xs(HPC["all"], level="estimate")["constant"]
        o = x.xs(HPC["out"], level="estimate")["constant"]
        assert c.nunique() == 1 and -0.6 < c.iloc[0] < -0.3
        assert o["dns_pi2"] > c.iloc[0] > o["hns_elb"]        # the plucking model carries the most level, the lower bound none
        assert (x.xs("HP", level="estimate")["vs_hp"] == 1).all()
    t = {(w, p, c): D.trained(w, p, "out", centred=c) for w in ("net", "lin", "hpc") for p in ("interior", "end") for c in (False, True)}
    hi, ni, li = t[("hpc", "interior", False)], t[("net", "interior", False)], t[("lin", "interior", False)]
    # the counts of the text, with the model of the test design left out
    assert int((hi < 1).sum()) == 9 and int((hi[list(OWN7)] < 1).sum()) == 3
    assert int((ni < hi).sum()) == 14 and int((li < hi).sum()) == 14
    assert int((ni < 1).sum()) == 12 and int((ni[list(OWN7)] < 1).sum()) == 5
    assert D.value("trown:net:interior:out:below:raw") == "5" and D.value("trown:net:end:out:below:raw") == "5"
    # "about half of what a fitted filter gains on a skewed cycle is an average level"
    g = {w: 1 - t[(w, "interior", False)][list(SKEWED)].mean() for w in ("net", "lin", "hpc")}
    assert 0.4 < g["hpc"] / g["net"] < 0.6 and 0.4 < g["hpc"] / g["lin"] < 0.6
    # the constant is ahead of both in the statistical plucking model and adds an error where the cycle is not displaced
    assert hi["kn_pluck"] < min(ni["kn_pluck"], li["kn_pluck"]) and hi["af_av"] < min(ni["af_av"], li["af_av"])
    assert hi.idxmax() == "hns_free" and hi[list(OTHER)].min() > 1 and hi["hns_elb"] > 1.2
    # mean error removed: a constant does nothing; at the lower bound the failure of the network is level only
    assert (t[("hpc", "interior", True)] == 1).all() and (t[("hpc", "end", True)] == 1).all()
    nc = t[("net", "interior", True)]
    assert int((nc < 1).sum()) == 14 and abs(nc["hns_elb"] - 1) < 0.03 and nc["kn_pluck"] > 1.2
    assert max(nc[d] for d in ("dns_pi2", "sgu_g99", "gs_elb")) < 0.85
    lc = t[("lin", "interior", True)]
    assert lc.notna().all() and D.value("trcount:lin:interior:out:belowc:raw") == str(int((lc < 1).sum()))
    # the last quarter: the same order of the three on average, and the counts of the text
    he, ne, le = t[("hpc", "end", False)], t[("net", "end", False)], t[("lin", "end", False)]
    assert ne.mean() < le.mean() < he.mean() < 1
    assert int((he < 1).sum()) == 11 and int((ne < he).sum()) == 14 and int((ne < le).sum()) == 12
    assert ne.idxmax() == "hns_elb" or ne["hns_elb"] > 1.1
    # the table of the text has two panels and every column
    tab = (ROOT / "paper" / "tables" / "learned_text.tex").read_text(encoding="utf-8")
    assert "A. Interior of the sample" in tab and "B. Last quarter of the sample" in tab and "HP plus constant" in tab
    rows = [line for line in tab.splitlines() if line.startswith("Plucking, inflation 2")]
    assert len(rows) == 2 and all(r.count("&") == 15 for r in rows)
    tex = (ROOT / "paper" / "paper.tex").read_text(encoding="utf-8")
    assert "On a model that neither has seen the two do equally well" in tex and "so the failure there is one of level only" in tex


def test_draft11_small_points_of_the_cold_read():
    """Draft 11: the statements that the cold reader of draft 10 flagged and that were checked in this pass."""
    from paper.make_paper import Data, MTGROUP, FULLSETS
    D = Data()
    # the Hodrick-Prescott mean error at the last quarter in the linear statistical model: under three standard errors
    r = pd.read_csv(ROOT / "results" / "realtime" / "raw_kn_clark.csv.gz")
    r = r[(r["target"] == "trend") & (r["filter"] == "HP")]
    e = r["est"] - r["true"]
    assert len(e) == 300 and 2 < e.mean() / (e.std(ddof=1) / np.sqrt(len(e))) < 3
    assert D.value("endse:kn_clark:t:1") == f"{e.mean() / (e.std(ddof=1) / np.sqrt(len(e))):.1f}"
    # "49 designs" of the newer filters: the 32 simulated and the 17 model designs
    assert D.value("mfstat:n:raw") == "49" and D.mf.index.get_level_values("design").nunique() == 32 + 17
    # other trends: the Hodrick-Prescott cycle is less skewed on a random walk in every structural design with a skewed cycle
    assert D.value("mtstat:rw_less_skewed:raw") == str(len(MTGROUP["skewed"])) == "10"
    assert float(D.value("mtstat:fresh_maxdiff")) < 0.05
    tab = (ROOT / "paper" / "tables" / "trends_text.tex").read_text(encoding="utf-8")
    assert sum(1 for line in tab.splitlines() if line.count("&") == 12 and "Design" not in line and "multicolumn" not in line) == 15
    # the three newer filters are not below the Hodrick-Prescott filter in any model design
    assert min(float(D.value(f"mfrange:{f}:all:min:rel_rmse")) for f in ("bHP", "BN", "QW")) > 1
    # the single G7 rejection to 2019Q4 is a positive triples statistic of the United Kingdom
    g = D.g7.reset_index()
    g = g[(g["sample_end"] == "2019Q4") & (g["null"] == "wild") & (g["p_two_sided"] <= 0.05)]
    assert len(g) == 1 and g.iloc[0]["country"] == "GBR" and g.iloc[0]["stat"] == "triples_hp" and g.iloc[0]["value"] > 0
    # the design in which volatility changes halves the standard deviation, as the labels now say
    assert "Standard deviation of the shocks halves" in (ROOT / "paper" / "tables" / "diag_full_extra.tex").read_text(encoding="utf-8")
    # the eleven designs outside the null of the bootstrap have the same number of series, 250 or more
    x = D.full[D.full.index.get_level_values("design").isin(FULLSETS["extrasym"] + FULLSETS["extrapow"])]
    assert x["n"].nunique() == 1 and x["n"].iloc[0] >= 250


def test_draft12_points_of_the_cold_read_of_draft11():
    """Draft 12: what the cold reader of draft 11 found wrong or missing, and what the text now says about it."""
    from paper.make_paper import Data, SKEWED, OTHER, OWN4, LABEL
    D = Data()
    A = list(SKEWED + OTHER)
    tex = (ROOT / "paper" / "paper.tex").read_text(encoding="utf-8")
    main = tex.split("\\appendix")[0]
    # the level is the larger part of the error of HP in three designs only, and the text names them
    share = pd.Series({d: D.rep.loc[(d, "trend", "HP"), "level_share"] for d in A})
    assert set(share[share > 0.5].index) == {"dns_pi2", "sgu_g99", "gs_high"} and D.value("levelshare:all:abovehalf:raw") == "3"
    assert "the plucking model at 2 percent inflation, the baseline wage-floor model and the design with strong hysteresis" in main
    assert "mostly an error of level" not in tex
    # with the level removed the error is of the same order where the cycle is symmetric
    lo, hi = float(D.value("hpresid:all:min")), float(D.value("hpresid:all:max"))
    slo, shi = float(D.value("hpresid:symm:min")), float(D.value("hpresid:symm:max"))
    assert 0.4 < lo <= slo <= shi <= hi < 0.9
    # the model gap is a second target in eleven designs; the other six repeat the first
    assert set(A) - set(D.second(A)) == {"hns_elb", "hns_free", "gi_occ", "gi_lin", "kn_pluck", "kn_clark"}
    assert D.value("secondtarget:all:raw") == "11" and D.value("secondtarget:skewed:raw") == "9"
    # the models: no "published models" in the text, the three departures are in the introduction
    assert "published models" not in tex and "our versions of seven models from published papers" in tex
    assert "Three of them reproduce those numbers only at a parameter value that differs from the printed one" in main
    assert set(OWN4) == {"dns_pi2", "af_base", "sgu_g99", "kn_pluck"}
    # counts of Table 7 are taken at its two decimals, so that the table gives them
    tab = (ROOT / "paper" / "tables" / "learned_text.tex").read_text(encoding="utf-8")
    rows = [[c.strip() for c in line.rstrip("\\ ").split("&")] for line in tab.splitlines() if line.count("&") == 15 and line.split("&")[0].strip() in LABEL.values()]
    assert len(rows) == 34
    num = lambda c: float(c.replace("$", "").replace("−", "-"))
    a = rows[:17]
    assert D.value("trcount:net:interior:out:below:raw") == str(sum(num(r[2]) < 1 for r in a))
    assert D.value("trcount:net:interior:out:above:raw") == str(sum(num(r[2]) > 1 for r in a)) == "5"
    assert D.value("trcount:hpc:interior:out:below:raw") == str(sum(num(r[8]) < 1 for r in a))
    assert D.value("trcount:net:interior:out:lin:raw") == str(sum(num(r[2]) < num(r[6]) for r in a))
    assert D.value("trcount:net:interior:out:lin:gt:raw") == str(sum(num(r[2]) > num(r[6]) for r in a))
    assert D.value("trlevel:interior:out:raw") == str(sum(abs(num(r[15])) > abs(num(r[13])) for r in a)) == "8"
    worse = {r[0] for r in a if abs(num(r[15])) > abs(num(r[13]))}
    assert {LABEL[d] for d in ("gs_elb", "gs_high", "gs_free", "gi_lin", "kn_clark", "hns_elb")} <= worse   # "the hysteresis designs and three symmetric ones"
    assert "fails in our version of the lower-bound model" in tex and "fails on one" not in tex
    # the mean minus the median of the HP cycle does nearly what the fit difference does
    x = D.full.xs(304, level="T")["reject_two_05"].unstack("stat").loc[list(SKEWED)]
    assert 0 < x["l1l2"].mean() - x["medgap_hp"].mean() < 0.06
    # the wild bootstrap costs the skewness test power and not the triples test; resampling over-rejects with fat tails
    assert D.rob.loc[("plain_k100", "skew_hp"), "reject_boot"] - D.rob.loc[("plain_k100", "skew_hp"), "reject_wild"] > 0.15
    assert D.rob.loc[("plain_k100", "triples_hp"), "reject_wild"] >= D.rob.loc[("plain_k100", "triples_hp"), "reject_boot"]
    assert D.rob.loc[("fat_tails_k000", "skew_hp"), "reject_boot"] > 0.10
    # one null: in the wage-rigidity model with the paper's shocks the HP cycle is skewed and the true cycle is not
    assert D.mod.loc[("af_base", "trend", "HP"), "skew_est"] < -0.3 and abs(D.full.loc[("af_base", "l1l2", 304), "true_skew"]) < 0.1
    assert "rejections of a true null" not in tex and "sufficient for it and not necessary" not in tex   # one null since draft 14
    # the appendix table of the shape has the correlations and the change of the cycle, which the text quotes
    sh = (ROOT / "paper" / "tables" / "models_shape_trend.tex").read_text(encoding="utf-8")
    assert "Correlation" in sh and "At the constraint" not in sh
    assert all(line.count("&") == 13 for line in sh.splitlines() if line.startswith("Plucking, inflation 2"))
    # the two papers with theory for stationary series are cited, and the paragraph on the training is in the appendix
    assert "bai_ng2005" in main and "psaradakis_vavra2022" in main
    assert "\\paragraph{The trained filter.}" in tex.split("\\appendix")[1] and "256 and 128 units" in tex


def test_draft12_slips_found_by_the_cold_reader():
    """Statements of draft 12 that its cold reader found wrong against the tables, as corrected."""
    from paper.make_paper import Data, SKEWED, OTHER
    from qhp.filters import hp_filter
    from qhp.kn import simulate_kn, KNParams
    D = Data()
    tex = (ROOT / "paper" / "paper.tex").read_text(encoding="utf-8")
    # the cycle of the absolute fit is more skewed than the true cycle in seven of the eleven skewed designs, not in all
    more = [d for d in SKEWED if round(D.rep.loc[(d, "trend", "qHP50"), "skew_est"], 2) < round(D.rep.loc[(d, "trend", "HP"), "skew_true"], 2)]
    assert D.value("q50skew:skewed:more:raw") == str(len(more)) == "7"
    assert set(SKEWED) - set(more) == {"af_av", "sgu_g99", "sgu_g98", "kn_pluck"}
    # the network with the model left out: below HP by more than two standard errors in ten designs, three of them symmetric
    z = pd.Series({d: (1 - D.lrn.loc[(d, "learned, family left out"), "vs_hp"]) / D.lrn.loc[(d, "learned, family left out"), "vs_hp_se"] for d in SKEWED + OTHER})
    assert set(z[z > 2].index) == {"dns_pi2", "dns_pi3", "dns_pi4", "sgu_g99", "sgu_g98", "sgu_g96", "gs_high", "gi_occ", "gi_lin", "kn_clark"}
    assert set(z[z < -2].index) == {"hns_elb", "hns_free", "kn_pluck"}
    assert D.value("trbeyond:below:raw") == "10" and D.value("trbeyond:above:raw") == "3"
    # no model is said to be reproduced without a departure
    assert "without a departure" not in tex and "without such a departure" not in tex
    # the mean error of 0.54 at the last quarter in the linear statistical model is not there on other seeds
    e = []
    for r in range(1500):
        sim = simulate_kn(304, np.random.default_rng([4242, r]), KNParams.model4())
        e.append(hp_filter(sim["y"])[1][-1] - (sim["natural"][-1] + sim["gap"][-1]))
    e = np.array(e)
    assert abs(e.mean()) < 2.5 * e.std(ddof=1) / np.sqrt(len(e)) and e.std(ddof=1) / np.sqrt(len(e)) < 0.1
    assert "series drawn with other seeds do not show it" in tex


def test_draft13_text_pass_on_the_cold_read_of_draft12():
    """Draft 13: the statements added in answer to the cold reader of draft 12, against the result files."""
    from paper.make_paper import Data, SKEWED, OTHER, OWN7, FULLSETS
    from qhp.fullboot import SIZE
    from qhp import us
    from qhp.filters import hp_filter, match_roughness
    D = Data()
    tex = (ROOT / "paper" / "paper.tex").read_text(encoding="utf-8")
    main = tex.split("\\appendix")[0]
    # the fit difference of US output to 2019Q4: a third of it from the first twelve quarters
    y = us.load().loc[:"2019-12-31", "y"].to_numpy()
    c, m = hp_filter(y, 1600.0)[1], match_roughness(y, 0.5)[2]
    assert D.value("usparts:2019Q4:share_first12:pct") == f"{100 * m[:12].sum() / m.sum():.0f}" == "34"
    assert D.value("usparts:2019Q4:share_first40:pct") == f"{100 * m[:40].sum() / m.sum():.0f}" == "65"
    assert abs(m.mean() / c.std() - float(D.asyus.loc[("2019Q4", "wild", "l1l2"), "value"])) < 0.005
    assert abs(m[12:-12].mean() / c[12:-12].std()) < abs(m.mean() / c.std())
    # thirteen designs with a symmetric cycle: eight inside the condition of the bootstrap, five outside it
    inside = SIZE + ("trend_linear_k000", "length_r97_k000", "fat_tails_k000", "vol_break_k000")
    outside = ("trend_breaks_k000", "ms_T200_p9_t00", "ms_k000", "skew_k000", "outlier_k000")
    assert set(inside) | set(outside) == set(SIZE) | set(FULLSETS["extrasym"]) and len(inside) == 8 and len(outside) == 5
    # since draft 14 the designs are sorted by whether the null holds and not by the condition of the bootstrap
    assert "Eight are inside it" not in tex and "inside the condition" not in tex and "outside the condition" not in tex
    # a rate of 0.07 or more is two standard errors above 0.05 with 500 series
    assert D.value("minabove2se:fat_tails_k000") == "0.07" and int(D.full.loc[("fat_tails_k000", "l1l2", 304), "n"]) == 500
    # the outlying quarter is no longer charged to size
    assert "Its size is not exact in that case" not in tex and "which is low power again" in main
    assert "the symmetry that the filter assumes" not in tex
    # the sets of designs named in Section 3.2
    sk = pd.Series({d: D.rep.loc[(d, "trend", "HP"), "skew_true"] for d in SKEWED + OTHER})
    assert sk[list(SKEWED)].max() == sk["hns_elb"] < -0.4 and sk[["gi_occ", "gi_lin", "gs_free", "kn_clark"]].abs().max() < 0.06
    assert [d for d in OWN7 if d in SKEWED] == ["dns_pi2", "hns_elb", "sgu_g99", "gs_elb", "kn_pluck"]
    # three of the seven calibrations are below HP by more than two standard errors with the model left out
    assert D.value("trbeyond:below:own:raw") == "3"
    # the gap of the plucking model at 3 and 4 percent inflation is close to a constant
    for d in ("dns_pi3", "dns_pi4"):
        assert abs(D.modzero(d, "gap") / abs(D.levelsplit(d, "gap")["mean_true"]) - 1) < 0.02
    # France to the last quarter: the skewness test rejects with the wild bootstrap
    assert float(D.value("g7:last:FRA:wild:skew_hp:p_two_sided")) <= 0.05 and D.g7.loc[(D.g7_last, "FRA", "wild", "skew_hp"), "value"] < -4
    # the two papers on the Hodrick-Prescott cycle of an integrated series
    assert "\\citet{dejong_sakarya2016}" in main and "\\citet{sakarya_dejong2020}" in main
    bib = (ROOT / "paper" / "references.bib").read_text(encoding="utf-8")
    assert "dejong_sakarya2016" in bib and "sakarya_dejong2020" in bib



def test_draft13_existing_bootstrap_beside_ours():
    """Draft 13: the bootstrap of the cycle of Psaradakis and Vavra (2019) on the same series as ours (qhp/cycleboot.py),
    and both versions of our bootstrap with a bootstrap for every series (qhp/resampleboot.py)."""
    import numpy as np
    import pandas as pd
    from paper.make_paper import Data, SKEWED, FULLSETS
    from qhp import cycleboot as C
    D = Data()
    tex = (ROOT / "paper" / "paper.tex").read_text(encoding="utf-8")
    main = tex.split("\\appendix")[0]
    res = ROOT / "results" / "asymtest"
    # the same designs, series and lengths as our bootstrap, and the same statistic on each series
    cyc = D.cyc.reset_index()
    assert cyc["design"].nunique() == 35 and len(list((res / "cycle").glob("*.csv.gz"))) == 108
    for d in cyc["design"].unique():
        assert int(D.cyc.loc[(d, "triples_hp", 120), "n"]) == int(D.full.loc[(d, "triples_hp", 120), "n"])
    a = pd.read_csv(res / "full" / "full_kappa_k100_B399_0000.csv.gz").set_index(["rep", "T", "stat"])["value"]
    b = pd.read_csv(res / "cycle" / "cycle_kappa_k100_B399_0000.csv.gz").set_index(["rep", "T", "stat"])["value"]
    assert np.allclose(a.loc[b.index], b)
    # the autoregression of the source: order by AIC up to the integer part of 10 log10 n, residuals centred
    rng = np.random.default_rng(0)
    x = np.zeros(304)
    for t in range(2, 304):
        x[t] = 1.2 * x[t - 1] - 0.4 * x[t - 2] + rng.normal()
    bb, e, shrunk = C.ar_fit(x)
    assert 2 <= bb.size <= int(np.floor(10 * np.log10(304))) == 24 and abs(e.mean()) < 1e-12 and not shrunk
    assert abs(bb[0] - 1.2) < 0.2 and C.draw(304, bb, e, rng).size == 304
    # triples: the two bootstraps are close under symmetry and in the skewed model designs
    assert D.value("cycset:sym13:triples_hp:all:reject_two_05:mean:3") == "0.046" and D.value("fullsetmean:sym13:triples_hp:all:reject_two_05:3") == "0.050"
    assert len(FULLSETS["sym13"]) == 13 and len(SKEWED) == 11
    assert D.value("cycset:skewed:triples_hp:304:reject_two_05:mean") == "0.54" and D.value("fullsetmean:skewed:triples_hp:304:reject_two_05") == "0.55"
    assert D.value("cycpair:skewed:triples_hp:304:gt:raw") == "2" and D.value("cycpair:skewed:triples_hp:304:lt:raw") == "2"
    # skewness: more power with the bootstrap of the cycle, and too many rejections when the variance changes
    assert D.value("cycpair:skewed:skew_hp:304:gt:raw") == "7"
    assert float(D.value("cycset:garch:skew_hp:all:reject_two_05:min")) >= 0.10 > 0.07 > float(D.value("fullset:garch:skew_hp:all:reject_two_05:max"))
    assert float(D.value("cycset:fattails:skew_hp:all:reject_two_05:max")) <= 0.05 < float(D.value("fullset:fattails:skew_hp:all:reject_two_05:min"))
    # one outlying quarter: the bootstrap of the cycle rejects less under both hypotheses
    for d in ("outlier_k000", "outlier_k050", "outlier_k100"):
        for st in ("skew_hp", "triples_hp"):
            assert D.cyc.loc[(d, st, 304), "reject_two_05"] < D.full.loc[(d, st, 304), "reject_two_05"]
    # our bootstrap with resampled residuals, a bootstrap for every series: the order of the faster method holds
    r = pd.read_csv(res / "resample_check.csv").set_index(["design", "bootstrap", "stat"])["reject_two_05"]
    for d in ("vol_garch_k000", "vol_break_k000", "fat_tails_k000", "outlier_k000", "kappa_k100"):
        assert r[(d, "resampled", "skew_hp")] > r[(d, "wild", "skew_hp")] + 0.02
    assert r[("outlier_k000", "resampled", "skew_hp")] > 0.5 and r[("kappa_k100", "resampled", "triples_hp")] < r[("kappa_k100", "wild", "triples_hp")]
    assert abs(r[("kappa_k000", "wild", "skew_hp")] - D.full.loc[("kappa_k000", "skew_hp", 304), "reject_two_05"]) < 0.02
    # independent draws with a bootstrap for every sample: resampling does not reject too often with fat tails
    assert r[("t4", "resampled", "skew")] < 0.05 < r[("t4", "wild", "skew")] < 0.07 and abs(r[("normal", "resampled", "skew")] - 0.05) < 0.01
    assert "tail:t4" not in tex and "fails all the same" not in tex and "\\paragraph{The resampled version.}" not in tex
    # the text
    assert "is not run beside it" not in tex and "\\paragraph{The bootstrap of the cycle beside the wild bootstrap.}" in main
    assert "\\paragraph{The bootstrap of the cycle.}" in tex.split("\\appendix")[1]
    assert "what this part adds to the existing tests is small" in main
    # slips found by the cold reader of draft 13: three rates print as 0.07 and are not two standard errors above 0.05;
    # the fit difference is not said to be "not a function of the cycle alone"; the summary gives both sides
    assert D.value("fullsetprint2se:extrasym:raw") == "3" and D.value("fullsetabove2se:extrasym:raw") == "14"
    assert "not a function of the cycle alone" not in tex and "makes artificial cycles and no series to filter" in main
    assert "the bootstrap of the cycle has more power and holds its size with fat tails" in main and "We read this as an effect of resampling" not in tex
    assert float(D.value("resampdiff:max")) <= 0.02 and "rows with $\\kappa = 1$ give power" not in tex
    assert "which does as well under an existing bootstrap of the cycle" in main.split("\\end{abstract}")[0]
    # US output: the triples test rejects on the sample to 2024Q4 with the wild bootstrap alone
    assert float(D.value("uscyc:2024Q4:triples_hp:p_two_sided:3")) > 0.10 > 0.05 > float(D.value("asyus:2024Q4:wild:triples_hp:p_two_sided:3"))
    tab = (ROOT / "paper" / "tables" / "diag_full.tex").read_text(encoding="utf-8")
    assert "Bootstrap of the cycle" in tab and "0.81" in [c.strip() for line in tab.splitlines() if "kappa=1" in line for c in line.rstrip("\\ ").split("&")]


def test_draft14_one_null_names_and_the_existing_bootstrap_on_us_series():
    """Draft 14: the null is stated once and the tables say where it holds; each bootstrap has one name; the bootstrap of the
    cycle is run on the unemployment rate and industrial production; a model's baseline design is not called its calibration."""
    import numpy as np
    import pandas as pd
    from paper.make_paper import Data, FULLSETS, NULLHOLDS, SKEWED, OTHER, design_table
    from qhp import dgp
    D = Data()
    tex = (ROOT / "paper" / "paper.tex").read_text(encoding="utf-8")
    main, app = tex.split("\\appendix")
    # the null holds in ten of the thirteen simulated designs with a symmetric cycle and in the two linear model designs
    assert len(FULLSETS["nullsim"]) == 10 and set(FULLSETS["nullsim"]) | set(FULLSETS["nullfalse"]) == set(FULLSETS["sym13"])
    assert set(NULLHOLDS) - set(FULLSETS["nullsim"]) == {"gi_lin", "gs_free"}
    # the Markov-switching design with equal intercepts is a linear autoregression: the regime does not enter the cycle
    rng = np.random.default_rng(0)
    a = dgp.simulate_ms(200, 0.9, 0.0, np.random.default_rng(3))[2]
    assert abs(pd.Series(a).skew()) < 1.0 and "which leaves a linear autoregression with normal shocks" in app
    assert "These are ten of the thirteen simulated designs with a symmetric cycle" in main
    for name in ("diag_full", "diag_full_extra"):
        tab = (ROOT / "paper" / "tables" / f"{name}.tex").read_text(encoding="utf-8")
        assert "Design & Null" in tab, name
    full = (ROOT / "paper" / "tables" / "diag_full.tex").read_text(encoding="utf-8")
    extra = (ROOT / "paper" / "tables" / "diag_full_extra.tex").read_text(encoding="utf-8")
    yes = lambda t: sum(1 for line in t.splitlines() if line.split("&")[1:2] == [" Yes "])   # noqa: E731
    assert yes(full) == 6 and yes(extra) == 16          # since draft 15 the second table has the two bootstraps in two panels
    # size where the null holds: 114 rates of the wild bootstrap, 8 more than two standard errors above 0.05, 6 of them with fat tails
    assert D.value("fullsetcells:nullsim:raw") == "114" and D.value("fullsetabove2se:nullsim:raw") == "8"
    assert D.value("fullsetabove2se:fattails:raw") == "6" and D.value("fullsetprint2se:nullsim:raw") == "3"
    assert 0.02 <= float(D.value("fullset:nullsim:all:all:reject_two_05:min:3")) and float(D.value("fullset:nullsim:all:all:reject_two_05:max:3")) < 0.08
    for st in ("l1l2", "triples_hp", "skew_hp"):
        assert abs(float(D.value(f"fullsetmean:nullsim:{st}:all:reject_two_05:3")) - 0.05) < 0.005
    # the two tests of the cycle over the same designs: the bootstrap of the cycle is above two standard errors more often
    assert D.value("cycabove2se:nullsim:raw") == "10" and D.value("fullsetabove2se:nullsim:two:raw") == "5"
    assert "we have not found the reason" in main and "are where to look first" not in main
    assert "Our reading, which is not tested" not in tex and "That reading is not tested here" not in tex
    # one name for each bootstrap
    for gone in ("our bootstrap", "with ours", "existing bootstrap beside", "the existing one,", "two versions of our"):
        assert gone not in tex, gone
    assert "Two bootstraps appear below, each under one name." in main
    # the table of the faster method is out of the paper
    assert "tab:diagrobust" not in tex and "giacomini" not in tex and "faster method" not in tex
    # the bootstrap of the cycle on the unemployment rate and industrial production (qhp/usparts.py)
    o = pd.read_csv(ROOT / "results" / "asymtest" / "us_other_cycle_bootstrap.csv").set_index(["series", "start", "end", "variant", "stat"])
    assert len(o) == 24 and (o["B"] == 999).all()
    u = o.loc[("unrate", "1948Q1", "2019Q4", "level_1600")]
    assert max(u.loc["triples_hp", "p_two_sided"], u.loc["skew_hp", "p_two_sided"]) < 0.05           # both reject, as with the wild bootstrap
    assert float(D.value("uso:unrate:1948Q1:2019Q4:wild:triples_hp:p_two_sided:3")) < 0.05
    assert o.loc[("unrate", "1948Q1", "2019Q4", "log_1600", "triples_hp"), "p_two_sided"] > 0.05   # and less clearly in logs
    ip = o.loc[("indpro", "1919Q1", "2019Q4", "level_1600")]
    assert ip.loc["triples_hp", "p_two_sided"] > 0.3 and ip.loc["skew_hp", "p_two_sided"] < 0.05     # the two do not agree on which rejects
    assert "For industrial production the two bootstraps do not agree on which statistic rejects" in main
    us = (ROOT / "paper" / "tables" / "diag_us_all.tex").read_text(encoding="utf-8")
    assert "Bootstrap of the cycle" in us and all(line.count("&") == 12 for line in us.splitlines() if line.startswith(("Real GDP", "Unemployment", "Industrial", "\\quad")))
    assert D.value("usocyc:unrate:1948Q1:2019Q4:level_1600:triples_hp:3") in us
    # the models: baseline designs of our versions, and three designs that are not at the printed parameters
    assert "calibration of the five papers" not in tex and "of the seven papers" not in tex
    st = design_table(D)
    assert sum(x.startswith("Paper, not as printed") for x in st.values()) == 3 and D.value("designstatus:paper:raw") == "8"
    assert {d for d, x in st.items() if x.startswith("Paper, not as printed")} == {"hns_elb", "gi_occ", "gs_elb"}
    assert "no code of the authors was run" in main and main.count("our version of the lower-bound model") >= 3
    # the range of the level over the eleven skewed designs comes first, and the definition of the target is on the first page
    assert D.value("levelsplit:trend:sys:skewed:min:pct") == "2" and D.value("levelsplit:trend:sys:skewed:max:pct") == "56"
    intro = main[main.index("\\section{Introduction}"):main.index("\\paragraph{What is known and what is added.}")]
    assert "The paper is a measurement" in intro and "when the true cycle is the deviation of output from the path that it would follow without shocks" in intro
    # Part 3: the largest ratio of its table is named, and the build does not repeat the training
    assert D.value("seedmean:af_av:sym:vs_hp") == "2.05" and "The largest ratio of the table is of the second kind" in main
    assert "the build of the paper reads their results and does not repeat them" in main
    assert "and a larger or tuned one might find what it did not" in main
    # small points: the discarded fits of the unobserved-components model, and the sampling error of the table by trend
    assert D.value("ucdiscard:n:raw") == "1" and D.value("ucdiscard:fits:raw") == "17,000"
    assert 2.0 < (float(D.value("mt:sgu_g99:i2:trend:HP:rmse")) - float(D.value("mod:sgu_g99:trend:HP:rmse"))) / float(D.value("mtdiff:sgu_g99:se:3")) < 2.5
    # one outlying quarter and a symmetric cycle: at 304 quarters the bootstrap of the cycle rejects less often with both tests;
    # in the shorter samples its skewness test rejects more often than the wild bootstrap, and its triples test less at every length
    for T in (120, 200, 240):
        assert D.cyc.loc[("outlier_k000", "skew_hp", T), "reject_two_05"] > D.full.loc[("outlier_k000", "skew_hp", T), "reject_two_05"] + 0.02
    for T in (120, 200, 240, 304):
        assert D.cyc.loc[("outlier_k000", "triples_hp", T), "reject_two_05"] < D.full.loc[("outlier_k000", "triples_hp", T), "reject_two_05"]
    assert "in them the order is the reverse for the skewness test" in main


def test_draft15_null_in_three_kinds_both_ranges_and_the_cuts():
    """Draft 15: the column Null has three values with one threshold; the headline has both ranges of the level and names
    the design at their top; the last quarter of Part 3 is read as Table 7 has it; the tables cut for length stay out."""
    from paper.make_paper import Data, FULLSETS, NULLHOLDS, NULLCUT, SKEWED, OTHER
    D = Data()
    tex = (ROOT / "paper" / "paper.tex").read_text(encoding="utf-8")
    main, app = tex.split("\\appendix")
    # one threshold: the eleven skewed designs are below -0.25, and of the other six only the lower bound without the bound is beyond it
    sk = pd.Series({d: D.rep.loc[(d, "trend", "HP"), "skew_true"] for d in SKEWED + OTHER})
    assert NULLCUT == 0.25 and len(SKEWED) == 11 and sk[list(SKEWED)].max() == sk["hns_elb"] < -NULLCUT
    assert sk[list(OTHER)].idxmin() == "gi_occ" and sk[list(OTHER)].idxmax() == "hns_free" and sk["hns_free"] > NULLCUT
    assert sk[[d for d in OTHER if d != "hns_free"]].abs().max() < 0.06
    # the second kind: the null is false and the true cycle is symmetric or close to it
    assert set(FULLSETS["nullsym"]) == set(FULLSETS["nullfalse"]) | {"af_base", "gi_occ"} and not set(FULLSETS["nullsym"]) & set(NULLHOLDS)
    kind = lambda t, k: sum(1 for line in t.splitlines() if line.split("&")[1:2] == [f" {k} "])   # noqa: E731
    full = (ROOT / "paper" / "tables" / "diag_full.tex").read_text(encoding="utf-8")
    extra = (ROOT / "paper" / "tables" / "diag_full_extra.tex").read_text(encoding="utf-8")
    assert (kind(full, "Yes"), kind(full, "No, sym."), kind(full, "No, skew.")) == (6, 2, 14)
    assert (kind(extra, "Yes"), kind(extra, "No, sym."), kind(extra, "No, skew.")) == (16, 6, 8)
    assert "HP cycle" in full and "Mean minus median" not in full and "B. Bootstrap of the cycle" in extra
    # where the null is false by little the filtered cycle has almost no skewness, and one outlying quarter gives it a large one
    hp = lambda d: D.full.loc[(d, "skew_hp", 304), "mean_stat"]   # noqa: E731
    assert max(abs(hp(d)) for d in ("ms_k000", "skew_k000", "gi_occ")) < 0.02 and hp("outlier_k000") < -0.7 and hp("af_base") < -0.35
    assert "so the rates are power, and there is none" in main and "does not set the tests off" not in tex
    # the headline: both ranges, and the design at the top of each
    s1 = {d: D.levelsplit(d)["sys"] for d in SKEWED}
    nine = [d for d in SKEWED if d not in ("hns_elb", "kn_pluck")]
    s2 = {d: D.levelsplit(d, "gap")["sys"] for d in nine}
    assert sorted(s1, key=s1.get)[-2:] == ["sgu_g99", "dns_pi2"] and sorted(s2, key=s2.get)[-2:] == ["sgu_g99", "dns_pi2"]
    assert (D.value("levelsplit:trend:sys:skewed:min:pct"), D.value("levelsplit:trend:sys:skewed:max:pct")) == ("2", "56")
    assert (D.value("levelsplit:gap:sys:skewed2:min:pct"), D.value("levelsplit:gap:sys:skewed2:max:pct")) == ("1", "81")
    nohyst = {d: v for d, v in s2.items() if d not in ("gs_elb", "gs_high")}
    assert min(nohyst, key=nohyst.get) == "af_av" and D.value("levelsplit:gap:sys:skewed2_nohyst:min:pct") == f"{100 * nohyst['af_av']:.0f}"
    intro = main[main.index("\\section{Introduction}"):main.index("\\paragraph{What is known and what is added.}")]
    concl = main[main.index("\\section{Conclusion}"):]
    for part in (intro, concl):
        assert "levelsplit:trend:sys:skewed_nohyst:max:pct" in part and "levelsplit:gap:sys:skewed2_nohyst:max:pct" in part
    assert "The top of both ranges is two designs, the plucking model at 2 percent inflation and the baseline wage-floor model" in intro
    # the lower bound: what the counterexample rests on, and the abstract says whose model it is
    abstract = main[main.index("\\begin{abstract}"):main.index("\\end{abstract}")]
    assert "fails in our version of the lower-bound model" in abstract and "One is the coefficient on inflation of 2" in main
    # the two bootstraps differ in two details of procedure that the text names
    assert "a largest order of the autoregression of 24 at 304 quarters" in main and int(10 * np.log10(304)) == 24
    assert "not only a lack of power" not in tex and "We have no tested explanation of these differences" in main
    # Part 3 at the last quarter: the network is below the linear filter in 12 designs and above in 5, where the interior has 8 and 7
    assert (D.value("trcount:net:end:out:lin:raw"), D.value("trcount:net:end:out:lin:gt:raw")) == ("12", "5")
    assert (D.value("trcount:net:interior:out:lin:raw"), D.value("trcount:net:interior:out:lin:gt:raw")) == ("8", "7")
    assert "The last quarter gives the same picture" not in tex and "the network does better against the linear filter than in the interior" in main
    assert float(D.value("lrn:hns_elb:out:vs_hp")) > 1.3 and "so the failure there is one of level only" in main
    # what was cut for length stays out, and the resampled version is one footnote and one appendix paragraph
    for gone in ("tab:g7", "tab:simother", "tab:diagcycle", "app:trends", "tables/countries", "tables/sim_other", "tables/diag_cycle_lengths"):
        assert gone not in tex, gone
    assert main.count("resampled version") == 1 and "resampled version" not in app
    assert "B. " not in (ROOT / "paper" / "tables" / "realtime_trend.tex").read_text(encoding="utf-8")


def test_draft16_last_pass_on_the_cold_read_of_draft15():
    """Draft 16: the median first and the hysteresis designs beside the ranges; counts over the baseline designs beside the
    main ones; the filter on the true cycle of the wage-rigidity model without a trend; Table 5 with three lengths for the
    three statistics; what was cut for length."""
    from paper.make_paper import Data, SKEWED, OWN7
    from qhp import fullboot as F
    D = Data()
    tex = (ROOT / "paper" / "paper.tex").read_text(encoding="utf-8")
    main, app = tex.split("\\appendix")
    # the headline over the nine skewed designs with a stationary cycle, and the two hysteresis designs beside it
    nine = [d for d in SKEWED if not d.startswith("gs_")]
    s1 = sorted(D.levelsplit(d)["sys"] for d in nine)
    assert len(nine) == 9 and D.value("levelsplit:trend:sys:skewed_nohyst:median:pct") == f"{100 * s1[4]:.0f}" == "28"
    assert (D.value("levelsplit:trend:sys:skewed_nohyst:min:pct"), D.value("levelsplit:trend:sys:skewed_nohyst:max:pct")) == ("2", "56")
    seven = [d for d in nine if d not in ("hns_elb", "kn_pluck")]
    s2 = sorted(D.levelsplit(d, "gap")["sys"] for d in seven)
    assert D.value("levelsplit:gap:sys:skewed2_nohyst:median:pct") == f"{100 * s2[3]:.0f}" == "54"
    assert (D.value("levelsplit:gap:sys:skewed2_nohyst:min:pct"), D.value("levelsplit:gap:sys:skewed2_nohyst:max:pct")) == ("27", "81")
    assert max(D.levelsplit(d)["sys"] for d in ("gs_elb", "gs_high")) < 0.12 and "the median is the better summary" in main
    # counts over the seven baseline designs beside the counts over all designs
    assert D.value("levelshare:own:abovehalf:raw") == str(sum(D.rep.loc[(d, "trend", "HP"), "level_share"] > 0.5 for d in OWN7)) == "2"
    x = D.full.xs(304, level="T")["reject_two_05"].unstack("stat").loc[list(D.skewedpaper())].round(2)
    assert len(x) == 5 and D.value("fullsetcount:skewedpaper:l1l2:triples_hp:304:raw") == str(int((x["l1l2"] < x["triples_hp"]).sum()))
    assert D.value("fullsetcount:skewedpaper:triples_hp:skew_hp:304:raw") == str(int((x["triples_hp"] < x["skew_hp"]).sum()))
    assert "The counts of the introduction and of the conclusion are over the baseline designs" in main
    # the wage-rigidity model with the paper's shocks: the filter keeps a skewed part of a cycle that is symmetric as a whole
    nt = pd.read_csv(ROOT / "results" / "asymtest" / "cycle_without_trend.csv").set_index("design")
    a = nt.loc["af_base"]
    assert abs(a["skew_true"]) < 0.05 and a["skew_hp_cycle"] < -0.35 and abs(a["skew_hp_cycle"] - a["skew_hp_series"]) < 0.05
    assert abs(a["skew_slow"]) < 0.1 and 0.15 < a["var_share_hp"] < 0.3 and a["n"] == D.full.loc[("af_base", "l1l2", 304), "n"]
    assert abs(a["skew_hp_series"] - D.full.loc[("af_base", "skew_hp", 304), "mean_stat"]) < 1e-3      # the same series as Table 5
    assert "not something that we have looked into" not in tex and "from the true cycle alone, without a trend" in main
    # the second kind of design, and the outlying quarter in the true cycle
    assert "false by an amount that we have not measured" in main and -0.25 < D.full.loc[("outlier_k000", "l1l2", 304), "true_skew"] < -0.15
    # Table 5 has the three statistics at three lengths, and the table by length is out
    tab = (ROOT / "paper" / "tables" / "diag_full.tex").read_text(encoding="utf-8")
    row = [c.strip() for line in tab.splitlines() if line.startswith("Plucking, inflation 2") for c in line.rstrip("\\ ").split("&")]
    assert len(row) == 17 and row[9:12] == [f"{D.full.loc[('dns_pi2', 'triples_hp', T), 'reject_two_05']:.2f}" for T in (120, 200, 304)]
    assert "tab:diagfulllengths" not in tex and "tables/diag_full_lengths" not in tex
    # the mean error is removed series by series in the interior and across series at the last quarter
    assert "In the interior of the sample the mean error is removed series by series" in main
    # what was cut: the appendix of derivations, the paragraph on the resampled version
    assert "app:derivations" not in tex and "\\section{Derivations}" not in tex and "\\paragraph{Implementation.}" in app
    assert [t for t in re.findall(r"\\subsection\{([^}]*)\}", main) if "US output" in t] == ["US output with an absolute fit", "The trained filter on US output"]
    # the qualifier on the triples test is in the abstract and in the conclusion
    abstract = main[main.index("\\begin{abstract}"):main.index("\\end{abstract}")]
    assert "preferred to skewness only for what one outlying quarter does" in abstract
    assert "The case for it over the skewness test is thin, since it rests on what one outlying quarter does in two designs" in main[main.index("\\section{Conclusion}"):]
    assert "pages   = {103766}" in (ROOT / "paper" / "references.bib").read_text(encoding="utf-8")
    # the wild bootstrap: roots are shrunk in few series, on the series of the runs behind the two tables of rejection rates
    sh = pd.read_csv(ROOT / "results" / "asymtest" / "wild_shrink.csv")
    assert set(sh["design"]) == set(F.DESIGNS) and len(sh) == 4 * len(F.DESIGNS) - 2          # one design has 200 quarters
    n304 = sh[sh["T"] == 304].set_index("design")["n"]
    assert all(n304[d] == D.full.loc[(d, "l1l2", 304), "n"] for d in n304.index)
    assert sh["shrunk"].max() < 0.01 and D.value("shrink:all:any:shrunk:max:3") == f"{sh['shrunk'].max():.3f}"
    assert D.value("shrink:all:any:shrunk:positive:raw") == str(int((sh.groupby("design")["shrunk"].max() > 0).sum())) == "6"
    assert sh["root_q90"].max() < 0.99 and sh["order_12"].max() < 0.2 and "The last of these is rare" in main
    # slips from the cold reading of draft 16: one symbol for one object, and the boosted filter below one in simulated designs only
    for name in ("sim_designs.tex", "sim_other.tex", "morefilters.tex"):
        t = (ROOT / "paper" / "tables" / name).read_text(encoding="utf-8")
        assert "\\rho" not in t and "\\phi" not in t
    assert "1600$" not in tex and "at 1600," not in tex
    mf = pd.read_csv(ROOT / "results" / "morefilters" / "summary.csv")
    low = mf[(mf["filter"] == "bHP") & (mf["target"] == "trend") & (mf["rel_rmse"] < 1)]["design"]
    assert len(low) and all(d.startswith("ms_") for d in low) and "The second is below one only in simulated designs with Markov switching" in main
