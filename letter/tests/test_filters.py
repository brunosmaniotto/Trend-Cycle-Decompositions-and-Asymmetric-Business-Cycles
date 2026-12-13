"""Verification of the rebuilt filters. Run from letter/: python -m pytest tests -q"""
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
from qhp.filters import (hp_filter, match_roughness, ols_line, qhp_filter,  # noqa: E402
                         roughness, trend_filter)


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
    assert len(ds) == 15 and sum(d["model"] == "dnwr" for d in ds.values()) == 3 and sum(d["model"] == "dns" for d in ds.values()) == 3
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
