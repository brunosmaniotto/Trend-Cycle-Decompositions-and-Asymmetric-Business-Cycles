"""Exploratory: does a filter learned from simulated economies carry over to a model it has
not seen?

Four families of economies, each with parameters drawn at random:
  A  reduced form of the simulated section: AR(1) driver cut above zero by a factor kappa
  B  New Keynesian model with and without the zero lower bound (qhp/nk.py)
  C  wage floor (qhp/dnwr.py)
  D  plucking, search and matching with a wage floor (qhp/plucking.py)
Every series gets an I(2) trend with roughness drawn log-uniformly on [0.02, 0.09].

The learned filter is the one of scratch/learned_filter.py: a neural net maps the 81-quarter
window around a quarter (straight line removed, divided by the sd of the series' HP cycle),
plus the skewness and first autocorrelation of the HP cycle, to the deviation of output from
its trend in that quarter.

For each family the net is trained on the other three and tested on the fixed designs of
that family ("left out"). A net trained on all four is the in-family reference ("all").
Compared with HP and the quantile HP at the quantile chosen by the likelihood rule.
All errors on interior quarters (40 dropped at each end, the window of the net).

Run from letter/ with PYTHONPATH=. : python scratch/learned_cross_model.py [train per family] [test per design]"""
import sys, time, warnings
from dataclasses import replace
from functools import lru_cache
from multiprocessing import Pool
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import skew
from sklearn.neural_network import MLPRegressor
from sklearn.preprocessing import StandardScaler
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from qhp import dnwr, modelsection as M, nk, plucking, simsection as S
from qhp.dgp import Calibration, simulate
from qhp.diagnostics import ald_criterion
from qhp.filters import hp_filter, match_roughness
warnings.filterwarnings("ignore")

K, T = 40, 304
J = np.arange(-K, K + 1)
Z = np.column_stack([np.ones(2 * K + 1), J])
PROJ = np.eye(2 * K + 1) - Z @ np.linalg.pinv(Z)
TAUS = (0.5, 0.65, 0.8, 0.9, 0.95)
NK_MENU = [(0.8, 0.35), (0.8, 0.45), (0.8, 0.5), (0.8, 0.55), (0.85, 0.25), (0.85, 0.3), (0.85, 0.35)]
DNWR_MENU = [0.4, 0.5, 0.7, 1.0, 1.4, 2.0, 2.5]            # delta / sigma_eps
PLUCK_MENU = [(1.02, 0.015), (1.025, 0.015), (1.03, 0.015), (1.04, 0.015), (1.02, 0.012), (1.03, 0.012), (1.03, 0.017), (1.04, 0.017)]
TESTS = {"A": ["kappa_k000", "kappa_k050", "kappa_k100"], "B": ["nk_base", "zlb_base", "zlb_severe"],
         "C": ["dnwr_d20", "dnwr_d10", "dnwr_d05"], "D": ["pluck_pi2", "pluck_pi3", "pluck_pi4"]}


def features(y):
    c = hp_filter(y, 1600.0)[1]
    s = c.std()
    W = np.lib.stride_tricks.sliding_window_view(y, 2 * K + 1) @ PROJ.T / s
    g = np.array([skew(c), np.corrcoef(c[1:], c[:-1])[0, 1]])
    return np.hstack([W, np.tile(g, (W.shape[0], 1))]).astype(np.float32), s


@lru_cache(maxsize=None)
def nk_sol(rho, sig, zlb):
    p = nk.NKParams(rho=rho, sigma_eps=sig, n_grid=201)
    return p, nk.solve(p, zlb=zlb)


@lru_cache(maxsize=None)
def dnwr_sol(ratio):
    p = dnwr.DNWRParams(delta=ratio, sigma_eps=1.0)
    return p, dnwr.solve(p)


@lru_cache(maxsize=None)
def pluck_sol(infl, sd):
    p = plucking.PluckParams(infl=infl ** (1 / 12), sd_a=sd)
    return p, plucking.solve(p)


def draw(args):
    """One training series: (features, target / scale)."""
    fam, i = args
    rng = np.random.default_rng([888, "ABCD".index(fam), i])
    cal = replace(Calibration(), sigma_zeta=float(np.exp(rng.uniform(np.log(0.02), np.log(0.09)))))
    if fam == "A":
        rho, sdz = rng.uniform(0.5, 0.97), rng.uniform(1.2, 3.5)
        cal = replace(cal, rho=rho, sigma_eps=sdz * np.sqrt(1 - rho ** 2))
        y, tr, c = simulate(T, rng.uniform(0, 1), "i2", rng, cal)
    elif fam == "B":
        rho, sig = NK_MENU[rng.integers(len(NK_MENU))]
        p, sol = nk_sol(rho, sig, bool(rng.integers(2)))
        o = nk.simulate_nk(T, rng, sol, p, cal=cal)
        y, c = o["y"], o["gap"]
    elif fam == "C":
        p, sol = dnwr_sol(DNWR_MENU[rng.integers(len(DNWR_MENU))])
        o = dnwr.simulate_dnwr(T, rng, sol, p, cal=cal)
        k = rng.uniform(0.5, 1.5)                      # the model is homogeneous: scale the gap
        y, c = o["trend"] + k * o["gap"], k * o["gap"]
    else:
        p, sol = pluck_sol(*PLUCK_MENU[rng.integers(len(PLUCK_MENU))])
        o = plucking.simulate_pluck(T, rng, sol, p, cal=cal)
        y, c = o["y"], o["natural"] + o["gap"]
    X, s = features(y)
    return X, (c[K:T - K] / s).astype(np.float32)


def test_one(args):
    did, rep = args
    if did.startswith("kappa"):
        d = {x["id"]: x for x in S.designs()}[did]
        y, tr, c = S.draw(d, rep)
    else:
        o = M.draw({x["id"]: x for x in M.designs()}[did], rep)
        y, c = o["y"], o["natural"] + o["gap"]
    X, s = features(y)
    sl = slice(K, T - K)
    hp = hp_filter(y, 1600.0)[1]
    q = {t: match_roughness(y, t)[2] for t in TAUS}
    rule = q[max(TAUS, key=lambda t: ald_criterion(q[t], t))]
    return did, rep, X, s, c[sl], hp[sl], rule[sl]


def fit(X, Y):
    sc = StandardScaler().fit(X)
    net = MLPRegressor(hidden_layer_sizes=(256, 128), batch_size=512, max_iter=12, early_stopping=False,
                       random_state=0, learning_rate_init=1e-3).fit(sc.transform(X), Y)
    return lambda Zt: net.predict(sc.transform(Zt))


if __name__ == "__main__":
    n_train = int(sys.argv[1]) if len(sys.argv) > 1 else 1200
    n_test = int(sys.argv[2]) if len(sys.argv) > 2 else 100
    t0 = time.time()
    with Pool(4, initializer=S._single_thread) as pool:
        train = {f: pool.map(draw, [(f, i) for i in range(n_train)], chunksize=25) for f in "ABCD"}
        tests = pool.map(test_one, [(d, r) for f in "ABCD" for d in TESTS[f] for r in range(n_test)], chunksize=5)
    print("simulated", round(time.time() - t0), "s", flush=True)
    stack = lambda fams: (np.vstack([x for f in fams for x, _ in train[f]]), np.concatenate([t for f in fams for _, t in train[f]]))
    nets = {}
    for f in "ABCD":
        t0 = time.time()
        nets[f] = fit(*stack([g for g in "ABCD" if g != f]))
        print("trained without", f, round(time.time() - t0), "s", flush=True)
    t0 = time.time(); nets["all"] = fit(*stack("ABCD")); print("trained on all", round(time.time() - t0), "s", flush=True)
    fam_of = {d: f for f in TESTS for d in TESTS[f]}
    rows = []
    rm = lambda e: float(np.sqrt(np.mean(e ** 2)))
    for did, rep, X, s, c, hp, rule in tests:
        out, inn = nets[fam_of[did]](X) * s, nets["all"](X) * s
        rows.append(dict(design=did, rep=rep, HP=rm(hp - c), rule=rm(rule - c), left_out=rm(out - c), all=rm(inn - c),
                         HP_level=float((hp - c).mean()), rule_level=float((rule - c).mean()),
                         left_out_level=float((out - c).mean()), all_level=float((inn - c).mean()),
                         left_out_corr=float(np.corrcoef(out, c)[0, 1]), HP_corr=float(np.corrcoef(hp, c)[0, 1]), sd_true=float(c.std())))
    df = pd.DataFrame(rows)
    df.to_csv(Path(__file__).resolve().parent / "learned_cross_model.csv", index=False, float_format="%.4f")
    pd.set_option("display.width", 220)
    print(df.groupby("design", sort=False).mean().drop(columns="rep").round(3).to_string())
