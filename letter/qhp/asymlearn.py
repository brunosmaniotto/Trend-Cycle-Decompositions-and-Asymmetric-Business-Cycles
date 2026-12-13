"""How close do simple statistics come to a sufficient statistic for asymmetry? A trained classifier as
the benchmark.

For two given models the likelihood ratio is the sufficient statistic for telling them apart, and a
classifier trained on simulated series estimates a monotone function of it for the mix of models it was
trained on. Here a classifier is trained to tell series with a symmetric cycle from series with an
asymmetric one, on the simulated process of qhp/dgp.py and on the seven published models, and is compared
with the bootstrap tests of qhp/asymtest.py on the same tracked test series.

Label: a design is asymmetric if the skewness of its true cycle is at least 0.25 in absolute value (for
the simulated process, kappa of 0.25 or more).

Inputs (66 numbers per series, none of which uses the level or the scale of the series): the ten
statistics of qhp/asymtest.py; 19 quantiles, 8 autocorrelations, 8 third-order cross moments and the
kurtosis of the standardised Hodrick-Prescott cycle; 19 quantiles and the kurtosis of the standardised
quarterly change.

Training series: 6,000 from the simulated process (kappa zero in half, otherwise uniform on 0.25 to 1;
persistence uniform on 0.5 to 0.97; the four trend processes at random) and 800 from each published model
(those of qhp/learned.py, with seeds the tracked runs do not use). Mixes: all, and each family left out
(the seven models, and the simulated process).

Test series: the tracked series of qhp/asymtest.py at full length. The classifier rejects symmetry when
its probability of asymmetry is above a threshold, set so that 5 percent of held-out symmetric training
series are rejected. Whether that size carries over to a symmetric model it has not seen is the question.

    python -m qhp.asymlearn [workers]        (from letter/; OMP_NUM_THREADS=1; about 35 minutes)

Writes results/asymtest/learn_features.csv.gz, learn_raw.csv.gz and learn_summary.csv.

    python -m qhp.asymlearn [workers] calibrate    the classifier's probability as a statistic with the
                                                   bootstrap null (learn_boot_features.csv.gz,
                                                   learn_calibrated.csv; about 15 minutes)
    python -m qhp.asymlearn [workers] groups       classifiers on subsets of the inputs (learn_groups.csv;
                                                   needs summary.csv of qhp/asymtest.py; about 2 minutes)
"""
from __future__ import annotations

import sys
import time
import warnings
from dataclasses import replace
from multiprocessing import Pool

import numpy as np
import pandas as pd
from scipy.stats import kurtosis

from . import asymtest as A
from . import learned as L
from . import modelsection as M
from . import simsection as S
from .dgp import Calibration, simulate
from .filters import hp_filter

OUT = A.OUT
QS = np.linspace(0.05, 0.95, 19)
SYMMETRIC_PUBLISHED = ("af_base", "gi_occ", "gi_lin", "gs_free", "kn_clark")          # |skewness of the true cycle| below 0.25
FAMILIES = L.FAMILIES + ("sim",)
N_SIM_TRAIN, N_PUB_TRAIN = 6000, 800
SEED = 20261218


def features(y):
    """Inputs of the classifier for one series."""
    s = A.statistics(y)
    c = hp_filter(y, 1600.0)[1]
    c = (c - c.mean()) / c.std()
    d = np.diff(y)
    d = (d - d.mean()) / d.std()
    f = [s[k] for k in A.STATS]
    f += list(np.quantile(c, QS)) + [np.corrcoef(c[k:], c[:-k])[0, 1] for k in range(1, 9)]
    f += [np.mean(c[k:] ** 2 * c[:-k]) for k in range(1, 5)] + [np.mean(c[k:] * c[:-k] ** 2) for k in range(1, 5)]
    f += [kurtosis(c)] + list(np.quantile(d, QS)) + [kurtosis(d)]
    return np.array(f, dtype=np.float32)


def _train_sim(i):
    warnings.filterwarnings("ignore")
    rng = np.random.default_rng([SEED, 0, i])
    kappa = 0.0 if rng.random() < 0.5 else float(rng.uniform(0.25, 1.0))
    rho = float(rng.uniform(0.5, 0.97))
    trend = ("i2", "rw", "breaks", "linear")[rng.integers(4)]
    base = Calibration()
    cal = replace(base, rho=rho, sigma_eps=base.sd_z * np.sqrt(1.0 - rho ** 2))
    y, _, _ = simulate(304, kappa, trend, rng, cal)
    return "sim", f"sim_{trend}", int(kappa > 0), features(y)


def _train_pub(args):
    warnings.filterwarnings("ignore")
    did, y, _, _ = L.train_draw(*args)
    return args[0], did, int(did not in SYMMETRIC_PUBLISHED), features(y)


def _test(args):
    warnings.filterwarnings("ignore")
    kind, design, rep = args
    y, _ = A._series(kind, design, rep)
    return design["id"], rep, features(y)


def family_of(did):
    return did.split("_")[0] if did.split("_")[0] in L.FAMILIES else "sim"


def simulate_all(workers=4):
    L._init()
    with Pool(workers, initializer=L._init) as pool:
        train = pool.map(_train_sim, range(N_SIM_TRAIN), chunksize=50)
        for f in L.FAMILIES:
            train += pool.map(_train_pub, [(f, i) for i in range(N_PUB_TRAIN)], chunksize=10)
        raw = {d["id"]: pd.read_csv(OUT / f"raw_{d['id']}.csv.gz") for _, d in A.all_designs()}
        jobs = [(kind, d, r) for kind, d in A.all_designs() if d.get("T", 304) == 304 for r in range(raw[d["id"]]["rep"].nunique())]
        test = pool.map(_test, jobs, chunksize=5)
    return train, test


def main(workers=4):
    from sklearn.ensemble import HistGradientBoostingClassifier
    warnings.filterwarnings("ignore")
    t0 = time.time()
    train, test = simulate_all(workers)
    print("simulated", round(time.time() - t0), "s", flush=True)
    fam = np.array([t[0] for t in train])
    lab = np.array([t[2] for t in train])
    X = np.vstack([t[3] for t in train])
    Xt = np.vstack([t[2] for t in test])
    tid = [t[0] for t in test]
    cols = [f"f{i}" for i in range(X.shape[1])]
    pd.concat([pd.DataFrame(X, columns=cols).assign(set="train", family=fam, design=[t[1] for t in train], label=lab),
               pd.DataFrame(Xt, columns=cols).assign(set="test", design=tid, rep=[t[1] for t in test])]
              ).to_csv(OUT / "learn_features.csv.gz", index=False, float_format="%.5f")
    rng = np.random.default_rng(SEED)
    hold = rng.random(len(lab)) < 0.2                      # held-out training series, for the threshold
    rows = []
    for left in (None,) + FAMILIES:
        use = np.ones(len(lab), bool) if left is None else fam != left
        clf = HistGradientBoostingClassifier(max_iter=300, learning_rate=0.05, random_state=0).fit(X[use & ~hold], lab[use & ~hold])
        p_hold = clf.predict_proba(X[use & hold])[:, 1]
        thr = np.quantile(p_hold[lab[use & hold] == 0], 0.95)
        acc = ((p_hold > 0.5) == lab[use & hold]).mean()
        p = clf.predict_proba(Xt)[:, 1]
        print("left out", left, "threshold", round(float(thr), 3), "held-out accuracy", round(float(acc), 3), flush=True)
        for d, r, v in zip(tid, [t[1] for t in test], p):
            if left is None or family_of(d) == left:
                rows.append(dict(design=d, rep=r, mix="all" if left is None else "family left out", p=v, reject=float(v > thr)))
    raw = pd.DataFrame(rows)
    raw.to_csv(OUT / "learn_raw.csv.gz", index=False, float_format="%.5f")
    s = raw.groupby(["design", "mix"], sort=False).agg(n=("reject", "size"), reject=("reject", "mean"), mean_p=("p", "mean")).reset_index()
    s.to_csv(OUT / "learn_summary.csv", index=False, float_format="%.4f")
    return s


def _boot(args):
    warnings.filterwarnings("ignore")
    kind, design, rep = args
    y, _ = A._series(kind, design, rep)
    return design["id"], rep, features(A.sieve_null(y, np.random.default_rng([SEED, 3, rep])))


def calibrate(workers=4):
    """The classifier's probability as a test statistic with the bootstrap null of qhp/asymtest.py: for each
    test series one series with symmetry imposed is drawn, and the critical value of a design is the 95th
    percentile of the classifier's probability over those series. Writes learn_boot_features.csv.gz and
    learn_calibrated.csv (rejection rates with the fixed threshold and with the bootstrap critical value)."""
    import re
    from sklearn.ensemble import HistGradientBoostingClassifier
    warnings.filterwarnings("ignore")
    f = pd.read_csv(OUT / "learn_features.csv.gz")
    cols = [c for c in f.columns if re.fullmatch(r"f\d+", c)]
    tr, te = f[f["set"] == "train"], f[f["set"] == "test"]
    X, lab, fam = tr[cols].to_numpy(), tr["label"].to_numpy().astype(int), tr["family"].to_numpy()
    by_id = {d["id"]: (kind, d) for kind, d in A.all_designs()}
    L._init()
    with Pool(workers, initializer=L._init) as pool:
        boot = pool.map(_boot, [by_id[d] + (int(r),) for d, r in zip(te["design"], te["rep"])], chunksize=5)
    Xb = np.vstack([b[2] for b in boot])
    pd.DataFrame(Xb, columns=cols).assign(design=[b[0] for b in boot], rep=[b[1] for b in boot]).to_csv(
        OUT / "learn_boot_features.csv.gz", index=False, float_format="%.5f")
    Xt, tid = te[cols].to_numpy(), te["design"].to_numpy()
    hold = np.random.default_rng(SEED).random(len(lab)) < 0.2
    rows = []
    for left in (None,) + FAMILIES:
        use = np.ones(len(lab), bool) if left is None else fam != left
        clf = HistGradientBoostingClassifier(max_iter=300, learning_rate=0.05, random_state=0).fit(X[use & ~hold], lab[use & ~hold])
        thr = np.quantile(clf.predict_proba(X[use & hold])[:, 1][lab[use & hold] == 0], 0.95)
        p, pb = clf.predict_proba(Xt)[:, 1], clf.predict_proba(Xb)[:, 1]
        for d in np.unique(tid):
            if left is None or family_of(d) == left:
                m = tid == d
                rows.append(dict(design=d, mix="all" if left is None else "family left out", n=int(m.sum()),
                                 reject_fixed=float((p[m] > thr).mean()), reject_bootstrap=float((p[m] > np.quantile(pb[m], 0.95)).mean()),
                                 false_alarm_of_fixed_on_bootstrap=float((pb[m] > thr).mean())))
    s = pd.DataFrame(rows)
    s.to_csv(OUT / "learn_calibrated.csv", index=False, float_format="%.4f")
    return s


NAMES = list(A.STATS) + [f"cq{i}" for i in range(19)] + [f"acf{i}" for i in range(1, 9)] + \
    [f"m21_{i}" for i in range(1, 5)] + [f"m12_{i}" for i in range(1, 5)] + ["kurt_c"] + \
    [f"dq{i}" for i in range(19)] + ["kurt_d"]
GROUPS = {"skewness only": ["skew_hp"], "ten statistics": list(A.STATS),
          "cycle quantiles": [n for n in NAMES if n.startswith("cq")] + ["kurt_c"],
          "third moments": ["skew_hp"] + [n for n in NAMES if n.startswith("m")],
          "cycle shape+dynamics": [n for n in NAMES if n.startswith(("cq", "acf", "m"))] + ["kurt_c", "skew_hp", "triples_hp"],
          "changes only": [n for n in NAMES if n.startswith("dq")] + ["kurt_d", "skew_d1"],
          "all": NAMES}


def groups():
    """Which inputs carry the classifier's power: the classifier trained on all models with subsets of the
    inputs, fixed threshold, beside the bootstrap test on skewness. Writes learn_groups.csv."""
    import re
    from sklearn.ensemble import HistGradientBoostingClassifier
    warnings.filterwarnings("ignore")
    f = pd.read_csv(OUT / "learn_features.csv.gz")
    cols = [c for c in f.columns if re.fullmatch(r"f\d+", c)]
    assert len(cols) == len(NAMES)
    tr, te = f[f["set"] == "train"], f[f["set"] == "test"]
    X, lab, Xt = tr[cols].to_numpy(), tr["label"].to_numpy().astype(int), te[cols].to_numpy()
    hold = np.random.default_rng(SEED).random(len(lab)) < 0.2
    s = pd.read_csv(A.OUT / "summary.csv")
    full = s[(s["T"] == s.groupby("design")["T"].transform("max")) & (s["stat"] == "skew_hp")].set_index("design")
    res = {}
    for g, use in GROUPS.items():
        idx = [NAMES.index(n) for n in use]
        clf = HistGradientBoostingClassifier(max_iter=300, learning_rate=0.05, random_state=0).fit(X[~hold][:, idx], lab[~hold])
        thr = np.quantile(clf.predict_proba(X[hold][:, idx])[:, 1][lab[hold] == 0], 0.95)
        res[g] = pd.Series((clf.predict_proba(Xt[:, idx])[:, 1] > thr).astype(float)).groupby(te["design"].to_numpy()).mean()
    R = pd.DataFrame(res)
    R["boot skew"], R["true skew"] = full["reject"], full["true_skew"]
    R.to_csv(OUT / "learn_groups.csv", float_format="%.4f")
    return R


if __name__ == "__main__":
    if len(sys.argv) > 2 and sys.argv[2] == "groups":
        R = groups()
        print(R.sort_values("true skew").round(2).to_string())
        sys.exit()
    if len(sys.argv) > 2 and sys.argv[2] == "calibrate":
        s = calibrate(int(sys.argv[1]))
        print(s.pivot(index="design", columns="mix", values=["reject_fixed", "reject_bootstrap"]).round(2).to_string())
        sys.exit()
    s = main(int(sys.argv[1]) if len(sys.argv) > 1 else 4)
    print(s.pivot(index="design", columns="mix", values="reject").round(2).to_string())
