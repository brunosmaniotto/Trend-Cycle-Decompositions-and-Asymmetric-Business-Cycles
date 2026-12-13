"""End-of-sample behaviour of the estimates on U.S. real GDP: quasi-real-time revisions.

For every quarter from 1978Q4 to 2019Q4 the estimates of modelrepairs.py and the four filters are
computed on the sample that ends in that quarter (final-vintage data, so this is the part of the
revision that comes from the filter and not from data revisions), and the value at the last observation
is kept. It is compared with the estimate for the same quarter on the sample to 2019Q4. Smoothing
parameters are matched again in every window and the two rules choose their quantile again in every
window. Baxter-King has no value in the last 12 quarters and is left out.

Statistics are over end dates up to 2016Q4, so that the final estimate is at least 12 quarters from the
end of its own sample, as in the simulations.

Run from letter/:  python -m qhp.usrealtime [workers]
Writes results/us/us_realtime.csv (statistics by estimate), us_realtime_rules.csv (the quantiles the two
rules choose across end dates) and us_realtime_gaps.csv (real-time and final series and the choices).
"""
from __future__ import annotations

import sys
import warnings
from multiprocessing import Pool

import numpy as np
import pandas as pd

from .modelrepairs import estimates
from .simsection import K, apply_filters
from .us import HERE, load

OUT = HERE / "results" / "us"
FIRST, END = 120, "2019-12-31"
RULES = ("tau_fit_upper", "tau_mode_upper")
KEEP = ("HP", "Hamilton", "UC", "qHP50", "Huber", "sq-abs", "elastic net", "abs-abs", "abs-abs 300", "eHP65", "qHP65", "qHP80",
        "qHP90", "HP+shift80", "likelihood rule, upper", "mode rule, upper")
_Y = None


def _init(y):
    global _Y
    _Y = y
    warnings.filterwarnings("ignore")


def _all(y):
    est, info, _ = estimates(y)
    four, _ = apply_filters(y)
    est = {**{k: four[k] for k in ("Hamilton", "UC")}, **est}
    return {k: est[k] for k in KEEP}, {k: info[k] for k in RULES}


def _window(end):
    est, info = _all(_Y[:end])
    return end, {k: v[-1] for k, v in est.items()}, info


def run(workers=4):
    d = load().loc[:END]
    y = d["y"].to_numpy()
    _init(y)
    final, final_info = _all(y)
    ends = list(range(FIRST, y.size + 1))
    with Pool(workers, initializer=_init, initargs=(y,)) as pool:
        res = sorted(pool.imap_unordered(_window, ends, chunksize=4))
    idx = d.index[[e - 1 for e, _, _ in res]]
    rt = pd.DataFrame([r for _, r, _ in res], index=idx)
    ch = pd.DataFrame([i for _, _, i in res], index=idx)
    fin = pd.DataFrame(final, index=d.index).loc[idx]
    return d, rt, fin, ch, final_info


def summarise(d, rt, fin, ch, final_info):
    use = rt.index <= d.index[len(d) - 1 - K]
    cbo = d["cbo_gap"].loc[rt.index][use]
    rec = d["usrec"].loc[rt.index][use] == 1
    rows = []
    for c in rt.columns:
        a, b = rt[c][use], fin[c][use]
        r = b - a
        rows.append(dict(estimate=c, n=int(use.sum()), mean_realtime=a.mean(), mean_final=b.mean(), mean_revision=r.mean(),
                         rms_revision=np.sqrt((r ** 2).mean()), sd_final=b.std(ddof=0),
                         noise_to_signal=np.sqrt((r ** 2).mean()) / b.std(ddof=0), corr=np.corrcoef(a, b)[0, 1],
                         same_sign=(np.sign(a) == np.sign(b)).mean(),
                         mean_realtime_in_recessions=a[rec].mean(), mean_final_in_recessions=b[rec].mean(),
                         rmse_cbo_realtime=np.sqrt(((a - cbo) ** 2).mean()), rmse_cbo_final=np.sqrt(((b - cbo) ** 2).mean())))
    t = pd.DataFrame(rows)
    choices = []
    for k in RULES:
        v = ch[k][use]
        row = dict(rule=k, final=final_info[k], mean=v.mean(), changes=int((v.diff().abs() > 1e-9).sum()), n=int(use.sum()))
        for q in sorted(ch[k].unique()):
            row[f"{q:g}"] = (v == q).mean()
        choices.append(row)
    return t, pd.DataFrame(choices).fillna(0.0)


def main(workers=4):
    OUT.mkdir(parents=True, exist_ok=True)
    d, rt, fin, ch, final_info = run(workers)
    t, c = summarise(d, rt, fin, ch, final_info)
    t.to_csv(OUT / "us_realtime.csv", index=False, float_format="%.4f")
    c.to_csv(OUT / "us_realtime_rules.csv", index=False, float_format="%.4f")
    g = pd.concat([rt.add_prefix("rt: "), fin.add_prefix("final: "), ch], axis=1)
    g.index.name = "date"
    g.to_csv(OUT / "us_realtime_gaps.csv", float_format="%.5f")
    print(t.to_string(index=False, float_format=lambda v: f"{v:.2f}"))
    print(c.to_string(index=False, float_format=lambda v: f"{v:.2f}"))


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 4)
