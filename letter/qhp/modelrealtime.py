"""The estimates at the end of the sample, on the published models: what a user sees in real time.

The tracked runs (modelsection.py, modelrepairs.py) score each estimate over the interior of the sample.
Here the same estimates, built by the same functions on the same series, are scored at the last quarter
only, where a two-sided filter has no future data. One observation per series. Baxter-King has no value
there and is left out.

    python -m qhp.modelrealtime [n] [workers] [prefixes]     (from letter/; default 300 series, 4 workers)

Writes results/realtime/raw_<design>.csv.gz (one row per series, target and estimate: the estimate and the
true cycle at the last quarter) and results/realtime/summary.csv. Resumable: finished designs are skipped.
"""
from __future__ import annotations

import sys
import warnings
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

from . import modelsection as M
from .filters import FilterError
from .modelrepairs import TAUS, UPPER, designs, estimates
from .simsection import apply_filters

OUT = Path(__file__).resolve().parent.parent / "results" / "realtime"


def _single_thread():
    import os
    for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[k] = "1"
    warnings.filterwarnings("ignore")


def one(args):
    design, rep = args
    warnings.filterwarnings("ignore")
    sim = M.draw(design, rep)
    y = sim["y"]
    try:
        est, info, q = estimates(y)
    except FilterError as e:
        return [dict(design=design["id"], rep=rep, failed=str(e))]
    four, _ = apply_filters(y)
    est = {**{k: four[k] for k in ("Hamilton", "UC")}, **est}
    rows = []
    for target, c in (("trend", sim["natural"] + sim["gap"]), ("gap", sim["gap"])):
        for name, e in est.items():
            rows.append(dict(design=design["id"], rep=rep, target=target, filter=name, est=e[-1], true=c[-1],
                             at_bound=bool(sim["at_bound"][-1])))
        for name, grid in (("upper", UPPER), ("full", TAUS)):          # the quantile that is best at this point: not feasible
            best = min(grid, key=lambda t: abs(q[t][-1] - c[-1]))
            rows.append(dict(design=design["id"], rep=rep, target=target, filter=f"oracle, {name}", est=q[best][-1], true=c[-1],
                             at_bound=bool(sim["at_bound"][-1])))
    for k in ("tau_fit_upper", "tau_mode_upper"):
        rows[0][k] = info[k]
    return rows


def run(n_rep=300, workers=4, only=None):
    OUT.mkdir(parents=True, exist_ok=True)
    for d in designs():
        if only and not any(d["id"].startswith(o) for o in only):
            continue
        f = OUT / f"raw_{d['id']}.csv.gz"
        if f.exists() and pd.read_csv(f)["rep"].nunique() == n_rep:
            continue
        with Pool(workers, initializer=_single_thread) as p:
            out = p.map(one, [(d, r) for r in range(n_rep)], chunksize=5)
        pd.DataFrame([r for x in out for r in x]).to_csv(f, index=False, float_format="%.5f")
        print(d["id"], "done", flush=True)


def summarise():
    rows = []
    for d in designs():
        f = OUT / f"raw_{d['id']}.csv.gz"
        if not f.exists():
            continue
        df = pd.read_csv(f)
        if "failed" in df:
            print(d["id"], "failed series:", int(df["failed"].notna().sum()), flush=True)
            df = df[df["failed"].isna()]
        df["err"] = df["est"] - df["true"]
        for target, g in df.groupby("target", sort=False):
            hp = g[g["filter"] == "HP"].set_index("rep")["err"]
            for name, x in g.groupby("filter", sort=False):
                e = x.set_index("rep")["err"]
                d2 = e ** 2 - hp.reindex(e.index) ** 2
                mse_hp = (hp ** 2).mean()
                b = x["at_bound"].to_numpy(bool)
                rows.append(dict(design=d["id"], target=target, filter=name, n=len(x), rmse=np.sqrt((e ** 2).mean()),
                                 vs_hp=np.sqrt((e ** 2).mean() / mse_hp),
                                 vs_hp_se=d2.std(ddof=1) / np.sqrt(len(d2)) / (2 * mse_hp * np.sqrt((e ** 2).mean() / mse_hp)),
                                 mean_err=e.mean(), mean_true=x["true"].mean(), sd_true=x["true"].std(),
                                 mean_est=x["est"].mean(), corr=np.corrcoef(x["est"], x["true"])[0, 1],
                                 share_at_bound=b.mean(), mean_err_at_bound=x["est"][b].mean() - x["true"][b].mean() if b.any() else np.nan))
    s = pd.DataFrame(rows)
    s.to_csv(OUT / "summary.csv", index=False, float_format="%.4f")
    return s


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 300
    w = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    only = sys.argv[3].split(",") if len(sys.argv) > 3 else None
    run(n, w, only)
    s = summarise()
    show = s[(s["target"] == "trend") & s["filter"].isin(["HP", "Hamilton", "UC", "qHP50", "qHP80", "likelihood rule, upper", "mode rule, upper"])]
    print(show.pivot(index="design", columns="filter", values="vs_hp").round(2).to_string())
