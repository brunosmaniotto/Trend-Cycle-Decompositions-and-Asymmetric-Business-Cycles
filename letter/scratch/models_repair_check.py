"""Exploratory: does moving the centre of the HP filter (quantile HP, trend roughness matched to
HP 1600) repair it on the structural-model series? 200 series per design, interior sample."""
import sys, warnings
from multiprocessing import Pool
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from qhp import modelsection as M
from qhp.filters import hp_filter, match_roughness
from qhp.simsection import K, _single_thread, score

TAUS = (0.5, 0.65, 0.8, 0.9, 0.95)


def one(args):
    did, rep = args
    warnings.filterwarnings("ignore")
    d = {x["id"]: x for x in M.designs()}[did]
    sim = M.draw(d, rep)
    y, c = sim["y"], sim["natural"] + sim["gap"]      # deviation from trend (the gap, except in pluck)
    s = slice(K, y.size - K)
    rows = [dict(design=did, rep=rep, filter="HP", **score(hp_filter(y, 1600.0)[1], c, s))]
    for tau in TAUS:
        rows.append(dict(design=did, rep=rep, filter=f"qHP{int(tau*100)}", **score(match_roughness(y, tau)[2], c, s)))
    return rows


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    ids = sys.argv[2].split(",") if len(sys.argv) > 2 else ["nk_base", "zlb_base", "zlb_severe", "dnwr_d20", "dnwr_d10", "dnwr_d05"]
    tag = "_" + sys.argv[3] if len(sys.argv) > 3 else ""
    jobs = [(d, r) for d in ids for r in range(n)]
    with Pool(4, initializer=_single_thread) as p:
        out = p.map(one, jobs, chunksize=5)
    df = pd.DataFrame([r for x in out for r in x])
    df.to_csv(Path(__file__).resolve().parent / f"models_repair_check{tag}.csv", index=False, float_format="%.5f")
    g = df.groupby(["design", "filter"], sort=False)[["rmse", "mean_err", "sd_err", "corr", "skew_est", "skew_true", "pos_est"]].mean()
    print(g.round(3).to_string())
