"""The end of the sample on U.S. real GDP with the data that were available at the time.

usrealtime.py cuts the final vintage at each end date, so its revisions are those of the filter
alone. Here the sample that ends in quarter t is the first vintage of real GDP that contains t
(data/us_gdp_vintages.csv, from ALFRED; see data/README.md), for t from 1991Q4 to 2019Q4. For each
t three estimates of the cycle in quarter t are kept:

    real time   last value on the first vintage that contains t
    quasi       last value on the final data cut at t, over the same quarters as that vintage
    final       value for t on the final data to 2019Q4

final - real time is the whole revision, final - quasi the part that comes from the filter and
quasi - real time the part that comes from revisions of the data. The estimates and the two rules
are those of usrealtime.py. A vintage that starts before 1949Q1 is cut there, where the final
file starts; the early vintages start in 1959Q1.

Statistics are over end dates up to 2016Q4, as in usrealtime.py.

Run from letter/:  python -m qhp.usvintages [workers]
Writes results/us/us_vintages.csv and us_vintages_gaps.csv.
"""
from __future__ import annotations

import sys
import warnings
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

from .simsection import K
from .us import HERE, load
from .usrealtime import _all

OUT = HERE / "results" / "us"
DATA = HERE / "data" / "us_gdp_vintages.csv"
END = "2019-12-31"
PARTS = ("total", "filter", "data")


def build(folder, out=DATA, first="1991Q4", last="2019Q4"):
    """folder holds GDPC1_<YYYY-MM-DD>.csv, one month-end vintage each, as returned by
    https://alfred.stlouisfed.org/graph/alfredgraph.csv?id=GDPC1&vintage_date=<YYYY-MM-DD>.
    Keeps, for each quarter, the earliest of these vintages whose last observation is that quarter."""
    cols = {}
    for f in sorted(Path(folder).glob("GDPC1_*.csv")):
        v = pd.read_csv(f)
        v.columns = ["date", "y"]
        v["y"] = pd.to_numeric(v["y"], errors="coerce")
        v = v.dropna()
        q = pd.PeriodIndex(pd.to_datetime(v["date"]), freq="Q")
        end = str(q[-1])
        if first <= end <= last and end not in cols:
            cols[end] = pd.Series(v["y"].to_numpy(), index=q.astype(str), name=f"{end}_{f.stem[6:].replace('-', '')}")
    d = pd.concat([cols[k] for k in sorted(cols)], axis=1).sort_index()
    d.index.name = "quarter"
    d.to_csv(out)
    return d


def vintages(path=DATA):
    d = pd.read_csv(path, index_col=0)
    return {c.split("_")[0]: (c.split("_")[1], d[c].dropna()) for c in d.columns}


def _one(args):
    end, vdate, v_index, v_values, f_index, f_values = args
    warnings.filterwarnings("ignore")
    start = max(v_index[0], f_index[0])
    yv = 100.0 * np.log(np.asarray(v_values)[list(v_index).index(start):])
    i0, i1 = list(f_index).index(start), list(f_index).index(end)
    yq = np.asarray(f_values)[i0:i1 + 1]
    if yv.size != yq.size:
        raise ValueError(f"vintage for {end} has {yv.size} quarters from {start}, the final file {yq.size}")
    rt, info = _all(yv)
    qs, _ = _all(yq)
    return end, vdate, yv.size, {k: v[-1] for k, v in rt.items()}, {k: v[-1] for k, v in qs.items()}, info


def run(workers=4):
    d = load().loc[:END]
    f_index = [str(p) for p in pd.PeriodIndex(d.index, freq="Q")]
    final, _ = _all(d["y"].to_numpy())
    final = pd.DataFrame(final, index=f_index)
    jobs = [(end, vdate, list(s.index), s.to_numpy(), f_index, d["y"].to_numpy()) for end, (vdate, s) in sorted(vintages().items())]
    with Pool(workers) as pool:
        res = sorted(pool.imap_unordered(_one, jobs, chunksize=2))
    ends = [r[0] for r in res]
    rt = pd.DataFrame([r[3] for r in res], index=ends)
    qs = pd.DataFrame([r[4] for r in res], index=ends)
    meta = pd.DataFrame(dict(vintage=[r[1] for r in res], n=[r[2] for r in res],
                             tau_fit=[r[5]["tau_fit_upper"] for r in res], tau_mode=[r[5]["tau_mode_upper"] for r in res]), index=ends)
    return d, f_index, rt, qs, final.loc[ends], meta


def summarise(d, f_index, rt, qs, fin, meta):
    last_ok = f_index[len(f_index) - 1 - K]
    use = np.array([e <= last_ok for e in rt.index])
    rec = pd.Series(d["usrec"].to_numpy() == 1, index=f_index).loc[rt.index].to_numpy()[use]
    rows = []
    for c in rt.columns:
        a, q, b = rt[c].to_numpy()[use], qs[c].to_numpy()[use], fin[c].to_numpy()[use]
        row = dict(estimate=c, n=int(use.sum()), mean_realtime=a.mean(), mean_quasi=q.mean(), mean_final=b.mean(), sd_final=b.std())
        for name, r in (("total", b - a), ("filter", b - q), ("data", q - a)):
            row[f"rms_{name}"] = np.sqrt((r ** 2).mean())
            row[f"mean_{name}"] = r.mean()
        row.update(ratio_total=row["rms_total"] / b.std(), ratio_filter=row["rms_filter"] / b.std(),
                   corr_realtime=np.corrcoef(a, b)[0, 1], corr_quasi=np.corrcoef(q, b)[0, 1],
                   same_sign=(np.sign(a) == np.sign(b)).mean(),
                   mean_realtime_in_recessions=a[rec].mean(), mean_quasi_in_recessions=q[rec].mean(),
                   mean_final_in_recessions=b[rec].mean(), n_recession=int(rec.sum()))
        rows.append(row)
    return pd.DataFrame(rows)


def main(workers=4):
    OUT.mkdir(parents=True, exist_ok=True)
    d, f_index, rt, qs, fin, meta = run(workers)
    t = summarise(d, f_index, rt, qs, fin, meta)
    t.to_csv(OUT / "us_vintages.csv", index=False, float_format="%.4f")
    g = pd.concat([meta, rt.add_prefix("rt: "), qs.add_prefix("quasi: "), fin.add_prefix("final: ")], axis=1)
    g.index.name = "quarter"
    g.to_csv(OUT / "us_vintages_gaps.csv", float_format="%.5f")
    print(t.to_string(index=False, float_format=lambda v: f"{v:.2f}"))
    print(meta[["tau_fit", "tau_mode"]].apply(pd.Series.value_counts).fillna(0).to_string())


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 4)
