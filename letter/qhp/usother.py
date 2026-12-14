"""The diagnostic on two US series in which the literature finds asymmetry: the unemployment rate and
industrial production (Sichel 1993 finds deepness in both and weaker evidence for output).

Data: data/us_unrate_indpro.csv, quarterly averages of monthly figures, built by build() from the files of
the two agencies (see data/README.md). The unemployment rate enters with its sign changed, so that a deep
slump is a low value as it is for output, and industrial production enters in logs times 100.

    python -m qhp.usother build <folder with ip_sa.txt and bls_*.json>
    python -m qhp.usother [B]
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from . import asymtest as A

DATA = Path(__file__).resolve().parent.parent / "data" / "us_unrate_indpro.csv"
SERIES = (("unrate", "1948Q1"), ("indpro", "1948Q1"), ("indpro", "1919Q1"))
ENDS = ("2019Q4", "2024Q4")
KEEP = ("l1l2", "triples_hp", "skew_hp", "medgap_hp")


def build(folder):
    """Quarterly averages from the Board's ip_sa.txt (series B50001, total index, seasonally adjusted) and
    from the BLS files bls_<year>.json (series LNS14000000). A quarter with a missing month is left empty."""
    folder = Path(folder)
    ip = {}
    for line in (folder / "ip_sa.txt").read_text().splitlines():
        p = line.split()
        if len(p) > 2 and p[0] == '"B50001"':
            for m, v in enumerate(p[2:], 1):
                ip[pd.Period(year=int(p[1]), month=m, freq="M")] = float(v)
    un = {}
    for f in sorted(folder.glob("bls_[12]*.json")):
        for o in json.loads(f.read_text())["Results"]["series"][0]["data"]:
            if o["period"].startswith("M") and o["period"] != "M13":
                try:
                    un[pd.Period(year=int(o["year"]), month=int(o["period"][1:]), freq="M")] = float(o["value"])
                except ValueError:
                    pass
    m = pd.DataFrame({"unrate": pd.Series(un), "indpro": pd.Series(ip)}).sort_index()
    q = m.groupby(m.index.asfreq("Q")).agg(lambda s: s.mean() if s.notna().sum() == 3 else np.nan)
    q = q.loc["1919Q1":]
    q.index = q.index.astype(str)
    q.index.name = "quarter"
    q.to_csv(DATA, float_format="%.4f")
    return q


def load():
    d = pd.read_csv(DATA, index_col="quarter")
    return pd.DataFrame({"unrate": -d["unrate"], "indpro": 100 * np.log(d["indpro"])})


def run(B=999):
    d = load()
    out = []
    for name, start in SERIES:
        for end in ENDS:
            y = d.loc[start:end, name]
            if y.isna().any():
                raise ValueError(f"{name} has a missing quarter between {start} and {end}")
            for wild in (True, False):
                t, order = A.apply(y.to_numpy(), B, seed=SERIES.index((name, start)), wild=wild)
                t = t[t["stat"].isin(KEEP)]
                out.append(t.assign(series=name, start=start, end=end, n=y.size, ar_order=order))
    r = pd.concat(out)[["series", "start", "end", "n", "ar_order", "null", "stat", "value", "boot_mean", "boot_sd",
                        "p_two_sided", "p_deep_slumps"]]
    r.to_csv(A.OUT / "us_other.csv", index=False, float_format="%.4f")
    return r


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[:1] == ["build"]:
        q = build(a[1])
        print(q.dropna(how="all").iloc[[0, -1]], q.notna().sum())
    else:
        r = run(int(a[0]) if a else 999)
        w = r[r["null"] == "wild"]
        print(w.pivot_table(index=["series", "start", "end"], columns="stat", values="p_two_sided").round(3).to_string())
        print(w.pivot_table(index=["series", "start", "end"], columns="stat", values="p_deep_slumps").round(3).to_string())
