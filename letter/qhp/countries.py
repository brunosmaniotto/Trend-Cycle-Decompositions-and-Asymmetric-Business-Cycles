"""The diagnostic of asymtest.py on real GDP of the G7 countries.

Data: data/g7_gdp_oecd.csv, quarterly real GDP from the OECD Quarterly National Accounts
(volume, chain-linked, US dollars at fixed purchasing-power parities, seasonally adjusted;
see data/README.md for the query and the date). build() turns the file the OECD returns into
the tracked one. Each series enters as 100 x log, so the currency unit is immaterial.

Samples start in 1961Q1, the first quarter all seven have, and end in 2019Q4 and in the last
quarter of the file. For each country and sample: the gap between the absolute-fit and the
squared-fit trend, the triples statistic and the skewness of the HP cycle, each with its
bootstrap p-values under both nulls (asymtest.apply, B series with symmetry imposed).

Usage (from letter/):  python -m qhp.countries [B] [workers]
Writes results/asymtest/countries.csv.
"""
from __future__ import annotations

import csv
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

from .asymtest import OUT, apply
from .filters import hp_filter
from .simsection import _single_thread

HERE = Path(__file__).resolve().parent.parent
DATA = HERE / "data" / "g7_gdp_oecd.csv"
G7 = ("USA", "JPN", "DEU", "FRA", "GBR", "ITA", "CAN")
NAMES = dict(USA="United States", JPN="Japan", DEU="Germany", FRA="France", GBR="United Kingdom", ITA="Italy",
             CAN="Canada")
START = "1961Q1"
ENDS = ("2019Q4", None)
URL = ("https://sdmx.oecd.org/public/rest/data/OECD.SDD.NAD,DSD_NAMAIN1@DF_QNA_EXPENDITURE_USD,/"
       "Q.Y.USA+JPN+DEU+FRA+ITA+GBR+CAN.S1..B1GQ.....LR..?startPeriod=1947-Q1&dimensionAtObservation=AllDimensions")


def build(source, out=DATA):
    """source: the SDMX-CSV file returned by URL (Accept: application/vnd.sdmx.data+csv)."""
    rows = {}
    with open(source, newline="") as f:
        for r in csv.DictReader(f):
            if (r["TRANSACTION"], r["PRICE_BASE"], r["UNIT_MEASURE"], r["ADJUSTMENT"]) != ("B1GQ", "LR", "USD_PPP", "Y"):
                continue
            rows.setdefault(r["TIME_PERIOD"].replace("-", ""), {})[r["REF_AREA"]] = float(r["OBS_VALUE"])
    d = pd.DataFrame.from_dict(rows, orient="index").sort_index()[list(G7)]
    d.index.name = "quarter"
    d.to_csv(out, float_format="%.3f")
    return d


def load(path=DATA) -> pd.DataFrame:
    d = pd.read_csv(path, index_col=0)
    return 100.0 * np.log(d)


def _one(args):
    country, end, y, B = args
    hp = hp_filter(y, 1600.0)[1]
    out = []
    for wild in (False, True):
        t, order = apply(y, B, wild=wild)
        out.append(t.assign(country=country, sample_end=end, n=y.size, ar_order=order, hp_sd=hp.std(), hp_min=hp.min()))
    return pd.concat(out)


def run(B: int = 999, workers: int = 4):
    d = load()
    jobs = []
    for end in ENDS:
        for c in G7:
            y = d.loc[START:end, c].dropna()
            jobs.append((c, y.index[-1], y.to_numpy(), B))
    with Pool(workers, initializer=_single_thread) as p:
        out = p.map(_one, jobs, chunksize=1)
    r = pd.concat(out)
    r = r[r["stat"].isin(["l1l2", "triples_hp", "skew_hp"])]
    r.to_csv(OUT / "countries.csv", index=False, float_format="%.4f")
    return r


if __name__ == "__main__":
    B = int(sys.argv[1]) if len(sys.argv) > 1 else 999
    w = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    print(run(B, w).to_string())
