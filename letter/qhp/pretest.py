"""Testing before repairing: what a user gets who leaves the Hodrick-Prescott filter only when the
diagnostic rejects symmetry.

No new simulation. The series of the published designs are the same in the run of the diagnostic
(asymtest, the first 300 series of each design) and in the run of the repairs (modelrepairs, 1,000 series),
so the two are joined by series. A series is a rejection when its statistic is below the 5 percent point of
the bootstrap statistics of its design, with the residuals at their dates (the one-sided test against
deep slumps, critical values as in asymtest.summarise). The estimate of a series is then the repair if
the test rejects and the Hodrick-Prescott cycle if it does not.

Writes results/repairs/pretest.csv: by design and statistic, the rejection rate and, for each repair, the
RMSE relative to Hodrick-Prescott when the repair is applied to every series and when it is applied on a
rejection, with standard errors of the ratios (from the paired differences across series).
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

RES = Path(__file__).resolve().parent.parent / "results"
REPAIRS = {"med": "qHP50", "q65": "qHP65", "q80": "qHP80", "q90": "qHP90", "lik": "likelihood rule, upper", "mode": "mode rule, upper"}
STATS = ("l1l2", "triples_hp", "skew_hp")


def decisions(design, stat, level=0.05, T=304):
    """Series -> True if the one-sided test rejects, for the series of the diagnostic run."""
    a = pd.read_csv(RES / "asymtest" / f"raw_{design}.csv.gz")
    a = a[(a["T"] == T) & (a["stat"] == stat)].set_index("rep")["actual"].dropna()
    w = pd.read_csv(RES / "asymtest" / f"wild_{design}.csv.gz")
    w = w[(w["T"] == T) & (w["stat"] == stat)]["wild"].dropna()
    return a < np.quantile(w, level)


def run(level=0.05):
    designs = [f.name[4:-7] for f in sorted((RES / "repairs").glob("raw_*.csv.gz"))]
    rows = []
    for d in designs:
        r = pd.read_csv(RES / "repairs" / f"raw_{d}.csv.gz")
        r = r[r["target"] == "trend"].pivot(index="rep", columns="filter", values="rmse")
        for stat in STATS:
            rej = decisions(d, stat, level)
            p = r.loc[rej.index]
            hp = p["HP"].to_numpy()
            row = dict(design=d, stat=stat, n=len(rej), reject=float(rej.mean()))
            for k, name in REPAIRS.items():
                x = p[name].to_numpy()
                y = np.where(rej.to_numpy(), x, hp)
                row[f"{k}_always"] = x.mean() / hp.mean()
                row[f"{k}_if"] = y.mean() / hp.mean()
                row[f"{k}_always_se"] = (x - hp).std(ddof=1) / np.sqrt(len(hp)) / hp.mean()
                row[f"{k}_if_se"] = (y - hp).std(ddof=1) / np.sqrt(len(hp)) / hp.mean()
            rows.append(row)
    out = pd.DataFrame(rows)
    out.to_csv(RES / "repairs" / "pretest.csv", index=False, float_format="%.4f")
    return out


def decisions_full(design, stat, level=0.05, T=304, rounds=None):
    """Series -> True if the one-sided test rejects with the p-value of that series (the full bootstrap of
    qhp.fullboot, 399 artificial series for each simulated series). This is the test a user can run."""
    files = sorted((RES / "asymtest" / "full").glob(f"full_{design}_B*.csv.gz"))
    if rounds is not None:
        files = files[:rounds]
    if not files:
        return None
    a = pd.concat([pd.read_csv(f) for f in files])
    a = a[(a["T"] == T) & (a["stat"] == stat)].set_index("rep")["p_low"].dropna()
    s = pd.read_csv(RES / "asymtest" / "full_summary.csv")          # the series that the summary of the run counts
    n = s[(s["design"] == design) & (s["T"] == T) & (s["stat"] == stat)]["n"]
    if n.empty:
        return None
    return (a.sort_index() <= level).iloc[:int(n.iloc[0])]


def run_full(level=0.05):
    """As run, with the decisions of the full bootstrap. Covers the published designs that the full
    bootstrap has reached, each on the series it has finished. Writes results/repairs/pretest_full.csv."""
    designs = [f.name[4:-7] for f in sorted((RES / "repairs").glob("raw_*.csv.gz"))]
    rows = []
    for d in designs:
        r = pd.read_csv(RES / "repairs" / f"raw_{d}.csv.gz")
        r = r[r["target"] == "trend"].pivot(index="rep", columns="filter", values="rmse")
        for stat in STATS + ("medgap_hp",):
            rej = decisions_full(d, stat, level)
            if rej is None:
                continue
            p = r.loc[rej.index]
            hp = p["HP"].to_numpy()
            row = dict(design=d, stat=stat, n=len(rej), reject=float(rej.mean()))
            for k, name in REPAIRS.items():
                x = p[name].to_numpy()
                y = np.where(rej.to_numpy(), x, hp)
                row[f"{k}_always"] = x.mean() / hp.mean()
                row[f"{k}_if"] = y.mean() / hp.mean()
                row[f"{k}_always_se"] = (x - hp).std(ddof=1) / np.sqrt(len(hp)) / hp.mean()
                row[f"{k}_if_se"] = (y - hp).std(ddof=1) / np.sqrt(len(hp)) / hp.mean()
                # the tested repair against the repair applied always, as a share of the RMSE of the filter, paired
                row[f"{k}_gain"] = (y - x).mean() / hp.mean()
                row[f"{k}_gain_se"] = (y - x).std(ddof=1) / np.sqrt(len(hp)) / hp.mean()
            rows.append(row)
    out = pd.DataFrame(rows)
    out.to_csv(RES / "repairs" / "pretest_full.csv", index=False, float_format="%.4f")
    return out


if __name__ == "__main__":
    import sys
    if "full" in sys.argv[1:]:
        o = run_full()
        pd.set_option("display.width", 250)
        print(o[o["stat"] == "l1l2"][["design", "n", "reject", "med_always", "med_if", "q80_always", "q80_if", "q80_if_se", "lik_always"]].round(3).to_string(index=False))
        sys.exit(0)
    o = run()
    pd.set_option("display.width", 250)
    print(o[o["stat"] == "l1l2"][["design", "n", "reject", "med_always", "med_if", "q80_always", "q80_if", "q80_if_se", "lik_always", "mode_always"]].round(3).to_string(index=False))
    print(o.pivot(index="design", columns="stat", values="q80_if").round(3).to_string())
