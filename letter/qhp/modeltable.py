"""Cross-model table of the models section: one row per published design, built only from the tracked
runs results/models/summary.csv (four filters, modelsection.py) and results/repairs/summary.csv, rules.csv
(repairs and rules, modelrepairs.py).

Three blocks, each for the two targets (deviation of output from its trend; the model's own gap):

    cycle    the true cycle: mean, standard deviation, skewness, share of quarters above zero
    filters  RMSE of HP, Baxter-King, Hamilton and UC; the mean error of HP and the share of its mean
             squared error that is a constant within the series (level; the rest is shape); skewness of
             each estimated cycle
    repairs  RMSE relative to HP of each change to the filter, of the two rules and of the oracle, and
             how often each rule leaves the median

Run from letter/:  python -m qhp.modeltable
Writes results/repairs/cross_model_<target>.csv and cross_model.md.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from . import modelrepairs as R
from . import modelsection as M

FOUR = ("HP", "Baxter-King", "Hamilton", "UC")
REPAIRS = ("qHP50", "Huber", "sq-abs", "abs-abs", "abs-abs 300", "elastic net")
RULES = ("likelihood rule, upper", "mode rule, upper", "likelihood rule, full", "mode rule, full",
         "oracle, upper", "oracle, full")
LABEL = dict(dns="Plucking (DNS)", af="Wage rigidity (AF)", sgu="Wage floor (SGU)", hns="Lower bound (HNS)",
             gi="Collateral (GI)", gs="Hysteresis (GS)", kn="Plucking, statistical (KN)")


def _best(x, prefix):
    """Best member of a family of fixed quantiles, by mean RMSE: (name, RMSE relative to HP)."""
    fam = x[x.index.str.startswith(prefix)]
    name = fam["vs_hp"].idxmin()
    return name[len(prefix):], fam.loc[name, "vs_hp"]


def build(target: str = "trend") -> pd.DataFrame:
    four = pd.read_csv(M.OUT / "summary.csv")
    rep = pd.read_csv(R.OUT / "summary.csv")
    rules = pd.read_csv(R.OUT / "rules.csv").set_index(["design", "rule"])
    rows = []
    for d in R.designs():
        f = four[(four["design"] == d["id"]) & (four["target"] == target)].set_index("filter")
        x = rep[(rep["design"] == d["id"]) & (rep["target"] == target)].set_index("filter")
        if f.empty or x.empty:
            continue
        hp = x.loc["HP"]
        row = dict(design=d["id"], model=LABEL[d["model"]], n=int(hp["n"]),
                   mean=hp["mean_true"], sd=hp["sd_true"], skew=hp["skew_true"], positive=hp["pos_true"])
        for name in FOUR:
            row[f"rmse {name}"] = f.loc[name, "rmse"]
        row["HP mean error"], row["HP level share"] = hp["mean_err"], hp["level_share"]
        for name in FOUR:
            row[f"skew {name}"] = f.loc[name, "skew_est"]
        row["HP at bound"], row["true at bound"] = f.loc["HP", "bound_err"], f.loc["HP", "bound_true"]
        for name in REPAIRS:
            row[name] = x.loc[name, "vs_hp"]
        for fam in ("qHP", "eHP", "HP+shift"):
            row[f"best {fam} q"], row[f"best {fam}"] = _best(x, fam)
        for name in RULES:
            row[name] = x.loc[name, "vs_hp"]
        for name in ("likelihood rule, upper", "mode rule, upper", "likelihood rule, full", "mode rule, full"):
            row[f"{name}: wins"] = x.loc[name, "better_than_hp"]
        for rule, col in (("likelihood", "tau_fit"), ("mode", "tau_mode")):
            for grid in ("upper", "full"):
                r = rules.loc[(d["id"], f"{col}_{grid}")]
                row[f"{rule} rule, {grid}: leaves median"] = 1.0 - r["0.5"]
                row[f"{rule} rule, {grid}: mean q"] = r["mean"]
        rows.append(row)
    return pd.DataFrame(rows)


def markdown(t: pd.DataFrame, title: str) -> str:
    def tab(cols, fmt):
        head = "| design | " + " | ".join(cols) + " |\n|" + "---|" * (len(cols) + 1) + "\n"
        body = ""
        for _, r in t.iterrows():
            cells = [r[c] if isinstance(r[c], str) else format(r[c], fmt.get(c, ".2f")) for c in cols]
            body += f"| {r['design']} | " + " | ".join(cells) + " |\n"
        return head + body + "\n"
    pct = {c: ".0%" for c in t.columns if c.endswith(("wins", "leaves median", "share")) or c == "positive"}
    out = f"## {title}\n\nThe cycle and the four filters (RMSE in percent of output). Level share: the part of the mean squared error of HP that is the squared mean error of each series.\n\n"
    out += tab(["mean", "sd", "skew", "positive"] + [f"rmse {n}" for n in FOUR] + ["HP mean error", "HP level share"], pct)
    out += "Skewness of the estimated cycles, and the HP error in the quarters at the constraint.\n\n"
    out += tab(["skew"] + [f"skew {n}" for n in FOUR] + ["true at bound", "HP at bound"], pct)
    out += "Repairs, RMSE relative to HP (below one is a gain).\n\n"
    out += tab(list(REPAIRS) + ["best qHP q", "best qHP", "best eHP q", "best eHP", "best HP+shift q", "best HP+shift"], pct)
    out += "Rules that choose the quantile from the data, RMSE relative to HP, and how often they leave the median.\n\n"
    out += tab(["likelihood rule, upper", "mode rule, upper", "oracle, upper", "likelihood rule, upper: wins",
                "mode rule, upper: wins", "likelihood rule, upper: leaves median", "mode rule, upper: leaves median"], pct)
    out += tab(["likelihood rule, full", "mode rule, full", "oracle, full", "likelihood rule, full: wins",
                "mode rule, full: wins", "likelihood rule, full: leaves median", "mode rule, full: leaves median"], pct)
    return out


def main():
    text = "# Published models: the cycle, the four filters, the repairs\n\n"
    for target, title in (("trend", "Target: deviation of output from its trend"), ("gap", "Target: the model's gap")):
        t = build(target)
        t.to_csv(R.OUT / f"cross_model_{target}.csv", index=False, float_format="%.4f")
        text += markdown(t, title)
    (R.OUT / "cross_model.md").write_text(text)
    return text


if __name__ == "__main__":
    print(main())
