"""Figures from the stored results. Usage: python make_figures.py"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
RES, FIG = HERE / "results", HERE / "figures"
BLUE, ORANGE, INK, GREY = "#257de0", "#f47230", "#191919", "#666666"
plt.rcParams.update({
    "font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": GREY, "axes.labelcolor": GREY, "xtick.color": GREY, "ytick.color": GREY,
    "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.6, "axes.axisbelow": True,
    "savefig.dpi": 300, "figure.dpi": 150,
})


def _shade(ax, rec):
    start = None
    for date, r in rec.items():
        if r and start is None:
            start = date
        if not r and start is not None:
            ax.axvspan(start, date, color="#efefef", lw=0)
            start = None


def us_figure():
    g = pd.read_csv(RES / "us_gaps.csv", index_col=0, parse_dates=True)
    fig, axes = plt.subplots(2, 1, figsize=(6.5, 5.6), sharex=True)
    ax = axes[0]
    _shade(ax, g["usrec"])
    diff = g["gap_HP"] - g["gap_qHP80"]
    ax.plot(g.index, diff, color=INK, lw=1.2)
    ax.axhline(0, color=GREY, lw=0.6)
    ax.set_ylabel("percent of GDP")
    ax.set_title("Quantile HP trend (tau = 0.8) minus HP trend", loc="left", fontsize=9, color=INK)
    ax = axes[1]
    _shade(ax, g["usrec"])
    ax.axhline(0, color=GREY, lw=0.6)
    ax.plot(g.index, g["cbo_gap"], color=GREY, lw=0.9, ls=(0, (3, 2)), label="CBO")
    ax.plot(g.index, g["gap_HP"], color=BLUE, lw=1.3, label="HP, 1600")
    ax.plot(g.index, g["gap_qHP80"], color=ORANGE, lw=1.3, label="Quantile HP, tau = 0.8")
    ax.set_ylabel("percent of potential")
    ax.set_title("Output gaps", loc="left", fontsize=9, color=INK)
    ax.legend(frameon=False, ncol=3, loc="lower left", fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "us_gaps.png")
    plt.close(fig)


def mc_figure():
    s = pd.read_csv(RES / "feasible_i2_T304.csv")
    fig, axes = plt.subplots(1, 2, figsize=(6.5, 2.9), sharey=True)
    series = [("qHP50", "tau = 0.5", GREY, (0, (3, 2))), ("qHP80", "tau = 0.8", ORANGE, "-"),
              ("HP+shift80", "HP shifted, 0.8", BLUE, "-")]
    for ax, col, se, title in [(axes[0], "ratio_to_HP1600", None, "Whole sample"),
                               (axes[1], "end_ratio_to_HP1600", None, "Last observation")]:
        ax.axhline(1.0, color=INK, lw=0.8)
        for name, label, color, ls in series:
            d = s[s["filter"] == name].sort_values("kappa")
            ax.plot(d["kappa"], d[col], color=color, lw=1.4, ls=ls, marker="o", ms=3.5, label=label)
        ax.set_title(title, loc="left", fontsize=9, color=INK)
        ax.set_xlabel("asymmetry of the cycle, kappa")
        ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
    axes[0].set_ylabel("trend RMSE relative to HP at 1600")
    axes[0].legend(frameon=False, fontsize=8, loc="lower left")
    fig.tight_layout()
    fig.savefig(FIG / "mc_ratio_by_asymmetry.png")
    plt.close(fig)


if __name__ == "__main__":
    us_figure()
    if (RES / "feasible_i2_T304.csv").exists():
        mc_figure()
