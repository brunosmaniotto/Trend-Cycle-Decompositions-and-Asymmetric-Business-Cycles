"""U.S. application: output gaps from real GDP, 1949Q1-2024Q4, against the CBO gap.

Data: data/us_gdp_cbo.csv (GDPC1, GDPPOT and USREC as downloaded from FRED on
2026-03-06 by the dissertation pipeline; see data/README.md).
All gaps are 100 x log deviations from the estimated trend.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from .filters import hp_filter, match_roughness, trend_filter

TAUS = [0.5, 0.65, 0.8, 0.9]
ZERO = 1e-6  # gaps smaller than this in absolute value count as zero
HERE = Path(__file__).resolve().parent.parent


def load(path=HERE / "data" / "us_gdp_cbo.csv") -> pd.DataFrame:
    d = pd.read_csv(path, index_col=0, parse_dates=True)
    d["y"] = 100.0 * np.log(d["gdpc1"])
    d["cbo_gap"] = d["y"] - 100.0 * np.log(d["gdppot"])
    return d


def gaps(y: np.ndarray) -> tuple[pd.DataFrame, dict]:
    """All gap estimates for one sample. Returns (gaps, smoothing parameters)."""
    out, lam = {}, {}
    out["HP"] = hp_filter(y, 1600.0)[1]
    lam["HP"] = 1600.0
    for tau in TAUS:
        l, _, c = match_roughness(y, tau, 1600.0)
        out[f"qHP{int(tau*100)}"], lam[f"qHP{int(tau*100)}"] = c, l
    out["abs-abs"] = trend_filter(y, 300.0, "check", "abs", 0.5)[1]
    lam["abs-abs"] = 300.0
    return pd.DataFrame(out), lam


def knots(trend: np.ndarray, tol: float = 1e-6) -> int:
    return int((np.abs(np.diff(trend, 2)) > tol).sum())


def describe(g: pd.DataFrame, cbo: pd.Series, mask: pd.Series) -> pd.DataFrame:
    rows = []
    ref = cbo[mask]
    for name in ["CBO"] + list(g.columns):
        x = (cbo if name == "CBO" else g[name])[mask]
        e = x - ref
        rows.append({
            "gap": name, "mean": x.mean(), "share_negative": (x < -ZERO).mean(), "share_zero": (x.abs() <= ZERO).mean(), "sd": x.std(ddof=1),
            "skewness": x.skew(), "min": x.min(), "max": x.max(),
            "corr_with_cbo": np.corrcoef(x, ref)[0, 1],
            "rmse_vs_cbo": np.sqrt((e ** 2).mean()),
            "rmse_vs_cbo_demeaned": np.sqrt(((e - e.mean()) ** 2).mean()),
            "rmse_vs_cbo_when_cbo_negative": np.sqrt((e[ref < 0] ** 2).mean()),
            "rmse_vs_cbo_when_cbo_positive": np.sqrt((e[ref >= 0] ** 2).mean()),
        })
    return pd.DataFrame(rows)


def quasi_real_time(y: np.ndarray, index: pd.DatetimeIndex, first: int = 120) -> pd.DataFrame:
    """Gap at the last observation of each expanding window, on final-vintage data.
    The quantile HP smoothing parameter is re-matched in every window."""
    rows = []
    for end in range(first, len(y) + 1):
        w = y[:end]
        r = {"date": index[end - 1], "HP": hp_filter(w, 1600.0)[1][-1]}
        for tau in TAUS:
            r[f"qHP{int(tau*100)}"] = match_roughness(w, tau, 1600.0)[2][-1]
        r["abs-abs"] = trend_filter(w, 300.0, "check", "abs", 0.5)[1][-1]
        rows.append(r)
    return pd.DataFrame(rows).set_index("date")


def main(out_dir=HERE / "results"):
    out_dir = Path(out_dir)
    d = load()
    y = d["y"].to_numpy()
    g, lam = gaps(y)
    g.index = d.index
    full = pd.concat([d[["y", "cbo_gap", "usrec"]], g.add_prefix("gap_")], axis=1)
    full.to_csv(out_dir / "us_gaps.csv", float_format="%.6f")

    all_q = pd.Series(True, index=d.index)
    ex_covid = pd.Series((d.index < "2020-01-01") | (d.index > "2021-12-31"), index=d.index)
    tabs = []
    for label, mask in [("1949Q1-2024Q4", all_q), ("excluding 2020-2021", ex_covid)]:
        t = describe(g, d["cbo_gap"], mask)
        t.insert(0, "sample", label)
        tabs.append(t)
    stats = pd.concat(tabs)
    stats["lambda"] = stats["gap"].map(lam)
    stats.to_csv(out_dir / "us_gap_stats.csv", index=False, float_format="%.4f")

    # sensitivity to the first observation: 1949Q1 against 1960Q1
    start = d.index.get_loc(pd.Timestamp("1960-03-31"))
    g60, lam60 = gaps(y[start:])
    g60.index = d.index[start:]
    sens = []
    for c in g.columns:
        diff = g60[c] - g[c].iloc[start:]
        sens.append({"gap": c, "max_abs_change": diff.abs().max(), "rms_change": np.sqrt((diff ** 2).mean()),
                     "change_at_1960Q1": diff.iloc[0], "lambda_1949": lam[c], "lambda_1960": lam60[c]})
    pd.DataFrame(sens).to_csv(out_dir / "us_sample_start.csv", index=False, float_format="%.4f")

    # quasi-real-time revisions from 1978Q4 on
    rt = quasi_real_time(y, d.index, first=120)
    rev = []
    for c in g.columns:
        r = g[c].loc[rt.index] - rt[c]
        m = r.index < "2020-01-01"
        rev.append({"gap": c, "rms_revision": np.sqrt((r ** 2).mean()), "rms_revision_pre2020": np.sqrt((r[m] ** 2).mean()),
                    "sd_final_gap": g[c].loc[rt.index].std(ddof=1),
                    "noise_to_signal": np.sqrt((r ** 2).mean()) / g[c].loc[rt.index].std(ddof=1),
                    "corr_realtime_final": np.corrcoef(rt[c], g[c].loc[rt.index])[0, 1]})
    pd.DataFrame(rev).to_csv(out_dir / "us_quasi_real_time.csv", index=False, float_format="%.4f")
    rt.to_csv(out_dir / "us_quasi_real_time_gaps.csv", float_format="%.6f")

    # gaps at NBER peaks and troughs (quarter containing the NBER month)
    turning = {"peak": ["1953-06-30", "1957-09-30", "1960-06-30", "1969-12-31", "1973-12-31", "1980-03-31",
                        "1981-09-30", "1990-09-30", "2001-03-31", "2007-12-31", "2019-12-31"],
               "trough": ["1949-12-31", "1954-06-30", "1958-06-30", "1961-03-31", "1970-12-31", "1975-03-31",
                          "1980-09-30", "1982-12-31", "1991-03-31", "2001-12-31", "2009-06-30", "2020-06-30"]}
    tp = []
    for kind, dates in turning.items():
        t = pd.concat([d.loc[dates, ["cbo_gap"]], g.loc[dates]], axis=1)
        t.insert(0, "kind", kind)
        tp.append(t)
    pd.concat(tp).to_csv(out_dir / "us_turning_points.csv", float_format="%.3f")

    tr_abs = y - g["abs-abs"].to_numpy()
    k = np.abs(np.diff(tr_abs, 2)) > 1e-6
    pd.DataFrame({"knot_quarter": d.index[1:-1][k]}).to_csv(out_dir / "us_absabs_knots.csv", index=False)
    return stats


if __name__ == "__main__":
    pd.set_option("display.width", 250)
    print(main().round(3).to_string())
