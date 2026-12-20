"""Exploratory: the four filters, quantile HP candidates and the two quantile rules on U.S. real
GDP, against the CBO gap (a benchmark, not the truth). Samples 1949Q1-2019Q4 and 1949Q1-2024Q4.
Statistics on the interior sample (12 quarters dropped at each end), as in the simulations.
Run from letter/ with PYTHONPATH=. ."""
import sys, warnings
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import gaussian_kde, skew
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from qhp.diagnostics import ald_criterion
from qhp.filters import hp_filter, match_roughness
from qhp.simsection import K, apply_filters
from qhp.us import load

TAUS = (0.5, 0.65, 0.8, 0.9, 0.95)
warnings.filterwarnings("ignore")


def kde_mode(c):
    g = np.linspace(np.quantile(c, 0.02), np.quantile(c, 0.98), 400)
    return g[np.argmax(gaussian_kde(c)(g))]


rows = []
for end in ("2019-12-31", "2024-12-31"):
    d = load().loc[:end]
    y, cbo = d["y"].to_numpy(), d["cbo_gap"].to_numpy()
    s = slice(K, y.size - K)
    est, info = apply_filters(y)
    q = {t: match_roughness(y, t)[2] for t in TAUS}
    crit = {t: ald_criterion(q[t], t) for t in TAUS}
    modes = {t: kde_mode(q[t]) for t in TAUS}
    t_fit, t_mode = max(TAUS, key=crit.get), min(TAUS, key=lambda t: abs(modes[t]))
    est.update({f"qHP{int(t*100)}": q[t] for t in TAUS})
    est["CBO"] = cbo
    print(end, "likelihood rule picks", t_fit, "criterion", {t: round(crit[t], 4) for t in TAUS})
    print(end, "mode rule picks", t_mode, "modes", {t: round(modes[t], 2) for t in TAUS}, "UC", info)
    for name, e in est.items():
        e, c = e[s], cbo[s]
        rows.append(dict(sample=end[:4], gap=name, mean=e.mean(), sd=e.std(), skew=skew(e), share_pos=(e > 0).mean(),
                         min=e.min(), max=e.max(), corr_cbo=np.corrcoef(e, c)[0, 1], rmse_cbo=np.sqrt(((e - c) ** 2).mean()),
                         rule="likelihood" if name == f"qHP{int(t_fit*100)}" else ("mode" if name == f"qHP{int(t_mode*100)}" else "")))
df = pd.DataFrame(rows)
df.to_csv(Path(__file__).resolve().parent.parent / "results" / "us" / "us_rules_check.csv", index=False, float_format="%.4f")
pd.set_option("display.width", 200)
print(df.round(3).to_string(index=False))
