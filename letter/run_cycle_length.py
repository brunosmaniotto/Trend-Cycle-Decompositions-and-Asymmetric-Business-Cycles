"""Cycle length. The persistence of the driver z is varied with its standard deviation
held at the calibrated value, so designs differ only in how long slumps last.
Feasible rules only (HP 1600; quantile and expectile HP matched to its roughness).
Usage: python run_cycle_length.py [n_rep]"""
import sys
from dataclasses import replace

import numpy as np
import pandas as pd

from qhp import feasible
from qhp.dgp import Calibration

n_rep = int(sys.argv[1]) if len(sys.argv) > 1 else 300
base = Calibration()
out = []
for rho in (0.0, 0.5, 0.8, 0.97):
    cal = replace(base, rho=rho, sigma_eps=base.sd_z * np.sqrt(1.0 - rho ** 2))
    s = feasible.run("i2", (0.0, 0.5, 1.0), n_rep=n_rep, cal=cal, tag=f"cyclelength_rho{int(round(rho*100)):02d}")
    s.insert(0, "rho", rho)
    out.append(s)
    print(rho, "done", flush=True)
pd.concat(out).to_csv("results/cycle_length.csv", index=False, float_format="%.5f")
