"""Run the simulations. Usage: python run_mc.py [main|feasible|robust|quick]

main      fit-by-penalty comparison with oracle and feasible smoothing parameters,
          I(2) trend, T = 304, 1,000 replications (about 50 minutes on 4 cores)
feasible  feasible rules only, with end-of-sample errors and the expectile variant,
          same seeds as main (about 10 minutes)
robust    other trends, a shorter sample, and a cycle with added noise, 300 replications each
quick     20 replications of two designs, for a smoke test
"""
import sys
from dataclasses import replace

from qhp import feasible
from qhp.dgp import Calibration
from qhp.montecarlo import run

mode = sys.argv[1] if len(sys.argv) > 1 else "main"
if mode == "main":
    run("i2", [0.0, 0.25, 0.5, 0.75, 1.0], n_rep=1000)
elif mode == "feasible":
    feasible.run("i2", n_rep=1000)
elif mode == "robust":
    k = (0.0, 0.5, 1.0)
    feasible.run("linear", k, n_rep=300)
    feasible.run("rw", k, n_rep=300)
    feasible.run("i2", k, T=120, n_rep=300)
    feasible.run("i2", k, n_rep=300, cal=replace(Calibration(), sigma_u=0.5), tag="feasible_i2_T304_noise05")
    run("linear", k, n_rep=300)
    run("rw", k, n_rep=300)
elif mode == "quick":
    run("i2", [0.0, 1.0], n_rep=20, out_dir="results_quick")
    feasible.run("i2", (0.0, 1.0), n_rep=20, out_dir="results_quick")
else:
    raise SystemExit(f"unknown mode {mode}")
