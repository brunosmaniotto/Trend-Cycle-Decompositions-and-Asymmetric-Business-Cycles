"""Loss on the cycle by penalty on the trend, each at its best smoothing parameter.

Three fits (square, check at 0.5, check at 0.8) by two penalties (square, absolute value),
on a smoothly drifting trend ("i2") and a trend with rare breaks in growth ("breaks"),
for symmetric, half-plucked and fully plucked cycles. Results go to results/grid/ so the
main tables are not overwritten. Usage: python run_loss_by_penalty.py [n_rep]"""
import sys

from qhp import montecarlo

montecarlo.ORACLE_SPECS = [
    ("sq / sq (HP)", "square", "square", None),
    ("sq / abs", "square", "abs", None),
    ("check50 / sq", "check", "square", 0.5),
    ("check50 / abs", "check", "abs", 0.5),
    ("check80 / sq", "check", "square", 0.8),
    ("check80 / abs", "check", "abs", 0.8),
]
n_rep = int(sys.argv[1]) if len(sys.argv) > 1 else 200
for trend in ("i2", "breaks"):
    s, meta = montecarlo.run(trend, (0.0, 0.5, 1.0), n_rep=n_rep, out_dir="results/grid")
    print(trend, meta["n_failures"], meta["seconds"], flush=True)
