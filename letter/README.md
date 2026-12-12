# Letter: code and results

This folder holds the code for the short version of the paper. It was written from
zero in December 2026 and does not import anything from `../code`, which is the
dissertation pipeline and is left as it was. The only place the old code is touched is
one test, which checks that the rebuilt filter reproduces the old one.

## What is here

| Path | Content |
| --- | --- |
| `qhp/filters.py` | HP filter, the three other fit-by-penalty combinations, the asymmetric least-squares variant, and the roughness-matching rule for the smoothing parameter |
| `qhp/dgp.py` | Simulated series: smooth stochastic trend plus a cycle whose asymmetry is one parameter |
| `qhp/calibration.py` | Calibration of the simulated series to CBO potential and the CBO gap |
| `qhp/montecarlo.py` | Fit-by-penalty comparison with oracle and feasible smoothing parameters |
| `qhp/feasible.py` | Feasible rules only, whole-sample and end-of-sample errors |
| `qhp/us.py` | U.S. gaps, comparison with CBO, sample-start and quasi-real-time checks |
| `tests/` | Verification of the filters, the two sign properties, the calibration and the simulated moments |
| `data/` | Pinned U.S. data, with its vintage |
| `results/` | Every number quoted in `CLAIMS.md`, as CSV or JSON |
| `CLAIMS.md` | What the letter can claim, and the file behind each claim |
| `CHANGELOG.md` | Each change, tied to the review finding it answers |

## Running it

```bash
pip install -r requirements.txt        # Python 3.13
python -m pytest tests -q              # 22 checks, a few seconds
python -m qhp.calibration              # results/calibration.json
python -m qhp.us                       # results/us_*.csv, about one minute
python run_mc.py main                  # about 50 minutes on 4 cores
python run_mc.py feasible              # about 10 minutes
python run_mc.py robust                # about 30 minutes
python make_figures.py                 # figures/*.png
```

All commands run from this folder. Simulations are seeded per replication, so the
results do not depend on the number of cores.

## Conventions

- Series are 100 times the log level, so gaps are in percent.
- The check loss is rho_tau(u) = u (tau - 1{u < 0}). At tau = 0.5 it is half the
  absolute value, so the dissertation's L1-HP filter at lambda = 600 is
  `trend_filter(y, 300, fit="check", penalty="abs", tau=0.5)` here.
- Trend RMSE and cycle RMSE are the same number, because the cycle error is minus the
  trend error. The tables say trend RMSE throughout.
- A solver that does not report an optimum raises `FilterError`. Simulation code counts
  these and writes them to a `*_failures.csv` file. Nothing is replaced by a missing value.
