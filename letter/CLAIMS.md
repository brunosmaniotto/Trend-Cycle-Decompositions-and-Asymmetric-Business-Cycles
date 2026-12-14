# Claims and the result behind each

**Superseded (13 December 2026).** This table belongs to the first, short version of 12 December. In the paper the list of claims is the text itself: every number is a `\N{key}` that `paper/make_paper.py` resolves from a file in `results/`, and the test `every_number_in_the_paper_comes_from_a_result_file` fails if one is not. The table below is kept as the record of the first version.

State after fix pass 1 (December 12, 2026). A claim enters the letter only if its row
points to a file in `results/` that the code in this folder regenerates.

Simulation numbers are trend RMSE relative to the HP filter at 1600, main design
(`python run_mc.py main` and `feasible`): 1,000 replications, 304 quarters. kappa is the
asymmetry of the cycle, from 0 (symmetric) to 1 (output never above trend). "qHP" is the
quantile HP filter of Yamada (2023): check-loss fit at quantile tau, HP's quadratic penalty,
smoothing parameter set by matching the roughness of the HP trend at 1600.

| # | Claim | Numbers | File |
| --- | --- | --- | --- |
| 1 | A quadratic fit term forces the gap to sum to zero and to be orthogonal to time, for any smoothing parameter and any penalty on differences of the trend. The mean trend error equals the mean true gap | Mean trend error of HP, the l1 trend filter and the OLS line equals the mean true gap at every kappa (−0.917 at kappa = 1) | proof in the report; `tests/test_filters.py`; `results/mc_i2_T304_summary.csv`, column `bias` |
| 2 | A check-loss fit at tau leaves at most a share tau of gaps negative and at most 1 − tau positive (Yamada 2023, Theorem 3.1) | U.S., tau = 0.8: 77.3 percent negative, 5.3 percent zero, 17.4 percent positive | `tests/test_filters.py`; `results/us_gap_stats.csv` |
| 3 | Under plucking no smoothing parameter rescues HP | kappa = 1: 0.98 at the best value on a grid from 10 to 1e8 | `results/mc_i2_T304_summary.csv`, `mc_i2_T304_lambda_curves.csv` |
| 4 | The fit term carries the gain, the penalty norm none | kappa = 1, each at its best smoothing parameter: square-square 0.98, square-abs 1.00, median-square 0.89, median-abs 0.91 | `results/mc_i2_T304_summary.csv`, rule `oracle` |
| 5 | The median is not enough; a quantile above one half is | kappa = 1: 0.92 (tau 0.5), 0.73 (0.65), 0.57 (0.8), 0.46 (0.9) | `results/feasible_i2_T304.csv` |
| 6 | The gain is more than a level shift | HP shifted so that 80 percent of gaps are negative: 0.78 at kappa = 1, 0.87 at 0.75. qHP at 0.8: 0.57 and 0.70 | `results/feasible_i2_T304.csv` |
| 7 | The filter is a bet on asymmetry | tau = 0.8 by kappa (0, 0.25, 0.5, 0.75, 1): 1.15, 1.04, 0.89, 0.70, 0.57. Break-even near kappa = 0.3 | `results/feasible_i2_T304.csv` |
| 8 | The gain holds at the last observation | tau = 0.8, error at the last observation relative to HP's: 1.11, 1.03, 0.92, 0.79, 0.70. Dissertation L1-HP: 1.9 to 2.6 | `results/feasible_i2_T304.csv`, columns `end_*` |
| 9 | On U.S. GDP the tau = 0.8 trend passes through the business-cycle peaks | Mean gap at 11 NBER peaks: +1.38 HP, −0.25 qHP 0.8. At 12 troughs: −3.52 and −5.27. Mean gap −1.30 | `results/us_turning_points.csv`, `us_gap_stats.csv` |
| 10 | The qHP gap is as stable as the HP gap | Start in 1960 instead of 1949, largest change: 0.91 (qHP 0.8), 1.49 (HP), 6.45 (L1-HP). RMS quasi-real-time revision: 1.13, 1.40, 3.87 | `results/us_sample_start.csv`, `us_quasi_real_time.csv` |
| 11 | HP is closer to the CBO gap | Correlation 0.81 (HP), 0.78 (tau 0.5), 0.75 (tau 0.8); RMSE 1.38, 1.44, 1.88. CBO gap negative in 53 percent of quarters, mean −0.21 | `results/us_gap_stats.csv` |

Robustness of claim 7 (tau = 0.8 at kappa = 0, 0.5, 1; 300 replications): 120 quarters
1.15, 0.91, 0.57; white noise of sd 0.5 added to the cycle 1.19, 0.95, 0.63; random-walk
trend 1.20, 0.99, 0.73; deterministic linear trend 1.17, 0.90, 0.58
(`results/feasible_*.csv`).

## Not claimed

- That the estimator is new. It is Yamada (2023).
- That the zero-mean property of HP is new. Aiyar and Voigts (2025) prove it for HP.
- That the quantile gap is closer to the CBO gap, in any sample.
- Anything about the Phillips curve, the Taylor rule, forecasting, other countries, or inference.
