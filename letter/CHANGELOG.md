# Change log, fix pass 1 (December 12, 2026)

Branch `claude/project-thread-ma1ajv`, on top of commit 83a0534. Every entry names the
finding it answers. Findings marked R come from the December 12 review, findings marked A
from the November 16 repository audit, and findings marked N were found in this pass.

Nothing under `code/`, `manuscript/` or `run_replication.py` was edited. All changes are
additions under `letter/`.

## Changes

| # | Finding | Change | Where | Check |
| --- | --- | --- | --- | --- |
| 1 | R: the L1-HP result is a straight-line effect; every asymmetric DGP has a linear true trend | New simulated series with a stochastic trend as smooth as CBO potential. An OLS line is a benchmark in every design | `qhp/dgp.py`, `qhp/montecarlo.py` | OLS line has 5 to 7 times the RMSE of HP in the main design |
| 2 | R: oracle smoothing parameters sit on grid edges (10 and 4000) | Log grids of 13 to 15 half-decade points per filter. The summary flags any optimum on an edge | `qhp/montecarlo.py` (`GRIDS`) | No optimum on an edge in any design |
| 3 | R: the gain comes from the fit term, not the penalty norm | All four fit-by-penalty combinations are implemented and run at their own best smoothing parameter | `qhp/filters.py` (`trend_filter`) | 2 by 2 in `results/mc_i2_T304_summary.csv` |
| 4 | R: no Monte Carlo standard errors; 20 to 50 replications in places | 1,000 replications in the main design, 300 in robustness designs. Standard errors on every mean and on the paired difference to HP | `qhp/montecarlo.py`, `qhp/feasible.py` | Columns `rmse_se`, `diff_se` |
| 5 | R, A F-0048: solver failures become missing values without a count | Filters raise `FilterError`. Simulation code counts failures and writes them to a file | `qhp/filters.py`, `*_failures.csv` | 0 failures in 410,000 solves in the main design |
| 6 | N: the quantile HP programme stalls in its primal form when the smoothing parameter exceeds about 10,000 (123 failures in the first run) | The filter is solved through its dual, which is well scaled for every smoothing parameter | `qhp/filters.py` (`_qhp_dual`) | Same solution as the primal to 1e-6 where both solve. Test at 1e7 |
| 7 | R: the L1 smoothing parameter of 600 is called cross-validated in `config.py` and smoothness-matched in the paper | One rule, stated in code: the quantile HP trend gets the same sum of squared second differences as the HP trend at 1600, series by series | `qhp/filters.py` (`match_roughness`) | Test: matched to 0.1 percent, and the rule makes the filter scale-equivariant |
| 8 | R: HP is closer to the CBO gap than L1; the abstract says the opposite | U.S. comparison rebuilt and reported as it comes out, on the whole sample and without 2020 to 2021 | `qhp/us.py`, `results/us_gap_stats.csv` | See `CLAIMS.md`, claim 7 |
| 9 | N: the CBO gap was a percent deviation and the filter gaps were log deviations, which differ by up to 0.4 points at −9 percent | All gaps are 100 times log deviations | `qhp/us.py` (`load`) | |
| 10 | R: CBO comparison on the 1949 sample, Taylor rule and Phillips curve on the 1960 sample | One sample, 1949Q1 to 2024Q4. Sensitivity to a 1960 start is a reported check | `qhp/us.py`, `results/us_sample_start.csv` | |
| 11 | R: the L1 gap moves by up to 6 points with the sample start; revisions were measured across vintages | Sample-start and quasi-real-time checks for every filter, at fixed dates | `results/us_sample_start.csv`, `results/us_quasi_real_time.csv` | |
| 12 | R: no data vintage is pinned (A F-0079, Q-0061, Q-0221) | GDP, CBO potential and the recession indicator from the March 6, 2026 download are committed | `data/us_gdp_cbo.csv`, `data/README.md` | GDP column equals the processed FRED file on all 260 shared quarters |
| 13 | R: requirements give lower bounds only | Exact versions pinned for the letter | `requirements.txt` | |
| 14 | R: "cycle RMSE" in the text, trend RMSE in the tables | The two are the same number. Code and outputs say trend RMSE and the README states the identity once | `README.md` | |
| 15 | A Q-0107: simulations draw from global random state with no seed | One generator per replication, seeded by (seed, replication). The same draws are used for every asymmetry level | `qhp/montecarlo.py`, `qhp/dgp.py` | Results do not depend on the number of cores |
| 16 | July plan, phase 1: filters rebuilt from zero and verified | HP against statsmodels; the three convex programmes against cvxpy; the rebuilt L1-HP against the old function; both against the stored March gaps | `tests/test_filters.py` | 22 tests pass. HP differs from the stored gap by 4e-10, L1-HP by 1.4e-5 |

## Findings confirmed again in the old code and left as they are

These sit in parts of the dissertation pipeline that the letter does not use. They were
re-checked in this pass by running the code at commit 83a0534.

| Finding | Check in this pass | Status |
| --- | --- | --- |
| The HANK simulation has a true cycle of exactly zero | `HANKModel().simulate(200, 50)` returns a cycle with maximum absolute value 0.0 | Not fixed. The mechanism simulations leave the letter |
| The plucking mechanism model discards its stochastic potential | Returned potential is exactly linear; the cycle has a standard deviation of 0.0016 on a level of 100 | Not fixed, same reason |
| Bootstrap cycle bands are percentiles of resampled cycles, not centred on the estimate | `code/utils/bootstrap.py`, lines 264 to 283 | Not fixed. No inference in the letter |
| Bootstrap replaces a failed replicate with the original fit | Same file, lines 269 to 272 | Not fixed |
| Oracle grids stop at 10 and 4000 | `code/simulations/sensitivity.py`, lines 247 and 368 | Superseded by change 2 |
| `config.py` calls 600 cross-validated | Line 9 | Not edited. Superseded by change 7 |
| README counts 12 DGPs and 9 mechanisms; the paper reports six and eight | `README.md` | Not edited |

## Known limits of the new code

- The asymmetric least-squares variant (`expectile_hp_filter`), a side column in
  `feasible.py`, did not converge in 7 of 900 runs of the linear-trend design. The
  failures are counted in `n_failed`. The HP, quantile HP and L1-HP filters had none in
  any design.
- In the linear-trend design the best smoothing parameter is the largest on the grid for
  every filter, because the true trend is a straight line. The summary flags these rows.

## Added after the first report (2026-12-12): Hamilton's regression filter

Bruno asked whether the dissertation's Hamilton result still holds. `qhp/hamilton.py` rebuilds
the filter (least squares, least absolute deviations, quantile regression) and
`qhp/hamilton_mc.py` runs it on the same simulated series as the other filters. The
least-squares cycle equals the legacy `l2_hamilton_filter` exactly and the LAD objective
agrees to 1e-8. Results are in `results/hamilton_*.csv` and `results/us_hamilton.csv`.

- The dissertation's number holds: LAD and least squares give nearly the same Hamilton cycle
  (cycle RMSE within 3 percent in every design; correlation 0.99 on U.S. GDP).
- The dissertation's reading does not hold. It concluded that Hamilton's filter "avoids the
  problem altogether". The least-squares cycle has mean zero in every sample because the
  regression has a constant, so its mean error equals the mean of the true gap, as for HP
  (0.90 at kappa = 1). LAD centres the median instead, which changes little.
- Hamilton's cycle is close to symmetric (skewness 0.12 at kappa = 1) when the true cycle
  has skewness -1.59. HP keeps about half of the skewness (-0.76).

## Not done in this pass

- No paper text was written or changed.
- The old pipeline was not re-run end to end. FRED cannot be reached from the cloud machine.
- The 24 open questions of the November audit were not answered. Three are settled by the
  rebuild for the letter's purposes (seeds, data vintage, origin of the smoothing parameter).
  The rest concern modules the letter does not use.

## Simulated-series section, 1,000 series per design (2026-12-12)

- `qhp/dgp.py`: `simulate_ms`, the unobserved-components process of Donayre (2023): random walk
  with drift plus a Markov-switching AR(1) cycle, his parameter values as defaults.
- `qhp/uc.py`: unobserved-components filter (Clark 1987) by maximum likelihood, two starting
  points, fits with a unit-root cycle rejected.
- `qhp/simsection.py`: the section's run. 32 designs (asymmetry, cycle length, trend process,
  Donayre's process) by four filters (HP, Baxter-King, Hamilton, unobserved components), all
  statistics on the quarters where every filter is defined. Output in `results/sim/`.
- Unobserved components failed on 9 of 32,000 series (both starts ended at a unit-root cycle).
  They are counted in the `failed` column of `results/sim/summary.csv` and left out of its averages.
- Each worker is limited to one linear-algebra thread. Without the limit the first run did not
  finish one design in ten minutes; with it a design takes about a minute on four cores.
- 99 series were recomputed with `simsection.refresh()` after the unit-root rule was added. A
  rerun of 20 stored series reproduced them to 5e-7 (the rounding of the CSV files).
- Tests: 26 pass (three added).

## Structural models: New Keynesian model with and without the zero lower bound (2026-12-12)

- `qhp/nk.py`: three-equation New Keynesian model driven by a natural-rate shock. Without the
  bound the grid solution equals the textbook linear one. With the bound the model is solved
  globally by time iteration on a 201-point Rouwenhorst grid. Errors in the Euler equation for
  the continuous shock, by Gauss-Hermite quadrature, are below 0.02 percent of output.
- A first version found the binding states by guess and verify. It cycled for every calibration
  and was replaced. Time iteration converges when an equilibrium exists and diverges when it
  does not; `solve` raises in that case. No equilibrium exists at persistence 0.9 with the
  other parameters as set, nor at 0.8 with shock sd 0.6 or more.
- Parameters: beta .99, sigma 1, kappa .024, rule coefficients 1.5 and .125, steady-state
  nominal rate 100 (1/beta - 1) = 1.01 percent a quarter. Designs: base (persistence .8, shock
  sd .5, at the bound in 8 percent of quarters), severe (.85, .35, 15 percent, close to the
  largest variance with an equilibrium), tech (base with a quarter of the natural-rate variance
  from stationary technology).
- `qhp/modelsection.py`: the section's run, six designs (three with the bound, each with a twin
  without it on the same shocks), 1,000 series, four filters, two targets (deviation from trend
  and the model's gap). Output in `results/models/`.
- `qhp/simsection.py`: the statistics moved into a function `score`, shared with the models
  run. A rerun of 12 stored series reproduced the stored values to 5e-7.
- With the bound the mean gap is between -0.02 and -0.07: the Phillips curve gives
  E x = (1 - beta) E pi / kappa. The bound skews the gap and leaves its mean near zero.
- Tests: 30 pass (four added).

## Structural models: downward nominal wage rigidity (2026-12-13)

- `qhp/dnwr.py`: the labour market of Schmitt-Grohe and Uribe (2016) (fixed labour supply,
  competitive firms, nominal wage growth with a floor) with the Euler equation, shock and
  interest-rate rule of `qhp/nk.py` and flexible prices. Two states (inherited real-wage
  overhang, natural rate), global solution by time iteration.
- Simulation solves each period's problem again from the stored expectation functions
  instead of interpolating the policy functions. A first version interpolated the policies
  across the kink: the wage floor was slack and employment below full in up to 6 percent of
  quarters, and the share of quarters with the floor binding moved with the grid (0.52 and
  0.48 on two grids). With the period solved exactly the share is 0.460 on both grids and the
  Euler error is about 0.01 percent of output.
- Designs: delta (the rate at which the full-employment wage rises above the floor) 2, 1 and
  0.5 percent a quarter, shock persistence 0.8, shock sd 1. Mean gap -0.56, -1.30, -1.90;
  floor binding in 27, 46, 57 percent of quarters. The gap is never positive.
- Limit: prices are flexible, so inflation has a sd of 1.7 to 2.1 percent a quarter.
- `qhp/modelsection.py`: three designs added (nine in all). Tests: 31 pass (one added).

## Structural models: plucking (2026-12-13)

- `qhp/plucking.py`: search and matching with downward nominal wage rigidity, the model of
  Dupraz, Nakamura and Steinsson (2025) without match heterogeneity (one productivity level,
  exogenous separations). Monthly, averaged to quarters. Their published model has
  match-specific productivity and endogenous separations and was not rebuilt.
- Parameters from their Table 2 (beta, eta, c, z, rho_a, inflation). Separation rate,
  bargaining power and productivity sd calibrated to their three targets with
  `scratch/plucking_calibration.py` (600,000 months): delta 0.0305, gamma 0.409, sd 0.0150,
  giving mean unemployment 5.70, sd 1.60, exit rate 2.00. Their values for the published model
  are gamma 0.43 and sd 1.5 percent.
- Differences from their reported numbers: unemployment without shocks is 3.5 percent here and
  3.1 in the paper; with shocks 50 percent larger mean unemployment is 15.5 here and 12.3 there.
- With zero inflation the model has no stationary equilibrium with employment: the real wage
  never falls and hiring stops. Designs use inflation of 2, 3 and 4 percent a year.
- The gap to the flexible-wage economy is negative in every month, also when the floor is
  slack, because firms hire less when wages may be stuck later.
- `qhp/modelsection.py`: three designs added (twelve in all). The two scratch checks of the
  repair now score against the deviation from trend, which is the gap in the other models.
- Tests: 32 pass (one added).

## Structural models: the plucking model as published (2026-12-13)

- `qhp/dns.py`: Dupraz, Nakamura and Steinsson (2025, JME 152) as published: match-specific
  productivity, endogenous separations, wage floor on ongoing and hiring wages. Built from the
  paper and its online appendix B, printed parameters (their Table 2), grids as in the
  appendix (11 points for A, 201 for x, 401 for the wage). `qhp/plucking.py` (the version
  without match heterogeneity) stays as a simpler comparison.
- Verification against the paper, with the authors' own statistics (median over samples of
  866 months; port of their findpeaksandtroughs.m, contractionsexpansions.m, truncation.m and
  dopluckingregressions.m in `turning_points` and `cycle_statistics`):

  | | Paper | Here |
  |---|---|---|
  | Flexible wages: unemployment mean, sd, exit rate | 5.7, 1.6, 2.0 | 5.70, 1.61, 2.01 |
  | Flexible wages: expansion on contraction, slope and R2 | 0.35, 0.16 | 0.33, 0.13 |
  | Flexible wages: contraction on expansion, slope and R2 | -0.04, 0.07 | -0.05, 0.05 |
  | Flexible wages: speed (points a year), duration (months) | 1.56, 1.56; 35.8, 36.1 | 1.67, 1.66; 32.9, 34.5 |
  | Steady-state unemployment, wage-floor parameters | 3.1 | 3.10 |
  | Wage floor: unemployment mean, sd, exit rate | 5.7, 1.6, 2.0 | 5.81, 1.50, 1.99 |
  | Wage floor: expansion on contraction, slope and R2 | 0.64, 0.42 | 0.61, 0.39 |
  | Wage floor: contraction on expansion, slope and R2 | -0.05, 0.04 | -0.03, 0.03 |
  | Wage floor: speed of expansions, contractions | 2.53, 4.56 | 2.71, 4.87 |
  | Wage floor: duration of expansions, contractions | 27.4, 18.3 | 24.9, 16.7 |
  | Wage floor, shocks 50 percent larger: mean unemployment | 12.3 | 12.4 |

  Flexible wages: 600 samples. Wage floor: 300 samples. The paper uses 5,000.
- Three things had to be learned from the authors' replication package
  (eml.berkeley.edu/~enakamura/papers/pluckingReplication.zip, read 2026-12-12, not run: no
  Matlab here), because the paper does not state them:
  1. Productivity A is simulated as a continuous AR(1) and the solution is interpolated
     between the 11 grid points. Simulating A as the 11-state Markov chain gives unemployment
     a sd of 3.6 instead of 1.6, because every move of the chain is a jump of three
     innovation standard deviations and the wage floor binds hard at each.
  2. The calibration targets are moments over whole samples; the statistics of Table 3 leave
     out expansions and contractions of 6.5 points or more.
  3. In simulate.m the value of a match (for the firing decision and for vacancy posting) is
     read at the current wage on a grid that the solution defines over last month's wage, so
     a wage held up by the floor is valued as if eroded by one more month of inflation. This
     differs from equations (B.3)-(B.4) and (13)-(14). `floor_path(..., as_coded=True)`
     reproduces it and gives the column above. Built from the equations alone
     (`as_coded=False`) the model gives unemployment 6.08, sd 1.76, exit rate 2.04, slopes
     0.63 and -0.03, speeds 3.54 and 6.91, durations 17.9 and 10.9; with gamma 0.425 and
     sigma_a 1.455 percent, inside the rounding of the printed 0.43 and 1.5, it gives 5.72,
     1.58, 1.99. This reading of their code was not confirmed with the authors.
- Not reproduced from their code: the wage grid (theirs runs from 1 - 4(sigma_a + sigma_x) to
  1 + 4(sigma_a + sigma_x), step 0.0006; here from the lowest to the highest Nash wage, step
  0.0002) and their conventions at grid nodes. These are the likely source of what is left
  (durations 9 percent shorter than printed).
- An earlier error in this file's first draft, found by this check: none of the equations,
  but the first simulation used the Markov chain for A (item 1).
- `qhp/modelsection.py`: designs dns_pi2, dns_pi3, dns_pi4 (as_coded, printed parameters;
  2 percent inflation is the paper's). Natural output is the flexible-wage economy with the
  same bargaining power and the same shocks.
- Tests: 33 pass (one added).
- Runs on the published model (2026-12-13): `results/models/raw_dns_pi{2,3,4}.csv`, 1,000 series
  each. Deviation from trend: mean -2.80, -1.49, -0.99 at 2, 3, 4 percent inflation; HP RMSE
  3.60, 2.66, 2.41 (see summary.csv for the other filters). Exploratory, 200 series:
  `scratch/models_tuning_check_dns.csv` (likelihood rule takes 30, 16, 12 percent off HP's
  RMSE; mode rule 11, 7, 6) and `scratch/models_repair_check_dns.csv`.

## Structural models: Abbritti and Fahr (2013) as published (2026-12-13)

- `qhp/perturb.py` (new): second-order perturbation of a model written as
  E f(y', y, x', x) = 0 (Schmitt-Grohé and Uribe 2004), with exact derivatives from a small
  forward-mode differentiation class, the first order by generalised Schur decomposition, and
  the pruned simulation of Kim, Kim, Schaumburg and Sims (2008). No dependency beyond numpy
  and scipy. Tested on the growth model with log utility and full depreciation, whose
  decision rules are known in closed form.
- `qhp/abbritti_fahr.py` (new): Abbritti and Fahr (2013, JME 60(7)), built from the working
  paper (ECB WP 1321, equations (1) to (11), Table 4): search frictions, capital, Rotemberg
  prices, an asymmetric (Linex) cost of adjusting nominal wages, Nash bargaining over wages and
  hours. Printed parameters. The published JME text was not available; the working paper was.
- The paper solves the model by second-order approximation, and with psi = 35,000 that
  approximation IS the model: the exact cost function differs from its second-order expansion
  a fraction of a percent away from the steady state (the expansion's marginal cost of a wage
  rise turns negative above 0.14 percent a quarter over the steady-state rate). Only the
  curvature phi_w and the third derivative psi of the cost enter. Without pruning the
  simulation explodes within 40 quarters, so the authors must have pruned.
- Cross-check with Dynare 6.0 under Octave 8.4 (`scratch/abbritti_fahr.mod`, my transcription
  of the same equations, run once in the cloud container): same eigenvalues, and on Dynare's
  own shocks the Python paths equal Dynare's to 1e-11 over 100,200 quarters
  (`tests/data/abbritti_fahr_dynare.csv` keeps the first 60). Dynare is not needed to run
  anything. This checks the solver, not my reading of the paper.
- Verification against the paper, `scratch/abbritti_fahr_check.py`, 100,000 quarters,
  HP-filtered logs (their Table 5) and skewness of annual log changes (their Table 6):

  | | Paper, DNWR | Here | Paper, symmetric | Here |
  |---|---|---|---|---|
  | sd output | 1.26 | 1.22 | 1.17 | 1.13 |
  | sd wage inflation | 0.82 | 0.78 | 0.32 | 0.31 |
  | sd inflation | 0.47 | 0.46 | 0.47 | 0.45 |
  | sd real wage | 0.93 | 0.88 | 0.50 | 0.49 |
  | sd unemployment | 4.59 | 4.46 | 3.94 | 3.81 |
  | sd hours | 0.83 | 0.78 | 0.70 | 0.65 |
  | sd employment | 0.47 | 0.46 | 0.39 | 0.38 |
  | sd vacancies | 10.67 | 10.13 | 8.97 | 8.57 |
  | sd investment | 3.81 | 3.44 | 3.60 | 3.25 |
  | corr with output: wage inflation, inflation, real wage | 0.16, 0.39, -0.11 | 0.16, 0.37, -0.09 | 0.74, 0.49, 0.39 | 0.73, 0.46, 0.42 |
  | corr with output: unemployment, hours, investment | -0.83, 0.73, 0.69 | -0.82, 0.71, 0.67 | -0.83, 0.68, 0.65 | -0.82, 0.66, 0.62 |
  | skewness: output, employment, unemployment | -0.36, -0.56, 0.54 | -0.36, -0.51, 0.49 | about 0 | -0.01, 0.05, -0.05 |
  | skewness: wage inflation, inflation, real wage | 1.06, 0.48, 0.12 | 1.24, 0.47, 0.16 | about 0 | 0.04, 0.07, 0.01 |
  | skewness: vacancies (level), investment, hours | -0.59, -0.08, -0.06 | -1.26, -0.10, -0.04 | about 0 | 0.04, -0.05, 0.01 |
  | corr of wage and price inflation | 0.40 | 0.50 | | 0.77 |

  Standard deviations are 2 to 6 percent below the printed ones (investment 10 percent) in
  both versions, with ratios to output and correlations within 0.03 (investment: 2.81 against
  3.02). The differences are not sampling error and do not come from approximating in logs
  instead of levels (tried) or from pruning. An investment cost of 5 instead of the printed 6
  brings every standard deviation within 3 percent; the paper says the preference shock was
  set to hit the output sd, and the printed 1.2 percent is rounded. Not resolved, and no code
  from the authors was found. Two misses that are larger: the skewness of vacancies and the
  correlation of wage and price inflation (the target that psi was chosen for).
- Typo noted: Table 4 prints 0.3 for the production function; the text gives the elasticity of
  output to hours as 0.7. The rule's response to output growth is zero in the baseline. Trend
  inflation is not stated and is immaterial if the wage cost is centred at steady-state wage
  growth (assumed).
- Output gap, defined as in Aiyar and Voigts (2019): output against the economy with flexible
  prices and wages and the same shocks. At the published shocks: mean -0.30, sd 1.02, skewness
  -1.35, positive in 44 percent of quarters; natural output has a sd of 2.65 around its steady
  state (technology shocks, autocorrelation 0.95), so the deviation of output from trend is
  mostly natural output and close to symmetric. With symmetric wage costs the gap has mean
  -0.10 and no skewness. Without the monetary shock the gap sd is 0.60; Aiyar and Voigts
  report 0.55 for "the original shock calibration" of their version.
- Aiyar and Voigts' own exercise is NOT reproduced. They use a risk-premium shock in place of
  the preference shock, no monetary shock, and set the shocks to a gap sd of 1.77 and
  autocorrelation 0.61 and a natural-output sd of 0.3. Doing the same here (`AV_SHOCKS`:
  rho_b 0.84, sd_b 0.26 percent, sd_z 0.06 percent) gives a mean gap of -0.60 over 100,000
  quarters; they report -1.02 and a shock sd of 33 basis points. Matching annual moments
  instead gives -0.66. Their steady-state output ("around 2") is the same as here (2.07).
  Their version of the model may be the JME one and their code is not public as far as I
  could find. The design `af_av` is therefore ours, in their manner.
- `qhp/modelsection.py`: designs af_base and af_av (17 designs). Results, 1,000 series each,
  `results/models/raw_af_{base,av}.csv`. af_base: level miss 0.28 for every filter; against the
  model gap HP has RMSE 1.04 with a gap sd of 0.98 (correlation 0.62, technology leaks into
  the cycle), Hamilton 2.55; against the deviation from trend HP 2.51, Hamilton 3.25. af_av:
  mean -0.58, sd 1.76, skewness -1.37; RMSE HP 1.09, Baxter-King 1.42, Hamilton 2.29,
  UC 1.19; level miss 0.58 to 0.61; HP keeps 80 percent of the skewness, Hamilton 20; the
  filters call 52 to 57 percent of quarters positive (truth 44).
- Exploratory, 200 series (`scratch/models_tuning_check_af.csv`, `models_repair_check_af.csv`),
  RMSE against the deviation from trend. af_av: HP 1.12, quantile HP at 0.65 0.83, at 0.80
  0.96, at 0.95 1.35; mode rule 0.85, oracle 0.78, likelihood rule 1.13 (it picks 0.80 to 0.95
  in 96 percent of series: it reads the skewness as a displaced centre, as it did at the zero
  lower bound). af_base: no quantile helps (HP 2.51, likelihood rule 2.58, mode rule 2.53).
  So the two rules rank in the opposite order to the plucking model, where the likelihood rule
  did better.
- Tests: 35 pass (two added; the three new or affected ones were run after the change, the
  other 32 were not rerun because nothing they use changed).

## Structural models: the wage floor as published, Schmitt-Grohé and Uribe (2016) (2026-12-13)

- `qhp/sgu.py` (new): the small open economy of Schmitt-Grohé and Uribe (2016, JPE 124(5)) under
  a currency peg, baseline case of equal intra- and intertemporal elasticities. Traded
  endowment and country interest rate follow the VAR(1) estimated on Argentine data; debt by
  value function iteration on 21 x 11 x 501 points; the wage is max(gamma x last wage,
  full-employment wage) and hours fall when the floor binds. The natural economy is the
  optimal exchange-rate policy (full employment), which shares debt and traded consumption
  with the peg in this case. `qhp/dnwr.py` (the same labour market inside a New Keynesian
  demand side) stays as the stylised comparison.
- Sources: the authors' slides for chapter 9 of their book
  (columbia.edu/~mu2166/book/dnwr/slides_dnwr.pdf: model, calibration table, grids, driving
  process, Table 9.4) and the paper's online appendix. NOT available: the JPE text itself and
  the authors' code archive usg_dnwr.zip (the server refused the download), so their
  discretised driving process (tpm.mat) is replaced by my implementation of their simulation
  approach (grids of plus and minus sqrt(10) standard deviations, 5 million draws; 155 of the
  231 grid points are ever visited). The half-width is from memory of their 2009 note, not
  from a source read in this pass.
- Verification. Driving process: sd of traded output 11.8 percent, of the interest rate 6.5
  percent a year, correlation -0.85 (their slide: 12, 6, -0.86). Mean unemployment under the
  peg, their Table 9.4, 400,000 quarters here:

  | gamma | 0.995 | 0.99 | 0.98 | 0.97 | 0.96 |
  |---|---|---|---|---|---|
  | Authors | 19.5 | 11.7 | 8.9 | 5.6 | 4.6 |
  | Here, wage on their grid (nearest point) | 16.3 | 11.3 | 8.5 | 5.4 | 4.4 |
  | Here, wage as a number | 18.1 | 13.0 | 8.1 | 5.6 | 4.1 |

- What the printed numbers do not say: the authors carry last period's wage on a grid of 500
  points between 0.25 and 6, equally spaced in logs, a step of 0.64 percent, while gamma = 0.99
  lets the wage fall by 1 percent a quarter. The rounding moves mean unemployment by one to two
  points, in a direction that changes with gamma (at 0.99 two steps down are 1.27 percent, at
  0.98 three steps are 1.91). With nearest-point rounding (my guess at their convention) four
  of the five numbers are within 0.4 points of theirs; gamma = 0.995, where the permitted fall
  is less than one step, is not (rounding up instead gives 45). The designs use the wage as a
  number, which is the model as written.
- Output for the filters: traded output plus nontraded output at a constant relative price
  (2.41, its mean under full employment; traded goods are 29 percent of output). The gap is
  output against full-employment output and is never positive.
- `qhp/modelsection.py`: designs sgu_g99 (the paper's baseline), sgu_g98, sgu_g96 (20 designs),
  1,000 series each, `results/models/raw_sgu_*.csv`. Deviation from trend: mean -7.80, -4.73,
  -2.30; sd 9.26, 7.33, 5.37; positive in 23, 28, 35 percent of quarters (the filters say 51
  to 58); the floor binds in 85, 74, 57 percent. RMSE HP 10.48, 6.99, 4.39; Baxter-King 10.61,
  7.23, 4.71; Hamilton 11.89, 8.51, 5.74; UC 9.46, 6.19, 4.03. The level miss equals the mean
  for every filter. Against the gap to full employment HP has RMSE 9.23, 5.79, 3.11 with gap
  sd 6.74, 5.08, 3.26.
- Exploratory, 200 series (`scratch/models_tuning_check_sgu.csv`, `models_repair_check_sgu.csv`),
  RMSE against the deviation from trend: HP 10.78, 7.18, 4.49; quantile HP at 0.95 6.39, 4.41,
  3.75 (at 0.80: 7.59, 4.75, 3.35); likelihood rule 8.29, 4.64, 3.41 (23, 35, 24 percent off
  HP); mode rule 9.81, 5.82, 3.53 (9, 19, 21); oracle 6.36, 4.17, 3.03.
- Tests: 36 pass (one added; it and the design-count test were run, the others were not rerun).

## Structural models: the lower bound as published, Hills, Nakata and Schmidt (2019) (2026-12-13)

- `qhp/hns.py` (new): the stylised model of Hills, Nakata and Schmidt (2019, European Economic
  Review 120; read as FEDS 2019-077, section 3 and appendices A and B): nonlinear New
  Keynesian model with Rotemberg price costs, a discount-factor shock and a lower bound of
  zero on the interest rate, solved globally by time iteration on the authors' grid. Its twin
  has no bound. `qhp/nk.py` (the log-linear three-equation model) stays as the stylised
  comparison.
- Verification against their Table 2 and Figure 2 (risky steady state: inflation, output in
  percent from the deterministic steady state, policy rate; 400,000 quarters for the rest):

  | | Paper | Here |
  |---|---|---|
  | Without the bound | 1.98, -0.04, 3.71 | 1.98, -0.04, 3.72 |
  | With the bound | 1.59, 0.15, 2.93 | 1.56, 0.17, 2.87 |
  | Share of quarters at the bound | 20 percent | 21 percent |
  | Mean inflation | 1.45 | 1.41 |
  | Skewness of inflation | -0.34 | -0.52 |

- Three things the paper does not say, or says differently:
  1. These numbers need an inflation coefficient of 2 in the rule. Table 1 prints 1.5. In both
     rows of their Table 2 the wedge of the policy rate (-0.82, -0.04) is exactly twice the
     wedge of inflation (-0.41, -0.02), which the printed rule cannot produce. With 1.5 the
     economy without the bound has a risky steady state of 1.93, -0.10, 3.65 and the iteration
     finds no equilibrium with positive rates when the bound is on. The default here is 2.
  2. The solution rests on the truncated grid: 201 points on 1 +/- 4 sigma, with sigma the
     innovation's sd, which is 2.4 unconditional sd, and linear extrapolation beyond. On a grid
     out to 3 unconditional sd the risky steady state of inflation is 1.47; out to 3.4 or more
     the iteration finds no equilibrium. The linearised model is at the edge of existence
     ((1 - rho)(1 - beta rho) = 0.0407 against rho kappa = 0.04). About 1.6 percent of
     simulated quarters lie outside the grid.
  3. Numerical settings matter at the level of the remaining differences: with 5 quadrature
     nodes instead of 21 the risky steady state is 1.59, 0.18, 2.92 and mean inflation 1.44.
     With an innovation sd of 0.37 instead of 0.38 percent it is 1.73 and the bound binds in 16
     percent of quarters.
  The main text's Phillips curve also leaves out the production subsidy that is in appendix A
  (it changes levels, not dynamics).
- The output gap is output against flexible-price output, which is constant. Mean 0.19, sd
  2.00, skewness -0.45 with the bound; mean 0.23, sd 1.55, skewness +0.38 without it. The mean
  is the effect of 2 percent trend inflation with unindexed price costs (0.17 at the
  deterministic steady state); the bound lowers it by 0.04. So the bound changes the shape of
  the gap and not its level, as in the stylised model.
- `qhp/modelsection.py`: designs hns_elb and hns_free (22 designs), 1,000 series each,
  `results/models/raw_hns_*.csv`. With the bound: RMSE HP 1.19, Baxter-King 1.39, Hamilton
  2.46, UC 1.21 (HP: 0.59 of the gap's sd; 0.61 in the twin); skewness kept HP 84 percent,
  Baxter-King 58, Hamilton 7, UC 82; at the bound the gap is -2.69 and HP is 0.88 too shallow.
- Exploratory, 200 series (`scratch/models_tuning_check_hns.csv`, `models_repair_check_hns.csv`):
  with the bound HP 1.18, likelihood rule 1.29 (10 percent worse, it picks 0.65 or 0.80 in 67
  percent of series), mode rule 1.15, quantile 0.80 1.79. Without the bound both rules stay at
  the median.
- Tests: 37 pass (one added; it and the design-count test were run, the others not rerun).

## Structural models: the collateral constraint as published, Guerrieri and Iacoviello (2017) (2026-12-13)

- New `qhp/occbin.py`: a piecewise-linear solver for models with occasionally binding
  constraints, written from the description of the method in Guerrieri and Iacoviello (2015)
  and in appendix D of the 2017 paper. Each regime is linearised around the steady state of
  the reference regime with the exact derivatives of `qhp/perturb.py`; the reference regime is
  solved by a generalised Schur decomposition; in each period the sequence of future regimes
  is guessed and verified with the authors' update rule. Any number of constraints.
- New `qhp/gi.py`: the estimated model of their section 3 and appendix B (patient and
  impatient households, housing as collateral, a borrowing limit with inertia that binds only
  occasionally, sticky prices and wages, habits, investment adjustment costs, a rule on
  year-on-year inflation with a lower bound of zero), 33 variables in levels, six shocks.
- Verification. The authors' replication files (ASYMMETRIES_CODES_JULY2017.zip on
  Iacoviello's page) were read, not run: the model file, the parameter file and the script for
  Figure 3.

  | | Paper | Here |
  |---|---|---|
  | Capital to annual output, investment to output, housing wealth to annual output | 2.1, 0.21, 1.5 | 2.08, 0.208, 1.55 |
  | Figure 3, house prices with the authors' two innovation sizes | +20, -20 | +20.04, -20.01 |
  | Figure 3, fall: consumption trough | "nearly 3%", about -2.6 on the figure, quarter 9 or 10 | -2.55, quarter 9 |
  | Figure 3, fall: hours | "about 2%", about -1.7 on the figure | -1.71 |
  | Figure 3, fall: peak of the multiplier | about 0.065 | 0.064 |
  | Figure 3, rise: consumption peak | "about 1%", about 0.8 on the figure | 0.76 |
  | Figure 3, rise: hours peak | "about 0.5%", about 0.35 on the figure | 0.36 |
  | Figure 3, rise: quarters with the limit slack | 2 to about 29 | 2 to 29 |
  | Standard deviation of consumption | 2.2 | 2.22 (linear model, population); 2.11 to 2.16 simulated |
  | Standard deviation of house prices | 11.3 | 11.28 (linear model, population); 10.3 to 11.3 simulated |

  After the last innovation the simulated path satisfies the linearised equations of the
  regime in force in each quarter to 1e-9 (a test). The solver is also tested on a small model
  that is itself piecewise linear, where its path satisfies the model's equations exactly.
- Things the paper does not say, or says differently:
  1. Four posterior modes in the printed Table 1 are the 5th percentiles (the two columns are
     equal in those rows): the inflation coefficient of the rule 1.5379, the Calvo parameter
     for prices 0.8913, the sd of the housing shock 0.0513 and of the monetary shock 0.0012.
     The authors' parameter file and stored estimates have 1.7196, 0.9182, 0.0737 and 0.0013,
     and the text says both Calvo parameters are 0.92. The defaults here are the file's values.
     With the printed values Figure 3 is nearly the same (consumption trough -2.53) but the sd
     of house prices would be 8.0 instead of 11.3 and that of consumption 2.11.
  2. Figure 3 uses innovations in quarters 2 to 8 (seven, none in the first quarter), of
     0.8420/7 for the rise and 0.8067/7 for the fall. The text says quarters 1 to 8 and "the
     same magnitude"; the rise needs a shock 4 percent larger to reach 20 percent.
  3. The authors' files discount the impatient household's wage Phillips curve with the
     patient household's discount factor; equation B.19 has the impatient one. `as_coded=True`
     (the default) follows the files; the difference is in the second decimal. Their capital
     accumulation has no adjustment-cost term (second order, no effect here). "Hours" in the
     figure is sigma n + (1 - sigma) n', each relative to its steady state.
  4. The text says about three quarters of house-price volatility comes from the housing
     shock. Here its share of the variance of house prices is 95 percent (linear model), 86
     percent of the one-quarter forecast error and 83 percent for quarterly growth. Not
     resolved; the total (11.28 against 11.3) matches.
  5. In 6.6 percent of simulated quarters the guess of future regimes is not confirmed: it
     alternates between two neighbouring dates for the return of the binding limit, neither of
     which meets both conditions. The authors' toolkit prints a warning and keeps the last
     path. Here the sequence with fewer slack quarters is kept; the two candidates differ by
     at most 0.02 percent of output in the current quarter.
- What the model implies for output. The paper defines no natural output, so the cycle is
  the deviation of output from its steady state (in levels, as the authors measure it; logs
  would add a skewness of -0.09 to the linear model). The limit is slack in 35 percent of
  quarters and the rate is at zero in 0.3 percent. Against the same economy on the same shocks
  with the limit always binding and no lower bound (1,000 series of 304 quarters), the
  constraints lower mean output by 0.15 (se 0.002), its sd by 0.07 (2.46 against 2.52) and its
  skewness by 0.03 (-0.05 against -0.02). The asymmetry of the paper is conditional on house
  prices: in Figure 3 output falls 1.13 percent after the fall in house prices and by 0.32
  after the rise. Housing shocks are 1.6 percent of the variance of output (investment shocks
  78 percent), so the unconditional distribution of output is close to symmetric. With housing
  shocks alone output has sd 0.27 and skewness -0.28, consumption -0.66.
- `qhp/modelsection.py`: designs gi_occ and gi_lin (24 designs), 1,000 series each,
  `results/models/raw_gi_*.csv`. RMSE with the constraints: HP 1.91, Baxter-King 1.91,
  Hamilton 2.97, UC 1.76; without: 1.97, 1.96, 3.03, 1.80. As a share of the cycle's sd the
  two are the same (HP 0.78, Hamilton 1.21, UC 0.71). Level miss 0.19 to 0.21 with the
  constraints, 0.04 to 0.06 without. HP keeps 54 percent of the cycle's sd: output is more
  persistent here (first autocorrelation 0.97, eighth 0.45) than in the other models, and HP
  1600 gives half of it to the trend.
- Exploratory, 200 series (`scratch/models_tuning_check_gi.csv`, `models_repair_check_gi.csv`):
  HP 1.94, likelihood rule 2.09, mode rule 1.97, best fixed quantile per series 1.86. In the
  linear twin, which is symmetric, the likelihood rule leaves the median in 44 percent of
  series and loses 8 percent (HP 1.99, rule 2.15); the mode rule leaves it in 16 percent and
  loses 1.5 percent. Every fixed upper quantile is worse than HP in both.
- Tests: 39 pass (two added; they and the design-count test were run, the others not rerun).

## Structural models: hysteresis as published, Garga and Singh (2021) (2026-12-13)

- The dissertation's hysteresis model was a reduced form (trend growth lowered by 0.2 times
  the negative part of last quarter's cycle) and not a published model. It is replaced by the
  benchmark model of Garga and Singh (2021, JME), read in the open Federal Reserve Bank of
  Boston working paper 19-19 (December 2019; the JME text has not been seen, and this file has
  no appendix): a New Keynesian model with staggered wages in which research spending
  responds to demand, so the growth rate of productivity is endogenous and a shortfall of
  demand lowers the level of output for good. The paper states the model in log-linear form
  with a lower bound of zero on the interest rate.
- New `qhp/gs.py`: their equations 22 to 30 with the parameters of their Table 1, solved with
  `qhp/occbin.py`. The solver now accepts roots on the unit circle, which the level of
  productivity needs (no effect on the Guerrieri and Iacoviello results; its test passes
  unchanged). No authors' code was found.
- Verification against their Figure 2 (impact responses read off the figure; wage inflation,
  real rate and growth at annual rates):

  | | Paper | Here, coefficient 0.25 | Here, coefficient 0.5 |
  |---|---|---|---|
  | Liquidity demand: output | -0.65 | -0.657 | -0.397 |
  | Liquidity demand: wage inflation | -0.25 | -0.247 | -0.149 |
  | Liquidity demand: real rate | -0.83 | -0.821 | -0.892 |
  | Liquidity demand: growth rate | -0.0155 | -0.0157 | -0.0095 |
  | Monetary: output | -0.45 | -0.451 | -0.271 |
  | Monetary: wage inflation | -0.21 | -0.208 | -0.125 |
  | Monetary: real rate | +0.10 | +0.098 | +0.059 |
  | Monetary: growth rate | -0.0105 | -0.0105 | -0.0063 |

- Things the paper does not say, or says differently:
  1. The text gives a coefficient on employment of 0.5 in the interest-rate rule. All eight
     numbers of Figure 2 are reproduced with 0.25 and none with 0.5. The default here is 0.25.
  2. Their lower-bound experiment (section 3.3, a two-state process for the natural rate and
     strict inflation targeting) is stated as an expected duration of 4.6 quarters and a
     natural rate of -3 percent, with a fall in output of 5 percent, in wage inflation of 1
     percent, and a permanent loss of 0.88 percent after 28 quarters at the bound. From their
     equations (and their own closed form in Proposition 7, which is the same linear system)
     those inputs give -6.4, -1.15 and -1.11 (27 quarters of lost growth). A persistence of
     0.80 and a natural rate of -2.0 percent give -5.0, -0.97 and -0.86. Not resolved;
     `low_state` computes the experiment.
  3. Their Table 3 (the permanent loss for other innovation elasticities) changes the research
     share along with the elasticity, by a mapping that is in the appendix. Not checked.
  4. The paper gives no shock variance for this model. Ours: liquidity-demand shocks with
     the persistence of Figure 2 (0.9) and an innovation of 0.33 percent a quarter, so the
     natural rate has an sd of 3 points a year and the gap would have an sd of 1.9 without the
     bound. The economy is then at the bound in 10 percent of quarters.
- What the model implies. With one shock, the growth rate of productivity is proportional to
  the gap: 0.006 a quarter per point of gap (0.011 with an inverse elasticity of 1.09), in
  booms as in slumps. The dissertation's reduced form had 0.2, on negative gaps only. The
  asymmetry comes from the lower bound and works through the gap. Over 76 years potential
  output ends 0.33 percent below its initial path on average with the bound (sd 1.08) and
  0.03 without (sd 0.90); with the elasticity of 1.09, 1.58 below (sd 2.78).
- Output for the filters: common stochastic trend + level of productivity relative to the
  initial path (`natural`, zero at the start of the sample) + output relative to productivity
  (`gap`). The deviation from trend is output against the path without shocks and has a unit
  root; the gap is output against potential in the paper's sense.

  | 1,000 series | gs_elb | gs_free | gs_high |
  |---|---|---|---|
  | Gap: mean, sd, skewness | -0.16, 2.28, -0.86 | -0.01, 1.90, 0.00 | -0.38, 3.07, -1.77 |
  | Deviation from trend: mean, sd, skewness | -0.34, 2.30, -0.83 | -0.04, 1.93, 0.01 | -1.21, 3.20, -1.56 |
  | RMSE against the gap: HP, Baxter-King, Hamilton, UC | 1.69, 1.78, 2.71, 1.81 | 1.45, 1.51, 2.42, 1.58 | 2.20, 2.36, 3.25, 2.27 |
  | RMSE against the deviation from trend | 1.98, 2.06, 2.97, 2.09 | 1.68, 1.73, 2.62, 1.80 | 3.18, 3.29, 4.15, 3.24 |
  | Skewness kept (gap), percent | 104, 76, 10, 85 | | 103, 71, 21, 87 |
  | Gap at the bound; HP's error there | -4.66; 2.55 too shallow | | -6.50; 3.55 too shallow |

  The level miss equals the mean of the target for every filter (0.16 to 0.18 against the
  gap, 0.33 to 0.36 against the deviation from trend; 0.38 and 1.21 in gs_high). A filter
  cannot see the permanent loss: its error against the deviation from trend is larger than
  against the gap by the size of the hysteresis term.
- Exploratory, 200 series, against the deviation from trend
  (`scratch/models_tuning_check_gs.csv`, `models_repair_check_gs.csv`): gs_elb HP 1.94,
  median trend (quantile 0.5) 1.80, quantile 0.65 1.80, likelihood rule 1.75 (10 percent
  better), mode rule 1.80, best quantile per series 1.58. gs_high: HP 3.09, quantile 0.65 or
  0.80 2.64, likelihood rule 2.47 (20 percent better), mode rule 2.73, best 2.23. gs_free:
  HP 1.66, likelihood rule 1.68 (it leaves the median in 30 percent of series), mode rule
  1.67. Unlike the lower-bound model of Hills, Nakata and Schmidt, both rules gain here, and
  so does the median trend on its own.
- Tests: 40 pass (one added; it, the two solver and collateral tests and the design-count
  test were run, the others not rerun).

## Repairs on the published models: tracked run and cross-model table (2026-12-13)

The rule and repair checks on the published models were exploratory (200 series, files in
`scratch/`). They are replaced by a tracked run on all 15 published designs with the same
1,000 series as the four-filter run of the models section.

- `qhp/filters.py`, three additions, no existing function changed.
  `huber_hp_filter` (Huber's fit term, squared penalty; iteratively reweighted HP steps).
  Against cvxpy: objective not above the reference, trend within 1e-4; a threshold above
  every residual gives the HP filter to 1e-9.
  `elastic_net_filter` (square fit, squared plus absolute-value penalty on the second
  differences). Against cvxpy: objective within 1e-6, trend within 0.2 percent of the cycle's
  standard deviation; no absolute-value term gives the HP filter, no squared term the l1 trend
  filter.
  `match_cycle_sd`: the smoothing parameter at which a filter's cycle has a given standard
  deviation. Filters with an absolute-value penalty have piecewise-linear trends, for which the
  roughness of the HP trend is not a usable common measure, so they are compared with HP at
  equal cycle size. With an absolute-value fit as well the problem is a linear programme whose
  solution moves in jumps; there the closest attainable size is taken (the first trial failed
  on 2 of 90 series before this).
- `qhp/modelrepairs.py` (new). For each series: HP; the HP cycle moved by a constant
  (`HP+shift`, same trend shape, another centre); quantile HP at nine quantiles and expectile
  HP at five, each as rough as the HP trend; Huber (threshold 1.345 robust standard deviations
  of the HP cycle), as rough as the HP trend; square fit with absolute-value penalty, absolute
  fit and penalty, elastic net (squared weight 800), each with the cycle size of HP; absolute
  fit and penalty at the dissertation's 300; the likelihood rule and the mode rule on the
  upper grid (0.5 and above) and on the full grid; the best quantile for the series (oracle).
  Scored against the deviation from trend and against the model's gap.
  15,000 series, none failed. About 80 minutes on four cores.
  Output: `results/repairs/raw_<design>.csv.gz`, `rules_<design>.csv`, `summary.csv`,
  `rules.csv`.
- `qhp/modeltable.py` (new) builds the cross-model table from the two tracked summaries:
  `results/repairs/cross_model_trend.csv`, `cross_model_gap.csv`, `cross_model.md`.

Results. RMSE relative to HP, deviation from trend as the target unless said otherwise;
paired standard errors are 0.016 or less for every number quoted. Ten designs have a
negatively skewed target (the three plucking, af_av, hns_elb, the three wage-floor, gs_elb,
gs_high); the other five are af_base, hns_free (skewness +0.38), gi_occ, gi_lin and gs_free.

1. The norm of the penalty does not matter. At equal cycle size the l1 trend filter is at
   1.000 to 1.012 of HP in all 15 designs and the elastic net at 0.999 to 1.002 (against the
   gap 0.998 to 1.014 and 0.999 to 1.003).
2. The dissertation's filter (absolute fit and penalty at 300) ranges from 0.73 to 1.50
   (0.83 to 1.94 against the gap). Its cycle has 0.86 to 1.22 of the true standard deviation
   where HP's has 0.48 to 0.82: at 300 it is a smoother trend, and that is what moves its
   score. At the cycle size of HP it is at 0.89 to 1.05: it gains where the median gains and
   loses 1 to 5 percent in the other five designs.
3. A robust symmetric fit helps and costs almost nothing. Median trend (quantile 0.5): 0.85
   to 0.98 in the ten designs with a negatively skewed target and 0.999 to 1.007 in the other
   five. Huber: 0.88 to 0.99 and 0.988 to 1.001.
   The cost is in the skewness: the median cycle is more skewed than the true one (dns_pi2
   -2.01 against -1.16, HP -1.54; gs_high -2.54 against -1.56, HP -1.83; gs_elb -1.27 against
   -0.83, HP -0.90). In the symmetric designs it adds none (gi_lin -0.06, gs_free 0.00).
4. An asymmetric fit helps most and is the least safe. Best fixed quantile: 0.95 in dns_pi2
   (0.60), sgu_g99 (0.59) and sgu_g98 (0.63); 0.90 in dns_pi3 (0.76); 0.80 in dns_pi4,
   sgu_g96 and gs_high (0.85, 0.77, 0.85); 0.65 in af_av and gs_elb (0.74, 0.93); 0.50 in
   af_base, both lower-bound designs, both collateral designs and gs_free. A fixed 0.80
   ranges from 0.67 to 1.68, and in the symmetric designs it produces skewness that is not
   there (gi_lin -0.75, gs_free -0.44, hns_free -0.09 where the truth is +0.38). Expectiles
   are milder versions of the same (0.80: 0.76 to 1.37).
5. Most of the gain of a high quantile is the centre. Moving the HP cycle by a constant
   reaches 0.66 in dns_pi2 where the quantile trend reaches 0.60, 0.68 against 0.59 in
   sgu_g99, 0.84 against 0.76 in dns_pi3. Against the
   plucking model's gap, which is never positive, the shift alone beats the quantile trend
   (0.46 against 0.53 in dns_pi2).
6. Rules on the upper grid. Likelihood rule: 0.70, 0.83, 0.88 (plucking), 0.77, 0.66, 0.79
   (wage floor), 0.90 and 0.80 (hysteresis); 1.01 in af_av, where it leaves the median in
   every series and goes too high (mean quantile 0.87, best 0.64); 1.10 in hns_elb; 1.09 and
   1.10 in the two collateral designs, where it leaves the median in 52 and 50 percent of
   series (the 200-series check had 44). Mode rule: 0.90, 0.93, 0.95; 0.91, 0.82, 0.80; 0.93
   and 0.89; 0.77 in af_av; 0.99 in hns_elb; 1.00 to 1.02 in the other five designs, where
   it leaves the median in 6 to 21 percent of series. In 15,000 series the mode rule chose 0.50 in 10,197,
   0.65 in 4,800 and 0.80 in 3: in practice it is a choice between two quantiles, which is why
   it cannot lose much and cannot reach the gains of a high quantile. On the full grid the
   likelihood rule loses 17 percent in the collateral designs (leaves the median in 80
   percent) and 5 percent in hns_free; the mode rule stays within 2 percent.
7. Level and shape. The mean error of HP equals the mean of the target with the sign changed
   in every design (largest difference 0.002). Share of HP's mean squared error that is a
   constant within the series: 63, 40, 29 percent (plucking), 57, 49, 38 (wage floor), 36
   (af_av), 11 to 14 (lower bound, collateral), 36, 33, 55 (hysteresis). In gs_free the share
   is 33 percent with a target of mean zero: the deviation from trend has a unit root there,
   every sample has its own level, and no filter sees it. Against the gap the same design
   has 12 percent.
8. Oracle on the upper grid: 0.59 to 0.99. In the ten designs with a negatively skewed
   target the better of the two rules is 3 to 18 points above it, and which rule is the
   better one differs by design (the likelihood rule in the plucking, wage-floor and
   hysteresis designs, the mode rule in af_av and hns_elb).

- Tests: 44 pass (four added: Huber and elastic net against cvxpy, cycle-size matching, the
  repairs on one series against the four-filter run, the cross-model table). The 26 filter
  tests were rerun against the changed `filters.py`; the model tests were not rerun (nothing
  they use changed).

## Kim and Nelson (1999) as published; the repairs on US GDP (2026-12-13)

- `qhp/kn.py` (new): the unobserved-components model with a Markov-switching pluck of Kim and
  Nelson (1999, JMCB), their equations 1 to 14, at the estimates for US GDP of their Table 1.
  `KNParams()` is their Model 1; `KNParams.model4()` is Clark's linear model, which they
  estimate on the same data as the symmetric alternative. `moments` gives what the parameters
  imply, `simulate_kn` the series.
  The paper is a statistical model and reports no simulated moments, so there is no number of
  theirs that a simulation can reproduce. What is checked: the parameter table, read from the
  page image (the text layer of the scan is garbled); the sums of the autoregressive
  coefficients that the text quotes (0.7969 and 0.9458); the simulation against the moments
  implied by the parameters (pluck in 18.9 percent of quarters, spells of 3.5 quarters,
  transitory component with mean -1.04 and sd 1.71 percent, skewness -1.24). The deepest point
  of a long pluck is 5.7 percent; the filtered estimates of their Figure 2 have troughs of 3.4
  to 4.6 percent between 1954 and 1982.
  Ours, not theirs: trend growth starts at 0.72 percent a quarter (the average of the two
  values of their footnote 7); the paper's main model gives none.
  Correction to an earlier note: 0.0057 and 0.0098 are the standard deviations of the shock to
  the level of the trend in normal times and in recessions, and 0.0024 that of the symmetric
  transitory shock in normal times (zero in recessions). An earlier reading had these
  reversed. Nothing was built on the earlier reading.
  With a random walk in trend growth of 0.07 percent a quarter, growth after 76 years has a
  standard deviation of 1.2 percent a quarter around its start. That is the published
  estimate, kept as it is.
- Designs `kn_pluck` and `kn_clark` (29 designs in all, 17 published), same seeds.
  Four filters, 1,000 series each. kn_pluck: cycle mean -1.03, sd 1.67, skewness -1.23, above
  zero in 32 percent of quarters. RMSE HP 1.65, Baxter-King 1.63, Hamilton 3.63, UC 1.73.
  Mean error 1.03 for every filter. Skewness of the estimated cycle: HP -0.45, Baxter-King
  -0.44, Hamilton -0.02, UC -0.38. In plucked quarters the cycle is at -3.33 and HP is 1.97
  too shallow. kn_clark: sd 2.82, RMSE 2.19, 2.17, 3.28, 2.00.
- Repairs, 1,000 series each, relative to HP. kn_pluck: median 0.94, Huber 0.96, l1 trend
  filter 1.01, elastic net 1.00, absolute fit and penalty 0.96 at the size of the HP cycle and
  1.68 at 300; best fixed quantile 0.80 (0.72); HP cycle shifted 0.80; likelihood rule 0.79
  (leaves the median in 93 percent of series), mode rule 0.87 (38 percent), best quantile per
  series 0.70. Level share of HP's mean squared error 41 percent. kn_clark: median 1.01,
  likelihood rule 1.09 (leaves the median in 38 percent), mode rule 1.03 (14 percent).
  The pattern of the structural models holds in the statistical one.
- `qhp/usrepairs.py` (new): the same estimates, from the same function, on US real GDP for the
  samples ending in 2019Q4 and 2024Q4, next to the four filters; output
  `results/us/us_repairs.csv`, `us_repairs_gaps.csv`. No truth here; the CBO gap is a
  reference, not a target.
  Sample to 2019Q4 (interior quarters): CBO gap mean -0.30, sd 2.28, skewness -0.19, -1.49 in
  recessions. HP 0.01, 1.52, -0.41, -0.70. Median trend -0.10, 1.55, -0.61, -0.91. Quantile
  0.80: -1.28, 1.68, -1.13, -2.48. l1 trend filter and elastic net as HP (means -0.01 and
  0.00, skewness -0.37 and -0.39). RMSE against the CBO gap: HP 1.44, median 1.44, Huber 1.43,
  expectile 0.65 1.41, quantile 0.80 1.80, UC 1.32, Hamilton 2.33.
  The likelihood rule chooses 0.80 (0.90 on the sample to 2024Q4); the mode rule chooses the
  median on both. On the sample to 2024Q4 the skewness of every square-fit cycle is driven by
  2020 (HP -0.95 against -0.41).
- How much the rules' choices on US GDP say. In the 1,000 series of kn_pluck (same length as
  the sample to 2024Q4) the likelihood rule is at 0.80 or above and the mode rule at the
  median in 31 percent of series; in kn_clark in 11 percent. For 0.90 or above with the mode
  rule at the median: 13 and 5 percent. What the two rules do on US GDP is about three times
  as likely under the plucking model as under the linear one, both as estimated on US GDP by
  the same authors. That is weak evidence, and it is evidence between these two models only.
- Tests: 46 pass (two added). Run: the two new ones, the cross-model table, the repairs on one
  series, the design counts. Not rerun: the others (nothing they use changed).

## First draft of the paper (`paper/`)

- `paper/paper.tex` (new): first full draft, "Business Cycle Filters and Asymmetric Cycles", 21
  pages. Sections: introduction with related work; what a filter assumes about the centre of
  the cycle (Propositions 1 and 2, Corollary 1); simulated series; published models; repairs
  (penalty, robust fit, asymmetric fit, rules); US GDP; beyond a fixed filter; conclusion;
  appendices with proofs, replication notes and the tables against the model gap. Open points
  are printed as boxes in the PDF. The introduction, the related-work paragraph and the
  conclusion are proposals.
- `paper/make_paper.py` (new): no result is typed in `paper.tex`. The text writes `\N{key}`
  and the script looks each key up in the tracked result files and writes `numbers.tex` (132
  keys); an unknown key stops the run. It also writes the ten result tables (`tables/`) and the
  two figures (`figures/`), and `results/local_centring.csv` (window means of the HP cycle and
  of the true cycle, 200 series of the calibrated plucking design, same seeds as the simulated
  section). Run from `letter/`: `PYTHONPATH=. python paper/make_paper.py`, then
  `pdflatex paper; bibtex paper; pdflatex paper; pdflatex paper` in `paper/`.
- Typed by hand, and flagged as open in the PDF: Table 3 (what each model is checked against)
  and Appendix B (replication notes). Their numbers are those of this change log and are
  asserted in the test suite, but they are not generated by `make_paper.py`. Also typed:
  parameter values (quantiles, smoothing parameters, printed coefficients of the papers).
  The statements that name the best fixed quantile by design are asserted in the new test.
- Proposition 2 (local centring) as stated in the draft: for any window s to e, the sum of
  psi(cycle) equals lambda times [(w_e - w_{e-1}) - (w_{s-1} - w_{s-2})], with w the
  derivative of the penalty at the second differences of the trend and zero outside 1..T-2.
  For HP the sum of the cycle over a window equals lambda (not 2 lambda) times the difference
  of the third differences of the trend at the two ends. Verified numerically over every
  window for HP and for the Huber fit (new test).
- Corrections made while checking the text against the result files:
  the mean error equals minus the mean of the cycle to within 0.05 for the four filters over
  all 49 designs (exactly for HP over the full sample; statistics leave out 12 quarters at each
  end); Hamilton keeps the least skewness in all 11 published designs with a negatively skewed
  cycle and in 15 of the 17 simulated ones (not in the persistent Markov-switching designs);
  the best fixed quantile is the median in seven designs, not six (the lower-bound model is
  one of them); in the wage-rigidity model with the paper's shocks the HP and the median cycle
  both have a skewness near -0.4 where the true one is -0.04, so the statement on the median
  fit in symmetric designs is now a comparison with HP (difference at most 0.07).
- Bibliography (`paper/references.bib`): entries of the old manuscript plus the new ones.
  Checked on RePEc: Abbritti and Fahr, JME 60(7), 871-886; Garga and Singh, JME 117, 871-886
  (the same page range in two volumes, both as listed). Not found: page numbers of Yamada
  (2023) and the article number of Dupraz, Nakamura and Steinsson (2025).
- Tests: 48 (two added: the two propositions; every key of the paper resolves and
  `numbers.tex` is in step with the result files). Run: the two new ones. Not rerun: the
  others (nothing they use changed).

## Replication run, and the estimates at the end of the sample

- `qhp/replication.py` (new): one tracked run of each structural model against numbers printed
  in its paper, `results/replication/checks.csv` (model, check, paper, here, unit, note; 80
  rows). `python -m qhp.replication [models]`, resumable by model. The paper's Table 4 and the
  numbers of Appendix B are now built from this file; Table 3 keeps only the list of models.
  Seeds and sizes are fixed in the file, so the numbers differ in the second decimal from the
  earlier sections of this log, which used other seeds:
  Dupraz, Nakamura and Steinsson, 200 samples of 866 months: unemployment 5.82, 1.52, exit rate
  1.99, slope 0.61 (paper 5.7, 1.6, 2.0, 0.64); from the paper's equations 6.09, 1.82, 2.04,
  slope 0.64; flexible-wage version 5.64, 1.64, 2.00, slope 0.29 (paper 0.35).
  Abbritti and Fahr, 100,000 quarters: sd of filtered output 1.21 (1.26), unemployment 4.40
  (4.59), investment 3.43 (3.81), skewness of annual output growth -0.33 (-0.36).
  Schmitt-Grohe and Uribe, 400,000 quarters, wage on their grid: 16.4, 11.3, 8.5, 5.4, 4.4
  (19.5, 11.7, 8.9, 5.6, 4.6); wage as a number 18.2, 13.1, 8.2, 5.6, 4.1.
  Hills, Nakata and Schmidt: 1.56, 0.17, 2.87 (1.59, 0.15, 2.93); 21 percent of quarters at
  the bound (20). Guerrieri and Iacoviello and Garga and Singh as before.
- `qhp/usrealtime.py` (new): quasi-real-time revisions on US GDP with the estimates of the
  repairs run and the four filters (Baxter-King has no value at the end). Expanding samples
  from 1978Q4 to 2019Q4, final-vintage data, smoothing parameters and the rules' quantiles
  chosen again in each sample; statistics over the 153 end dates to 2016Q4. Output
  `results/us/us_realtime.csv`, `us_realtime_rules.csv`, `us_realtime_gaps.csv`. It replaces
  the earlier `results/us_quasi_real_time.csv`, which had fewer estimates.
  RMS revision over sd of the final estimate: HP 1.09 (correlation 0.45), median 1.14, Huber
  1.10, l1 penalty 1.21, elastic net 1.15, quantile 0.65 0.94, 0.80 0.85, 0.90 0.83, HP
  shifted 1.09, UC 0.82, Hamilton 0.19, absolute fit and penalty at 300 1.78 (mean revision
  2.86). So the quantile trends are revised less than HP, and not because of the level.
  Recession quarters: HP -2.42 in real time, -0.62 after revision; quantile 0.80 -3.33 and
  -2.39. Rules across the 153 samples: likelihood rule 0.8 in 70 percent, 0.9 in 21, 0.65 in
  9, never the median; mode rule the median in 67 percent, 0.65 in 33.
- `qhp/modelrealtime.py` (new): the same estimates on the 17 published designs, scored at the
  last quarter of the sample, 300 series each (the series of the tracked runs),
  `results/realtime/raw_<design>.csv.gz`, `summary.csv`. One observation per series, so the
  ratios to HP have standard errors up to 0.07 (0.11 for Hamilton).
  HP at the last quarter: RMSE 1.24 to 1.61 times its interior RMSE; mean error still close to
  minus the mean of the cycle (2.97 against -2.85 in dns_pi2); at the constraint as shallow as
  in the interior (2.73 against 2.84 in dns_pi2, 9.65 against 8.72 in sgu_g99).
  Relative to HP at the last quarter: Hamilton 1.01 to 2.01, above 1.10 in 14 of 17 designs,
  so not being revised does not make it more accurate there; UC 0.84 to 1.03; median 0.89 to
  1.06 (its interior gain is gone in most designs); quantile 0.8 0.71 to 0.89 in the eight
  designs whose best fixed quantile is 0.8 or more and 1.01 to 1.33 in the six without negative
  skewness; likelihood rule 0.72 to 0.96 and 0.98 to 1.05; mode rule 0.83 to 1.02 and 0.99 to
  1.04.
- Paper: new Section 7, "The end of the sample" (models at the last quarter; US GDP in quasi
  real time), Tables 10 and 11; Table 4 generated; Appendix B reads its numbers from the
  replication run. 25 pages, 204 generated numbers.
- A mistake to avoid: running two jobs with multithreaded linear algebra on the four cores made
  the plucking model about twelve times slower. Set `OMP_NUM_THREADS=1` before the long runs.
- Tests: 50 (two added: the replication file against a rerun of one model and against the
  statements of the text; one US window, one model series and the summaries of the two
  end-of-sample runs). Run: the four that touch the paper. Not rerun: the others (nothing they
  use changed).

## A learned filter on the published models (Section 8 of the paper)

- `qhp/learned.py` (new), a tracked version of `scratch/learned_cross_model.py` on the published
  designs. A network with two hidden layers (256, 128; scikit-learn, 12 passes) maps the
  81-quarter window around a quarter (straight line removed, divided by the sd of the series' HP
  cycle) and the skewness and first autocorrelation of the HP cycle to the deviation from trend
  in that quarter. Training: 800 series per model family (seven families, designs drawn at
  random within a family, seeds 100,000 and up, trend roughness drawn log-uniformly between
  0.02 and 0.09, every second window). Test: the first 200 tracked series of each of the 17
  designs, with HP, the median trend, the two quantile rules and the best quantile per series
  computed on the same series. Scores over the quarters with a full window (40 dropped at each
  end). Ten training mixes: all; each family left out; the six designs without negative
  skewness; the eleven with it. `python -m qhp.learned 800 200 4` with `OMP_NUM_THREADS=1`,
  about 20 minutes. Output `results/learned/raw.csv.gz`, `summary.csv`, `us.csv`, `us_gaps.csv`.
- RMSE relative to HP. Trained on all: below one in 16 of 17 designs (0.54 to 0.96; lower
  bound 1.08), below the best quantile per series in 10; also in designs where no quantile
  helps (collateral 0.84, 0.84; linear statistical 0.86), because its cycle has 0.67 to 1.27 of
  the true sd where the HP cycle has 0.49 to 0.94. Family left out: below one in 13 of 17 and
  below the likelihood rule in 8; plucking 0.74, 0.72, 0.77; wage floor 0.79, 0.73, 0.72;
  collateral 0.85, 0.86; fails in the lower-bound model (1.33, 1.16; mean error -1.04 against
  -0.20 for HP) and in the statistical plucking model (1.13).
- The level follows the training mix. Trained on the skewed designs: mean error -1.10 in the
  linear collateral model and -1.33 in the linear statistical model, RMSE 1.09 and 1.11.
  Trained on the symmetric designs: mean error 7.32 against HP's 8.10 in the baseline
  wage-floor model, 0.78 against 1.02 in the statistical plucking model; 1.90 of HP's RMSE in
  the wage-rigidity model with demand shocks.
- US GDP, 1959Q1 to 2009Q4 (the quarters with a full window): mean of the learned cycle -0.79
  (all), -0.10 (symmetric designs), -1.03 (skewed designs), -0.51 to -1.02 with one family left
  out; HP 0.02, CBO -0.20. In recessions -2.16 (all), HP -0.64, CBO -1.73. Sd 2.26, HP 1.54,
  CBO 2.21.
- Limits, stated in the paper: each network is trained once, so variation across training runs
  is not measured; the network sees a window and has no estimate for the last 40 quarters.
- Paper: Section 8 rewritten with these results, Tables 12 and 13; 27 pages, 250 generated
  numbers. Tests: 51 (one added). Run: the new one and the test of the paper's numbers.
- Variation across training runs (added after the first run): `python -m qhp.learned 800 200 4 3`
  trains every network three times from different starting weights and orders of the data;
  `results/learned/seeds.csv`, `us_seeds.csv`. The first run reproduces `summary.csv` exactly.
  Ratio to HP below one: trained on all in 15 or 16 of 17 designs, family left out in 11 to 13.
  Largest move of a ratio across runs: 0.10 (all), 0.10 (left out), 0.12 (skewed mix), 0.24
  (symmetric mix, in the plucking and wage-rigidity designs). US mean of the cycle: all -0.79
  to -0.67, symmetric mix -0.10 to 0.22, skewed mix -1.14 to -0.98: the mix moves the level by
  more than the run does. The paper reports the first run and these ranges; the statement that
  each network is trained once is gone. 265 generated numbers.

## The learned filter at the end of the sample (Section 8.2 of the paper)

New module `qhp/learnedrealtime.py`, results in `results/learned/end_raw.csv.gz`, `end_summary.csv`, `end_us.csv` and `end_us_gaps.csv`. Run: `OMP_NUM_THREADS=1 python -m qhp.learnedrealtime 800 300 4 3` from `letter/`, about 20 minutes on 4 cores.

- The network of `qhp/learned.py` needs 40 quarters on each side of a quarter. The new one is trained for the last quarter of a sample: last 81 quarters (line removed, scaled by the standard deviation of the HP cycle of the sample to that date), skewness and first autocorrelation of that cycle. Same size, same training series (`learned.train_draw`, split out of `learned.train_series` without changing its random draws), each cut at about 46 end dates from quarter 120. Mixes: all seven families and each family left out. Three training runs.
- Test: the 300 tracked series per design of `qhp/modelrealtime.py`, cut at 184, 224, 264 and 304 quarters; HP recomputed on each cut. At 304 quarters the HP value is checked against `results/realtime/` and the other estimates are read from there.
- Four end dates, RMSE relative to HP, first run: trained on all, below one in 15 of 17 designs (0.62 to 1.05); family left out, 13 of 17 (0.70 to 1.11). Across runs 15 to 16 and 12 to 13. No gain in af_base (0.99), gs_free (1.00), hns_elb (1.05, mean error -0.78 against -0.15). Standard errors up to 0.04 (series as the unit).
- Level reduced, not removed: mean error 0.85 against 2.92 in dns_pi2, 4.66 against 7.96 in sgu_g99. Correlation with the true cycle at the last quarter 0.62 against 0.24 (dns_pi2), 0.43 against 0.16 (gi_lin).
- Last quarter of the full sample (one point per series, standard errors up to 0.07): below the likelihood rule in 13 designs and below the quantile trend at 0.8 in 17; with the family left out, 8 and 11. Several of these differences are inside their standard errors.
- US GDP, end dates 1978Q4 to 2019Q4, network trained on all: mean -0.85 (CBO -0.86, HP in real time -0.06), correlation with the CBO gap 0.80 (HP 0.38), root mean square distance 1.16 (HP 2.09). Against the two-sided network, end dates to 2009Q4: root mean square revision 1.34, 0.61 of the standard deviation of the final estimate (HP 1.60 and 1.08 on the same dates); 0.56 to 0.69 with one family left out, 0.61 to 0.63 across runs. The one-sided and two-sided networks differ in level (-0.88 against -0.39 on the common dates).
- Limits: final-vintage data; the "final" estimate comes from a different network; agreement with the CBO gap is not accuracy.
- Bibliography: pages of Yamada (2023) added (1631-1645, as listed on RePEc). The article number of Dupraz, Nakamura and Steinsson (2025) is still missing.
- Test `test_learned_filter_at_the_end_of_the_sample` (52 tests in all).
- Read-through of draft 4 against its own tables. Corrected: the abstract and the conclusion said the mean error "equals" (and "exactly") the mean of the cycle, now "to within 0.05" as in the introduction; Section 4.2 says why the equality is not exact (12 quarters left out at each end); Section 8.1 said five training mixes and lists four; Section 3 gave one true skewness for two designs. The abstract now covers Sections 7 and 8.

## A diagnostic for asymmetry (after the referee pass on draft 4)

Direction set by Bruno on 2026-12-13: the paper is a numerical-experiment paper without propositions, and it ends with a diagnostic that tells a user of a filter that asymmetry may be driving the result, a simple repair (the trend with an absolute fit), and a short closing note on the learned filter. This section records the work on the diagnostic. The paper text is not changed yet.

New modules `qhp/asymtest.py` and `qhp/asymlearn.py`, results in `results/asymtest/`.

- Statistics, each computed from the one series and signed so that deep slumps are negative: skewness of the HP cycle (`skew_hp`), the triples statistic of that cycle, the gap between its mean and its median, the share of quarters above zero, the gap between its mean and its mode, the mean of the median-trend cycle over the standard deviation of the HP cycle (`l1l2`, the comparison of the absolute fit with the squared fit), time reversibility, and the skewness of Hamilton's residual and of the one-quarter and eight-quarter changes.
- Null: an autoregression for the change of the series (order by AIC up to 12), centred residuals resampled with a random sign, changes cumulated. This is the sieve bootstrap with symmetrised residuals of Psaradakis and Vavra (2018), applied to the change of a series with a trend and followed by the filter. Monte Carlo with one bootstrap series per simulated series (Giacomini, Politis and White 2013). Lengths 120, 200 and the full sample; 500 series per simulated design and 300 per published design. Run: `OMP_NUM_THREADS=1 python -m qhp.asymtest 500 300 4`, about 40 minutes.
- False alarms at the 5 percent level, two-sided, in the symmetric simulated designs: `skew_hp` 0.057 on average (0.034 to 0.080), triples 0.051, `l1l2` 0.050; the same at 120 and 200 quarters; 0.05 to 0.06 in the symmetric published designs except `af_base`.
- `af_base` is rejected in 53 percent of series although the deviation of output from its deterministic path has skewness near zero there. The component that the HP filter keeps is skewed (the HP and median cycles have skewness near -0.4, recorded earlier). The diagnostic tests the cycle the filter delivers.
- Power of `skew_hp` at 304 quarters: 0.18, 0.59, 0.78, 0.76 for kappa of 0.25, 0.5, 0.75, 1; 0.32 when the trend is a random walk; 0.39 when the cycle is very persistent (0.97); 0.06 to 0.22 in the Markov-switching designs. Published designs: 0.33 to 1.00 in the eleven skewed ones (`sgu_g99` 0.33, `hns_elb` 0.44, `dns_pi4` 0.51, `kn_pluck` 0.55, `af_av` 1.00). `l1l2` has less power than skewness in most designs (0.11, 0.31, 0.65, 0.75 across kappa). The triples statistic is ahead in the wage-floor model. The statistics on changes, on Hamilton's residual and on the mode have almost no power. The median trend failed to match the roughness of the HP trend in at most 0.3 percent of series of one design; those are dropped for `l1l2` and counted in the column `failed`.
- The test is about shape. A cycle with a symmetric shape and a displaced level is not detectable from one series.
- US GDP with this null (`results/asymtest/us.csv`, 999 bootstrap series): to 2019Q4 skewness of the HP cycle -0.46, p-value 0.057 two-sided and 0.031 against deep slumps; triples 0.155; `l1l2` 0.154. To 2024Q4: p-values 0.024 (skewness), 0.034 (triples), 0.156 (`l1l2`). The p-values with the second null are below.
- Sufficient statistics. There is no finite set of statistics that is sufficient for "symmetric or not" without a model. For two given models the likelihood ratio is sufficient, and a classifier trained on simulated series estimates a function of it. `qhp/asymlearn.py` trains a gradient-boosting classifier on 66 inputs (the ten statistics, quantiles, autocorrelations and third-order cross moments of the standardised HP cycle, quantiles of the standardised change), on all models and with each family left out; `python -m qhp.asymlearn 4`, about 45 minutes. With a fixed threshold that gives 5 percent false alarms on held-out training series, the classifier trained on all models rejects in 0.88 of series on average over the 25 test designs with absolute skewness of 0.25 or more, against 0.68 for bootstrap skewness. With the family left out it gives false alarms on symmetric processes it has not seen: 0.15 in `kappa_k000`, 0.98 and 0.42 at persistence 0.5 and 0.8, 0.86 in `af_base`.
- Where the extra power comes from (`results/asymtest/learn_groups.csv`, classifier trained on all models, average power on the same 25 designs): skewness alone 0.62, the ten statistics 0.68, quantiles of the cycle 0.69, third-order moments 0.72, shape and dynamics of the cycle 0.85, the distribution of changes alone 0.69, all inputs 0.88.
- The same classifier with the bootstrap null (`python -m qhp.asymlearn 4 calibrate`, `learn_calibrated.csv`): its probability is the statistic and the critical value of a design is the 95th percentile over the series with symmetry imposed. Average power falls to 0.58 (trained on all) and 0.35 (family left out), below bootstrap skewness (0.68). With its fixed threshold the classifier calls asymmetric 88 to 96 percent of the series with symmetry imposed that were built from the kappa = 1 designs, and 94 percent of those built from `dns_pi2`. Most of what the classifier responds to survives the symmetrisation: second moments and the size distribution of the shocks, which identify the model in the training mix and are not asymmetry.
- Fast bootstrap against a full one (`asymtest.check_warp`, 199 bootstrap series for each simulated series, `check_full_bootstrap*.csv`). Rejection rates of the two-sided 5 percent test, full then fast: skewness 0.57 and 0.59 (`kappa_k050`), 0.82 and 0.76 (`kappa_k100`), 0.95 and 0.90 (`dns_pi2`), 0.55 and 0.55 (`kn_pluck`), 0.36 and 0.33 (`sgu_g99`), 0.06 and 0.06 (`gi_occ`); triples 0.52 and 0.59, 0.66 and 0.67, 0.68 and 0.73, 0.50 and 0.53, 0.40 and 0.44, 0.04 and 0.03. 500 series for the simulated designs and 300 for the published ones. In the symmetric designs `kappa_k000` and `trend_rw_k000` (200 series) the full bootstrap rejects in 0.040 and 0.055 for skewness (0.050 and 0.040 with the fast one).
- Innovations that are symmetric and not identically normal (`asymtest.robust`, `robust_summary.csv`, 500 series per design; the base process with an I(2) trend and a cycle whose innovations are GARCH(1,1), Student t with four degrees of freedom, or have a standard deviation that halves at mid-sample). With the null above, skewness rejects a symmetric cycle in 0.162 (GARCH), 0.132 (Student t) and 0.074 (variance break) of series; triples in 0.064, 0.078 and 0.014; `l1l2` in 0.040, 0.072 and 0.042. The false alarms of skewness with fat tails were not expected: the residuals are resampled, so their distribution is kept. A reading, not tested: the residuals of the autoregression are uncorrelated and not independent when the series is a trend plus a cycle, large ones come in clusters, and resampling breaks the clusters.
- A second null, `sieve_null_wild`: each residual stays at its date and takes a random sign (a wild bootstrap with Rademacher weights on the residuals of the sieve). Symmetry is imposed and the pattern of the variance over time is kept. Same designs: skewness 0.060, 0.076, 0.040; triples 0.062, 0.052, 0.050; `l1l2` 0.034, 0.068, 0.042. Power at kappa = 1 with normal innovations: skewness 0.61 (0.81 with the first null), triples 0.68 (0.61), `l1l2` 0.59 (0.69).
- The second null on all 49 designs (`python -m qhp.asymtest 500 300 4 all wild`, about 15 minutes; columns `reject_wild`, `reject_low_wild`, `sd_wild` of `summary.csv`). False alarms in the 19 designs whose true cycle has skewness below 0.1 in absolute value, `af_base` aside: 0.053 on average for skewness, 0.050 for triples, 0.046 for `l1l2`, none above 0.08. Average power over the 29 designs with absolute skewness of 0.25 or more: skewness 0.50, triples 0.52, `l1l2` 0.48 (0.60, 0.52 and 0.47 with the first null). The advantage of skewness comes with the null that fails when the variance changes. With the null that holds, the three statistics are close, and the comparison of the absolute fit with the squared fit is one of them.
- US GDP with the second null (`us.csv` has both, 999 series each). To 2019Q4, p-value two-sided and against deep slumps: skewness 0.097 and 0.045, triples 0.077 and 0.043, `l1l2` 0.158 and 0.077. To 2024Q4: skewness 0.124 and 0.059, triples 0.016 and 0.010, `l1l2` 0.080 and 0.046.
- Other statistics (`python -m qhp.asymtest 200 100 4 kappa,trend_rw,length_r97,dns_pi2,kn,sgu_g99,hns_elb,af,gs_elb,gi_occ rules`, files `rules_<design>.csv.gz`, 19 designs, 200 series for the simulated and 100 for the published ones, first null, about 10 minutes). The gain of the likelihood rule over the median on the two-sided grid, signed, as a statistic with a bootstrap critical value: false alarms of 0.01 to 0.09 in five symmetric designs (0.053 on average), against 2 to 29 percent for the rule with its fixed threshold. Power above skewness when the cycle has a ceiling (0.94 against 0.76 at kappa = 1; 0.62 against 0.39 with persistence 0.97) and below it in `kn_pluck` (0.24 against 0.55) and `gs_elb` (0.22 against 0.77); 0.48 against 0.56 on average over 13 skewed designs. Skewness of the HP cycle at a larger smoothing parameter has less power on average (0.46 at 6400, 0.39 at 25600, 0.29 at 102400) and does not help when the trend is a random walk (0.29 against 0.32). The asymmetry of the band between the quantile trends at 0.2 and 0.8 has the least (0.27).
- Shape and level. Across the 49 designs the average skewness of the HP cycle has a correlation of 0.83 with the skewness of the true cycle and of 0.20 with its mean. The diagnostic tells a user that the shape is asymmetric. It carries no information on how far the level is displaced.
- The analysis of input subsets is now `python -m qhp.asymlearn 4 groups` and reproduces the file from the scratch script.
- Test `test_asymmetry_diagnostic` (53 tests in all).
- The second null at 120 and 200 quarters (`python -m qhp.asymtest 500 300 4 all wildshort`, files `wildshort_<design>.csv.gz`, about 15 minutes; stopped once on 2026-12-13 and resumed). False alarms in the 19 symmetric designs, gap, triples, skewness: 0.056, 0.052, 0.055 at 120 quarters (largest 0.09, 0.10, 0.08) and 0.052, 0.064, 0.064 at 200. Average power in the skewed designs: 0.28, 0.35, 0.33 at 120 quarters and 0.39, 0.45, 0.41 at 200.

## Draft 5 of the paper (after the referee pass and Bruno's direction of 2026-12-13)

No new runs beyond the diagnostic. `paper/paper.tex` is rebuilt; draft 4 is in the history at 13e47df and as a PDF in the project files.

- Form: a numerical-experiment paper. No proposition or corollary environments. The centring facts are stated in the text of Section 2 with their sources (Whittaker 1923 and Henderson 1924 for the preservation of moments, Yamada 2023 for the quantile property, King and Rebelo 1993 and Hamilton 2018 for the fourth-difference form) and the algebra is in an appendix called Derivations.
- Structure: introduction with five numbered statements; what each filter assumes; the experiments (calibrated process, seven models, how the series are built and scored); the level; the shape; the end of the sample; the penalty; a diagnostic for asymmetry; a simple repair and its limits; US GDP; a way forward (three paragraphs on the learned filter); conclusion. The tables and text of the old Section 8 are in an appendix.
- Referee's fatal points. F1: the published Aiyar and Voigts (2025) is cited and the contribution is restated around it; the article itself is still unread, and a box says so. F2: no result is presented as a new proposition. F3: Section 3.3 says that a trend is added to every structural design, which trend, that it is the kind the HP filter is built for, and that the seeds are shared. F4: the three discrepancies with published papers are stated as what our code needs to match the reported numbers, not confirmed with the authors. F5: four open-point boxes remain (Aiyar and Voigts and new references; journal texts and the discrepancies; one country and final-vintage data; the learned-filter appendix), the "First draft" note is gone.
- Other referee points taken up in the text: the mean of the deviation from the no-shock path is not a pure measure of asymmetry (lower-bound model); the level share mixes asymmetry and persistence; the false alarms of the likelihood rule and its result on a two-sided grid are reported; the "three times as likely" sentence on US GDP is gone from the introduction and the section gives the two percentages; Bera et al. (2016) cited for the asymmetric Laplace likelihood; `scikit-learn` added to `requirements.txt`.
- Not taken up, because they need new runs or Bruno: a second trend process for the structural designs; other filters (Kamber-Morley-Wong, Phillips-Shi, Quast-Wolters); other countries and real-time vintages; errors with the level removed beside every relative error; the reading of the published Aiyar and Voigts.
- `paper/make_paper.py`: lookups for the diagnostic (`asy`, `asyT`, `asygrp`, `asygrpT`, `asyn`, `asycorr`, `rob`, `asyus`, `asychk`, `asylrn`, `asylrnd`, `asygroups`, `asyfeat`, `asyrule`), four tables (`diag`, `diag_robust`, `diag_us`, `diag_classifier`), and a missing value now stops the run. 434 generated numbers, 37 pages.
- New bibliography entries were typed from bibliographic listings and from memory and have not been checked against the sources.

### Reference check after draft 5

The sixteen bibliography entries added in draft 5 were compared with the
journals' or RePEc's listings. Fifteen matched as typed. `verbrugge1997` had
page numbers that no listing confirms (the journal is electronic); they were
replaced by the DOI. `aiyar_voigts2025` gained its DOI; volume, issue and pages
are confirmed by RePEc. Not confirmed by a listing we saw: the last page of
Henderson (1924) and of Randles et al. (1980), and the year of Whittaker's
paper (the publisher dates volume 41 to 1922, the literature cites 1923). The
published Aiyar and Voigts article itself is still unread; the publisher's page
refused the request.

### Aiyar and Voigts settled on the working-paper versions

Bruno (13 December): the published article cannot be obtained, use the working
paper. The introduction cites the published article and a footnote says that
our account follows the working-paper versions (IMF WP 19/183 and a version of
February 2022). The February 2022 version was read through an automatic reader
(the direct download was refused), so no number of theirs is quoted in the
introduction. What it covers, as read: two-sided HP filter and the IMF
multivariate filter on the Abbritti-Fahr model; a one-sided HP filter inside a
policy rule; no Hamilton, band-pass or unobserved-components filter on
simulated data; no test of asymmetry; mean gap -1.08 before and -0.46 after a
correction for uncertainty. The positioning paragraph was rewritten to match,
and the open-point box on the unread article was removed.

## Draft 6: other trends, the level removed, three more filters, vintages and the G7

Four additions asked for by the referee report on draft 4 and agreed on
13 December. No earlier result changed. `paper/paper.pdf` is draft 6, 46 pages.

1. **Other trends for the structural designs** (`qhp/modeltrend.py`,
   `results/modeltrend/`, Appendix E.1, Table "The structural designs on four
   trends"). The model's series are kept and the trend added to them is
   replaced: the paper's trend on its own seeds (reproduces the stored series
   to 2e-5), the same process on fresh seeds, a random walk with drift, a
   straight line. 15 designs, 500 series, four filters. The mean error is the
   mean of the cycle with the sign changed on every trend (largest distance
   0.03). HP has the lowest RMSE in 9 / 10 / 5 / 0 of the 15 designs on the
   four trends and the unobserved-components model in all 15 on a line;
   Hamilton has the highest in every design on every trend. On a random walk
   the HP cycle is less skewed (plucking at 2 percent: -1.33 against -1.63).
2. **Errors with the level removed.** Every table of ratios to HP has a
   second panel or columns with the mean error taken out (`vs_hp_c` in
   `paper/make_paper.py`). The median trend's gain in the wage-floor models
   and the statistical plucking model is level; the best quantile in the
   plucking model at 2 percent goes from 0.60 to 0.85 of HP.
3. **Three more filters** (`qhp/morefilters.py`, `results/morefilters/`,
   Appendix E.2): the Beveridge-Nelson filter of Kamber, Morley and Wong
   (2018), the boosted HP filter of Phillips and Shi (2021), the modified
   Hamilton filter of Quast and Wolters (2022), on all 49 designs. All three
   centre the cycle on zero. RMSE relative to HP: 1.02 to 1.84, 0.92 to 1.21
   (below one only in four Markov-switching designs), 1.07 to 2.45. Share of
   the true skewness kept in the skewed designs, on average: HP 65 percent,
   boosted 54, Beveridge-Nelson 29, modified Hamilton 25. Check: on US GDP to
   2016Q2 the code chooses the signal-to-noise ratio 0.24 that Kamber et al.
   report. The boosted filter's stopping rule follows the authors' R function
   as we read it and was not run against R. The step of the search for the
   ratio (0.01) is ours.
4. **US GDP on the data of the time** (`qhp/usvintages.py`,
   `data/us_gdp_vintages.csv`, Section 10.2). First-release vintages from
   ALFRED for 1991Q4 to 2019Q4. HP revision 1.15 (filter alone 1.20, data
   alone 0.44); Hamilton 0.76 (0.60 and 0.85); quantile 0.8 keeps a lower
   ratio of revision to signal than HP (0.84 against 1.08).
5. **The diagnostic on the G7** (`qhp/countries.py`, `data/g7_gdp_oecd.csv`,
   `results/asymtest/countries.csv`, Section 10.3). From 1961Q1. To 2019Q4 the
   gap rejects symmetry in no country at 10 percent, the US included (the
   evidence in the sample from 1949 does not appear from 1961); the UK
   rejects with the triples statistic on the positive side; French skewness
   (-1.96) is one quarter, 1968Q2. To 2026Q3 the gap rejects for Canada only.
   The paper says this plainly.

Tests: five new ones (`three_more_filters`, `published_designs_on_other_trends`,
`errors_with_the_level_removed`, `diagnostic_on_the_g7`, `us_vintages`); the
whole suite, 58 tests, passes in under a minute. `results/cache/` (model
draws reused by `modeltrend`) is not tracked and is rebuilt by the run.

## Wave 1 on draft 6: hostile pass and first fixes (2026-12-13)

A cold referee read of the PDF, a check of the JEDC guide and of prior art, and
numerical attacks on the diagnostic. Everything found, with its status, is in
`notes/referee-pass-draft-6.md`. The referee's recommendation was "reject in
current form". What changed in this wave:

1. **New run, `qhp/permanent.py`** (`results/asymtest/permanent_*.csv`, 500
   series, about 90 seconds on 6 cores, `python -m qhp.permanent 500 6`). Five
   designs. A symmetric cycle on a trend whose growth is asymmetric (switching
   growth at Hamilton's 1989 estimates, rounded; a random walk with rare
   permanent losses) gives no false alarms, 0.04 to 0.07 for the three
   statistics. A fully asymmetric cycle behind the switching trend is not
   found (0.04 for the gap); behind rare losses it is found in 0.20. One
   quarter 8 percent lower with a symmetric cycle makes the skewness test with
   resampled residuals reject in 0.61, against 0.02 for the gap with residuals
   at their dates. New table `diag_permanent` and two paragraphs in Section 8.2.
2. **The gap and the mean-minus-median statistic.** The tracked raw files
   already held the Cabilio-Masaro statistic of the HP cycle (`medgap_hp`).
   Its correlation with the gap across series is 0.78 in the median design
   (0.45 to 0.82), and it rejects in 0.43 of series from the skewed designs
   where the gap rejects in 0.48. Section 8.1 says so, cites Cabilio and Masaro
   (1996) and states the gap as a contrast in the manner of Hausman (1978).
3. **Sampling error of the rejection rates.** Resampling the series and the
   bootstrap series behind the critical values gives standard errors of up to
   0.02 in the symmetric designs, 0.04 in the median skewed design and up to
   0.10 (`asyse` keys in `paper/make_paper.py`). Section 8.2 reports them and no
   longer ranks the three statistics; the recommendation says to read the
   triples statistic first if power is what matters. The different numbers for
   kappa = 1 in the two tables of Section 8.2 are other draws, said in a note.
4. **Wording that the tables contradicted.** The null of the bootstrap is
   stated as a joint one. The rejections in the wage-rigidity design with the
   paper's shocks are called false alarms against the true cycle. "A rejection
   tells the user that the zero mean of the HP cycle is not the centre of the
   true cycle" is replaced (in the lower-bound model the cycle has deep slumps
   and a positive mean). The level share is defined as the per-series quantity
   and its 10 percent baseline in a symmetric design is stated. "Not revised"
   for Hamilton's filter is now "hardly revised". Appendix E says that its
   tables use the first 500 series.
5. **Submission format.** Abstract 248 words (JEDC allows 250). Keywords and
   JEL codes. Psaradakis and Vávra cited as published (2019). The absolute-fit
   trend is credited to Yamada (2023) at one half where it is introduced. The
   superscripts of the two cycles no longer read as powers. One of the three
   reference details in the open-point box (Randles et al.) is confirmed.

Tests: one new (`diagnostic_when_the_trend_is_asymmetric`), 59 pass. The paper
is 48 pages; nothing was cut in this wave.

Checked and not in the paper: the estimated unobserved-components model
against the smoother at the true parameters (1.98 against 1.56, HP 1.80, on 60
series; the excess is samples where the likelihood piles up, not a bug), and
the diagnostic on US unemployment, industrial production and payrolls from
1960 (numbers in the notes file).

Environment note: the pinned requirements need Python 3.12 or later. On the
Windows machine a Python 3.13 environment sits in `.venv313/` at the root of
the clone (not tracked). `make_paper.py` and the tests rewrite
`results/us/us_repairs*.csv` and two figures with differences in the fourth
decimal on Windows; these are restored with `git checkout` and not committed.


## Fix pass on draft 7, first part (2026-12-13, evening)

The plan is `notes/fix-plan-draft-7.md`. Bruno's instructions for it: no
journal is chosen, there is no limit on the number of cycles, papers are
fetched before he is asked for them, and "the goal is to build as much as
possible; we can then pick what is best". What changed:

1. **Unemployment and industrial production** (plan A3, A4). New data file
   `data/us_unrate_indpro.csv` from the BLS and the Board of Governors (FRED
   refused scripted downloads; the file agrees with the dissertation's FRED
   copy on the 260 quarters they share). `qhp/usother.py` applies the
   diagnostic. Symmetry is rejected for the unemployment rate from 1948
   (two-sided p-values to 2019Q4: gap 0.023, triples 0.003, skewness 0.024),
   one-sided for industrial production from 1948 (0.029, 0.015, 0.040), and
   not from 1919 (gap 0.174). New subsection and table in Section 10.
2. **The fat-tails result has an explanation that was tested** (plan D3).
   The draft said that resampling fails with fat tails because the residuals
   of the sieve come in clusters, "which we have not tested". Tested, and it is
   not so: the squared residuals are uncorrelated in that design, and with
   independent draws from a Student distribution with four degrees of freedom
   the skewness test with resampled values rejects in 7.4 percent of samples
   at a nominal 5, against 4.9 with signs changed in place. `qhp/tailcheck.py`,
   `results/asymtest/tail_check.csv`. The sentence is replaced.
3. **Reference points for Table 3** (plan E1, part of E2). The tracked run
   `results/benchmark_*.csv` (best linear smoother and a particle smoother at
   the true parameters, 160 series) was not in the paper. It is now a table
   and a paragraph in Section 4, with the RMSE of an estimate of zero.
   Hamilton's RMSE is above that of the zero estimate in the calibrated
   design; the text now says so and says why the RMSE is a partial score for
   his filter.
4. **Credits** (plan B1, B2). The sieve bootstrap with symmetrised residuals
   is credited to Psaradakis (2003), with Psaradakis and Sola (2003) and
   Psaradakis and Vávra (2019) as its applications; the draft credited only
   the last and said 19 tests where their paper has twenty. The version with
   residuals at their dates is placed with Gonçalves and Kilian (2004) and
   Davidson and Flachaire (2008).
5. **Literature** (plan B3, B4). De Long and Summers (1986), McKay and Reis
   (2008), Kohlscheen, Moessner and Rees (2024), Schüler (2024), Franke,
   Kukacka and Sacht (2025), Kamber, Morley and Wong (2025), Koenker, Ng and
   Portnoy (1994), Schnabel and Eilers (2009), each for what its text says.
   The open-point box says in which version each was read. Verbrugge (1997)
   has its pages. The G7 subsection compares with Psaradakis and Sola's tests
   on the same seven countries (they reject for four, on samples to 1997).
   An earlier note of ours said they "found little"; that was wrong.
6. **Replication notes** (plan C1, C3 in part, C4, C5).
   Schmitt-Grohé and Uribe: with the wage grid printed in the article (500
   points between 0.5 and 5.3) our code gives a mean unemployment of 13.5
   percent, the baseline of the article's Table 4. The book slides' grid gives
   11.3 against their 11.7. Abbritti and Fahr: the model is that of the
   working paper; the article's tables have other moments, now listed next to
   ours (unemployment s.d. 6.63 in the article, 4.59 in the working paper,
   4.40 here). Garga and Singh: "which has no appendix" was wrong and is
   removed; the manuscript of June 2020 refers to appendices that we have not
   seen and gives no values for the coefficients of the rule in its main text.
7. **Abstract** (plan D1): approach first and no numbers, as
   `Bruno_writing_style.md` asks. 258 words.
8. **Full bootstrap** (plan A1): `qhp/fullboot.py`, eight designs, four
   lengths, 399 draws for each of 1,000 series, running. A faster search for
   the smoothing parameter (`match_roughness_near` in `qhp/filters.py`, a
   third of the solves, same stopping rule) is used for the bootstrap draws
   only; no existing result is touched by it.
9. `README.md` rewritten for the paper as it is; `CLAIMS.md` marked as the
   record of the first short version; `HANDOFF.md` no longer names a journal.

Tests: five new (`unemployment_and_industrial_production`,
`fat_tails_and_resampling`, `full_bootstrap_module`,
`best_achievable_benchmark_and_journal_checks`,
`roughness_matching_from_a_guess`), 64 in all. The paper is 50 pages.

Waiting: the published article of Aiyar and Voigts (2025) and the online
appendix of Garga and Singh (plan C2, C3).

## Fix pass on draft 7, second part (2026-12-13, night)

10. **Testing before repairing** (plan A5). `qhp/pretest.py` joins the run of
    the diagnostic and the run of the repairs by series (no new simulation)
    and writes `results/repairs/pretest.csv`. New subsection 9.4 and table.
    For the median trend the test changes little. For a quantile of 0.8 it
    cuts the largest loss in the six designs without negative skewness from
    66 percent to about 1 percent and keeps part of the gain elsewhere; it
    does not protect in the lower-bound model (17 percent worse than HP).
    One sentence on it in the introduction. Test `testing_before_repairing`.

Not run after this part: the whole test suite (the new test passes on its
own; the suite passed, 64 tests, before this part). Still open in the plan:
A2 (Section 8.2 from the full bootstrap, which is running), A6, D2, D4, D5,
D6, the second "our reading" sentence (Section 10.1), E2 for the published
designs, C2 and C3.

## Fix pass on draft 7, third part (2026-12-14, morning)

11. **Section 8.2 from the full bootstrap** (plan A2, D5). The run of
    `qhp/fullboot.py` (399 artificial series for every simulated series,
    residuals at their dates, four lengths) has 375 series for each of
    eight designs at the time of writing and goes on. `paper/make_paper.py`
    reads `results/asymtest/full_summary.csv` (keys `full:`, `fullrange:`,
    `fullcount:`, `fullwarp:`, `warpsd:`) and writes Table `tab:diagfull`.
    The number of series is itself a key, so the text follows the run.
    What it shows, two-sided at 5 percent:
    - false alarms between 0.03 and 0.06 for the three statistics in four
      symmetric designs at 120, 200, 240 and 304 quarters;
    - power rises with the length; at 304 quarters the gap rejects in 0.63
      of series from the plucking model and 0.22 from the lower-bound model;
    - **the gap is the least powerful of the three**. It is below the
      triples statistic in all 16 cells (four designs by four lengths) and
      well below skewness in the two published designs (0.63 against 0.87,
      0.22 against 0.44 at 304 quarters).
    The text now says this in Section 8.2, in statement 5, in the abstract
    and in the conclusion. The paper has not been reorganised around another
    statistic. That choice is Bruno's.
12. **The fast method understates the skewness test.** In the symmetric
    designs the fast (warp-speed) method and the full bootstrap agree to
    0.03. In the plucking model at 200 quarters the fast method gives the
    skewness test 0.22 and the full bootstrap 0.72. Tested reason, from the
    stored runs: the fast method takes one critical value for a design, and
    in that model the spread of the artificial series differs by sample
    (s.d. 0.36 in the third of samples with the smallest skewness, 0.87 in
    the third with the largest; for the gap 0.063 and 0.059). The sentence
    "the experiments do not rank them" is gone, and the 49-design table is
    described as a guide to where power is high and low, not as a ranking.
    The sentence on the G7 that quoted "14 to 85 percent at 200 quarters"
    now quotes the two published designs of the full bootstrap.
13. **A second run for the other published designs.** `qhp/fullboot.py`
    takes `broad` as first argument and then runs the fourteen published
    designs not in the first run. Seeds depend on the position of a design
    in `DESIGNS`, which is only appended to. `summarise` now leaves out a
    round that some design has not finished. The run is chained after the
    first run reaches 500 series (see `HANDOFF.md`). An open-point box in
    Section 8.2 says that the table and the statements of power will cover
    all seventeen published designs when it ends.
14. **Shape against level for the three statistics** (plan A6, D2). Section
    8.3 gave the two correlations for skewness only. They are now given for
    the gap (0.85 with the skewness of the true cycle, 0.21 with its mean)
    and the triples statistic (0.78, 0.23) as well. Statement 5 uses the
    same words.
15. **Table of simulated designs** (plan D4). Table `tab:simdesigns` in
    Section 3 is written from `simsection.designs()`, the calibration and
    the defaults of `dgp.simulate_ms`, so it cannot drift from the code.
16. **The second untested reading** (plan D3). The draft said, untested,
    that a high quantile is revised less because it "leans on the
    expansions". Split of the revisions on US GDP by the sign of the final
    Hodrick-Prescott cycle (key `rtsplit:`): at a quantile of 0.8 the
    revisions are 0.54 of those of HP in the 77 quarters above trend and
    1.13 in the 76 below. The paper now says that a high quantile is more
    stable when output is high and no more stable in a slump.
17. **Hamilton against zero in the published designs** (plan E2). An
    estimate of zero in every quarter has a lower RMSE than Hamilton's
    filter in 14 of the 17 published designs and than no other filter in
    any. Hamilton's correlation with the true cycle is below that of HP in
    all 17 (0.38 to 0.63 against 0.56 to 0.86). Keys `modstat:ham_*`.
18. **Style** (plan D6). One paragraph that opened with "We" and five
    semicolons in the replication notes rewritten. No em dashes, banned
    connectives or hedges were found in the text. The conclusion is split
    in two paragraphs and brought in line with items 11, 14 and with the
    section on testing before repairing.
19. **The gap without the search** (plan A6). The plan asked for the gap
    "with both trends at 1600". A fixed parameter for the absolute fit is
    not invariant to the scale of the series, so `qhp/gapvariants.py` tries
    two rules that are (the parameter scaled by the mean absolute HP cycle,
    by equal slopes or by equal values of the two fit terms), each with one
    quadratic programme in place of about a dozen. Five designs, 300 series,
    critical values of the fast method. The rules give a smoother trend
    (parameter 1.5 to 1.7 times that of the search in the median series), a
    statistic correlated 0.88 to 0.94 with the gap, a wider distribution
    under the null, and less power in three of the four skewed designs
    (0.21, 0.50 and 0.47 against 0.29, 0.63 and 0.61; equal in the
    lower-bound model). One paragraph in Section 8.1 says that matching the
    roughness is worth its cost. `results/asymtest/gap_variants.csv`, key
    `gapvar:`, test `gap_without_the_search`.
20. **Hostile pass on draft 7.** A cold reader on the PDF of `f2dc87d`.
    Report and our checks of it in `notes/referee-pass-draft-7.md`; the
    plan that follows, which is not started, in `notes/fix-plan-draft-8.md`.
    Four of its points were errors of this fix pass and are corrected:
    the sentence of Section 8.4 that still said the gap has "a few points"
    less power than the triples test (it is 0.09 on average over the 16
    cells and 0.18 at most, key `fulldiff:`); the conclusion's "all three
    reject" for unemployment, which holds for 1948 to 2019 and not to 2024;
    the note of the full-bootstrap table on which series it uses; and
    "Draft 6" in the title footnote.

## Draft 8, first part: the paper in four steps (2026-12-14)

Plan: `notes/fix-plan-draft-8.md` (second version), after Bruno's go. The paper is reordered on his four
steps. Nothing was deleted from the repository; what left the text is listed in item 9.

1. **Order of the paper** (S1.1, S2.1, S3.5, S3.6, S4.1). Sections: 4 The filters when the cycle is
   asymmetric (level, shape, end of sample); 5 Is it the loss function? (penalty, absolute fit, asymmetric
   fit, rules); 6 The two fits compared: a diagnostic (statistic and null, series whose cycle is known,
   what a rejection says, testing before repairing, US series, six other countries); 7 Away from these
   filters; 8 Conclusion. The introduction, the abstract and the conclusion follow the four steps. The
   numbered statements are now seven, grouped by step. The main text is 31 pages (was 39 of 53).
2. **Credits and what is added** (S1.1). The paragraph "what this paper adds" no longer claims "scale and
   separation" as the contribution. It says that several results are known for one filter, one model or one
   kind of series and that the paper puts them on one footing and adds to them. Level shares are given as a
   range and a median over the 17 designs (9 to 63 percent, median 36) in place of the two largest.
3. **Table of the 17 model designs** (S1.2, referee R1, P2). New `design_table` in `paper/make_paper.py`
   reads the parameters from the code (`GSParams`, `HNSParams`, the design dictionaries, and the source of
   `modelsection.draw` for the strong-hysteresis value). 8 designs are a paper's calibration, 6 are variants,
   3 are twins. It replaces the list of models; the replication table moved to Appendix B. "Published
   designs" is "model designs" everywhere.
4. **No design dropped on results** (X4, P11). `results/models/summary.csv` has 12 designs of our four
   stylised models that are not in the paper. Checked from the tracked file: their mean errors are minus the
   mean of the cycle to within 0.03, and Hamilton's filter has the largest error in 12 of 12. The paper says
   so (keys `stylised:`).
5. **RMSE defined, standard errors given** (S1.4, referee R5). Section 3.3 now says that the RMSE of a
   design is the mean over series of the RMSE of each series, that ratios are ratios of such means, and that
   the level share is pooled, with the largest standard errors of RMSE, mean error and skewness (keys
   `sestat:`, computed from the per-series files).
6. **The lower bound** (S1.3, mismatch 7). The introduction says "in most of these models the cycle has a
   negative mean". Section 3.3 states the positive mean of the lower-bound model (0.19, and 0.23 without the
   bound) and that a skewed cycle is not always a displaced one.
7. **Step 3 on the bootstrap a user can run** (S3.1, S3.2, S3.7, referee F2, F3, R2).
   - One table in the text (`tab:diagfull`, new layout): the gap at 120, 200 and 304 quarters, one-sided at
     304, and the triples, skewness and mean-minus-median tests beside it. 500 series for each of eight
     designs at this commit. The table by length for all statistics is in Appendix F.
   - The text says that the gap is the mean-minus-median statistic of Cabilio and Masaro for the cycle with
     an absolute fit, and compares it with that statistic on the Hodrick-Prescott cycle (above it in 13 of
     16 cells, by 0.04 on average).
   - New key `fulljoint:`. A test that rejects when either the gap or the triples statistic has a p-value
     of 0.025 or less rejects in 0.69 and 0.31 of series from the plucking and the lower-bound model at 304
     quarters, where the triples test alone has 0.73 and 0.35. Combining the two does not help.
   - The bootstrap is described in five steps (mean of the change, order by AIC on a common sample, first
     12 changes with one sign, residuals at their dates, the two p-value formulas), with a test that the
     code does what the steps say.
   - The fast (warp-speed) method is out of the main text. Its tables are in Appendix F with their limit
     stated in the first paragraph.
8. **What a rejection says** (S3.3, referee F4). Section 6.3 replaces the correlation with the raw mean
   (0.21, a number in other units than the statistic) by the mean over the standard deviation (0.53; 0.70
   in ranks) and by partial correlations: gap and standardised mean given skewness -0.08 over 49 designs and
   0.20 over the 17 model designs; gap and skewness given the standardised mean 0.78 and 0.77 (new
   `Data.shape`, keys `shape:`). The statistics follow the level only through the shape.
9. **What left the text.** To Appendix F: the 49-design table, the tables on shocks that are not normal and
   on an asymmetric trend, the gap without the search, the classifier. To Appendix G: the table of
   estimated US cycles and the two real-time subsections (one paragraph remains in the text). To Appendix
   H: the other simulated designs and the best achievable estimate. Out of the paper: the one-sided learned
   filter on US GDP in quasi real time (table and paragraph; `results/learned/end_us.csv` and the code
   remain), and the second half of the discussion of the one-sided network.
10. **Step 4** (S4.1). Four paragraphs and one table in the text (`tab:learnedtext`, new: the two networks
    by training mix). Appendix C keeps the design and the full tables.
11. **Testing before repairing with the p-value of each series** (S3.4, started). `qhp/pretest.py` has
    `run_full`, which uses the decisions of the full bootstrap and writes `results/repairs/pretest_full.csv`
    for the designs the run has reached (three at this commit). In the plucking model the rejection rate is
    0.74 where the pooled critical value gave 0.85, and a quantile of 0.8 on a rejection has 0.77 of the
    RMSE of Hodrick-Prescott. The table of the text still uses the pooled critical value until the fourteen
    other model designs are in.
12. **The long run.** `qhp/fullboot.py` has a third group (`EXTRA`, appended, so no seed changes): straight
    and broken lines, persistence 0.97, fat tails, a variance break, a symmetric Markov-switching process,
    the three designs with an asymmetric trend or an outlier, and two fully asymmetric cycles behind a
    volatile trend. Stage one ended at 500 series for each of the first eight designs. The fourteen other
    model designs are running (125 series each first).
13. **Mismatches of the referee's list** (X1): 1 (two samples for one skewness, now both named), 3 (lengths
    shared by the two runs), 5 (two samples for the quantile of 0.8, both given), 7 (item 6), 9 (highest
    false alarms now with the length, and the hysteresis design at 120 quarters named), 10 (the skewness
    column across tables). Mismatch 6 waits for item 11.
14. **Literature** (X3, started). Read and cited: De Long and Summers (1988, journal pages 433 to 437) for
    the gaps view; Kim, Morley and Piger (2005, from the working paper of 2003). No open copy found of
    Morley and Piger (2012) or Sinclair (2010), nor of Athreya (1987) on the bootstrap with heavy tails; not
    cited. The sentence that the failure of resampling "was not what we expected" is gone.
15. **Appendix A** has a paragraph of implementation details (referee P8), with a test that each constant
    it states is the one in the code.
16. Tests: five new (`draft8` in their names). A bug of this pass, caught before the commit: the new table
    of the text overwrote the rows of the table of Appendix C in `make_paper.py`; fixed, with a test.

## Draft 8, second part: Hamilton's regression with another fit (2026-12-14)

17. **Step 2 for Hamilton's filter** (S2.2). New `qhp/hamiltonfit.py`: Hamilton's regression by least
    squares, by least absolute deviations and with the check function at 0.8, on 300 series of each of
    the 17 model designs (same seeds and interior quarters as the other filters). Results in
    `results/repairs/hamilton_summary.csv` and `hamilton_raw.csv.gz`; keys `hamfit:`, `hamfitrange:`,
    `hamfitcount:`, `hamfitdiff:`, and `ham:`, `hamratio:` for the calibrated design
    (`results/hamilton_i2_T304.csv`, a run of the letter stage).
    - The absolute fit leaves the RMSE between 0.969 and 1.015 of that with least squares (standard
      errors at most 0.003). It is lower only in the three wage-floor designs.
    - The level error does not move (2.74 against 2.81 in the plucking model) and the cycle is not more
      skewed (-0.27 against -0.38, truth -1.20).
    - The quantile fit gains in 4 designs (0.77 in the plucking model, 0.75 in the baseline wage floor)
      and loses up to 49 percent elsewhere, as for the Hodrick-Prescott filter.
    - Reason given in the text, with a test: Hamilton's residual is close to a two-year change, and the
      change of a time-reversible cycle is symmetric whatever the skewness of its level (skewness of the
      eight-quarter change of the calibrated cycle at kappa = 1 is under 0.1 in absolute value, where the
      cycle has under -1.2).
    A new paragraph in Section 5.2 reports this, with one sentence each in statement 5, the abstract and
    the conclusion, and a sentence that Baxter-King has no fit term and that for the unobserved-components
    model another fit is another model.


## Draft 8, third part: the diagnostic on all 17 model designs (2026-12-14)

18. **The per-series bootstrap now covers the 17 model designs** (S3.1, S3.4). The run
    `python -m qhp.fullboot broad 125 399 6 125` ended on 14 December (125 series, 399 artificial series
    each, four lengths, for the fourteen model designs that the first run did not have). Block files in
    `results/asymtest/full/`, summary in `results/asymtest/full_summary.csv` (group `broad`).
    - Three model designs with a symmetric cycle (collateral constraint, its linear counterpart,
      hysteresis without the bound): the three statistics reject in 0.008 to 0.072 of series over the
      four lengths (standard error about 0.02).
    - Nine other designs with negative skewness, 304 quarters: the gap rejects in 0.23 (plucking at 4
      percent inflation) to 0.98 (wage rigidity with demand shocks) of series, one-sided 0.35 to 0.99.
    - Ranking over the eleven designs with negative skewness: the gap is below the skewness test in all
      eleven and below the triples test in 7. In the two hysteresis designs and the plucking model at 3
      and 4 percent inflation it is level with or ahead of the triples test, within two standard errors.
    - Wage rigidity with the paper's shocks: true skewness -0.01, rejections 0.19 (gap), 0.35 (triples),
      0.50 (skewness). The same was in Appendix F with the fast method; it is now in Section 6.2 as the
      design that shows the null is about the filtered series.
    - Lower bound without the bound (skewness +0.41): 0.18 two-sided, 0.02 against deep slumps.
19. **Table 9** (`tables/diag_full`) has 22 designs in four blocks and a column with the number of
    series (500 or 125). The appendix table by length has the same designs. New keys `fullset:` and
    `fullsetcount:` (sets `skewed`, `skewed9`, `symm`, `models`).
20. **Section 6.4 uses the p-value of each series** (`python -m qhp.pretest full`,
    `results/repairs/pretest_full.csv`, `tables/pretest_full`, keys `pref:`, `prefrange:`). A quantile of
    0.8 applied on a rejection ranges from 0.76 to 1.14 of the RMSE of the Hodrick-Prescott filter
    (0.67 to 1.70 applied always); the largest loss in the six designs without negative skewness falls
    from 70 to 2 percent; the lower-bound model still loses 14 percent. New in the text: in the two
    hysteresis designs the tested quantile is below both alternatives (0.92 against 1.01, 0.84 against
    0.87). The run with the pooled critical value (`pretest.csv`) is kept for one sentence of
    Appendix F, which says that the two methods agree.
21. Statement 6 of the introduction and the conclusion give the range over the eleven designs. The
    open-point box of Section 6.2 is gone; three boxes remain (sources read, versions read, Appendix B).
    One new test (`test_draft8_diagnostic_on_all_model_designs`).

## Hostile pass on draft 8 (2026-12-14)

22. A cold reader read the PDF of commit `234a18b`. Its report, with our own check of each point, is in
    `notes/referee-pass-draft-8.md`, and the plan for draft 9 in `notes/fix-plan-draft-9.md`. Four slips
    of draft 8 itself were corrected at once:
    - **The absolute fit and the level.** The abstract, statement 5 and the conclusion said that the
      absolute fit repairs none of the level. It removes 5 to 45 percent of the mean error in the ten
      designs whose cycle has a negative mean (median 15) and adds to the error at the lower bound
      (-0.29 against -0.19). The three sentences and Section 5.2 now say so (key `meancut:`). For
      Hamilton's regression "the level stays where it was" became "moves little outside the wage-floor
      designs", with the largest difference (0.56) stated.
    - The sentence "A model that is not linear does not by itself set the tests off" is gone. One of
      the three designs behind it is linear and one is described in the paper as close to symmetric.
    - "Lowers it in 3 designs" is now "by more than two standard errors in 3 designs" (a fourth ratio
      is 0.9998).
    - In Section 6.4 the wage-rigidity model is the exception in its rejections, not in its loss.
    One new test (`test_draft8_absolute_fit_and_the_level`). Nothing else of the report is acted on
    before Bruno's go.

## Draft 9: the fix pass on the hostile reading of draft 8 (2026-12-14)

Bruno's go on the six decisions of `notes/fix-plan-draft-9.md`, all as recommended (D5 with "no worries
if it is a bit longer"; D6 is his: he asks for copies of three papers).

23. **Step 1 is a property, and its cost is the finding** (D1, referee F1). Section 2 says that the
    centring is a property of the filters and not a finding. The introduction has three statements
    where it had seven. Section 4 reports what the centring costs by model. New in
    `paper/make_paper.py`: `Data.levelsplit` splits the level share of the Hodrick-Prescott error into
    the squared mean of the mean errors of a design (systematic, what one constant would remove) and
    their variance across series; keys `levelsplit:`. Systematic part, deviation from the path without
    shocks: 2 to 56 percent in the eleven skewed designs (median 26), at most 6 in the other six. The
    confirmations on other trends and filters are two sentences.
24. **The definition of trend** (D2, referee F2). Section 3.3 argues for the path without shocks by its
    use (the gaps view; what a policy rule responds to) and says that against the deviation from
    average output no filter has a level error. Table 2 is new (`tables/models_text`) and has the scores
    against the model's own gap beside the main ones. Against the model gap the systematic part is 1
    to 81 percent in the skewed designs (median 38).
25. **Step 3 is an evaluation of symmetry tests** (D3a, referee F3). Section 6 asks whether the
    difference between the two fits is enough to infer asymmetry and answers that it gives a valid test
    and not the best one. The statistic is called the fit difference (it was "the gap", which is also
    the output gap), in the text and in every table header. The triples test is recommended. The
    sentence on Hausman is gone. A paragraph says that no proof of validity is offered and that the
    evidence is the size experiments. One set of p-values from 999 artificial series of 288 quarters
    takes about 68 seconds on one core (timed in `python -m qhp.extras unrate`), and the text names the
    function a user can call (`qhp.asymtest.apply`). Section 6.3 of draft 8 is one paragraph and a
    footnote. New figure `figures/power_length.pdf`.
26. **Testing before repairing with three tests and paired standard errors** (referee R5, R8).
    `qhp/pretest.py` (`run_full`) writes, for each repair, the tested repair minus the repair applied
    always over the RMSE of the filter, with the standard error of the paired difference. Table 5 of
    the text (`tables/pretest_stats`) has the quantile trend at 0.8 after each of the three tests. The
    table of draft 8 is Table `tab:pretestfull` in Appendix F. A sentence that was not in draft 8: at
    the lower bound the test with more power does more damage (the skewness test rejects in 57 percent
    of series and the tested quantile has 1.26 of the RMSE of the filter, against 32 percent and 1.14
    with the fit difference).
27. **Step 2 with one table for the two filters** (referee F4, R7). `tables/fits` (Table 3) has, for the
    Hodrick-Prescott penalty and for Hamilton's regression, the RMSE with an absolute fit over that
    with a squared fit and the mean error and the skewness with each. The tables of the penalties and
    of the rules, the table of shapes and the table of the last quarter are in a new Appendix C.
    Section 5.4 is one paragraph.
28. **Data** (referee R8, R9). One table for the US series (`tables/diag_us_all`), with two rows that
    filter the unemployment rate in other ways (`python -m qhp.extras unrate`, tracked in
    `results/asymtest/us_unrate_robust.csv`; the first variant repeats the tracked run to the fourth
    decimal). The result is weaker than the text of draft 8 implied and the text says so: with a
    smoothing parameter of 100,000 the two-sided p-values are 0.123 (fit difference), 0.001 (triples)
    and 0.053 (skewness), and in logs 0.041, 0.055 and 0.152. No statistic rejects at 5 percent in all
    three ways of filtering. The 2026Q3 half of the G7 table is discussed (Canada rejects with two
    statistics; France's skewness has a p-value of 0.01 with the wild bootstrap, so its protection
    against one quarter is not complete). The text says that the tables hold more than a hundred
    p-values without adjustment and where each sample ends.
29. **The lower-bound twin** (referee R3). Its positive skewness is the cost of changing prices in the
    model's resource constraint (output is consumption plus a cost that is quadratic in inflation, and
    the target is 2 percent). `python -m qhp.extras hns`: without the bound the log of consumption has
    a skewness of -0.02 and the log of output 0.40 over 400,000 quarters. Appendix B says so. The
    abstract says "checked against a number that its paper reports, with variants of our own".
30. **Length** (D5). 29 pages of text with the three open-point boxes (33 in draft 8), 8 tables and 4
    figures (13 and 2). Tables and figures of the text float. A supplementary part at the end has the
    tables against the model gap, the trained classifier and the US estimates in real time. New figure
    `figures/example_series.pdf` (one series of the plucking model, `python -m qhp.extras example`).
31. **More designs with a bootstrap for every series** (referee R1, R13). `python -m qhp.fullboot extra 125 399 6 125`
    runs the test as a user runs it on eleven designs that Appendix F had only with the fast method
    (`results/asymtest/full/full_<design>_B399_0000.csv.gz`, group `extra` of `full_summary.csv`,
    `tables/diag_full_extra`). Nine have a symmetric cycle: a straight-line and a broken-line trend, a
    persistence of 0.97, Student t shocks, a variance break, the symmetric Markov-switching cycle, the two
    asymmetric trends and one outlying quarter. Over 102 rates (three statistics, four lengths, two for
    the Markov-switching design) the mean rejection rate at 5 percent is 0.050 and the range 0.000 to
    0.112, with a standard error of 0.02 for each; two rates are above 0.09. The highest is the fit
    difference on the last 120 quarters of the Markov-switching design. The two designs with a fully
    asymmetric cycle say how far the trend hides it: 0.24, 0.26 and 0.22 at 304 quarters behind a random
    walk, and 0.03, 0.02 and 0.01 behind a trend whose growth switches between two states. The second
    was already in the fast method (0.04) and the text had not drawn the consequence; Section 6.4 now
    says that the tests have no power there. Section 6.3 cites these rates in place of those of the fast
    method.
32. **The changes of the model cycles** (referee R7). `python -m qhp.extras reversibility 300 2` writes
    `results/repairs/reversibility.csv`: the skewness of each model cycle and of its change over one and
    eight quarters, 300 series for each design. The argument for why an absolute fit changes little in
    Hamilton's regression was made for a reversible cycle, which the calibrated process is and the
    models need not be. In the eleven skewed designs the eight-quarter change has a skewness between
    -0.31 and 0.03 where the level has -1.59 to -0.43, and it keeps less than a quarter of the skewness
    of the level in ten of them. The exception is the wage floor with gamma = 0.96 (-0.31 against -0.84).
    Section 5.2 has these numbers.
33. **Which test, and why** (D3a; a correction of this pass). The first text of draft 9 said that the
    triples test is "near the top in every design". It is not: at 304 quarters the skewness test rejects
    more often in six of the eleven skewed model designs and less often in four. The recommendation now
    rests on what it can rest on, that one quarter does not move the triples statistic, which matters in
    any sample with 2020 in it, and the text says that a user without such a quarter should read the
    skewness test beside it. The abstract, statement 3 and the conclusion say the same.
34. **A linear filter beside the network** (D4, referee R11). `python -m qhp.extras linear 800 200 3` fits,
    by least squares with a ridge of 1e-6, a filter that is linear in the inputs of the network (the 81
    quarters of the window and two statistics of the Hodrick-Prescott cycle) to the training windows of
    each training mix, and scores it on the test series of the network (`results/learned/linear.csv`,
    columns of `tables/learned_text`). Fitted to all seven models it is below Hodrick-Prescott in 15 of
    the 17 designs, with ratios from 0.69 to 1.06, where the network (mean of three runs) is below in 16
    with 0.54 to 1.09. The network is below the linear filter in 13 designs, 10 of them skewed, when both
    have seen the model, and in 9 of 17 when neither has, with a ratio of the two between 0.88 and 1.13.
    The paper now says that most of the gain over Hodrick-Prescott does not need a network and that what
    the network adds does not carry over to a model it has not seen (abstract, introduction, Section 7,
    Appendix D). This weakens what draft 8 said for the learned filter, and it is the more useful result.
35. **Two model cycles on a random-walk trend** (referee R2). `python -m qhp.extras rwtrend 125 399 5` puts
    the cycles of the plucking model at 2 percent inflation and of the lower-bound model on the
    random-walk trend of Appendix E and runs the three tests with a bootstrap for every series, the
    median trend, and the quantile trend at 0.8 with and without the test
    (`results/asymtest/rwtrend_raw.csv.gz`, `rwtrend_summary.csv`). At 304 quarters the fit difference,
    the triples test and the skewness test reject in 0.45, 0.54 and 0.67 of the plucking series (0.63,
    0.73 and 0.88 on the trend of the text) and in 0.16, 0.25 and 0.32 of the lower-bound series (0.21,
    0.35, 0.46). The median trend has 0.94 and 0.99 of the RMSE of Hodrick-Prescott (0.93, 0.96), and the
    quantile trend applied on a rejection 0.81 and 1.12 (0.77, 1.14). A paragraph of Appendix F and one
    sentence of Section 6.3. In the summary file the columns on the repairs are for the whole series and
    are to be read at T = 304 only.
36. **Tests.** Ten tests with `draft9` in their names (the level split, the structure of the text, the
    tested repair, unemployment filtered in other ways, the lower-bound twin, Hamilton in each design,
    the extra designs, the changes of the model cycles, the network against a linear filter, the
    random-walk trend). Each names the cells or the designs that a sentence names.

## Hostile pass on draft 9 (2026-12-14)

37. A cold reader read the PDF of commit `7220c4a`. Its report, with our own check of each point, is in
    `notes/referee-pass-draft-9.md`, and the plan for draft 10 in `notes/fix-plan-draft-10.md`. The
    judgement is lower than for draft 8 (desk rejection about 70 percent with the unfinished parts
    cleaned, against 45). Slips of draft 9 itself were corrected at once, and nothing else was changed:
    - the footnote said "Draft 8";
    - the abstract and Section 3.2 said that each model is checked against a number of its paper, and
      Kim and Nelson report no simulated moments;
    - Section 3.3 said that the results on the shape and on the tests "do not depend on the definition"
      of the true cycle. The tests use no target, but the skewness of the true cycle does depend on it
      (-0.04 and -1.17 in the wage-rigidity model with the paper's shocks), and the text now says so;
    - "The systematic part is what asymmetry adds" (the lower-bound twin has 6 and the lower bound 2);
    - the conclusion said that Hamilton's filter is the least accurate "in most designs" where the
      text and the files say every design; statement 1 said its cycle is "close to symmetric in every
      one" of the skewed designs, and it is the least skewed of the four in every one;
    - three model designs were called "not linear processes by construction", and two of them are;
    - "9 of the fifteen structural designs on the trend of the text" is on the fresh draws of
      Appendix E (Table 2, on other series, has 10);
    - the note of Table 8 gave the largest standard error of one of the two linear columns;
    - three references to "Section 5.2" for the quantile rules, which are in Section 5.4 since the
      reordering;
    - Canada "closest to a rejection, with 0.12" left out its p-values of 0.05 and 0.03 for the other
      two statistics.
    One point of the reader was checked beyond the files: Hamilton's filter has a mean error of about
    -0.76 at the last quarter of a symmetric series on the baseline trend. It is a property of the
    regression on a trend whose growth wanders (it is zero when the drift is zero) and not an error of
    the code. The paper does not say it yet.

## Draft 10: back to three parts (2026-12-14)

38. Bruno set the scope after the hostile pass on draft 9: the paper does three things and no more.
    (1) The usual filters against versions of them with an absolute fit, on the simulated processes, the
    published models and US data. (2) A test from the difference between the two fits, with skewness and
    the triples statistic beside it. (3) A filter trained on the models, as the constructive ending.
    The four "steps" of drafts 8 and 9 are gone, and so is the plan in `notes/fix-plan-draft-10.md`
    as far as it re-framed the paper (its list of work that needs no decision still stands).
    Taken out of the paper, with code and results left in the repository:
    - quantile trends above one half, Huber's fit, the expectile trend and the elastic net;
    - the rules that choose a quantile from the data (likelihood and mode rules) and their figure;
    - testing before repairing (Section 6.5 and its two tables);
    - the tables against the model gap (old Appendix H), the trained classifier (old Appendix I), the
      best achievable estimate (old Table 29), the quasi-real-time and vintage tables of US GDP;
    - the first-run tables of the learned filter with quantile rules beside it (old Appendix D).
    Changed:
    - Section 5 is "The same filters with an absolute fit": Hodrick-Prescott, Hamilton's regression, the
      absolute-value penalty in one short subsection, and US output (figure moved here, without the
      quantile trend).
    - Section 6 proposes the test and reports the three statistics together. The sentence that
      recommended the triples test as the one to use is gone: over the eleven skewed designs the skewness
      test rejects most often, and on US GDP the fit difference is the statistic that 2020 moves least.
    - Section 7 is a full section on the trained filter: design, results on the models, models it has
      not seen, a linear filter as benchmark, the last quarter, US output, and what the filter assumes.
      Numbers are means over the training runs, except the US table (first run, as its note says).
    - Abstract of about 175 words on the three parts; three statements in the introduction.
    - The three open-point boxes are out of the PDF and kept in `notes/sources-read.md`.
    - Paths, module names and "tracked files" are out of the text; the title footnote gives the address
      of the code only.
    - Tables: `repairs_trend` has the absolute fit, the absolute penalty and both; `realtime_trend`
      has Hamilton, the unobserved-components model and the absolute fit; `us` has the four filters and
      the two L1 versions.
    The PDF has 51 pages (67 in draft 9), the text 27.

39. The second 125 series of the fourteen model designs with a bootstrap for every series are in
    (14 December 2026, evening), so each of those designs now has 250 series and a standard error of
    at most 0.032 for a rejection rate. What moved: the fit difference rejects less often than the
    triples test in 10 of the eleven skewed designs (7 with 125 series) and less often than the
    skewness test in 10 (it was 11; the exception, the wage-floor design at 0.98, is 0.672 against
    0.664). The sentence of Section 6.3 that named four designs in which it was level with the triples
    test is replaced. Means over the eleven designs at 304 quarters: skewness 0.64, triples 0.55, fit
    difference 0.49. The file `results/repairs/pretest_full.csv` is still on the first 125 series; the
    paper no longer uses it.

## Draft 10, the referee's remaining points (2026-12-18)

Bruno answered "Yes, continue" to going on with the points of the hostile pass on draft 9 that
still apply after the cut to three parts. Nothing here adds a section; each item is a column, a
sentence or a correction inside one of the three parts.

40. What changed, by the point of `notes/referee-pass-draft-9.md` that it answers.
    - **A benchmark that puts the errors in proportion.** Table 2 has a column for an estimate of
      zero in every quarter, for both targets (`modzero`, `modzerocount` keys of
      `paper/make_paper.py`, from `results/models/raw_<design>.csv`). The Hodrick-Prescott,
      Baxter-King and unobserved-components filters are below it in all 17 designs; Hamilton's
      filter is above it in 14, all but the three wage-floor designs. Against the gap that the
      model defines the Hodrick-Prescott filter is above it in 4 designs (the three of the plucking
      model, whose gap hardly moves, and the wage-rigidity model with the paper's shocks).
    - **Hamilton's filter at the last quarter with a symmetric cycle.** Section 4.3 gives its mean
      error there from `results/sim/summary.csv` (column `end_bias`): -0.76 on the trend of the
      calibrated process and -0.72 on a broken line, against -0.10 for the Hodrick-Prescott filter;
      -0.02 on a random walk and -0.06 on a straight line.
    - **Headline numbers by status of the design.** The gain of the absolute fit and the rejection
      ranges of the tests are given for the five skewed designs that are a paper's own calibration
      (`skewedpaper` in the `range` and `fullset` keys) beside the range over all eleven. The 15
      percent gain is our variant of the wage-rigidity model and is said to be one.
    - **The trend of the calibrated process** is stated in the text (`cal` keys).
    - **Wording.** "At the nominal rate" for the size of the tests, Hamilton's cycle "close to
      symmetric whatever the truth", "large shocks" for the random-walk trend, the rejections in
      the wage-rigidity model with the paper's shocks (false alarms against the deviation from the
      path without shocks, detections against the model's gap, whose skewness is -1.17), "as it
      must be" for the mean error (true up to the quarters at the ends that the score leaves out).
    - **An asymmetric cycle and one outlying quarter together** (the reader's F5 and C20). New
      designs `outlier_k050` and `outlier_k100` in `qhp/permanent.py` and a group `outlier` in
      `qhp/fullboot.py`, appended so that no seed of an earlier design moves; 250 series each, 399
      artificial series for every series. At 304 quarters the skewness test rejects in 0.23 and
      0.37 of series, against 0.40 and 0.65 without the quarter; the triples test in 0.67 and 0.75
      (0.50 and 0.72 without); the fit difference in 0.36 and 0.70 (0.32 and 0.70). Section 6.3
      now says that the ranking of the three depends on the sample, in place of the sentence that
      no design had the two together. The rates are a third block of Table `tab:diagextra`.
    - **Literature.** Morley and Piger (2012), Morley and Panovska (2020), Beaudry and Koop (1993)
      and Jensen et al. (2020) in the introduction; Goulet Coulombe (2025) and Guimaraes (2022) in
      Section 7. How each was read is in `notes/sources-read.md`; no number from them is quoted.
    - **Smaller points.** The subsection on the G7 is no longer headed "Six other countries"; the
      note of the US table says what 2020 does to the unobserved-components cycle; the note of the
      table on other trends says that the last-quarter ranges of Section 4.3 are not in it. The
      two bibliography entries with pages 871 to 886 were checked against Crossref and are right.
    - **Not done.** "We" with one author and the statement of Claude's part (deferred by Bruno);
      the title; the nine symmetric extra designs are still at 125 series.

41. The linear filter at the last quarter (`python -m qhp.extras linear_end 800 300 3`, about an hour;
    `results/learned/linear_end.csv`). Least squares on the training windows of the one-sided
    network, scored on its test series at the four end dates. It is below the Hodrick-Prescott
    filter in 17 of 17 designs fitted to all models and in 15 with the model of the design left out
    (the network: 15 and 13), with standard errors of at most 0.033. The network is below the
    linear filter in 12 designs in both cases, the plucking and wage-floor designs among them.
    Table 7 has four columns for the last quarter and both mean errors of the linear filter;
    Section 7.2 no longer says that no linear filter was fitted there.

## Hostile pass on draft 10 (2026-12-18)

42. A reader who had seen nothing of the project read the PDF of commit `e10c1a8` as a hostile
    referee. Its report, with what we found when we checked each point, is
    `notes/referee-pass-draft-10.md`. Judgement: desk rejection at the JEDC level about 50 percent
    (97 on draft 9), then reject 50, major revision 45, minor 5; the same tier of journals as
    before. Its two fatal points are that no single contribution stands out after the paper's own
    caveats and that Part 3 lacks two benchmarks (HP plus a fitted constant, ratios with the mean
    error removed). Its main advice, to drop Part 3 and build the paper on the tests, is against the
    scope Bruno set and is recorded only. Slips corrected at once: a doubled backslash that printed
    "kappa" on page 16; "helps most where the filtered cycle is most skewed" (not what Table 3
    shows); "in the direction of that gap" (the mean moves, the distance quarter by quarter does
    not); the linear filter's mean error in Table 7 (the table had one fit and the text the other);
    three citations to tables that do not print the numbers; "the ten designs" (ten of the skewed
    ones); three near-ties with the triples test named; "over the sample" in the conclusion; the
    count for the last quarter with the model left out in the introduction; a note that one column
    of the table on other trends is the first 500 series. No fix pass beyond these until Bruno says
    go; the four decisions for him are at the end of the notes file.

## Draft 11: the fix pass on the hostile reading of draft 10 (2026-12-18 and 19)

Bruno said go on the four recommendations of `notes/referee-pass-draft-10.md` (D1 to D4). The three
parts of the paper stay as they are. No section, no framing and no model was added.

43. **Two benchmarks for the trained filter (D1).** `qhp/extras.py hp_constant` fits the
    Hodrick-Prescott cycle plus a constant, in units of the standard deviation of that cycle, to the
    training series of the networks: all seven models, and the six other than that of the test design;
    interior of the sample and last quarter (`results/learned/hp_constant.csv`). The constant is
    -0.44 in the interior and -0.46 at the last quarter with all models. With the model left out it
    lowers the RMSE of the Hodrick-Prescott filter in 9 of 17 designs in the interior (3 of the seven
    papers' own calibrations) and in 11 at the last quarter, and raises it where the cycle is not
    displaced, by up to 32 percent (lower-bound model without the bound). Over the eleven skewed
    designs it gains 6 percent on average in the interior, where the network and the linear filter
    gain 12 each, so about half of the gain on a skewed cycle is an average level. The network is
    below the constant in 14 of 17 designs and the linear filter in 14; the constant is ahead of both
    in the statistical plucking model and in the wage-rigidity model with demand shocks. The second
    benchmark is the ratio with the mean error removed, for which a constant does nothing: the
    network with the model left out is below one in 14 of 17 designs in the interior (first training
    run; the networks were trained on another machine and are not retrained here, so the other runs
    have no such ratio), with 0.79, 0.70 and 0.80 in the plucking, wage-floor and hysteresis models
    at their papers' calibration, 1.00 at the lower bound (the failure there is level only) and 1.38
    in the statistical plucking model (whose error is mostly level). `qhp/extras.py linear` was run
    again to record the same ratio for the linear filter (`vs_hp_c` in `results/learned/linear.csv`;
    its other columns came out identical to the file of 14 December). With the mean error removed and
    the model left out the linear filter is below one in 16 of 17 designs, the statistical plucking
    model being the exception for it as for the network. Table 7 now has two panels (interior and
    last quarter) with the network, the linear filter and the constant side by side, the ratios with
    the mean error removed and the mean errors. The abstract, the introduction and the conclusion
    say that a linear filter does about as well as the network on models that neither has seen and
    that a constant has about half of the gain where the cycle is skewed.
44. **One test is recommended (D2).** Section 6 is now "Testing the symmetry of the filtered cycle".
    The null is stated as the symmetry of the cycle that the filter delivers, in the abstract, the
    introduction and the section. The triples test with the wild bootstrap is the one the paper
    recommends; the fit difference "is reported for what it measures", the number of percentage
    points by which the trend moves when the fit is changed. "Valid" is gone as a claim ("We have no
    proof that either version is valid for these statistics"); "false alarms" became "rejections
    under symmetry"; the two versions of the bootstrap are "the wild bootstrap" and "resampling" in
    text and table headers.
45. **No plucking filter among the usual ones (D3).** One sentence in Section 5.1: the plucking
    unobserved-components models of Kim and Nelson and of Sinclair allow a cycle whose mean is not
    zero; they are not run as filters here.
46. **Length (D4).** The paper has 43 pages where draft 10 had 52: the text 24 (it had 28), the appendices 13 (20), the references 4. The target of 22 and 12 is not met; what is over is mostly the tables of Sections 4, 6 and 7. The introduction is three paragraphs, one for each part, and two of
    literature. Out of the paper: the figure of power by sample length, the table of the faster
    Monte Carlo and its three paragraphs, the table on permanent shocks by the faster method, the
    fit difference without the search, the table of US output under two bootstraps, the table of
    three more recent filters (a paragraph with the same numbers stays, Appendix D), the footnote on
    shapes in Section 6.4, the zero benchmark in the calibrated design. Moved: the table on other
    trends to Section 4.1 with three trends in place of four (fresh draws of the trend are one
    sentence), the G7 table to Appendix E with one paragraph in the text. Appendix tables float.
47. **The symmetric designs outside the null: 250 series.** `python -m qhp.fullboot extra 250 399 6
    125` added a second block of 125 series to the eleven designs of that group. Over the nine symmetric designs, three statistics and four lengths (102 rates) the mean rejection
    rate is 0.054. Six rates are more than two binomial standard errors above 0.05, and five of them are
    with Student t shocks at 120 and 200 quarters (0.08 to 0.09), which 125 series did not show. The
    text, the abstract and the conclusion now say that the tests reject too often with fat-tailed
    shocks in short samples. The run goes on to 500 series.
    A round of 125 series takes about an hour and a half on six cores.
48. **Counts by model.** Where a count is the argument the text now gives it over the seven models
    at the calibration of their papers (keys `trown`, `fullset:skewedpaper`), beside the count over
    the 17 designs. Table 1 calls the three designs without the constraint "No constraint" (they
    were "twins"). Section 3.2 says that the designs are based on the papers and are not exact
    replications, and that the three parameter values at which our code matches a paper's numbers
    have not been confirmed with the authors and may be errors of ours.
49. **Literature.** Eight papers were read by a reader of ours on 18 December
    (`notes/sources-read.md` says how each was read and what was not). Cited in one clause each:
    Kim and Ruge-Murcia (2009) and Benigno and Ricci (2011) as models of downward wage rigidity;
    Harvey and Jaeger (1993) and Cogley and Nason (1995) for cycles that the Hodrick-Prescott filter
    produces on integrated series; Ramsey and Rothman (1996) for symmetry as reversibility in time
    (abstract only; the statement on the change of a reversible series in Section 5 is ours and is
    not attributed to them); Coibion, Gorodnichenko and Ulate (2018) on official estimates of
    potential output; Cerra, Fatás and Saxena (2023) on permanent losses. The body of the published
    Aiyar and Voigts article could not be read; the account in the introduction now says "close to
    zero" for the multivariate filter and "a monetary or fiscal rule", after its abstract, and the
    footnote says which versions the account follows. The sentence on the mean of the cycle not
    being identified is now attributed to Morley and Piger only, whose Section II we read.
50. **Small points of the cold reader.** The mean error of 0.54 of the Hodrick-Prescott filter at the
    last quarter in the linear statistical model is 2.8 of its standard errors on 300 series and is
    sampling error (the model is symmetric); the note of the end-of-sample table gives the standard
    errors of the mean errors (key `endse`). The "49 designs" of the newer filters are the 32
    simulated and the 17 model designs, checked against the result file. The design in which "the
    variance halves" halves the standard deviation of the shocks (the code was right, two labels
    were not). The correlations of Section 4.2 are said to be in no table. Not done: nothing was
    sent to the authors of the models.

51. **Slips found by the cold reading of draft 11, corrected at once (19 December).** Eight sentences
    that a table or a cited paper contradicted, listed in `notes/referee-pass-draft-11.md`: the error
    of the filters is not "mostly" level (the level share is above one half in 3 of 17 designs); what
    the Hamilton columns of Table 4 are relative to; the three newer filters are not below
    Hodrick-Prescott in the interior (two of them are at the last quarter in some designs); a
    cross-reference; Hamilton's cycle is the least skewed in the model designs, not in every simulated
    one; Psaradakis and V\'avra (2019) already rank a bootstrap triples test first, which the draft
    did not say when it recommended that test; the eight designs of a sentence of the introduction;
    and both halves of what Hodrick (2020) finds. No number changed.

52. **The eleven designs outside the null of the bootstrap at 500 series (19 December).** The run of
    item 47 finished (`python -m qhp.fullboot extra 500 399 6 125`). Over the nine symmetric designs,
    three statistics and four lengths the mean rejection rate is 0.053 and the largest 0.086. With a
    standard error of 0.010 for a rate, 14 of the 102 are more than two standard errors above 0.05:
    6 with Student t shocks (0.07 to 0.08, one of them at 304 quarters), 6 with a symmetric cycle and
    one quarter 8 percent lower (skewness and triples, 0.07 to 0.09 at 200 quarters and more), and one
    each with a straight-line and a broken-line trend. The paper said that only fat tails in short
    samples were an exception. It now says that the tests reject above the nominal rate with fat-tailed
    shocks or one outlying quarter (abstract, introduction, Section 6.3, conclusion, Appendix E), and
    the paragraph that recommends the triples test says that its size is not exact with such a quarter.

## Draft 12 (19 December 2026): the fix pass on the cold reading of draft 11

Bruno said go on the plan of `notes/referee-pass-draft-11.md`. No section, table or run was added.

53. **The models are called what they are.** "Seven published models" is gone from the abstract, the
    title of Section 3.2, the caption of Table 1 and Section 7. The introduction says that three of the
    seven reproduce their paper's numbers only at a parameter that differs from the printed one and
    that none is confirmed with its authors. Section 3.2 names the four that are reproduced without
    such a departure (the two plucking models, wage rigidity, the wage floor) and says that the level
    numbers of the introduction are theirs. Section 7.2 gives the count of the network over these four
    (key `trprinted`, set `OWN4`). Nothing was sent to the authors.
54. **Level and shape.** The level is the larger part of the mean squared error of Hodrick-Prescott in
    3 of the 17 designs, which the introduction, Section 4.1 and the conclusion now say. With the mean
    error of each series removed the error has between 0.50 and 0.83 of the standard deviation of the
    true cycle, and 0.72 to 0.74 in the four designs with a symmetric cycle (key `hpresid`): most of
    the error is what a smoothing parameter of 1,600 does to any persistent cycle. The summary against
    the model gap is over the 11 designs that have a second target (9 of them skewed; keys
    `secondtarget`, group `skewed2`), and the text says that the other six repeat the first target.
55. **One null.** The null of the tests is the symmetry of the filtered cycle. The bootstrap imposes a
    condition that is sufficient for it. Section 6.4 no longer calls the rejections in the wage-rigidity
    model "rejections of a true null": the Hodrick-Prescott cycle of that model has a skewness of
    -0.40 where the true cycle has 0.02, so under the null as stated they are correct.
56. **The test section.** A paragraph on the mean minus the median of the Hodrick-Prescott cycle, which
    Table 5 printed and the text did not mention: it rejects in 0.46 of series on average over the
    eleven skewed designs where the fit difference rejects in 0.49, without a second trend. The
    paragraph that recommends the triples test says that part of its ranking is the bootstrap (the
    skewness test rejects in 0.81 of series with resampled residuals and 0.61 with the wild bootstrap
    in the calibrated design with kappa = 1) and why the wild bootstrap is kept. The choices that the
    experiments do not vary are listed. Bai and Ng (2005) and Psaradakis and V\'avra (2022) are cited
    for the theory that exists for stationary series, after reading them (`notes/sources-read.md`).
    Power for the G7 samples is quoted at 240 quarters. "Should recover that" is gone.
57. **The trained filter.** The abstract says that it fails at the lower bound. Counts of Table 7 are
    taken at the two decimals that the table prints, with ties on neither side (the network is ahead
    of the linear filter in 8 designs and behind in 7 with the model left out, where draft 11 said 9;
    the constant is below Hodrick-Prescott in 10 designs and 4 calibrations at the last quarter,
    where draft 11 said 11 and 5). The mean error of the network is larger in absolute value than
    that of Hodrick-Prescott in 8 of 17 designs with the model left out (key `trlevel`), which the
    text now says. The gain of 15 percent on the symmetric linear designs is named as what fitting to
    the persistence and the trend buys, against which the other gains are to be read. A paragraph in
    Appendix B gives the training (layers of 256 and 128 units, Adam, 12 passes, how the training
    series are drawn).
58. **Numbers that no table printed.** The correlations of the Hodrick-Prescott and Hamilton cycles
    with the true cycle and the skewness of the eight-quarter change of the true cycle are columns of
    Table 10, in place of the two columns at the constraint, which the text never used. The three
    sentences on Hamilton's mean error at the last quarter with a symmetric cycle are cut. The
    skewness of the model gap of the wage-rigidity model went with the rewrite of Section 6.4. Two
    resampled p-values stay in the text, marked as not in the table. Appendix D still gives ranges
    and refers to the files for the results by design.
59. **Small points.** Verbrugge (1997), Razzak (2001) and Koenker, Ng and Portnoy
    are cited again. The first page says "This version". "More powerful filter", "the two are level",
    "It has three limits", "What separates the two is one quarter" and "filtered in levels" are
    reworded. Step 5 of the bootstrap defines S, and the footnote says how roots are shrunk. Table 3
    says that the Baxter-King filter was run and is not shown, and which random walk it uses. The note
    on the mean error of 0.54 no longer asserts sampling error without a reason. Appendix F opens with
    its sentence, before its tables.

## Cold reading of draft 12 (19 December 2026)

60. **A second reader, the same verdict, eight slips.** The report, our checks and the plan are in
    `notes/referee-pass-draft-12.md`. The reader recommends rejection at JEDC or JAE on three
    grounds: every new proposal is shown by the paper to fail or be dominated, the test does not
    test what Part 1 identifies and its null is used unevenly, and the models are not shown to
    reproduce their papers. Eight statements were wrong against the tables or the appendix and are
    corrected: the median cycle is more skewed than the true one in 7 of the eleven skewed designs
    and not in all (key `q50skew`); the fit difference is below the triples test in 8 designs with
    2 ties at two decimals, where the text said 10 (`fullsetcount` now compares at two decimals);
    "reproduced without a departure" is "built at the parameters their papers print", with what is
    not exact in each of the four; the gain of the network that exceeds two standard errors is in
    10 designs, three of them symmetric, and not in "the hysteresis designs" (key `trbeyond`); the
    note on the mean error of 0.54 at the last quarter of the linear statistical model gave a
    reason that does not apply to a model with its own trend, and series with other seeds show
    -0.03 with a standard error of 0.05 (a test draws 1,500); "trained once"; the rows of Table 15
    with a skewed cycle are within the faster method; the note of Table 3 on seeds. One finding of
    the reader is confirmed and not yet in the text: the first twelve quarters carry a third of the
    fit difference of US output.


## Draft 13: the fix pass on the cold reading of draft 12 (19 December 2026)

61. **The existing bootstrap is run beside ours.** `qhp/cycleboot.py` applies the autoregressive sieve
    bootstrap of Psaradakis and Vavra (2019, their Section 3, read in the accepted manuscript) to the
    Hodrick-Prescott cycle of the same series as `qhp/fullboot.py`: 35 designs, 13,500 series, four
    lengths, 399 artificial cycles each (`results/asymtest/cycle/`, `cycle_summary.csv`; about two
    hours on six cores). One step is ours and is recorded by series: roots of 0.999 or more are
    shrunk (at most 2 percent of the series of a design at 120 quarters, none at 240 or 304). Tables
    5 and 14 have two more columns, and Section 6.3 has a paragraph. What it shows: for the triples
    test the two bootstraps are close (mean rejection of a symmetric cycle 0.046 against 0.050 over
    thirteen designs and four lengths; 0.54 against 0.55 on average in the eleven skewed model
    designs at 304 quarters, a paired difference beyond two standard errors in 2 designs each way).
    The skewness test has more power with the bootstrap of the cycle (0.69 against 0.64, more in 7
    of 11) and rejects a symmetric cycle in 0.10 to 0.15 of series with GARCH shocks. With one
    outlying quarter the bootstrap of the cycle rejects less under both hypotheses (skewness 0.02
    against 0.23 at kappa 0.5). The abstract, the introduction and the conclusion now say that for
    the triples test the existing bootstrap does as well as ours unless one quarter stands out, and
    the conclusion says that what Part 2 adds to the existing tests is small. On US output to
    2024Q4 the triples test rejects with the wild bootstrap (p 0.016) and not with the bootstrap of
    the cycle (p 0.166); Section 6.5 says so (`qhp/usparts.py`, `us_cycle_bootstrap.csv`).
62. **An explanation in Appendix E was an artefact of the faster method and is replaced.** The
    appendix said that resampling fails with fat tails "and the failure needs no time series", on
    independent draws scored with one critical value for all samples (0.074 against 0.049). With a
    bootstrap for every sample, as a user runs it, the order is the reverse: 0.035 with resampled
    values and 0.054 with signs changed in place (`qhp/resampleboot.py`, 4,000 samples). The same
    module runs both versions of our bootstrap with a bootstrap for every series on six designs
    (500 series, 304 quarters, `results/asymtest/resample_check.csv`). That confirms what Table 15
    shows by the faster method for our own resampled version: the skewness test rejects a symmetric
    cycle in 0.14 of series with GARCH shocks, 0.09 with fat tails and 0.61 with one outlying
    quarter, against 0.06, 0.06 and 0.07 with the wild bootstrap. The text now uses these rates, and
    reads the failure of our resampled version as one of resampling the residuals of the change of
    the series, which is stated as untested. The keys `tail:` are no longer in the text.
63. **The text pass on the reader's points.** One null stated exactly, with the thirteen symmetric
    designs sorted into eight inside the condition of the bootstrap and five outside it, fat tails
    called a failure of size and the outlying quarter not charged to size. "The symmetry that the
    filter assumes" is gone: the centre cannot be tested on one series and the shape can. The models
    are "our versions" in the abstract and the introduction, and Section 3.2 gives the mean gap of
    -0.58 against the -1.02 of Aiyar and Voigts. The three sets of designs are named once. The two
    skewed hysteresis designs are a third case in Section 4. The plucking gap at 3 and 4 percent is
    said to be near a constant. The explanation of least absolute deviations in Hamilton's
    regression no longer claims the wage-floor designs. US output: the first twelve quarters carry
    34 percent of the fit difference (`us_fit_difference_parts.csv`). The case for the triples test
    over skewness is called thin, and France is in the text. De Jong and Sakarya (2016) and Sakarya
    and de Jong (2020) are cited, both read in the authors' manuscripts (`notes/sources-read.md`).
    The claims on the trained filter count what is beyond two standard errors. New keys: `cyc`,
    `cycset`, `cyccount`, `cycpair`, `cycabove2se`, `resamp`, `uscyc`, `usparts`, `modzero`,
    `minabove2se`, and the sets `sym13` and `garch`. Tests: 96.

## Cold reading of draft 13 (19 December 2026)

64. **A third reader: no fatal numerical error, the same two editorial grounds, slips corrected.**
    The report, our checks and the plan are in `notes/referee-pass-draft-13.md`. The reader would
    reject at JEDC as the paper stands and says JEDC is attainable after a major revision. The two
    grounds are that no part has a result a reader must cite, which the paper now says of itself,
    and that the magnitudes rest on reconstructions. Corrected at once, all in text written for
    draft 13 or in contradiction with a table: "the fit difference is not a function of the cycle
    alone" was wrong (the Hodrick-Prescott cycle fixes the series up to a line) and is replaced by
    what is true, that the bootstrap of the cycle makes no series to filter; the summary of the
    comparison gave only what favours our bootstrap and now gives both sides; an untested reading
    of why the bootstrap of the cycle rejects less with an outlying quarter is removed; "close" is
    "close on average and not in every design"; the ranges over four lengths are said to be outside
    the tables; 14 rates are two standard errors above 0.05 where 17 print as 0.07 or more, and the
    text says why (key `fullsetprint2se`); the wild rates of the comparison in Appendix E differ
    from Tables 5 and 14 by the sampling error of the bootstrap (key `resampdiff`); the notes of
    Tables 5 and 15; three small wordings. 48 pages, 96 tests.

## Draft 14 (19 December 2026): the fix pass on the cold reading of draft 13

65. **One null, and the tables say where it holds.** The null of the three tests is stated once
    (Section 6.2): the filtered cycle of the sample and its negative have one distribution. It
    holds where trend and cycle are linear in shocks whose joint distribution is unchanged by a
    change of all signs. Tables 5 and 14, and the new Table 15, have a column Null. It is Yes in ten
    of the thirteen simulated designs with a symmetric cycle and in the two linear model designs.
    The sorting of draft 13 by "the condition of the bootstrap" is gone: it had the broken-line
    trend and the switching design with equal intercepts on the wrong side (both are linear with
    symmetric shocks, checked in `qhp/dgp.py`). Size is counted where the null holds: 114 rates of
    the wild bootstrap, 8 more than two standard errors above 0.05, 6 of them with fat tails. The
    three designs with a symmetric cycle and a false null (two skewed trends, one outlying quarter)
    have their own paragraph. Sets `nullsim`, `nullfalse`, `nullmod`; `fullsetabove2se:<set>:two`.
66. **The bootstrap of the cycle on the unemployment rate and industrial production.**
    `qhp/usparts.py` runs it (999 artificial cycles) on the samples of Table 6 and on the two other
    ways of filtering the rate; `results/asymtest/us_other_cycle_bootstrap.csv`, key `usocyc`, two
    columns in Table 6. The unemployment rate to 2019Q4 rejects with both bootstraps at 1,600
    (triples 0.006, skewness 0.008, against 0.003 and 0.024) and less clearly in logs. For
    industrial production the two do not agree on which statistic rejects, and the text says so. A
    run of seconds, approved with the plan.
67. **The comparison of the two bootstraps is quoted at the length the tables print**, 304 quarters,
    and a new appendix table (`diag_cycle_lengths`) has the bootstrap of the cycle at the four
    lengths for the thirteen designs with a symmetric cycle. Each bootstrap has one name: the wild
    bootstrap, the resampled version, the bootstrap of the cycle. "Ours" and "the existing one" are
    gone from Section 6 and Appendix E.
68. **Explanations.** The rejections above the nominal rate with fat tails are said to have no
    explanation, and the three choices that the experiments do not vary are named as where to look.
    Three readings that were not tested are cut (why the wild bootstrap costs the skewness test
    power, why our resampled version fails, why a fall in the trend leaves no skewness). The table
    of the faster Monte Carlo (Table 15 of draft 13) and its text are out of the paper; the
    comparison of the wild bootstrap with the resampled version rests on the runs with a bootstrap
    for every series. `results/asymtest/` keeps the files of the faster method.
69. **The models are baseline designs of our versions.** "The calibration of the papers" is
    replaced by "the baseline design of a model" throughout, defined in Section 3.2. Table 1 has the
    status "Paper, not as printed" for the lower-bound, collateral-constraint and hysteresis
    designs. The introduction says that no code of the authors was run. The lower-bound model is
    "our version" where it carries a claim.
70. **Framing and ranges.** The first page says what the paper is, in one paragraph with numbers:
    a measurement, with magnitudes and limits. The level is 2 to 56 percent of the mean squared
    error over the eleven skewed designs first, then 15 to 56 in the eight of the four models at
    printed parameters. The definition of the target is on the first page. The abstract says "two
    of its three results are limits" and "three of the seven, one of them close to symmetric".
71. **Part 3.** "Nothing nonlinear" is said of a network of this size; the 2.05 of Table 7 is named;
    the text says that the build reads the training runs and does not repeat them; "Symm." is said
    to be six designs.
72. **Small points.** The tests use the whole sample and the text says why. One fit in 17,000 of
    the unobserved-components model is discarded (key `ucdiscard`). The column Text of Table 3
    differs from Table 2 by 0.23 in the baseline wage-floor design, 2.2 standard errors of that
    difference, the largest of fifteen (key `mtdiff`). One name for the median trend. The paragraph
    on the G7 countries is in the appendix beside its table, with four sentences left in the text.
    Not done: one row order across tables; the length. The paper has 50 pages, two more than draft
    13. Tests: 97.
73. **Found while writing the new table: with one outlying quarter the order of the two bootstraps
    depends on the length.** At 304 quarters the bootstrap of the cycle rejects a symmetric cycle
    with one outlying quarter less often than the wild bootstrap (skewness 0.01 against 0.09). In
    the shorter samples, which do not all contain the quarter, its skewness test rejects in 0.12,
    0.14 and 0.10 of series against 0.05, 0.08 and 0.08. The text of draft 13 gave the rates at 304
    alone. Section 6.3 now gives both, and a test pins them.

## Cold reading of draft 14 (19 December 2026)

74. **A fourth reader: no fatal numerical error, reject at JEDC as it stands, slips corrected.**
    The report, our checks and the plan are in `notes/referee-pass-draft-14.md`. One slip
    mattered: the text said that the bootstrap of the cycle "gives the same answer" for the
    unemployment rate as the wild bootstrap in the three ways of filtering, and Table 6 shows that
    its skewness test rejects in all three (0.008, 0.012, 0.045). Corrected. Also corrected: the
    distance between the two sets of artificial series is printed at three decimals (0.014); six
    of the seven models are checked against numbers of their papers, not seven; the linear
    statistical model is said to be counted among the simulated designs where the null holds; the
    eight designs of the introduction are said to include a variant of ours; one sentence without
    a referent; "resampled residuals" and "Cycle" in a table header; the note of Table 3 gives the
    difference in skewness between its 500 series and the 1,000 of Tables 4 and 10 (key
    `mtdiff:<design>:se:<column>`). 50 pages, 97 tests.

## Draft 15 (19 December 2026): the fix pass on the cold reading of draft 14

75. **The seven-item plan of `notes/referee-pass-draft-14.md`, applied; 45 pages, 98 tests.**
    Length: Section 6 and its appendix shortened, the resampled version to one footnote and one
    appendix paragraph, the column mean minus median out of Table 5, the two appendix tables of
    rejection rates merged into one with two panels, the G7 table and the table of other trends
    out, the appendix on three recent filters to a footnote, panel B of the last-quarter table
    and the one-sided panel of the table by length out. The null: the column Null has three
    values (Yes; No, sym.; No, skew.) with a threshold of 0.25 on the skewness of the true cycle
    (`NULLCUT`, `FULLSETS["nullsym"]`, asserted against `true_skew` in the build), and Table 5
    prints the mean skewness of the Hodrick-Prescott cycle. The headline gives both ranges of
    the level, 2 to 56 percent against the path without shocks and 1 to 81 percent against the
    model's own gap, with the plucking model at 2 percent inflation at the top of both. The
    plan named the wage-floor model there and was wrong. Wording on the models, the two
    differences of procedure between the bootstraps, and the last quarter in Part 3 (the
    network is below the linear filter in 12 of 17 designs there) follow the plan.
    Not done: the page target of about 43 (45 reached). The pins of earlier drafts were moved
    to the new wording and `test_draft15_null_in_three_kinds_both_ranges_and_the_cuts` pins the
    new statements. Our own reading of the new PDF corrected three statements: the bootstrap
    of the cycle shares the failure of the resampled version when the variance changes (0.15
    and 0.09) and not with fat tails or an outlying quarter, where the first wording said it
    did not fail; one of the two skewed trends, not both, hides an asymmetric cycle; the note
    of Table 5 says that "No, skew." covers a positive skewness (the lower bound without the
    bound), which is not one of the eleven skewed designs.

## Cold reading of draft 15 (19 December 2026)

76. **A fifth reader: no fatal problem and no number that contradicts a table; slips corrected.**
    Report, our checks of its twenty mismatches and a plan are in
    `notes/referee-pass-draft-15.md`. Corrected at once: the mean gap of the wage-rigidity
    design in Appendix B was typed by hand ("-0.6") and is now the key of Section 3.2; the
    linear filter is the best linear predictor from the inputs of the network, not from the
    window; Section 3.3 says that the tables of Section 6 take the moments of the true cycle
    over the whole sample (the cause of -1.22 against -1.16 for the plucking model); the note
    of Table 2 says why the systematic share cannot be rebuilt from the RMSE column; "under
    the null" is no longer said of designs in which the null is false; the note of Table 15
    points to the designs that only Section 6 uses; a row of Table 8 is "the other six
    designs". Two pairs of equal numbers that the reader flagged in Tables 8 and 17 are
    coincidences at two decimals (checked in the result files). 45 pages, 98 tests.

## Draft 16 (20 December 2026): the short last pass on the cold reading of draft 15

77. **Two small runs that answer sentences the paper left open (`qhp/draft16.py`).**
    (a) The wage-rigidity model with the paper's shocks: the Hodrick-Prescott filter applied
    to the true cycle alone, without a trend, returns a skewness of -0.41 on the 250 series of
    Table 5, where the series with its trend gives -0.40 and the true cycle as a whole 0.02.
    The part of the true cycle that the filter keeps has 22 percent of its variance, and the
    slow part has a skewness of 0.07 (`results/asymtest/cycle_without_trend.csv`, key
    `notrend:`). (b) The wild bootstrap shrinks the coefficients of its autoregression in at
    most 0.6 percent of the series of a design at any length, and in 6 of the 35 designs at
    all; the 90th percentile of the largest root is below 0.98 everywhere
    (`results/asymtest/wild_shrink.csv`, key `shrink:`). The reader of draft 15 had asked
    whether the shrinking was at work in every main design. It is not.
78. **Text.** The headline gives the median first (28 percent over the nine skewed designs
    with a stationary cycle, 54 against the model's gap), says that the top of both ranges is
    two designs, and gives the two hysteresis designs beside the ranges. Counts over the
    seven baseline designs stand beside the counts over all designs in the introduction,
    Section 6.3, Section 7 and the conclusion, and Section 3.2 says what the counts are over.
    The second kind of design is said to have a null that is false in principle by an amount
    not measured, and the outlying quarter is said to be in the true cycle (skewness -0.18).
    Section 3.3 says how the mean error is removed: series by series in the interior, across
    series at the last quarter. Draft 15 said "over the design", which was wrong for the
    interior tables. The abstract and the conclusion carry the qualifier on the triples test.
    Part 3 no longer says that the network "found nothing nonlinear". Two sections on US
    output have two titles. Dupraz et al. (2025) has its article number; the two entries with
    pages 871 to 886 were checked on RePEc and are both right.
79. **Length: 45 pages to 44, against a target of 43.** Out: the appendix of derivations (two
    sentences in a footnote, the paragraph on implementation moved to the replication
    notes), the table of rejection rates by length (Table 5 now has the three statistics at
    120, 200 and 304 quarters in 17 columns; 240 quarters stay in the files), the paragraph
    on the resampled version (its footnote stays), most of the footnote on the three recent
    filters. The additions of item 78 took back about half a page. 99 tests.
80. **Cold reading of draft 16 (sixth reader, PDF only), slips corrected.** No fatal problem
    and no number in the text that contradicts a table; fit to post as it stands, in the
    reader's words. Corrected at once: the tables of simulated designs say "persistence"
    where they had the symbols of equation (2); the note of Table 10 counts columns as the
    other notes do; 1,600 is written one way; footnote 3 says that the boosted filter is
    below one only in simulated designs with Markov switching (four of 49, none a model
    design); the first sentence of "Asymmetry in the trend" in Appendix C; the clause on the
    interior in Section 7.2 stands beside its count again; Sinclair (2009) has its article
    number (RePEc listing, through a web search). Checked and left: the standard errors in
    the note of Table 3 are right (2.2 and 2.5 standard errors, the largest of fifteen).
    The report, our checks and what is left are in `notes/referee-pass-draft-16.md`.
