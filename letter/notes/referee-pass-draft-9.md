# Hostile pass on draft 9 (14 December 2026)

One cold reader, briefed as a hostile referee for a journal at the level of JEDC, who read the PDF of
commit `7220c4a` (67 pages) and was allowed read-only checks of the result files. It did not see the
notes, the change log, the handoff file, the tests or an earlier draft. It was told the four steps the
paper is meant to follow. Working notes, not a public statement of results.

The last column says what we checked ourselves. **confirmed** means we recomputed it or found the
sentence; **partly** means the fact holds and the reading is stronger than the fact, or only part was
checked; **not checked** is what it says; **reading** is a judgement and not a fact to check. Points
marked **fixed** were slips of draft 9 itself (sentences written in the pass of 14 December) and were
corrected at once. Everything else waits for the plan (`fix-plan-draft-10.md`) and for Bruno.

## Judgement of the referee

- Desk rejection at a journal like JEDC: about 97 percent as the draft stands (three open-point boxes,
  a footnote that says "Draft 8", repository language in the text); about 70 percent with the boxes
  removed and nothing else changed.
- Conditional on review: reject 55, major revision 40, minor revision 5.
- Three reasons: (1) no positive headline: by the paper's own sentences step 1 is a known property,
  step 2 is algebra and a theorem of Yamada, the statistic of step 3 is "not the best one" and the
  network of step 4 "does no better than a linear filter"; (2) the collection of models does not carry
  the weight put on it (parameters that differ from the printed ones, sources not read in published
  form, 9 of 17 designs ours, and a definition of the true cycle and an added trend that drive the
  headline numbers); (3) the recommendation of the test section is not supported by its own Monte
  Carlo.
- Tier as it stands, in the referee's view: a working paper. Cut to about 25 pages with one message:
  Macroeconomic Dynamics, B.E. Journal of Macroeconomics, Studies in Nonlinear Dynamics and
  Econometrics, Empirical Economics, Journal of Business Cycle Research. "Not at JEDC, JAE or JBES
  level."
- Against draft 8 (75 percent as it stood, 45 cleaned; reject 50, major 45): worse on every number.
  Two readers differ, so a few points mean nothing, but the pass did not move the judgement on
  contribution, and making the paper more exact about what is known made the first reason sharper.

## Fatal, in the referee's view

| | Point | Our check |
|---|---|---|
| F1 | The draft shows its unfinished state: three boxes (sources read from abstracts, "has not been read" on the published Aiyar and Voigts), the footnote "Draft 8" and "the folder letter/", repository language in the text (`qhp/replication.py`, `qhp.asymtest`, `results/asymtest/summary.csv`, "tracked files"). Footnote 1 and Appendix B keep the problem with the boxes gone. | **confirmed.** Five `\texttt` paths in the text. The footnote now says Draft 9 (**fixed**); the rest is for the plan. |
| F2 | The contribution is not established. Each step concedes its own result; what is left is breadth and the split of the level share, "a calibration property". | **reading**, and the one that matters. The sentences quoted are ours and are accurate. |
| F3 | "Each rebuilt ... and checked against a number that its paper reports" is not what Appendix B delivers: Kim and Nelson has no check; three models match only at a parameter that differs from the printed one; Abbritti and Fahr is built at the working-paper calibration; the wage-floor table shows the on-grid numbers while the designs use the exact wage (13.07 against the book's 11.7 at 0.99); Garga and Singh's lower-bound experiment is not reproduced as stated; headline extremes ("up to 15 percent", "45 percent of the mean error", rejection in 98 and 100 percent) come from our own demand-shock variant. | **confirmed** for each fact (`results/replication/checks.csv`, rows 44 to 52 for the wage floor; Table 9 note for Kim and Nelson). The abstract and Section 3.2 no longer say "each" (**fixed**). The rest is for the plan. |
| F4 | The object estimated is not pinned down. "The results on the shape of the cycle and on the tests of symmetry do not depend on the definition" is contradicted by the wage-rigidity model with the paper's shocks (skewness -0.04 on the first target, -1.17 on the model's gap), whose rejections the text calls false alarms. Against the model gap the plucking gap is close to a constant (s.d. 0.90, 0.19, 0.08; never positive) and the Hodrick-Prescott filter does worse than an estimate of zero there, so "81 percent" is a filter scored against a near-constant. "The systematic part is what asymmetry adds" is contradicted by the lower bound (2) and its twin (6). The hysteresis cycle has a unit root and its moments are sample moments. | **confirmed.** Against the model gap the filter has a larger RMSE than zero in the three plucking designs and in the wage-rigidity model with the paper's shocks (2.86 against about 2.74, 1.74 against 1.29, 1.41 against 0.78, 1.04 against 1.02; `results/models/summary.csv`, zero from mean and s.d.). The two sentences were written in this pass and are corrected (**fixed**): the text now says that the tests use no target and that the skewness of the true cycle depends on it, with the two numbers. The near-constant gap and the unit root are for the plan. |
| F5 | The recommendation of the triples test does not follow from the evidence. Over the eleven skewed designs at 304 quarters the mean rejection rate is 0.640 for skewness, 0.542 for triples, 0.485 for the fit difference, and the order is the same at every length and one-sided. No design has an asymmetric cycle and an outlying quarter. The paper gives the robustness title to the fit difference as well (Appendix F, Appendix I). On data the triples p-value for US GDP moves from 0.077 to 0.016 when 2020 is added. | **confirmed** (0.640, 0.542, 0.485; 0.397, 0.342, 0.262 at 120 quarters). On US GDP the statistics move by 109 percent (skewness), 33 percent (triples) and 7 percent (fit difference) when 2020 is added, so by the paper's own argument the fit difference is the one that a quarter moves least. For the plan: a decision and one run. |

## Referee level

| | Point | Our check |
|---|---|---|
| R1 | No theory for the bootstrap; size evidence is four designs with 500 series and nine with 125; lengths are nested; fat tails give 0.05 to 0.09, the Markov-switching cycle 0.08 to 0.11, persistence 0.97 gives 0.00 to 0.05; the abstract's "at the nominal rate" is stronger than this; no results at 10 percent though the file has them. | **confirmed.** Runs and wording, plan. |
| R2 | Results are conditional on the added trend more than the text admits. Trend growth is a random walk with s.d. 0.75 by the last quarter against a mean of 0.78, so about 15 percent of series end with falling potential. The random-walk trend "with large shocks" has an s.d. of 0.53. Power is 0.24 to 0.26 behind a random walk and 0.03 behind a switching trend, which makes "the tests find little" on the G7 uninformative. Unreported: Hamilton's filter has a mean error of -0.76 at the last quarter under a symmetric cycle on the baseline trend (-0.93 to -0.67 on the other trends with changing growth, about zero on a random walk and a line). | **confirmed**, and the last point is real and not a bug. On 2,000 fresh series the mean error of Hamilton's cycle is -0.31 at quarter 12, 0.19 at 150 and -0.57 at 304, and it is zero throughout when the drift is set to zero; at the last quarter it is -1.43 in the series where growth fell and 0.32 where it rose (scratch check, not a tracked run). A regression with fixed coefficients on a trend whose growth wanders leaves a pattern in the residual. Section 4.3 reports the ratio with the mean error removed and does not say this. Plan. |
| R3 | The systematic share is (mean of cycle)^2 over MSE, a property of the calibration. The zero estimate is given only for the calibrated process; in the model designs the filter beats it modestly and Hamilton's is worse than zero in about 14 of 17. | **confirmed**: on the first target the Hodrick-Prescott filter is below the zero estimate in all 17 and Hamilton's in 3, the wage floors. Plan: a column. |
| R4 | Step 2 overclaims. The penalty result is algebra for the centre and near-mechanical for the RMSE, since the cycle is tuned to the same size. "Repairs part of the shape": the absolute fit moves the skewness further from the truth in 5 of the 11 skewed designs and closer in 5. "Up to 15 percent" is our variant; in the published calibrations the gain is 2 to 7 percent. | **confirmed** from Table 3 (further in the plucking model at 2 and 3 percent, the wage floor at 0.96 and both hysteresis designs; a tie at 4 percent). The text says the median cycle is "more skewed than the true one" as a limit; the abstract says "repairs part of the shape". Plan. |
| R5 | "Close to symmetric in every one of them" against Hamilton skewness of -0.46, -0.38, -0.36, -0.28 in Table 10, when -0.45 is what makes the lower-bound design skewed. The RMSE "charges it for a scale that it was not built to match" and the abstract ranks it. The check-function results for Hamilton are in no table. | **confirmed.** Statement 1 now says "the least skewed cycle of the four in every one of them" (**fixed**). The abstract, Section 4.2 and the conclusion keep "close to symmetric whatever the truth", which is older; plan. |
| R6 | Data. "Little in output" against one-sided p-values of 0.043 and 0.045 for US GDP. Table 25: to 2019Q4 the triples p-value is 0.155 resampled and 0.077 wild, and the text discusses the bootstrap only for skewness. US series stop in 2024Q4 and the OECD's in 2026Q3. "Canada is the country closest to a rejection, with 0.12" when its one-sided p-values for triples and skewness are 0.05 and 0.03. The UK rejects on the positive side in both samples. "No statistic rejects at 5 percent in all three" filterings of unemployment against the abstract's "find asymmetry in unemployment". "Should recover that known fact" is circular. | **confirmed.** The Canada sentence now gives the three p-values (**fixed**). The rest is for the plan. |
| R7 | Step 3 is disconnected from step 1: the tests read shape and the error is level. The fit difference barely beats mean minus median (0.485 against 0.449), and the "13 of 16 cells" comparison is reported for the four favourable designs only. | **confirmed** (0.485, 0.449). Reading on the first sentence, and the paper says the same in Section 6.4. |
| R8 | Step 4 does not earn its place. The comparison with the linear filter is reported fairly (the reader reproduced every count). No linear benchmark at the last quarter; test models share the training trend; three runs with spreads up to 0.24; no literature; Table 8 (means) and Table 14 (first run) give different numbers for the same columns; the note says "at most 0.034" and the file has 0.040 for the second column. | **confirmed.** The note now gives both (**fixed**). Plan. |
| R9 | Table 29: the best linear smoother has 1.35 against 1.34 for the filter at kappa = 1, and "has the level error of the filters" only because it is not given the known mean. | **confirmed** (`results/benchmark_summary.csv`). Plan. |
| R10 | Literature: Morley and Piger (2012) absent by admission; Morley and Panovska (2020), Jensen et al. (2020), Beaudry and Koop (1993) belong (from the reader's memory); nothing on learned filters; the overlap with Psaradakis and Sola needs an exact statement. | **not checked.** Reading the sources is a work item. |
| R11 | Structure: 67 pages, 36 tables, an abstract of about 430 words; Sections 5.3, 5.4, 6.5, 7 and Appendices D, I, J are separable; the trend calibration, the zero benchmark and the targets by model are missing from the text; Table 2 is small; counts over designs are used throughout despite "not a number of independent trials". | **confirmed** (the abstract has over 400 words). Plan. |

## Polish

P1 "we" and "our" with one author. P2 "false alarms" for size. P3 terms that drift (fit difference and
three other names; median trend, trend with an absolute fit, median fit; true cycle, deviation from
trend, first target; wild bootstrap, residuals at their dates; fast, faster; three uses of "trend";
three plucking models). P4 "the relation is exact" when the denominator is the s.d. of another cycle.
P5 a generic title and an abstract that is a list. P6 the same pages for two articles in the
bibliography (both entries say 871 to 886; not re-read against the journal). P7 the s.d. of the
unobserved-components cycle falls from 2.15 to 0.89 with 2020 in the sample, without comment.

## Inconsistencies and wrong references (the reader's list C)

| | Point | Our check |
|---|---|---|
| 1 | Footnote: "Draft 8", "letter/" | **fixed** (Draft 9); the folder is for the plan |
| 2 | "each ... checked" against Kim and Nelson | **fixed** |
| 3 | "do not depend on the definition" against Table 30 | **fixed** |
| 4 | "what asymmetry adds" against 2 and 6 | **fixed** |
| 5 | "as it must be" against -0.33 and 0.34 | rounding; the identity is over the interior only. Plan |
| 6 | "9 of the fifteen" against 10 in Table 2 | two sets of series; the sentence now says "on fresh draws" (**fixed**) |
| 7 | "The other six are ..." lists five designs | **confirmed**, a sentence of draft 8. Plan |
| 8 | Hamilton "close to symmetric in every one" | **fixed** in statement 1 |
| 9 | Conclusion "in most designs" against "in every design" | **fixed** (15 of 15 on each of four trends, 17 of 17 in Table 2) |
| 10 to 12, 27 | The same quantity with two to five values (true skewness of the calibrated and plucking designs, of the wage-rigidity model, of the US cycle) | **confirmed**: different sets of series or samples each time. Plan |
| 13 | Section 7 (means of runs) against Appendix D (first run); -0.89 and -1.38 in no table | **confirmed**. Plan |
| 14 | 0.034 against 0.040 | **fixed** |
| 15 | "Section 5.2" for the quantile rules, three times | **fixed** (a label for Section 5.4) |
| 16 to 18 | Numbers cited to a table that does not have them (24 of 32; last-quarter ranges on other trends; Hamilton with the check function) | **confirmed**. Plan |
| 19 | "not linear processes by construction" of a linear design | **fixed** |
| 20 | Robustness to one quarter claimed for two statistics | **confirmed**; see F5 |
| 21 | Outlier design: 0.03, 0.06, 0.10 in the text and 0.02, 0.08, 0.10 in the appendix | two methods, both named in the appendix. Plan |
| 22 | US data to 2024Q4, OECD to 2026Q3 | **confirmed**. Plan |
| 23 | Canada | **fixed** |
| 24 | A paragraph on US data inside "Six other countries"; seven countries in the table | **confirmed**. Plan |
| 25, 26, 28 | Small points of wording (Table 1 note, "repeated" against the footnote, "the advanced economies") | **not checked**. Plan |

## What the referee would not touch

Section 2 and Appendix A; the explicit disclaimers; the split of the level share, the twins and the
panels with the mean error removed; the lower-bound counterexample; the bootstrap for every series
against the fast method (0.22 against 0.72), "a real methodological observation"; the sign-flip check
with Student t shocks and France in 1968; the linear filter and the left-out model beside the network;
reproducibility ("every number I checked matched the tracked files, apart from the items flagged").
