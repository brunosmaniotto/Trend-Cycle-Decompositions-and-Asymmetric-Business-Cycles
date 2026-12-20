# Hostile pass on draft 8 (14 December 2026)

One cold reader, briefed as a hostile referee for a journal at the level of JEDC, who read the PDF of
commit `234a18b` (61 pages) and was allowed read-only checks of the result files. It did not see the
notes, the change log or the handoff file. It was told the four steps the paper is meant to follow.
Working notes, not a public statement of results.

The last column says what we checked ourselves. **confirmed** means we recomputed it or found the
sentence; **partly** means the fact holds and the reading is stronger than the fact, or only part was
checked; **not checked** is what it says; **reading** is a judgement and not a fact to check. Points
marked **fixed** were slips of draft 8 itself (sentences written on 14 December) and were corrected at
once. Everything else waits for the plan (`fix-plan-draft-9.md`) and for Bruno.

## Judgement of the referee

- Desk rejection at a journal like JEDC: about 75 percent as the draft stands (three open-point boxes, a
  footnote on sources read from working papers, "each may be an error of ours" on the replications);
  about 45 percent with those cleaned and nothing else changed.
- Conditional on review: reject 50, major revision 45, minor revision 5.
- Three reasons: (1) the headline of step 1 is an algebraic identity plus results the paper attributes to
  others, and the new statistic of step 3 loses to two older ones in the paper's own tables; (2) the
  level error is measured against a definition of trend (the path without shocks, on a smooth trend we
  add) that the paper does not defend; (3) sprawl: four steps, 33 tables, 2 figures, six different
  numbers of series.
- Tier as it stands, in the referee's view: Macroeconomic Dynamics, Studies in Nonlinear Dynamics and
  Econometrics, B.E. Journal of Macroeconomics, Empirical Economics. JEDC "only after re-centring on one
  claim".
- Against draft 7 (75 percent, then 50): the same as it stands, a little better once cleaned. The
  restructuring on four steps did not move the judgement on contribution.

What the reader recomputed and found to match: Tables 9, 10 and 24 and every count of Section 6.2, the
Hamilton paragraph, Tables 4, 7 and 8, the correlations of Section 6.3, Appendix E counts, local
centring, Table 13, the learned-filter counts.

## Fatal, in the referee's view

| # | Finding | Our check |
|---|---|---|
| F1 | The headline of step 1 is an identity reported as an experimental finding: any filter that annihilates a constant returns a cycle with mean zero, so "to within 0.05" over 49 designs confirms algebra. The same for statement 4 (the penalty is invariant to a line; the other penalties are tuned to the HP cycle's s.d.). "The centring is local" is the high-pass property known since King and Rebelo (1993). Fix: state it once as a proposition in half a page, drop the confirmations, make the size of the level share the object. | **reading**, and a fair one. Section 2 does say "the consequence is immediate"; statement 1 still words it as a result of the experiments. |
| F2 | The level error depends on the definition of trend as the path without shocks. Against the ergodic mean the cycle has mean zero and the level error vanishes. The paper says the level is not identified and then scores the filters' normalisation as 9 to 63 percent of MSE. The level share is 10 percent in a symmetric design and 33 percent in a mean-zero one. The top of the range is a currency peg with a mean of -7.80. Fix: argue for the definition by the use of the gap, or put the model's own gap (Appendix D) in the text; report the level share in excess of the symmetric twin. | **partly**. The numbers are those of Tables 4 and of p. 12. The objection is one of framing and the paper has the material to answer it (Appendix D, the gaps view of De Long and Summers). |
| F3 | The diagnostic is dominated in the paper's own tables: below the triples test in 16 of 16 cells, below skewness in all eleven model designs, 0.04 above the mean-minus-median statistic of the HP cycle, which needs no quadratic programme. An unreported statistic in the tracked fast run (`pos_hp`, the share of positive quarters) has almost its power. The bootstrap is Psaradakis (2003) with sign flips. Fix: reframe step 3 as an evaluation of feasible symmetry tests after HP filtering on structural models, recommend the triples test, and reduce the gap to a subsection. | **confirmed** on the numbers. Fast method, 28 designs with skewness below -0.3, longest sample: gap 0.49, `pos_hp` 0.44, mean minus median 0.44, skewness 0.50, triples 0.53. The reframing is Bruno's decision (it is his step 3). |
| F4 | Abstract, statement 5 and conclusion said the absolute fit repairs "none of the level". The body and the files say otherwise: the mean error falls from 2.30 to 1.57 (wage floor, 0.96), 0.58 to 0.32 (wage rigidity, demand shocks), 0.34 to 0.22 and 1.21 to 0.93 (hysteresis), and rises at the lower bound (-0.19 to -0.30). Section 5.2 quoted the two designs with the smallest change. The median cycle overshoots the true skewness in 7 of 11 designs. For Hamilton, "the level stays where it was" although the mean error falls from 4.82 to 4.27 and from 2.38 to 1.83 in two wage-floor designs. | **confirmed** and **fixed**. Over the ten designs with a negative mean the absolute fit removes 5 to 45 percent of the mean error (median 15). The abstract, statement 5, the conclusion, Section 5.2 and the Hamilton paragraph now say so, with a key (`meancut:`) and a test. The overshoot of skewness was already the "second limit" of Section 5.2. A column of mean errors in Table 7 is for the plan. |

## Referee-level

| # | Finding | Our check |
|---|---|---|
| R1 | Size holds for linear processes only. "A model that is not linear does not by itself set the tests off" rested on a linear model, a twin without its constraint, and a model the paper itself calls close to symmetric. The two controls that are nonlinear in output reject at 0.19 to 0.50 and 0.18 to 0.36. The abstract's "false alarms at the nominal rate" needs "for linear processes". | **confirmed**; the sentence is **fixed** (removed; it was written on 14 December). The abstract is for the plan. |
| R2 | Power is conditional on the smooth trend. The model designs were never run on a random-walk trend for the diagnostic or the repairs, and on that trend a fully one-sided calibrated cycle is found in 0.24 of series. | **confirmed** as a gap in the design. Appendix E has the four filters on other trends, not the repairs or the diagnostic. |
| R3 | Replications not at submission standard: three models matched only at a parameter that differs from the printed one, Abbritti-Fahr matched to the working paper, the Aiyar-Voigts design not reproduced, Garga-Singh shock size ours, the no-bound twin with skewness +0.38 unexplained. The abstract's "compared with numbers in their own papers" oversells. | **confirmed** as a description of what the paper says. The referee's remedy of writing to the authors about discrepancies is ruled out by Bruno; calling our variants ours and softening the abstract is open. |
| R4 | Counts over designs ("17 of the 17", "all eleven", "16 of the 16 cells") treat variants of seven models and nested sample lengths as independent. | **confirmed**. |
| R5 | Mixed run sizes. The last-quarter ratio 1.24 to 1.61 divides a cross-section RMSE on 300 series by a mean of per-series RMSEs on 1,000 (Jensen). "14 of the 17" rests on ratios with standard errors up to 0.11. "The test selects the samples in which the repair helps" rests on 0.84 against 0.87. Last-quarter mean error of 0.54 in the linear statistical model. | **partly**. The hysteresis sentence holds on the paired differences, which the paper does not report: -0.090 (s.e. 0.017) and -0.029 (s.e. 0.011). The other three points are **not checked**. |
| R6 | Hamilton's filter is scored on RMSE against an object it does not estimate, and the ranking is in Hodrick (2020), Franke et al. (2025) and Donayre (2023). Headline the correlation or the RMSE after rescaling. | **reading**. |
| R7 | "The cause is the fit term" holds for the HP family only; the Hamilton half of step 2 has no table; the time-reversibility argument is shown for the calibrated process, not the models; four ratios are below one, not three. | **partly**. The wording on the three designs is **fixed** ("by more than two standard errors"; the fourth is 0.9998). The rest is for the plan. |
| R8 | Selection. The 2026Q3 half of Table 13 is not discussed (Canada 0.02 for the gap and 0.01 for triples, France 0.01 for skewness). Table 10 shows only the gap as pretest; with the skewness pretest the quantile gives 0.73 in the plucking model and 1.26 at the lower bound. Table 14 reports the first of three training runs, the best of the three (16, 15, 15 and 13, 11, 12). | **confirmed**, all three (`countries.csv`, `pretest_full.csv`, `learned/seeds.csv`). |
| R9 | Data: over a hundred p-values without adjustment; the UK rejection is one p of 0.01 among 42; the US result depends on the start date; US samples end in 2024Q4 and G7 samples in 2026Q3; unemployment is filtered in levels with one smoothing parameter. | **partly**; the start-date point is the paper's own sentence. |
| R10 | Section 6.3: correlations across 49 designs of our own making carry no inferential weight; a partial correlation of -0.08 is not evidence. Cut to a footnote; the lower-bound example makes the point. | **reading**. |
| R11 | Step 4 does not earn its place: trained and tested on the same class of trend; its gain in symmetric designs is what the best linear smoother gets; leaving a model out is not leaving a mechanism out; no model-based benchmark. Cut to a paragraph or make it another paper. | **reading**. Step 4 is in the paper by Bruno's decision. |
| R12 | Literature: Morley and Piger (2012) must be read and cited; Morley and Panovska (Macroeconomic Dynamics) on asymmetric gaps in ten economies bears on the G7 result and is missing; the published Aiyar and Voigts article is unread. From the reader's memory: Beaudry and Koop (1993), Ramsey and Rothman (1996), Jensen et al. (2020), Coibion et al. (2018), de Jong and Sakarya (2016), Phillips and Jin (2021), Brantley et al. (2020), Madrid Padilla and Chatterjee (2022). | **not checked**. Morley and Panovska is new to us. Two of the others await copies. |
| R13 | No validity argument for the bootstrap; size shown on four linear designs; the fast method gives 0.07 to 0.08 on a straight line and with t(4) shocks. | **partly**. The run in progress (`fullboot extra`) is the per-series bootstrap on those designs. |
| R14 | "Any user can compute": one p-value is about a dozen quadratic programmes times 999. Report run time and release a function. | **reading**; run time is easy to report. |
| R15 | The shape evidence is partly level again: the share of positive quarters is the centring; "too shallow when a constraint binds" is 2.84 where the mean error is 2.80; the HP cycle is more skewed than the truth in three designs, so "none recovers the shape" is too strong. | **partly**: the skewness numbers are those of the repairs file (HP -1.54 against a true -1.16 in the plucking model). |

## Polish

| # | Finding | Our check |
|---|---|---|
| P1 | The three open-point boxes and the footnote on sources must go before submission. | known |
| P2 | "The gap" names the statistic, the CBO gap and the model gap. Rename the statistic. | **confirmed** |
| P3 | Stale cross-references: "the repair of the next section" (p. 53); Section 5.2 for the rules of 5.4; Appendix F.1 for "0.01 to 0.09"; Section 6.5 announces the G7; "Paper" means two things in Tables 2 and 22. | first one **confirmed**, others **not checked** |
| P4 | Numbers that differ across places without explanation (Hamilton skewness 0.13 and 0.12; true skewness -1.55, -1.59, -1.58; CBO gap mean -0.30 and -0.20; 1.49/1.36 printed as 1.09). Sinclair (2010) against 2009. | Sinclair **fixed**; the others are different runs or samples and **not checked** one by one |
| P5 | Results stated three times; seven statements mix identities, known results and qualified negatives. Keep three. | **reading** |
| P6 | 33 tables, 2 figures, no picture of a series with its true and estimated cycle. Dot plots for Tables 4, 5, 7, 9; power against length as a figure. | **reading**; a figure of one series is cheap |
| P7 | Cuts: Section 7 and Appendix C, Appendix G.1 and G.2, Appendix F.1, Tables 6 and 8 to the appendix, Tables 19 to 21 online, Section 5.4 to a paragraph. Target 22 to 25 pages of text, 6 tables, 4 figures. | **reading** |
| P8 | The Hausman analogy does not hold, since neither trend is efficient under the null. | **confirmed** as an argument |
| P9 | "is the exception ... the loss is 2 percent": the exception is the rejection rate. | **fixed** |
| P10 | "We" with one author; the journal rows of Table 15 read as a failed replication. | known |
| P11 | Result files of Table 9 untracked. | **fixed** before the report came back (commit `234a18b`). Four block files of the unfinished extra run are untracked and feed no number. |
