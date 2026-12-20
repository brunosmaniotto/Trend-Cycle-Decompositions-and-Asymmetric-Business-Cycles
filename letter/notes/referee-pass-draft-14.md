# Cold reading of draft 14 (19 December 2026)

A fourth reader, in a fresh thread, read the PDF of draft 14 (commit `c0009e1`, 50 pages) and
nothing else. The brief was the hostile one of the earlier passes. This file has the report in
short, our checks of what it lists, the slips corrected at once, and a plan that waits for Bruno.

## Verdict

Reject at JEDC as it stands ("at best reject-and-resubmit"). Competitive as it stands at
Macroeconomic Dynamics, B.E. Journal of Macroeconomics, Studies in Nonlinear Dynamics and
Econometrics, Empirical Economics. After a realistic revision (about 32 pages, verified models,
the tests reduced, proper benchmarks for Part 3) JEDC is plausible; JAE is not without theory for
the bootstrap or a finding in the data. No fatal numerical error: the reader recomputed the counts,
ranges and means of Tables 1, 2, 4, 5, 6, 7, 10, 11, 12, 13, 14, 15 and found them consistent with
the text, and Tables 5, 13, 14 and 15 agree cell by cell.

The single change the reader says would most raise the paper's chances: run the authors' own code
for every model that has it and show that the simulated cycles coincide, relegate the models that
cannot be verified (hysteresis, lower bound), and build the paper on one result, the split of the
error into level and shape plus the linear filter with a model left out, against a tuned
Hodrick-Prescott filter and the unobserved-components model.

## Fatal, in the reader's words

- **F1. No result a reader must cite.** Each part ends in its own negative verdict. The framing is
  called honest and not enough for JEDC or JAE. The one positive magnitude, 2 to 56 percent, is the
  squared mean of a model over the error of the filter, and against the model's own gap it is 1 to
  81 with a median of 52 (Section 4.1), so the headline is one of two defensible numbers.
- **F2. The models.** Three match only at values that are not printed; hysteresis has our shock
  size and a check "read by eye"; the lower-bound counterexample rests on a coefficient of 2 and on
  counting adjustment costs in output; the wage-rigidity model is built at the working paper and
  cited as the article; the wage-floor designs use the exact wage where the check is on the grid;
  the statistical model has no check; Aiyar and Voigts (2025) is described from the working paper.
- **F3. The null is used in two ways.** Rejections in the wage-rigidity design (true skewness
  0.02) are called correct, and non-rejection in the three designs with a symmetric cycle and a
  false null is presented as a virtue, which under the stated null is zero power. The column Null
  covers designs where a rejection is wanted, unwanted and immaterial. That the null is false in
  the two trend designs and in the collateral model is asserted and no skewness of the filtered
  cycle is shown. Part 2 should not take 14 pages.

## Referee-level

R1 target and scale (the peg economy is at the top of every range); R2 "printed" language (the
demand-shock design is ours; the plucking match needs a convention of the code; 0.7 against 0.3);
R3 the hysteresis cycle has a unit root and enters the medians; R4 size and power (first difference
of an I(2) series; fat tails unexplained; power not size-adjusted; the two bootstraps differ in the
largest order, 24 against 12, and in the centring of the p-value; the resampled version has no
table; the choice of the triples test rests on two designs); R5 applications (164 p-values; the
rejection for unemployment is on a kind of series no design has; "not only a lack of power" does
not follow); R6 Part 3 (no tuned Hodrick-Prescott filter and no unobserved-components model beside
the network; standard errors within a run; the clear wins on skewed models left out are two; at the
last quarter the network leads the linear filter in 12 of 17 and the text says "the picture is the
same"); R7 Hamilton with an absolute fit, two explanations not separated; R8 Table 7 mixes means of
three runs with numbers of the first run.

## Mismatches the reader listed, and our checks

| # | Reader | Check | What we did |
|---|---|---|---|
| 1 | One outlying quarter, wild skewness test: 0.09 in Table 14, 0.07 in Appendix E, tolerance "0.01" | Right. 0.086 and 0.072, other artificial series; the distance of 0.014 printed as 0.01 | Printed at three decimals, and the two rates named |
| 2 | "The numbers on the level that the introduction quotes are theirs" has no referent | Right, the sentence meant the four models at printed parameters | Rewritten with the range |
| 3 | "Seven models checked against numbers the papers report"; the statistical model is not checked | Right, Table 9 has six | "The six structural ones are checked", the statistical one is at its published estimates |
| 4 | "Eight designs built at printed parameters" include the demand-shock design, which is ours | Right as to the wording | The clause names it as a variant |
| 5 | Null holds "in the two model designs that are linear"; Table 5 has Yes for the linear statistical model too | Right, it is counted among the simulated designs | Said so in Section 6.2 |
| 6 | "No statistic rejects in all three ways of filtering. The bootstrap of the cycle gives the same answer": its skewness p-values are 0.008, 0.012, 0.045 | **Right, and the sentence was wrong.** Written in this pass | Corrected: with the bootstrap of the cycle the skewness test rejects in all three and the triples test in two |
| 7 | Skewness of the HP cycle, plucking at 2 percent: -1.63 in Table 3 and -1.54 in Tables 4 and 10 | Two samples (first 500 series and all 1,000); 2.5 standard errors of the difference, the largest of fifteen designs; strong hysteresis 2.1 | Note of Table 3 gives it with its standard error (key `mtdiff:<design>:se:<column>`) |
| 8 | Table 8 says "symmetric designs" for six designs of which four are symmetric | Right | Plan |
| 9 | "The larger part in 3 of 17" is the level share, after sentences on the systematic part (2 above half) | Right, two measures side by side | Plan (one clause) |
| 10 | US series end in 2024Q4, G7 in 2026Q3 | Right, two data vintages | Plan, needs a data refresh and Bruno's go |
| 11 | "Each has one name": "with resampled residuals" on p.25, "Cycle" in Table 14 | Right | Both changed |
| 12 | "Lowest RMSE in 9 of fifteen" cannot be checked from Table 3 | Right, Baxter-King is not printed | Plan |

## Slips corrected at once

All in text written for draft 14 or in contradiction with a table: mismatches 1 to 7 and 11 above.
Mismatch 6 is the one that mattered: the paper said the two bootstraps agree on the unemployment
rate in all three ways of filtering, and Table 6 of the same draft shows that the skewness test
rejects in all three with the bootstrap of the cycle. After these the draft builds at 50 pages and
the 97 tests pass.

## Plan for the next pass (waits for Bruno's go)

Text and tables from files that exist, unless marked.

1. **Length, by the reader's list, in place of an online appendix.** Section 6 and Appendix E from
   14 pages to about 8: the resampled version to one footnote and one appendix paragraph; the
   column mean minus median out of Table 5; Tables 14 and 15 merged; the G7 table out and its text
   to four sentences; Section 6.4 merged into 6.3. Introduction from 3.3 pages to about 2.3.
   Appendix D to a footnote. Table 19 and panel B of Table 11 out. About 6 to 7 pages, to about 43.
   Not cut, because they are in the three things the paper does: Section 5.2 and the US table, the
   absolute penalty and Table 12, Section 7.3.
2. **The null, read one way (F3).** The column Null gets three values (holds; false, true cycle
   symmetric; false, true cycle skewed), and the mean skewness of the filtered cycle is given for
   the three designs of the middle kind and for the collateral model (it is in `full_summary.csv`).
   The sentence "does not set the tests off" becomes what it is under the stated null: the null is
   false by little and the tests have no power against it.
3. **The headline with its second number (F1, R1, R3).** 2 to 56 percent against the deviation from
   the path without shocks, 1 to 81 against the model's own gap, in the introduction and the
   conclusion; the ranges without the hysteresis designs beside them; the wage-floor model named as
   the top of each range.
4. **Wording on the models (F2, R2).** The abstract says "our version" for the lower bound; the
   lower-bound paragraph says what the counterexample rests on (coefficient of 2, adjustment costs
   in output); the plucking convention and the 0.7 are in Section 3.2 where "printed" is used.
5. **The two bootstraps (R4).** The two differences of procedure (largest order, centring) in the
   text; "no tested explanation" kept; the sentence "not only a lack of power" cut (R5).
6. **Part 3 (R6, R8).** "The picture is the same" at the last quarter replaced by what Table 7 has
   (the network leads the linear filter in 12 of 17 there); "about half" with the two averages and
   what they include; one base for Table 7 or a note; Table 8 label.
7. **Small points.** Mismatches 8, 9, 12; one definition of "skewed design" with its threshold;
   one name for the true cycle; gamma defined.

**For Bruno (decisions, none started).**
- *The models.* The reader's main advice is to run the authors' own code where it exists. We read
  the files of two papers and ran none. Doing it means downloading replication packages and, for
  some, Matlab or Dynare. It is a check of what is in the paper and not a new part, and it is days,
  not hours.
- *Benchmarks for Part 3.* A Hodrick-Prescott filter with the smoothing parameter tuned on the
  training series, and the unobserved-components model in Table 7. Both are new runs.
- *US data to 2026.* The US series stop in 2024Q4 and the G7 file runs to 2026Q3.
- *The journal.* Four readers in a row have said: not JEDC as it stands, yes at Macroeconomic
  Dynamics or SNDE.
- *Still open from before:* the published Aiyar and Voigts article, the title.

## What the fix pass did (draft 15, 19 December 2026)

All seven items were applied to the text and the build (item 75 of the change log). 50 pages
became 45, against a target of about 43. Main text is about 29 pages. 98 tests pass, one of
them new for this draft, and the style check is clean.

| Item of the plan | Done | Not done |
|---|---|---|
| 1. Length | Section 6 from about 10 pages to 8, the appendix on the tests from 5 to 3.5, the appendix on recent filters to a footnote, four tables out, one panel out of two others | 45 pages and not 43; the introduction is 2.7 pages and not 2.3 |
| 2. The null | Column Null with three values, threshold 0.25, the skewness of the filtered cycle in the tables, low rates read as low power | |
| 3. The headline | Both ranges in the introduction and the conclusion, the top design named, ranges without the hysteresis designs | The plan named the wage-floor model at the top; the data put the plucking model at 2 percent inflation there |
| 4. The models | "Our version" in the abstract, what the lower-bound counterexample rests on, the plucking convention and the 0.7 | |
| 5. The two bootstraps | The two differences of procedure in the text; "not only a lack of power" cut | No run that isolates either difference |
| 6. Part 3 | The last quarter as Table 7 has it (12 of 17), "about half" with its averages, the first-run ratios marked, Table 8 labels | |
| 7. Small points | Mismatches 8, 9 and 12, one definition of a skewed design, one name for the true cycle, gamma defined | |

Our own reading of the new PDF corrected three statements (item 75 of the change log). The
decisions listed above still wait for Bruno.
