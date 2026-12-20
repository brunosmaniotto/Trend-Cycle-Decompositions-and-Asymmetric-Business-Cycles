# Cold reading of draft 13 (19 December 2026)

A reader in a fresh thread read the PDF of draft 13 (49 pages, commit `23c9f34`) as a hostile referee
for JEDC, with no access to the repository. This file has the verdict, the findings, our checks of
them, the slips corrected at once, and the plan that waits for Bruno's go.

## Verdict of the reader

Reject at JEDC in the present form, with a resubmission possible if the editor will take a paper of
careful negative results. No fatal numerical error: "almost every count and mean I could redo from
the tables is right". As it stands: Macroeconomic Dynamics, Studies in Nonlinear Dynamics and
Econometrics, B.E. Journal of Macroeconomics, Empirical Economics, Journal of Business Cycle
Research. After a major revision (one message, models verified or relabelled, a coherent null):
JEDC attainable, IMF Economic Review or Oxford Bulletin plausible, JAE a stretch, JME, REStat and
JBES not realistic. This is one step better than the readers of drafts 11 and 12, who put JEDC out
of reach.

## Fatal findings (editorial, not arithmetic)

- **F1. No result that a reader must cite.** The paper says of each part that it is known (Part 1,
  the level follows from the centring), small (Part 2, "what this part adds to the existing tests is
  small") or not the work of the network (Part 3). Remedy asked: no new experiment; declare the
  paper a measurement with two negative results in the title, abstract and first page, state one
  headline, and shorten Parts 2 and 3 to what supports it.
- **F2. The magnitudes rest on reconstructions that are not verified**, and the text still counts
  by "the calibration of the papers". Three of seven models match only at a parameter that is not
  the printed one; Abbritti and Fahr uses 0.7 where a table of the working paper prints 0.3 and
  misses the article's moments; the plucking model matches with a code convention that differs from
  the equations; the wage-floor model fails at one grid; Kim and Nelson is not checked; no file of
  an author was run; the published Aiyar and Voigts article is not read; the one level number with
  an outside benchmark is missed (-0.58 against -1.02). Remedy asked: "our baseline version of each
  model" everywhere, Status "Paper, parameter ours" for three rows of Table 1, headlines over the
  four models at printed parameters first, read the published article, and say in the abstract that
  no code of an author was run.

## Referee-level findings

- **R1. The null is stated three ways** (marginal symmetry, the sample and its negative have one
  distribution, the skewness of the Hodrick-Prescott cycle), and the thirteen symmetric designs are
  sorted by the bootstrap's sufficient condition and not by whether the null holds. The broken-line
  trend satisfies the null and is "outside"; Student shocks plus a Gaussian trend are not one linear
  process and are "inside"; GARCH shocks are not independent; the two designs with an asymmetric
  trend break the joint null and are read as size. Remedy asked: one null (marginal symmetry of the
  filtered cycle), and a column in Tables 5 and 14 saying whether it holds in each design.
- **R2. The comparison with the bootstrap of the cycle.** The summaries in the abstract,
  introduction and conclusion are fair. The body was not complete: (a) ranges over four lengths
  that no table prints; (b) "close" holds on average and not by design; (c) "keeps more power for
  both tests when one quarter stands out" described the two bootstraps unevenly; (d) the reason for
  keeping the wild bootstrap compares with our own resampled version; (e) the recommended test is
  above the nominal rate with fat tails under both bootstraps; (f) the p-values and the lag ranges
  differ; (g) "the fit difference is not a function of the cycle alone" is wrong as mathematics,
  since the Hodrick-Prescott cycle fixes the series up to a line; (h) the one clear rejection of the
  paper, the unemployment rate, is reported with the wild bootstrap alone.
- **R3. Appendix E.** Two readings were not marked as untested; the experiment on independent draws
  explains neither failure; the reading for our resampled version fits an additive outlier and not
  Student innovations; the rejections of the wild bootstrap with fat tails have no explanation, and
  the three choices that are not varied are the suspects.
- **R4. The lower-bound design** carries the counterexample in five places and rests on a rule
  coefficient of 2 where the paper prints 1.5. Say "in our version of the model" in each.
- **R5.** The range "15 to 56 percent in the eight skewed designs" leaves out the three with 2, 3
  and 11. Give 2 to 56 for the eleven first.
- **R6.** "The level error rests on a definition" belongs on the first page; the plucking gap at 3
  and 4 percent is a difference between two steady states.
- **R7. Part 3.** "Several models" should be "three of seven, one of them symmetric"; "has found
  nothing nonlinear that carries over" is too strong for a default network; the 2.05 of Table 7 is
  not mentioned; the tables of Part 3 are not rebuilt by the build.
- **R8.** The tests use the whole sample where the scores drop twelve quarters at each end.
- **R9, R10, R11.** Counts by design where a count by paper is promised; the discarded
  unobserved-components fits are not counted; US series stop at 2024Q4 where the G7 table runs to
  2026Q3.

## Mismatches the reader listed, and our checks

| # | Reader | Check | What we did |
|---|---|---|---|
| 1 | "14 rates at 0.07 or more", Table 14 prints 17 | Right as guessed: three rates are 0.066 to 0.068 and print as 0.07 | Clause added, key `fullsetprint2se` |
| 2 | Ranges of the bootstrap of the cycle over four lengths, tables print 304 | Right | Text says so and where the others are |
| 3, 4 | Wild rates of Appendix E differ from Tables 5 and 14 | Right: other artificial series, largest distance 0.014 | Sentence added, key `resampdiff` |
| 5 | "differ by 0.03 at most" against 0.13 and 0.09 | The 0.03 is for the wild bootstrap | Said so, and the 0.13 of the faster method named |
| 6 | Note of Table 15 "rows with kappa 1 give power" | Right, the note contradicted the text | Note corrected |
| 7 | Standard error 0.011 in the note of Table 5 | Right once the new columns are in the block | Note says "of the wild bootstrap" |
| 8 | "Table 5 at four sample lengths" | Right | Reworded |
| 9 | 1.12 and 1.01 after the sentence on ratios with the mean error removed | Right | Reworded |
| 10 | "Symm." is six designs, "the four called symmetric" | Right, two labels | Plan (polish) |
| 11 | Skewness 0.38 and 0.40 of one model | Two samples, as checked on draft 12 | Plan (one clause) |
| 12 | Abbritti and Fahr would make four papers | The text of their paper has 0.7 and one table prints 0.3; we count three | Plan: say it where the three are counted |
| 13 | "with the triples test first", tables put the fit difference first | Right | Reworded |
| 14 | Table 3 against Table 2, wage floor 2 percent higher | Not checked | Plan: standard error of that row |

The reader found consistent: Tables 1 and 17, every range and count of Sections 4.1, 4.2, 4.3, 5.1
and 5.2, the counts and means of Section 6.3 and of Section 7.2, and every p-value of Sections 6.4
and 6.5.

## Slips corrected at once (all in the text written for draft 13, or contradictions with a table)

1. "The fit difference, which is not a function of the cycle alone" was wrong. The text now says
   that the bootstrap of the cycle makes artificial cycles and no series to filter.
2. The summary of the comparison listed only what favours our bootstrap. It now gives both sides:
   for skewness the existing one has more power and holds its size with fat tails, ours holds its
   size when the variance changes, and with an outlying quarter ours rejects more often under both
   hypotheses. The reading "an effect of resampling" is removed, and the text says that we have no
   tested explanation.
3. "The two bootstraps are close" is "close on average and not in every design", with the two
   designs where they differ most.
4. The ranges over four lengths are said to be outside the tables.
5. Appendix E: the rates of the wild bootstrap in the new comparison differ from Tables 5 and 14 by
   the sampling error of the bootstrap, and the text says so. The 0.03 is said to be for the wild
   bootstrap. The two details in which the source's procedure differs from ours are stated.
6. Notes of Tables 5 and 15, "four sample lengths", "the triples test first", the 1.12 and 1.01 of
   Section 7.2, and the count of rates above two standard errors.
7. "Keeps each residual at its date ... and the skewness test pays for it" is marked as a reading
   that is not tested.

After these the draft builds at 48 pages and the 96 tests pass.

## What scope excludes

Nothing in this report asks for a new section. The reader asks for no new experiment except the
p-values of the existing bootstrap for the unemployment rate and industrial production (R2 h),
which is the comparison already approved, applied to two more series (seconds).

## Plan for the next pass (waits for Bruno's go)

1. **Framing (F1).** Abstract, first page and conclusion say what the paper is: a measurement of
   the level error, an absolute fit that helps a little, tests that add little to the existing
   ones, and a trained filter that is matched by a linear one. One headline sentence with numbers
   on the first page. This is the paper Bruno described on 14 December, said plainly.
2. **Length.** Back under 40 pages. Section 6 and Appendix E carry the most that can go: Table 15
   and the faster method (now superseded by the runs with a bootstrap for every series), Appendix C,
   Appendix D, the G7 table to an appendix line.
3. **Models (F2, R4).** "Our baseline version of each model" in place of "the calibration of the
   papers"; Status "Paper, parameter ours" in three rows of Table 1; headline ranges over the four
   models at printed parameters first; "in our version of the model" at the five places where the
   lower-bound model carries a claim; the abstract says that no code of an author was run.
4. **One null (R1).** Marginal symmetry of the filtered cycle, stated once. A column in Tables 5
   and 14 says whether it holds in the design (yes, no, or not known), and size is counted only
   where it does. Text and one column, no run.
5. **The comparison (R2 h, a).** The p-values of the existing bootstrap for the unemployment rate
   and industrial production beside ours in Table 6 (seconds). The rates of the existing bootstrap
   at the shorter lengths into the appendix table, from the file that exists.
6. **Explanations (R3).** Name the three choices that are not varied as the suspects for the
   rejections with fat tails; cut the readings that are not tested or mark each.
7. **Ranges and Part 3 (R5, R6, R7).** 2 to 56 percent for the eleven designs first; the sentence
   on the definition of the target on the first page; "three of seven, one of them symmetric" in
   the abstract; the 2.05 of Table 7; "nothing nonlinear" softened; a line saying that the tables of
   Part 3 come from runs that the build does not repeat.
8. **Small points (R8 to R11, mismatches 10, 11, 12, 14, polish).** One name for each of the three
   bootstraps and for the trend with an absolute fit; one row order; the count of discarded
   unobserved-components fits; the US fit difference on the interior beside the whole sample (it is
   in the text already); the standard error behind mismatch 14.

**For Bruno.** The published Aiyar and Voigts article is still the one source we cite without
having read it in its final form, and the reader names it. The journal tier: with this pass done,
the reader's own ladder says JEDC is attainable and the safe targets are Macroeconomic Dynamics and
Studies in Nonlinear Dynamics and Econometrics.

## What the fix pass did (draft 14, 19 December 2026)

Bruno said go on the eight items. Items 65 to 72 of `CHANGELOG.md` have the detail.

| Item | Done | Not done, or done otherwise |
|---|---|---|
| 1 Framing | A paragraph on the first page with the numbers; abstract and conclusion say that two of the three results are limits | |
| 2 Length | Table 15 of draft 13 and the faster method are out; three untested readings cut; the G7 paragraph moved beside its table | **Not reached: 50 pages, two more than draft 13.** The headline paragraph, the statement of the null, the two columns of Table 6 and the new table of the bootstrap of the cycle at four lengths added more than the cuts removed. Appendix C was not cut: its three tables are the evidence for Sections 4 and 5. Under 40 needs appendices C to G (about eleven pages of tables) to become a separate online appendix, which is a choice for Bruno. |
| 3 Models | "Baseline design" in place of "calibration of the papers"; Table 1 status "Paper, not as printed" in three rows; "our version" for the lower-bound model; no code of the authors was run | The abstract says "our versions of seven models from published papers" and not the sentence on the authors' code, for the word limit |
| 4 One null | Stated once; a column Null in Tables 5, 14 and 15; size counted where it holds | The null is stated as joint (the cycle of the sample and its negative have one distribution), which implies the symmetry of each quarter that the reader asked for. The column has Yes and No, and no "not known": the collateral-constraint model is No because the model is not linear, and the note of Table 5 says that its true cycle is close to symmetric |
| 5 The comparison | The bootstrap of the cycle on the unemployment rate and industrial production; the comparison quoted at 304 quarters; a table with the four lengths | |
| 6 Explanations | Three suspects named for fat tails; untested readings cut | |
| 7 Ranges and Part 3 | 2 to 56 first; definition of the target on the first page; "three of the seven"; the 2.05; "nothing nonlinear" softened; the build and the training runs | |
| 8 Small points | One name per bootstrap and for the median trend; whole sample against interior; discarded fits; the standard error behind mismatch 14 (2.2 standard errors, the largest of fifteen designs) | One row order across tables |

What the pass found that the reader had not: the sorting of draft 13 put two designs on the wrong
side (the broken-line trend and the switching design with equal intercepts satisfy the null); with
the bootstrap of the cycle, industrial production rejects on skewness where the wild bootstrap
rejects on the triples statistic.
