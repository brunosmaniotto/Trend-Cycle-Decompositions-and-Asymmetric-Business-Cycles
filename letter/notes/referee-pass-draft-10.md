# Hostile pass on draft 10 (18 December 2026)

A reader who had seen nothing of the project read the PDF of commit `e10c1a8` (52 pages) as a hostile
referee for a journal of the JEDC level. It read the PDF and its text only, not the repository. Its
copy did not yet have the linear filter at the last quarter (Section 7.2 said none was fitted). What
follows is its report in our words, point by point, with what we found when we checked each one
against the files. Slips are corrected at once and marked **fixed**; everything else waits for
Bruno's go.

## Judgement of the referee

- Desk rejection at JEDC as it stands: about 50 percent (the reader of draft 9 said 97).
- Conditional on review: reject 50, major revision 45, minor revision 5 (55, 40, 5 on draft 9).
- Tier today: Macroeconomic Dynamics, Studies in Nonlinear Dynamics and Econometrics, Empirical
  Economics, B.E. Journal of Macroeconomics. The same tier as the reader of draft 9 named.
- In one sentence: "a careful, honest set of experiments that does not yet have a result".
- The change it thinks would help most: make it one paper on what tests of symmetry on filtered
  output can and cannot detect across the seven models, with the bootstrap that keeps dates as the
  contribution and the triples test as the recommendation, in about 25 pages, and drop Part 3.
  **This is against the scope Bruno set on 14 December** (three parts; "This shouldn't become a paper
  about diagnosing asymmetry"). It is recorded here and not acted on.

## Fatal, in the referee's view

F1. **No contribution survives the paper's own caveats.** The level error "needs no experiment";
the loss of shape is credited to earlier papers; the absolute fit gains 2 to 7 percent and nothing at
the end of the sample; the new statistic "has the least power of the three"; a linear filter "has
most of the gain". Three thin papers that share a simulator, 52 pages and 24 tables.
*Our check.* Each quotation is in the paper and each is true. This is the paper Bruno asked for
("L1 helps, but it's not enough ... then we give a more positive result"), so the question is one of
framing and length, not of facts. What is in our hands: say in the abstract and introduction what is
new in one sentence each (the size of the level error by model with its systematic part; the
date-keeping bootstrap with size and power on seven models; a trained filter scored on unseen
models), and cut pages.

F2. **Part 3 is tilted and its headline is weak.** A filter fitted to the models is compared with HP
at a fixed smoothing parameter and a forced zero mean; training and test series share a trend
process; there is no HP plus a fitted constant and no smoothing parameter tuned on the training set.
With the model left out the linear filter beats HP in 14 designs and the network in 12; the 12
include ratios of 0.98 and 0.99 with standard errors of 0.04. Table 7 has no panel with the mean
error removed, so the gain may be a constant.
*Our check.* **Confirmed** on every count of fact. Ratios with the model left out: 0.98 (wage
rigidity, paper's shocks) and 0.99 (hysteresis at the bound) are within one standard error of one.
The mean error of the network in the wage-floor model is 4.83 against 8.10 for HP, so part of the
gain there is level. Two benchmarks would answer most of this at low cost and inside Part 3: (a) HP
plus a constant fitted on the training series, (b) the ratios with the mean error of each estimate
removed, which the result files already allow. Decision for Bruno (D1 below).

## Referee level

R3. "Valid test" in the introduction against "No proof of validity is offered" in Section 6.2; size
rests on four designs with 500 series and nine with 125; with Student t shocks every cell is 0.05 to
0.09. *Check:* **confirmed**. The word "valid" should go; the nine symmetric designs can be taken to
500 series (about three hours of machine time). Plan.

R4. The proposed statistic is dominated by the triples test, which is free and as robust to one
quarter (0.67 against 0.36 at kappa 0.5). The edge over mean minus median holds in four chosen
designs. *Check:* **confirmed**, and the new outlier run makes it plainer. The paper already says
the fit difference has the least power; it does not yet say in so many words which test to use.
Bruno took out the recommendation of the triples test on 14 December ("three reported together").
Decision D2.

R5. The null is symmetry of the filtered cycle, not of the cycle: rejections of 0.18, 0.34, 0.48
where the main target is symmetric, and power below size behind a switching trend. The abstract
should say so. *Check:* **confirmed**; the body says it (Section 6.4), the abstract does not. Plan.

R6. Empirical overstatement. The introduction says the three reject symmetry for unemployment; the
body says no statistic rejects at 5 percent in all three ways of filtering. GDP is "at the border"
only one-sided (two-sided 0.158, 0.077, 0.097). "A single quarter moves least" is shown by adding
twenty quarters, and the p-value of the fit difference halves (0.158 to 0.080). *Check:*
**confirmed** as wording; the numbers are as printed. Plan.

R7. The design favours HP: every table of the text uses the trend for which 1600 is near optimal; on
a random walk HP is best in 5 of 15. Put two trends in the text. *Check:* **confirmed** and said in
Section 3.3 and Appendix D. Moving one panel of Table 13 into the text is possible. Plan, small.

R8. No estimator that allows a cycle with a nonzero mean (Kim and Nelson's or Sinclair's model as a
filter; peak interpolation). Only the median of the quantile filter. *Check:* true. The upper
quantiles were in drafts 8 and 9 and were cut on 14 December as outside the plan. A plucking
unobserved-components model as a fourth "usual" filter would be a new run. Decision D3.

R9. Replication: three of seven models match only at parameters the papers do not print; one shock
size is ours; some moments differ from the articles. Call the designs "based on" and contact the
authors. *Check:* the facts are those of Appendix B. **No contact with the authors** (Bruno's
rule). "Based on" for the designs that depart from a paper is a wording change. Plan.

R10. Abstract, introduction and conclusion argue by counts of designs, which Section 3.2 says are
not independent trials. *Check:* **confirmed**. Plan: counts by model (seven) where a count is
needed.

R11. Literature: Aiyar and Voigts described from the working papers while the 2025 article is
cited; missing Cerra, Fatas and Saxena (2023), Coibion, Gorodnichenko and Ulate (2018), Benigno and
Ricci (2011), Kim and Ruge-Murcia (2009), Ramsey and Rothman (1996), Harvey and Jaeger (1993), Cogley
and Nason (1995). *Check:* none of the seven is cited. The published Aiyar and Voigts has not been
read (Bruno was to ask for a copy). Plan: fetch and read, working papers first.

## Polish

P12. Raw "kappa = 0.5 and kappa = 1" on page 16. **Confirmed**, a doubled backslash. **Fixed.**
P13. "Helps most where the filtered cycle is most skewed": Table 3 has the largest gain at a
skewness of -1.09. **Confirmed. Fixed** (the sentence now says the gain does not follow the skewness
design by design).
P14. "In the direction of that gap": the distance to the CBO gap is 1.44 for both fits.
**Confirmed. Fixed** (the mean moves; the distance quarter by quarter does not, and both numbers are
given).
P15. Signed errors without a reason: Hamilton's -0.76 at the last quarter; HP's 0.54 in the linear
statistical model at the last quarter. The first is the sentence added in this pass, which states
the fact and a one-line reason; the second is **not checked**. Plan.
P16. The introduction gave the count for the last quarter with the model seen (15) and not unseen
(13). **Fixed** (both).
P17. Prose that repeats the tables, private vocabulary ("false alarms", "twins", "residuals at their
dates"), a four-page introduction. Plan.

## Inconsistencies and wrong references

| Point | Our check |
|---|---|
| Section 4.3: last-quarter mean errors cited to Appendix F, whose tables lack them | **confirmed**, a sentence of this pass. **Fixed** (says the tables do not print them) |
| Section 4.3: ranges cited to Appendix D and "not in the table"; 0.99 against the conclusion's "largest error ... on every trend" | the 0.99 is the last quarter, the conclusion is over the sample. **Fixed** ("over the sample") |
| Section 4.1: 24 and 32 cited to a table of seven designs | **confirmed. Fixed** (cites the list of designs and says the table prints seven) |
| Section 4.2: correlations and ratios of standard deviations in no table | **confirmed**. Plan |
| Section 7.2: linear filter's mean error -0.89 against -0.71 in Table 7; -1.38 in no table | the table had the filter fitted to all models, the text the one fitted without the model. **Fixed** (the table has both). -1.38: plan |
| True skewness at kappa 1: -1.55, -1.59, -1.58 | three sets of series. Plan (one sentence in Section 3) |
| HP skewness, plucking at 2 percent: -1.54 against -1.63 | the second is the first 500 of the 1,000 series. The halves differ by 0.17 with a standard error of 0.07 (the skewness of one series has a standard deviation of 1.06); no such gap in three other designs. **Fixed** (the note says the column uses the first 500) |
| "Less often than the triples test in 10" with printed ties | 0.296/0.304, 0.236/0.244, 0.256/0.272. **Fixed** (says three are within one standard error) |
| "The ten designs whose cycle has a negative mean": Table 2 has 14 | ten of the skewed designs. **Fixed** |
| Footnote "49 designs" against designs outside the 32 and 17 | **not checked**. Plan |
| Two references with pages 871 to 886 | checked against Crossref on 18 December: both are right |

## What the referee would not touch

Table 2 (the zero column, the split of the level share, the twins, the second target); the candour
of Appendix B; the handling of the outlying quarter in Section 6 (a bootstrap for every series, both
versions, both sample ends, the documented failure of the shortcut) and Section 6.4.

## Added after the reader's copy

The linear filter for the last quarter (`qhp/extras.py linear_end`,
`results/learned/linear_end.csv`): below HP in 17 designs fitted to all models and in 15 with the
model left out (the network: 15 and 13); the network is below the linear filter in 12 and 12. It is
in Table 7 and Section 7.2. It strengthens F2: the linear filter is ahead of the network on the
count at the last quarter too.

## Decisions for Bruno

D1. Part 3 benchmarks. Recommended: add HP plus a constant fitted on the training series, and the
ratios with the mean error removed, as two columns of Table 7; say in the abstract that a linear
filter fitted to the models has most of the gain. No new section.
D2. Which test to use. Recommended: say plainly that the triples test with the date-keeping
bootstrap is the one to use and that the fit difference is reported for what it measures. The
alternative is the present "report all three".
D3. A filter with a nonzero mean among the usual ones (a plucking unobserved-components model).
Recommended: no, it is a new run and a fourth thread; say in one sentence that such models exist and
are estimated in the papers cited.
D4. Length. Recommended: cut the text to about 22 pages and the appendices to about 12, the
introduction to two pages.

## What the fix pass did (draft 11, 18 and 19 December 2026)

Bruno said go on D1 to D4 on 18 December. Item numbers are those of `CHANGELOG.md`.

| Point | What was done |
| --- | --- |
| F1, no single contribution stands out | Not a new contribution. The introduction now has one paragraph for each part that says what is new in it and what is not, and the paper recommends one test (item 44). The referee's advice to drop Part 3 was not followed (scope). |
| F2, Part 3 lacks two benchmarks | Done (item 43): the Hodrick-Prescott cycle plus a constant fitted to the training series, and ratios with the mean error removed, both in Table 7. The constant has about half of the gain where the cycle is skewed; the network and the linear filter are below it in 14 of 17 designs each; with the mean error removed the network is below one in 14 of 17 (first training run). |
| "Valid test", the null | Done (item 44): the null is the symmetry of the filtered cycle, in the title of Section 6, the abstract and the introduction; no claim of validity. |
| Size on 125 series | 250 series for each of the eleven designs (item 47), and the run goes on to 500. The 250 series show what 125 hid: with fat tails the tests reject in 8 to 9 percent of series at 120 and 200 quarters. The text, the abstract and the conclusion now say so. |
| Unemployment and G7 sentences | Toned down: the triples test first, "less clearly when it is filtered in other ways", the G7 text is one paragraph and its table is in Appendix E. |
| Counting by design | Counts over the seven models at their papers' calibration beside the counts over 17 designs (item 48). |
| Designs that depart from a paper | "Based on", with the three parameter values named in Section 3.2 and the sentence that none is confirmed with the authors (item 48). Nothing was sent to the authors. |
| Missing papers | Seven read and cited in a clause each; the published Aiyar and Voigts could not be read beyond its abstract and notes (item 49, `notes/sources-read.md`). |
| D3 | One sentence (item 45). |
| D4 | Item 46. |
| P15, the mean error of 0.54 | Checked: 2.8 standard errors on 300 series, sampling error; the note of the table says so (item 50). |
| "49 designs" | Checked: 32 simulated and 17 model designs (item 50). |
| Correlations of Section 4.2, -1.38 of Section 7 | The text says the tables do not print the correlations; the means across training runs in Section 7.3 are described as such. |
| P17, vocabulary | "False alarms", "twins" and "residuals at their dates" are gone from the text and the table headers; a test keeps them out. |

Not done, and why. The mean-error-removed ratios of the network in the interior are for the first
training run only, because the per-series errors of the other two runs were not kept and the networks
were trained on another machine. The body of the published Aiyar and Voigts article was not read.
The paper still has "we" with one listed author (deferred by Bruno).
