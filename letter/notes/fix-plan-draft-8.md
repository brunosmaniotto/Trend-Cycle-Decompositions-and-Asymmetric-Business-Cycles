# Fix plan after the hostile pass on draft 7 (14 December 2026)

Source: `referee-pass-draft-7.md`. Nothing below is started. It waits for Bruno's go, and four of the
items are his choices. The long run that is already going (see `HANDOFF.md`) is not part of this plan
and continues.

The referee's judgement, for scale: desk rejection at a journal like JEDC about 75 percent as the draft
stands and about 50 percent after the cuts; the paper fits a field journal one tier below as it is.

## Choices for Bruno

| # | Choice | Recommendation |
| --- | --- | --- |
| Q1 | **The lead statistic.** The gap has less power than the triples test in all 16 cells of the full-bootstrap table (0.09 on average), and a little more than its classical relative, the mean-minus-median of the HP cycle. | Lead with the test, not with the gap. The contribution of the last third becomes: a bootstrap that imposes symmetry on a series with a trend, with the right false alarms at 30 to 76 years, and a ranking of statistics under it. The triples statistic is the recommended test. The gap stays as the effect size in the units of the filter (how far the trend moves when the fit changes) and as the link to the fit-term argument and to the repair. |
| Q2 | **The fast method.** Most tables of Section 8 and the table on testing before repairing use it, and the paper now shows it to fail for skewness. | Take it out of the paper. Run the full bootstrap on every design used for size or power, at 250 series, and rebuild the tables on it. Cost: about two nights of this machine after the run now going. The fast run stays in the repository as a check. |
| Q3 | **Length and what goes.** 53 pages, 32 tables. The referee would drop the learned filter (Section 11, Appendix C), the classifier (8.4) and the two real-time subsections (10.1, 10.2), and fold Sections 4 to 7 into one. You decided on 30 to 40 pages, three closing paragraphs for the learned filter, and the appendix "for now". | Main text to 35 pages. Learned filter: three paragraphs in the conclusion, Appendix C to an online appendix or out. Classifier: one paragraph. Real-time subsections: one page in the text, tables to the appendix. Sections 4 to 7 keep their order and lose about a third (one table per section in the text). |
| Q4 | **The title.** The PDF says "Business Cycle Filters and Asymmetric Cycles". Your brief says "Business cycle filters and asymmetry". | Yours. |

## A. The diagnostic on the full bootstrap (referee F2, F3; needs Q1, Q2)

| # | Item |
| --- | --- |
| A1 | Full bootstrap for the designs that test size and are not linear with symmetric shocks: the six published designs without negative skewness, straight line and broken line at kappa 0, the symmetric Markov-switching designs, persistence 0.97. Most of the published ones are in the second stage of the run now going. |
| A2 | Full bootstrap for the designs of Tables 13 (other innovations) and 14 (asymmetric trend, one outlying quarter). |
| A3 | All the stored statistics in the full-bootstrap table, at least the mean-minus-median of the HP cycle and the skewness of the first difference, which needs no filter. The run stores four; the skewness of the difference has to be added (`qhp/fullboot.py`, new blocks only). |
| A4 | Testing before repairing with the feasible test: the p-value of each series from its own artificial series, in place of the pooled critical value. Needs the full bootstrap on the 17 published designs (A1). |
| A5 | Section 8 rewritten on A1 to A4. The fast method leaves the text. State that the gap is the mean-minus-median statistic of the absolute-fit cycle over the s.d. of the HP cycle. Say in one sentence what a rejection licenses. The symmetric design with 0.09 and 0.10 at 120 quarters is discussed or disappears with the fast method. |
| A6 | The bootstrap described so that it can be replicated: drift, initial values, the p-value formula. The known result on resampling without enough moments is cited (to be read first: Athreya 1987, Knight 1989) and the paragraph is shortened. |

## B. The claim on the level (referee F4)

| # | Item |
| --- | --- |
| B1 | Section 8.3 redone with the mean over the s.d., rank correlations, the partial correlation given the skewness, and one scatter by design. In the 17 published designs the gap has a correlation of 0.39 with the raw mean, 0.67 with the mean over the s.d. and 0.78 in ranks, and the skewness and the standardised mean are themselves correlated at 0.69. |
| B2 | Statement 5, the last sentence of the abstract and the conclusion follow B1. "No statistic of a single series reveals how far the level is displaced" is too strong if B1 says what it seems to say. |
| B3 | The introduction's "the cycle has a negative mean" for a lower bound, against a mean of +0.19 in the model as we define the cycle. Reword, and say in the model section why. |

## C. What is new (referee F1)

| # | Item |
| --- | --- |
| C1 | The introduction says once which statements are identities and which are measurements, and what the measurements add (the share of the error that is level, by model; the shape; Hamilton; the repairs that fail). |
| C2 | The published Aiyar and Voigts (2025) read and the paper placed against it. Waits for the article (Bruno offered to ask). |
| C3 | The level shares in the introduction: the range and the median over the 17 designs, in place of the two largest. |

## D. Designs and replications (referee R1, R4, R5)

| # | Item |
| --- | --- |
| D1 | One table of the 17 model designs: published calibration or variant, which shocks, what was changed. "Published" is dropped from the variants ("Wage rigidity, demand shocks" is ours). "Hysteresis, strong" defined. The abstract's "each rebuilt and checked against its own paper" brought in line with Appendix B. |
| D2 | Replication notes in neutral words throughout ("our code matches only at ..."). No letter to the authors about discrepancies (Bruno's rule). A number for "a grid much wider than theirs". |
| D3 | RMSE defined (mean over series of the RMSE of each series), ratios and level share defined, standard errors for the skewness and mean-error columns. |
| D4 | A sentence that none of the designs in the result files was dropped on results (the files hold earlier designs that the paper does not use), after checking that this is so. |
| D5 | The straight-line results (where HP is not the best filter) referred to from the main text next to the main tables. |

## E. Text (polish list, mismatches)

| # | Item |
| --- | --- |
| E1 | The six open mismatches of the referee's list. Where two tables give the same quantity on different samples, one sample is used or the note says so. |
| E2 | Labels explained where the designs are introduced. One name for each bootstrap. Table headers that mean two things. Forward references in Tables 9 and 10. |
| E3 | Literature of R9, after reading: De Long-Summers (1988), Morley-Piger (2012), Sinclair (2010), Kim-Morley-Piger (2005), Cogley-Nason (1995), Harvey-Jaeger (1993), Ramsey-Rothman (1996), Clements-Krolzig (2003), Zheng-Gastwirth (2010), Bastianin-Manera. Fetch first, cite only what was read. |
| E4 | "In the manner of Hamilton (2018)" reworded. "We" with one author: Bruno's style choice. |
| E5 | Empirical section: the unemployment result credited to De Long-Summers and Sichel as a known fact that the test recovers; a sentence on the number of p-values; the conclusion on GDP stated once. |
| E6 | Open-point boxes: each is closed, turned into a stated limitation, or removed with its content, before any version leaves the repository. |

## Order

1. Q1 to Q4 from Bruno.
2. A1 to A4 run (after the run now going, or in its place for the third stage). B1, C1, C3, D1 to D5, E1 to
   E6 meanwhile.
3. A5, A6, B2, B3 and the cuts of Q3 when the runs are in.
4. Draft 8, then a new cold reader.
