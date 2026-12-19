# Cold reading of draft 11 (18 December 2026)

A reader in a fresh thread was given the PDF of draft 11 (commit `3a50fd1`, 43 pages) and nothing
else, with the brief of a sceptical referee for a field journal. It read all 43 pages, recomputed
the counts, ranges and means that the printed tables allow, and checked abstracts and catalogue
records of cited papers on the web (no full texts). This file has its points in short form, what we
checked of them against the result files, the slips corrected at once, and the plan that goes to
Bruno. No fix pass starts before Bruno says go.

## Its verdict

Reject at the Journal of Applied Econometrics or the Journal of Economic Dynamics and Control as the
paper stands, and a desk rejection at the first would not surprise it. Not at the level of JAE, JEDC
or JBES. Part 1, done properly, is at the level of Macroeconomic Dynamics, the B.E. Journal of
Macroeconomics, Studies in Nonlinear Dynamics and Econometrics or Empirical Economics, as a major
revision. "The honesty is to the author's credit and it is also the case against publication."

Its statement of the contribution: the four filters centre the cycle on zero and so miss the mean
of an asymmetric cycle and much of its skewness, and a median fit removes little of that; the
difference of the two fits gives a bootstrap test of the filtered cycle, compared with skewness and
triples, with triples recommended; a filter trained on model series beats HP(1600) on models left
out about as much as a fitted linear filter does, half of the gain on skewed designs being a
constant.

## Fatal, in its view

**F1. No part has a new result at the level of a field journal, and the paper says so itself.**
Part 1: the mean error is an identity (the paper: "needs no experiment"), and the rest is credited
by the paper to others (centring to Whittaker, Henderson and Aiyar and Voigts; loss of skewness to
Psaradakis and Sola; Hamilton's cycle to Donayre; the median to Yamada). What is left is a catalogue
of the mean of the gap in seven models, the split into level and shape, the second target, the last
quarter, and a gain of 2 to 7 percent from the median fit. The one piece it had not seen is the
argument for why an absolute fit does nothing in Hamilton's regression. Part 2: the statistic
proposed is "not the best of the three"; the test recommended is the one that Psaradakis and Vávra
(2019) already rank first, which the draft did not say; bootstrap tests on detrended G7 output are
Psaradakis and Sola (2003); there is no theory; and the test is about shape where Part 1's problem
is level. Part 3: with the model left out the network has 0.91 of the error of HP and the linear
filter 0.90; half of the gain on skewed designs is a constant; and the comparator is HP at a fixed
1,600 against filters fitted to series that share a trend process with the test series.

**F2. The "seven published models" are not the published models.** The abstract and the
introduction say "rebuilt and checked against numbers that their papers report", and Section 3.2
and Appendix B then list a coefficient of 2 where the lower-bound paper prints 1.5, file values that
differ from four printed entries in the collateral model, 0.25 where the hysteresis paper says 0.5
with a shock size of ours and an experiment not reproduced, a convention read from code that was not
run in the plucking model (expansions of 24.5 months against 27.4), 0.7 against a printed 0.3 in the
wage-rigidity model, a grid dependence in the wage-floor model, and a mean gap of Aiyar and Voigts
that is not reproduced. "None has been confirmed with the authors, and each may be an error of
ours." It calls this fatal as it stands and curable.

## Referee-level

- **R1.** "The error of the filters is mostly an error of level" (Section 6.4) contradicts Table 2:
  the level share is above half in 3 of 17 designs. Most of the error of HP is not level; with the
  mean taken out HP leaves about 2.3 against a cycle with a standard deviation of 2.95 in the
  plucking design. The larger problem is that HP(1600) gives persistent cycles to the trend, and the
  paper does not say so.
- **R2.** The target does much of the work. The true cycle is the deviation from the path without
  shocks, so its mean includes what nonlinearity does to average output. Two of the seven "models of
  asymmetric fluctuations" are not asymmetric by that definition. The model-gap columns of Table 2
  repeat the first target for six designs, and the summary over "eleven" includes them. Against the
  model gap HP is worse than zero in the three plucking designs, which gets one sentence.
- **R3.** The null is stated three ways: symmetry of the filtered cycle (abstract), a linear
  autoregression with symmetric innovations (Section 6.2), symmetry of the true cycle (Table 5,
  "rejections of a true null").
- **R4.** Size. The exception in the abstract is fat tails in short samples only; the symmetric
  design with one outlying quarter gives 0.07 to 0.09 for the triples test, which is the test and
  the situation recommended. The "6 of 102" count cannot be reproduced from two printed decimals.
  With 250 series a rate has a standard error of 0.014.
- **R5.** The recommendation of triples is confounded with the bootstrap. In Table 15 the wild
  bootstrap takes 20 to 30 points of power from the skewness test with no outlier present (0.81 to
  0.61 at kappa = 1), because flipping signs in place cannot reject skewness carried by a few large
  residuals. The outlier evidence is two designs of 250 series. Table 15 is by the fast method and
  differs from Table 5 by up to 0.11 in power.
- **R6.** Table 5 has a column "Mean minus median" that the text never mentions. It needs no second
  filter and no search and is within 0.07 of the fit difference in 11 of 13 skewed rows.
- **R7.** Ad hoc elements of the bootstrap are not reported on: the autoregression of the first
  difference when the trend is I(2), how often roots are shrunk, lag choice by AIC up to 12, and no
  comparison with a sieve bootstrap on the filtered cycle. Bai and Ng (2005) and Psaradakis and
  Vávra (2022) give theory for skewness and for the triples statistic under dependence and are not
  cited.
- **R8.** Applications: "tests that work on data as they do on the models should recover that" is
  circular; one-sided p-values after the sign is seen; a rate filtered in levels under a bootstrap
  for a series with a trend; power at 200 quarters quoted for samples of 236 when Table 13 has 240.
- **R9.** Fairness: every structural design has the smooth trend for which HP is optimal (Table 3
  answers this and should be in the main comparison); the smoothing parameter is never varied;
  Table 3 has no Baxter-King column, so the count "9, 5, 0" cannot be checked; discarded UC fits are
  not counted; Hamilton's scale-free comparison is in numbers that no table prints.
- **R10.** The median is no more the centre of a plucked cycle than the mean, so "helps, not
  enough" was foreseeable. "Costs about 1 percent" has no design-level standard errors.
- **R11.** The trained filter, kinder in the text than in Table 7. "Fails on one": with the model
  left out the ratio is above one in 5 of 17 designs and at 2 of 7 calibrations. The absolute mean
  error of the network with the model left out is larger than that of HP in 8 of 17 designs, the
  hysteresis family among them. The fitted filters gain 14 to 16 percent on the symmetric linear
  designs, which is what fitting to the shared trend buys and is the baseline for the skewed ones.
  Several counts turn on ties at two decimals. Standard errors are within a run, for 3 runs.
- **R12.** Section 7 cannot be replicated from the text: widths, activation, loss, optimiser,
  epochs, stopping, 800 per model or per design, the distribution of roughness, the 46 dates.
- **R13.** Literature: Psaradakis and Vávra (2019) cited without its conclusion; missing Psaradakis
  and Vávra (2022), Bai and Ng (2005), Razzak (2001), Verbrugge (1997), Koenker, Ng and Portnoy
  (1994); Hodrick (2020) cited for half of what it finds; the closest antecedent read from a working
  paper and an abstract.
- **R14.** Results that are not in the paper: Hamilton's means at the last quarter, the
  correlations, the skewness of eight-quarter changes, all of Appendix D, a skewness of -1.17, two
  p-values.
- **R15.** The mean error of 0.54 in Table 11 is called sampling error by assertion.
- **R16.** One paper? The thread is real, but Part 2 tests shape where Part 1's problem is level,
  and Part 3 finds that a constant and a linear filter do the work.

Polish: 30 points (date in the footnote, "we" with one author, "more powerful filter", terms used
before they are defined, one object with six names, the lower-bound example told four times,
Tables 17 to 19 printed before the heading of their appendix, bibliography details).

## What we checked

| Point | Check against the result files | Finding |
| --- | --- | --- |
| R1 | Level share of the MSE of HP by design (`Data.levelsplit`) | Right. Above one half in 3 of 17 (0.63, 0.57, 0.55). The sentence was wrong. Corrected (slip 1). |
| F1, Part 2 | Psaradakis and Vávra (2019), read earlier as the authors' manuscript | Right. Their conclusion is that a bootstrap version of the triples test does best. The draft recommended the same test without saying so. Corrected (slip 6). |
| Mismatch 2 | Note of Table 4 against the opening of Section 5 | Right. The Hamilton columns are relative to least squares, on 300 series. Corrected (slip 2). |
| Mismatch 3 | The eight designs of the key `levelsplit:...:skewed` | The eight include the statistical plucking model. Wording corrected (slip 8). |
| Mismatch 4 | `modzerocount:gap:HP:all` | 4 from unrounded numbers; the fourth is a tie at two decimals (1.04 and 1.04). Left; for the fix pass. |
| Mismatch 5 | Where Table 19 is cited | Section 4.2. Corrected (slip 4). |
| Mismatch 6 | Appendix B on the wage-rigidity model | The text of the paper gives 0.7 and its table prints 0.3, so "three of the papers" stands, and the sentence should say so. For the fix pass. |
| Mismatch 7 | Table 19, Markov-switching design | Right. Hamilton's cycle is not the least skewed there. Corrected to "in the model designs" (slip 5). Hamilton has the largest error on every trend (15 of 15 on each), which stays. |
| Mismatch 8 | Newer filters at the last quarter | Right. The statement holds in the interior only. Corrected (slip 3). |
| Mismatch 9 | Skewness of the same design in different tables | Different sets of series (1,000, 500, 250). Known; the general caveat covers it. A sentence where an argument is built on it is for the fix pass. |
| R4 | The six rates above two standard errors at 250 series | Five with fat tails; the sixth is the triples test at 240 quarters with one outlying quarter (0.092). The text named only the fat tails. Done on 19 December with the 500 series (item 52 of the change log): 14 of 102 rates are above two standard errors, 6 with fat tails and 6 with one outlying quarter, and the abstract, Section 6.3 and the conclusion say so. |
| R6 | Text search for "mean minus median" | Right. The column is in Table 5 and the text never mentions it. |
| R11 | Mean errors of Table 7 | Right. Larger in absolute value than HP's in 8 of 17 designs in the interior and in 5 at the last quarter. The text names the lower bound only. For the fix pass. |
| R11 | Designs above one with the model left out | Right: 5 of 17; at the papers' calibrations the lower bound (1.31) and statistical plucking (1.07). The body says so; the abstract says "fails on one". For the fix pass. |
| R13 | Hodrick (2020) | Corrected to both halves, from the abstract (slip 10). Razzak and Verbrugge were read for draft 9 and went out in the cut. |
| F2 | Section 3.2 and Appendix B | Every item it lists is in the paper as it says. The abstract and introduction say "published models" and "checked" without the qualification. For the fix pass. |

Not checked: its literature claims about Bai and Ng (2005) and Psaradakis and Vávra (2022), which
we have not read.

## Slips corrected at once (19 December, marked here, no new content)

1. Section 6.4: "a large part of the error of the filters, where the cycle is displaced, is an error
   of level" in place of "mostly".
2. Section 5, opening: what the Hamilton columns of Table 4 are relative to, and on how many series.
3. Section 4.1: the three newer filters are not below HP "in the interior of the sample".
4. Appendix F: the cross-reference is to Section 4.2.
5. Introduction and conclusion: Hamilton's cycle is the least skewed "in the model designs".
6. Introduction and Section 6.3: Psaradakis and Vávra (2019) rank a bootstrap triples test first on
   stationary series; our experiments reach the same choice for a filtered series.
8. Introduction: "the two plucking models, the wage-rigidity model and the wage-floor model".
10. Section 4.2: Hodrick (2020) finds Hamilton's filter less accurate on the more complex of his
    processes and not on simple ones.

The paper is 44 pages after these. 92 tests pass.

## Plan for the next fix pass (waits for Bruno)

Nothing here adds a section, a table or a run beyond the 500-series run that is already going. The
structure of three parts stays (scope of 14 December). The reader's advice to make it one paper by
cutting Parts 2 and 3 down is not followed.

1. **Models (F2).** Abstract and introduction say "seven models rebuilt from published papers" and
   say in one sentence that three reproduce their paper's numbers only at a parameter that differs
   from the printed one. Headline counts are also given over the models that reproduce as printed.
   No letters to authors.
2. **Level and shape (R1, R2).** Say that most of the error of HP is not level outside three
   designs and that the rest is persistence that HP(1600) gives to the trend. Give the model-gap
   target a paragraph and take the six designs without a second target out of its summary.
3. **The test (R3 to R8).** One null, stated once, and each design placed under it or not. Say that
   the wild bootstrap costs the skewness test power and why it is used all the same. A paragraph on
   mean minus median, which does nearly what the fit difference does at no cost. The outlier design
   in the size exception. Power at 240 quarters for the G7. Drop "should recover that". Cite Bai and
   Ng and Psaradakis and Vávra (2022) after reading them.
4. **The trained filter (R11, R12).** Abstract: "fails on the lower-bound model and is behind on
   another". The level error in the hysteresis designs. Gains read against the 14 to 16 percent of
   the symmetric linear designs. Counts without ties. A replication paragraph (widths, loss,
   optimiser, stopping) in the appendix.
5. **Numbers that no table prints (R14).** Each goes into an existing appendix table or the
   sentence goes.
6. **Polish**, the 30 points, and Razzak and Verbrugge back in a clause.

For Bruno to decide: the journal tier, given this verdict; and whether he can get the published
Aiyar and Voigts article, which we have read only in its working paper and abstract.

## What the fix pass did (draft 12, 19 December 2026)

Bruno said go on 19 December. Items 53 to 59 of `CHANGELOG.md`.

| Point | What was done |
| --- | --- |
| F1 | Not answered by a new result, as planned. The introduction now says of each part what is known: the level is not most of the error, the recommended test is the one of Psaradakis and V\'avra (2019), and what Part 2 adds is the statistic, the bootstrap for a series with a trend and the evaluation on models with a known cycle. The reader's advice to cut Parts 2 and 3 down was not followed (scope). |
| F2 | Item 53. The models were not confirmed with their authors and no code of theirs was run. |
| R1, R2 | Item 54. The plucking designs against the model gap have a clause, not a paragraph. |
| R3 | Item 55. |
| R4 | Item 52 (the 500 series). |
| R5, R6 | Item 56. |
| R7 | The choices not varied are listed; how often roots are shrunk was not counted (it would need a run). |
| R8 | Item 56 and the sentence on the one-sided p-values. The samples still end at different dates, now with the reason. |
| R9 | Table 3 says that Baxter-King was run. The smoothing parameter is still not varied, and the discarded fits of the unobserved-components model are not counted. |
| R10 | The third limit of the absolute fit is now "not established at the last quarter", with the standard error. |
| R11, R12 | Item 57. Standard errors are still within a training run, which Section 7.4 says. |
| R13 | Items 56 and 59. The published Aiyar and Voigts article is still read only in its abstract; the sentence on what they propose is now about the working paper. Hodrick (2020) is read in its abstract only. |
| R14 | Item 58. |
| R15 | Reworded; no new seeds were run. |
| R16 | Not answered (scope). |
| Polish | Most of the 30. Not done: one name for the trend with an absolute fit throughout (P6), a table of the counting units (P7), the figures (P11), the bibliography details (P30), and "we" with one author (deferred by Bruno). |

The text is longer for it: 45 pages, about 26 of text, where draft 11 had 44 and 25.
