# Cold reading of draft 15 (19 December 2026)

A fifth reader, in a fresh thread, read the PDF of draft 15 (45 pages) and nothing else. This
note has the report in short, our checks of its list of mismatches against the result files,
the slips corrected at once, and a plan that waits for Bruno. No fix pass has been started.

## The report in short

- **Fatal problems: none.** The reader recomputed every count, range, median and average
  that the printed tables allow and found no number in the text that contradicts a table.
  This is the first reading with no numerical mismatch.
- **Journal.** JEDC: reject after review, with a real risk of a desk reject. Macroeconomic
  Dynamics: major revision. SNDE: major revision. Five readers in a row have now said the
  same thing about the tier.
- **What the objections are about.** Contribution and validation, not arithmetic. Parts 2
  and 3 are negative results by the paper's own account, and Part 1 measures our versions of
  the models, which are not checked against the authors' code on the mean or the skewness of
  the cycle.
- **The reader's single change.** Stop presenting the fit-difference test and the wild
  bootstrap as a contribution, and rebuild the paper in two parts on models validated with
  the authors' code. This is against the scope that Bruno set on 14 December (three parts)
  and is reported here, not proposed.
- **Length.** The reader says 45 pages are not justified and that the content supports about
  22 pages of text. Its list of cuts is under "Plan" below.

## Referee-level points

Needing new computation, in the reader's order.

1. The models are not validated on the mean or the skewness of the gap. Table 9 checks
   standard deviations, durations and impulse responses, with several misses of 10 percent
   or more, and the one published mean gap (Aiyar and Voigts, -1.02) is not reproduced
   (-0.58). Asked for: the authors' code for the two designs at the top of every range, or
   the word "illustrative" in the abstract.
2. The lower-bound counterexample rests on a coefficient of 2 and on output that includes the
   cost of changing prices. Asked for: the same design with consumption as the cycle.
3. The hysteresis designs are scored against a cycle with a unit root. Asked for: take them
   out of every range, median and count.
4. Wage rigidity with the paper's shocks: the filter returns a skewness of -0.40 from a true
   cycle with -0.04, and the text says we have not looked into it. Asked for: the filter on
   the true cycle without a trend, which is one run.
5. The wild bootstrap fits an autoregression to first differences where the trend is
   integrated of order two, so the shrinking of roots may be at work in every main design,
   and its frequency is reported only for the other bootstrap. Asked for: those frequencies,
   a version on second differences, more series where two bootstraps are ranked.
6. The recommendation of the triples test rests on two rows with 250 series each. Asked for:
   an outlying quarter in the model designs, or the qualifier in the abstract and conclusion.
7. The unemployment rate is the one clear rejection and no design is of its kind. Asked for:
   a stationary bounded design, or cut the application.
8. Part 3: runs made once on another machine, three starting values, default settings, no
   benchmark with a tuned smoothing parameter and no model-based smoother; "found nothing
   nonlinear" is too strong for an untuned network.
9. The first 500 series differ from the 1,000 by more than two standard errors in two cells
   (disclosed in the note of Table 3).

Needing rewriting only.

10. The top of each headline range is two designs, and the median is 26 percent. The 81
    percent is measured where the filter does worse than an estimate of zero against a gap
    that is close to a constant. Asked for: lead with the median.
11. Page 7 promises counts over the seven baseline designs where a count is the argument,
    and the text then argues with counts over 17, 15 or 11 designs.
12. "The null is false" is asserted for designs whose filtered cycle has a skewness of 0.003,
    -0.011 and -0.007 and nominal rejection rates, which cannot be told from the null
    holding.

## The reader's mismatches and our checks

| # | Reader | Our check | Action |
|---|---|---|---|
| 1 | Table 15 is "the simulated designs" and Section 6 uses designs that are not in it | Right. Table 15 lists the designs of Sections 3 and 4 | Slip, corrected: its note now points to the notes of Table 14 |
| 2 | "Skewed" has two uses: eleven designs below -0.25, and "No, skew." for the lower bound without the bound; Table 8 calls the other six "not skewed" | Right for Table 8. The note of Table 5 already says it | Slip, corrected: the row of Table 8 is "Network, the other six designs" |
| 3 | The four designs "called symmetric" include the collateral model, which Table 5 codes "No, sym." | No contradiction: its true cycle is symmetric (-0.05) and the null on the filtered cycle is false. Two classifications side by side are hard to read | Plan |
| 4 | Counts: promise on page 7 against practice | Right | Plan |
| 5 | "Interior" drops 12 quarters in Sections 3 to 5 and 40 in Section 7 | Right, and disclosed | Plan (two names) |
| 6 | "Mean error removed" is over the design, by series, or across series, by table | Right | Plan (one definition, or a name for each) |
| 7 | The linear filter is called the best linear predictor "from the window", and its inputs include two statistics of the HP cycle | Right | Slip, corrected |
| 8 | The skewness of the true cycle differs by table, and Table 5 is more negative in 9 of 11 | Right, and the cause is the reader's: `full_summary.csv` takes the moment over the whole sample (plucking, -1.216 at 304 quarters) and the scores over the interior (-1.156). The sample skewness also grows with the length (-0.85 at 120 quarters) | Slip, corrected: Section 3.3 now says so |
| 9 | "Systematic" of Table 2 cannot be rebuilt from its columns | Right: the RMSE column is a mean of roots | Slip, corrected: one sentence in the note |
| 10 | "Lowest RMSE in 9 of fifteen" cannot be checked from Table 3 | Right, and disclosed in the note | None |
| 11 | "Three of the papers" need values that are not the printed ones, and the wage-rigidity paper prints 0.7 and 0.3 | The paper prints both, and we use the one in its text. The count of three stands | Plan (one clause) |
| 12 | -0.58 on page 8 and "-0.6" in Appendix B | Right, and the second was typed by hand | Slip, corrected: both are the same key |
| 13 | Table 8: two pairs of equal minima | Coincidence: -7.4478 and -7.4530, -8.2482 and -8.2511 in `results/learned/us.csv` | None |
| 14 | Table 17: two values equal in both samples | Coincidence: 2.2767 and 2.2757, -0.9140 and -0.9104 in `results/us/us_repairs.csv` | None |
| 15 | The US series end in 2024Q4 and the G7 file in 2026Q3 | Right; a decision that waits for Bruno | Decision |
| 16 | Numbers with no table (G7 counts, French GDP, persistence, windows, Cabilio and Masaro, three recent filters) | Right; each is a key from a result file | Plan (say once where they are) |
| 17 | "Under the null" used where the null is false | Right, the wording was confusing | Slip, corrected in two sentences |
| 18 | The design with one outlying quarter is "No, sym." and its true skewness is not shown | The quarter is in the true cycle, whose skewness is -0.18 at 304 quarters and -0.22 at 200, under the threshold of 0.25 and not far from it | Plan (print it) |
| 19 | Garga and Singh (2021) and Abbritti and Fahr (2013) have the same pages, 871 to 886 | The bibliography has volume 117 and volume 60 with those pages. From memory both are right; not checked against the journal in this pass | Plan (check) |
| 20 | The working paper 19/183 "dated February 2022" is cited as 2019 | As intended: the number is of 2019 and the version read is of 2022 | None |

Polish points taken as slips: "the least of it" on page 8 is now "the one closest to zero".

After the corrections: 45 pages, 98 tests, 502 numbers, no overfull box, style check clean.

## Plan (waits for Bruno)

The readings have converged. Draft 15 has no numerical error that a careful reader could
find, and what is left is of two kinds: wording that a short pass can settle, and questions
of validation and contribution that no text pass can settle. Our recommendation is one last
short pass and then the preprint, with the tier of the journal decided by the decisions
below and not by further cycles.

A short pass, text only.

1. **Headline.** The median (26 percent) beside each range, and one sentence that the top of
   both ranges is two designs. Ranges and counts without the hysteresis designs first, with
   them second.
2. **Counts.** Where a count over 17, 15 or 11 designs carries an argument, the count over
   the seven baseline designs beside it, or the promise of page 7 taken back.
3. **The second kind of design.** Say that the null is false in principle and by an amount
   that we did not measure, print the true skewness of the design with one outlying quarter,
   and keep the two classifications (true cycle, null) apart in one place.
4. **Names.** Two names for the two interiors, one definition of "mean error removed" for
   each table, one name for the median trend, two titles for the two sections on US output.
5. **The triples test.** The qualifier "the case over skewness is thin" in the abstract and
   the conclusion.
6. **Part 3.** "Found nothing nonlinear" restated as what an untuned network of this size
   did; the settings of the training in one sentence.
7. **References.** Check the two entries with the same pages and the article number of
   Dupraz et al. (2025).

Two small runs, inside the three parts, that answer a sentence the paper leaves open.

8. The filter on the true cycle of the wage-rigidity model without a trend (point 4 above).
   A few seconds.
9. How often the roots are shrunk in the wild bootstrap, by design (point 5). This needs a
   pass over the series without the bootstrap, minutes.

Length. The reader's cuts, with our view of each.

| Cut | Pages | Our view |
|---|---|---|
| Appendix A to a footnote | about 1 | Yes |
| Footnote 2 (three recent filters) to two lines | 0.2 | Yes |
| The paragraph on the resampled version (the footnote stays) | 0.3 | Yes |
| Table 13 merged into Table 5 | 0.7 | Yes, if Table 5 stays readable |
| Section 4.3 and Table 11 to one paragraph | about 1 | Bruno's call: the last quarter is where the filters are used |
| The G7 paragraph | 0.2 | Bruno's call |
| Section 7.3 and Table 8 | about 1 | No: the plan of draft 14 kept it |
| The absolute penalty and its columns of Table 12 | 0.5 | No: the plan of draft 14 kept it |

The four "yes" rows give about two pages, so 43.

## Decisions that wait for Bruno

- *The authors' own code* for the two designs at the top of every range (plucking at 2
  percent inflation, the baseline wage floor). This is the point that all five readers put
  first. It needs downloads and Matlab or Dynare, and days.
- *The lower bound with consumption as the cycle.* A new design of ours, and it would change
  the counterexample.
- *New benchmarks for Part 3* (a tuned smoothing parameter, an unobserved-components model).
- *An outlying quarter in the model designs*, and *a stationary bounded design* for the
  unemployment rate. Both are new bootstrap runs.
- *US data to 2026.*
- *The journal.* Not JEDC as it stands; Macroeconomic Dynamics or SNDE.
- *Still open from before:* the published Aiyar and Voigts article, the title, and how the
  paper says "we" with one author (the reader noted it).

## What the fix pass did (draft 16, 20 December 2026)

Bruno said go on 20 December. 45 pages became 44, against a target of 43. 99 tests pass, one
of them new for this draft, and the style check is clean. Items 77 to 79 of the change log.

| Item of the plan | Done | Not done |
|---|---|---|
| 1. Headline | Median first, the nine designs with a stationary cycle, the hysteresis designs beside, "the top of both ranges is two designs" | |
| 2. Counts | Baseline counts beside the counts over all designs in the introduction, Sections 6.3 and 7 and the conclusion; the sentence of Section 3.2 restated | The ranking of the filters by trend (9 of fifteen) has no baseline count |
| 3. The second kind of design | False in principle, by an amount not measured; the outlying quarter is in the true cycle (-0.18); the two classifications set apart in Section 6.2 | The true skewness of that design is in the text, not in a column of the table |
| 4. Names | The two interiors, how the mean error is removed in each table, the median trend and the absolute fit, two titles for the sections on US output | Section 7 still says "interior" for its narrower one, with a sentence that says so |
| 5. The triples test | Qualifier in the abstract and the conclusion | |
| 6. Part 3 | "Found nothing nonlinear" restated; the settings of the training in one sentence | |
| 7. References | Both entries with pages 871 to 886 are right (RePEc); article number of Dupraz et al. added | |
| 8. Wage rigidity without a trend | Run and in the text: the filter keeps a skewed part (22 percent of the variance) of a cycle that is symmetric as a whole | |
| 9. Shrunk roots | Run and in the text: at most 0.6 percent of the series of a design | The version of the bootstrap on second differences was not run (not in the plan) |
| Length | The four cuts we said yes to | 44 pages and not 43; Section 4.3 and the G7 paragraph were left for Bruno and are in |

Found while doing the pass: Section 3.3 of draft 15 said that the mean error is removed
"over the design". In the interior tables it is removed series by series. Corrected.
