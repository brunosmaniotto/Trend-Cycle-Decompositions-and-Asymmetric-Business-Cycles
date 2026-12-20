# Cold reading of draft 12 (19 December 2026)

A fresh reader with no access to the repository read the PDF of draft 12 (45 pages, commit `8c3c07e`)
as a sceptical referee for a field journal. It could search the literature and nothing else. This
file holds its report in short form, what we checked of it, the slips corrected at once, and the plan
for the next pass. No fix pass beyond the slips is made until Bruno says go.

## Verdict of the reader

Reject at JEDC, JAE or JBES, where a desk reject "would be defensible". Major revision at best at
Macroeconomic Dynamics or SNDE. As it stands at the level of the B.E. Journal of Macroeconomics, the
Journal of Business Cycle Research or Empirical Economics. "The arithmetic is almost entirely clean;
the problems are contribution, the logic of the test, and the status of the seven models."

This is the second reader in a row with this verdict (the reader of draft 11 said the same of the
tier). Draft 12 removed that reader's text and table mismatches; it did not move the verdict.

## Fatal points

- **F1. Every new proposal is shown by the paper itself to fail or be dominated.** The absolute fit
  lowers RMSE by 2 to 7 percent at the five skewed calibrations and is not established at the last
  quarter. The fit difference is not the best of the three, and the mean minus the median does
  nearly the same without a second trend. The network does as well as a linear filter, and half its
  gain on skewed designs is a constant. Part 1 is an identity plus model moments (Aiyar and Voigts,
  Psaradakis and Sola, Donayre, Hodrick, Yamada); Part 2 recommends a statistic that an existing
  paper ranks first; Part 3 finds that the network adds nothing over least squares.
- **F2. The test does not test what Part 1 identifies, and its null is not a hypothesis on a
  process.** No filter "assumes symmetry"; they impose a zero mean, and the level error is a
  non-zero mean, which is not identified. Section 6.4 concedes that skewness of the filtered cycle
  is neither necessary nor sufficient for a level error. "The filtered cycle has a symmetric
  distribution" is not defined for a two-sided filter of an integrated series in a finite sample.
  The null is used unevenly: rejections in the wage-rigidity model are "correct" because the
  filtered cycle is skewed, while rejections with a symmetric cycle and one quarter at -8 percent,
  whose filtered cycle is asymmetric in the sample by construction, are charged to size. Table 5 is
  ordered by the skewness of the true cycle, not of the filtered one. There is no validity result.
- **F3. The magnitudes are attributed to published models that the paper has not shown it
  reproduces.** Appendix B has departures in every structural model, not three: the plucking model
  matches with a convention from the code that differs from the paper's equations; the
  wage-rigidity model is built at the working-paper calibration, does not match the journal's
  moments, and its demand-shock variant gives a mean gap of -0.6 where Aiyar and Voigts report
  -1.02; the wage-floor check is on the authors' grid and the designs use the exact wage; the
  lower-bound model needs a coefficient of 2 where 1.5 is printed; the collateral model is our
  OccBin, checked against a figure read by eye; the hysteresis model has a coefficient of 0.25 for
  0.5 and a shock size of ours; the statistical models have no check. No tolerance for "reproduced"
  is stated. "Reproduced without a departure" (p. 2) is not true of the eight designs it is said of.

## Referee-level points

| | Point |
| --- | --- |
| R1 | The level error rests on the reference path. At 3 and 4 percent inflation the model gap of the plucking model is nearly a constant, so "HP does worse than zero" there is close to degenerate. The lower-bound result ("skewed and not displaced") rests on counting price-adjustment costs as output. |
| R2 | Designs are not on a common scale (s.d. of the cycle from 1.55 to 9.26 on one trend). The baseline wage-floor design drives the extremes of several ranges. |
| R3 | The cycle of the hysteresis designs has a unit root; a detrending filter cannot recover it. These designs should be reported apart from the counts and medians. |
| R4 | Absent benchmarks: (i) an asymmetric unobserved-components filter; (ii) the existing sieve bootstrap on the HP cycle itself, and the asymptotic tests; (iii) HP with a tuned smoothing parameter or the optimal linear filter; (iv) one-sided HP and Christiano-Fitzgerald. Without (ii) the recommendation of Part 2 has no comparison behind it. |
| R5 | "Four designs satisfy the condition" of the bootstrap: in three of the four the trend is I(2), so no stationary finite autoregression exists for the change. Several of the "nine designs that the null does not cover" are inside the condition (Student-t innovations, persistence 0.97, straight-line trend), so the fat-tail rejections are a failure of size under the bootstrap's own null. The unemployment rate is treated as I(1) with no size evidence for that case. |
| R6 | The recommendation of the triples test rests on two rows of Table 14 (two values of kappa, 250 series, no model design) and on rows of Table 15 that the appendix says are not the user's test. France to 2026Q3 (skewness -4.83, p = 0.01) is not discussed. |
| R7 | The fit difference on US output appears to be driven by the start of the sample: the statistic is not trimmed while the simulations score with the ends trimmed. |
| R8 | Standard errors by design are never given, only maxima. Counts over designs that share draws carry Sections 4 to 7. The abstract and conclusion say "most models" where the body concedes that the count overstates. Table 7A mixes first-run and three-run columns. |
| R9 | The linear filter is a finite-sample estimate of the optimal linear signal-extraction filter and should be tied to that literature. The network is given the skewness of the HP cycle as an input. The weights are not said to be supplied. "Does more" (p. 28) oversells. |
| R10 | "The median cycle is more skewed than the true one" is false in 4 of 11 designs. The explanation of why least absolute deviations moves Hamilton's residual only in the wage-floor designs does not fit Tables 4 and 10. |
| R11 | The mean error of 0.54 at the last quarter of the linear statistical model is explained by shared trend draws, but that model has its own trend. |
| R12 | Discarded fits of the unobserved-components model are not counted. |
| R13 | At the last quarter the Beveridge-Nelson filter has 0.86 to 1.11 of HP's RMSE (Appendix D); Sections 4.1 and 4.3 mention only the interior. |
| R14 | US series end in 2024Q4 and the G7 table in 2026Q3. One-sided p-values for output are brought in through a hypothetical user. |
| R15 | Missing: de Jong and Sakarya (2016), Sakarya and de Jong (2020), Morley, Nelson and Zivot (2003), Beveridge and Nelson (1981), Eo and Morley (2022), Perron and Wada, quantile trend filtering, Christiano and Fitzgerald (2003), one-sided HP, Canova (1998), Chen, Chou and Kuan (2000), Belaire-Franch and Peiro (2003), Harding and Pagan (2002). |

Polish, 18 points: no stated threshold for "skewed" and "symmetric" (the sets change between pages);
"the five papers with a skewed cycle" and "the calibration of the seven papers" never listed; four
names for the trend with an absolute fit; "interior" is 12 quarters in Sections 4 and 5 and 40 in
Section 7; two row orders across tables; how the skewness of a design is computed; three values for
one skewness (-1.16, -1.22, -1.20) without a cross-reference; the same numbers in the abstract,
introduction, section and conclusion; Tables 2 and 7 cannot be read without the text; twenty tables.

The reader recomputed the counts, ranges, means and medians of Tables 1 to 20 and found them
consistent, apart from the fifteen items below.

## Our checks

| Claim of the reader | Check | Result |
| --- | --- | --- |
| Median cycle more skewed than the true one in 7 of 11, not all | `results/repairs`, `qHP50` against `skew_true` | Confirmed: 7 of 11. Not in af_av, sgu_g99, sgu_g98, kn_pluck. **Slip 1.** |
| Fit difference below triples in 8 with 2 ties at two decimals, not 10 | `full_summary.csv`, 304 quarters | Confirmed: 10 unrounded (0.296/0.304 and 0.236/0.244 print as ties). **Slip 2.** |
| "Reproduced without a departure" is not true of the four models | Appendix B of the draft | Confirmed. Wording of draft 12, ours. **Slip 3.** |
| "Gain beyond sampling error is that of the plucking, wage-floor and hysteresis designs" | `learned.csv`, first run, `vs_hp_se` | Wrong both ways. Below HP by more than two s.e. in 10 designs: plucking (3), wage floor (3), strong hysteresis, the two collateral designs, the linear statistical model. The other two hysteresis designs are not. Above by more than two in 3 (lower bound with and without the bound, statistical plucking). **Slip 4.** |
| The note on 0.54 gives a wrong reason | The statistical models draw their own trend (`qhp/kn.py`) | Confirmed that the reason was wrong. On 4,000 series with other seeds the mean error at the last quarter is -0.03 with a standard error of 0.05, so sampling error is the right reading. **Slip 5**, and a test on 1,500 series. |
| "Trained 3 times" against "trained once" | Appendix B | A wording clash, not a fact. **Slip 6.** |
| Section 6.3 uses the kappa = 1 rows of Table 15, which the appendix says are for the symmetric case | Appendix E | Confirmed. **Slip 7.** |
| Table 3 note: "on its own seeds" and "the first 500 of the series behind Table 2" | `qhp/modeltrend.py`: kind `i2` is the trend of the model runs, same seeds | The second is right; the first read as the opposite. **Slip 8.** The differences from Tables 2 and 10 are those of 500 against 1,000 series. |
| The fit difference of US output comes from the start of the sample | `qhp/us.py`, median-trend cycle by quarter | Confirmed. To 2019Q4 the first 12 quarters carry 34 percent of the sum and the first 40 carry 65 percent; to 2024Q4, 29 and 55 percent. On the interior alone the statistic is -0.067 and -0.087 against -0.101 and -0.108. Not corrected; plan item 5. |
| Skewness of lower-bound output -0.50 and 0.40 against -0.45 and 0.38 | Appendix B says "over a long simulation"; Table 2 is over the samples | Not an error. Section 6.4 quotes the long-simulation value with its source. |
| "14 of 102 rates above two standard errors" cannot be checked from Table 14 | The table prints rates, not standard errors | True. Plan item 6. |
| Fat tails, high persistence and a straight-line trend are inside the bootstrap's condition | Definition in Section 6.2 | True of the definition as written. Plan item 1. |
| Not checked | The reader's reading of de Jong and Sakarya and the other missing papers; whether sign changes of residuals are older than the paper suggests (the reader marks this as memory). |

## Slips corrected at once (commit after `8c3c07e`)

1. Section 5: the median cycle is more skewed than the true one "in 7 of the eleven skewed designs"
   (key `q50skew`).
2. Section 6.3: the fit difference is below the triples test in 8 designs and ties it in 2, at the
   two decimals of Table 5 (`fullsetcount` now compares at two decimals).
3. Introduction, Section 3.2, Section 7.2: the four models are "built at the parameters their papers
   print". Section 3.2 adds that they are not exact either and says in what (convention from the
   code, working-paper calibration, exact wage against a grid).
4. Section 7.2: the designs in which the network differs from HP by more than two standard errors
   (key `trbeyond`: 10 below, 3 above).
5. Table 11 note: the wrong reason is gone; "Series of this model drawn with other seeds do not show
   it", with a test.
6. Appendix B: "The three runs were made on another machine ... and are not repeated by the build."
7. Appendix E: the rows with kappa = 1 compare the two bootstraps within the faster method and are
   not the power of the user's test.
8. Table 3 note: "with the draws of Table 2".

94 tests after the slips (93 before): `test_draft12_slips_found_by_the_cold_reader` is new.

## What the reader asks that the scope excludes

Cutting Section 7 to a benchmark or out, dropping the fit difference to a remark, an asymmetric
unobserved-components filter, a tuned HP, one-sided HP and Christiano-Fitzgerald as further filters.
The paper keeps its three parts (decision of 14 December).

## Plan for the next pass (text only, except where marked)

1. **One null, used the same way everywhere (F2, R5).** Sort the thirteen symmetric designs by the
   bootstrap's condition as it is written: inside it and over-rejecting (fat tails) is a failure of
   size and is called that; outside it (GARCH, a break in volatility, a broken trend, one outlying
   quarter) is a rejection of the condition and not of symmetry, and the outlying quarter is said to
   make the filtered cycle asymmetric in the sample. Say that the condition holds only approximately
   under the trend of the text. Drop "the symmetry that the filter assumes" for "the filter centres
   the cycle at zero"; keep the bridge to Part 1 at what Section 6.4 can carry.
2. **The models as our versions (F3).** Abstract and introduction say "our versions of seven models
   from published papers". Section 3.2 gets one sentence per model on how far it reproduces its
   paper, with the -0.6 against -1.02 and the wage-floor grid in the text and not only in the
   appendix. No code of the authors is run and nothing is sent to them.
3. **Counts and designs (R1, R3, R8).** Hysteresis designs reported apart in the counts of Sections
   4 and 5 (keys, no run). The plucking gap at 3 and 4 percent said to be near a constant. Abstract
   and conclusion on the trained filter say what is beyond two standard errors.
4. **Two mechanisms (R10, R13).** Reword why least absolute deviations moves Hamilton's residual, or
   cut the explanation. Say in Section 4.3 that the Beveridge-Nelson filter is near HP at the last
   quarter.
5. **US output (R7, R14).** One sentence with the share of the fit difference that the first twelve
   quarters carry (a key from the data, no table), and what it means for the reading of Table 6.
6. **The triples recommendation (R6).** Rest it on Table 14 and say how thin that is; France in one
   clause; standard errors where the text counts rates above the nominal level.
7. **Literature (R9, R15).** De Jong and Sakarya (2016) and Sakarya and de Jong (2020) for the
   dependence of the HP cycle; the optimal linear filter for Section 7; the others where a sentence
   already speaks of their subject. Each read before it is cited.
8. **Polish.** A threshold for "skewed" stated once; the five and the seven calibrations marked in
   Table 1; one name for the trend with an absolute fit; one row order; "interior" defined per
   section.

**One question for Bruno beyond the text.** R4 (ii): run the existing procedure, a sieve bootstrap
on the HP cycle itself (Psaradakis and Sola 2003), beside ours in the size and power designs. It is
inside Part 2, it is the comparison that the reader says the recommendation lacks, and it is a run
of some hours with one more column in Tables 5 and 14. It is the only item that could change what
Part 2 can claim.

## What the fix pass did (draft 13, 19 December 2026)

Bruno's answer to the question above was "Yes, let's run it", so the pass is the eight items and the
comparison run. Items 61 to 63 of the change log have the detail.

**The comparison (R4 ii).** Done, on every design and series of our own run. It does not favour our
bootstrap for the test that the paper recommends. For the triples test the bootstrap of Psaradakis
and Vavra on the Hodrick-Prescott cycle has the same size and the same power as ours, within
sampling error, unless one quarter stands out. For the skewness test it has more power and loses
size when the variance changes. The paper now says this in the abstract, the introduction, Section
6.3 and the conclusion, and the conclusion says that what Part 2 adds to the existing tests is
small. This is the reader's F1 confirmed for Part 2, in the paper's own words.

**A wrong explanation found on the way.** The appendix explained the failure of resampling with fat
tails by an experiment on independent draws that used the faster method. With a bootstrap for every
sample the result reverses. The paragraph is rewritten, and both versions of our bootstrap were run
with a bootstrap for every series on six designs to check that the rest of what the appendix says
about them holds. It does.

**Done as planned.** Items 1 to 7 of the plan. From item 8: the threshold and the sets of designs
named once, "interior" per section, the five and seven calibrations listed.

**Not done.**
- R2 (what the filters assume beyond a centre): one sentence in Section 6, no more.
- R4 (i), (iii), (iv): further filters, a tuned smoothing parameter and other tests are outside the
  three parts.
- R12: the unobserved-components fits that are discarded are still not counted in the text.
- Item 8 in part: one name for the trend with an absolute fit and one row order across tables.
- The published Aiyar and Voigts article and Hodrick's full text are still not read.
- "We" with one author, and how the paper states Claude's part: deferred by Bruno.
- Length: the draft is 49 pages, three more than draft 12, with the conclusion on page 30.
