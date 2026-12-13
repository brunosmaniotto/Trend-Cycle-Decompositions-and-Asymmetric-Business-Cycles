# Hostile pass on draft 6 (13 December 2026)

Three readers, run in parallel. Working notes, not a public statement of results.

1. A cold referee who saw only `paper/paper.pdf` (draft 6, 46 pages), briefed as a hostile JEDC referee.
2. A web check of the JEDC guide for authors and of prior art for the diagnostic.
3. Numerical attacks on the diagnostic from the tracked result files and three new runs.

Status after wave 1 is in the last column of each table: **fixed**, **partly**, **open** (needs a
decision or a long run), **no** (not accepted, with the reason).

## 1. Referee report: recommendation "reject in current form"

Reasons given: the diagnostic does not test the null the paper says it tests and is not shown to be
new; the size and power evidence is too thin for the claims; findings 1 to 4 are identities or
restatements of Aiyar-Voigts, Psaradakis-Sola and Donayre, and the "seven published models" are in part
not the published models.

### Fatal

| # | Point | Status |
| --- | --- | --- |
| F1 | The bootstrap null is "the change of the series is a linear autoregression with symmetric innovations", a joint null. The paper sold it as a test of "the problem" (the level). Wage rigidity with the paper's shocks (true skewness 0.01) rejects in 0.20 to 0.34 and is taken out of the size average. Lower bound: skewness -0.45 and mean +0.19, so a "deep slumps" rejection points to the wrong side. Section 8.3 sentence "the zero mean of the HP cycle is not the centre of the true cycle" is contradicted. No design with a symmetric cycle and skewed permanent shocks, one outlier quarter, or a broken trend. | **partly**. Null stated exactly in 8.1. The wage-rigidity rejections are called false alarms against the true cycle. The 8.3 sentence is replaced and cites the lower-bound case. New run `qhp/permanent.py`: skewed permanent shocks (no false alarms), one outlier quarter, and the broken-line numbers are quoted. Still open: "A user can test for the problem" in the abstract and in statement 5. |
| F2 | G is close to Pearson's mean-minus-median skewness (Cabilio-Masaro 1996) and is the weakest of the three statistics in Table 9: means over the eleven skewed published designs 0.51 / 0.55 / 0.59 (gap, triples, skewness) at 304 quarters and 0.27 / 0.34 / 0.33 at 120. On US GDP it is the one that does not reject. "The trend it uses is the repair" is not a statistical reason. | **partly**. The relation is stated with numbers (correlation 0.78 in the median design, range 0.45 to 0.82; the gap rejects in 0.48 against 0.43 for the mean-minus-median statistic). Hausman framing added. The text no longer ranks the three and tells a user who wants power to read triples first. Open: whether the gap stays the lead statistic (Bruno). |
| F3 | Critical values from 300 to 500 warp-speed draws, no standard errors. The same design gives 0.71 / 0.68 / 0.51 in Table 9 and 0.59 / 0.68 / 0.61 in Table 10. Full-bootstrap check only for skewness with resampling. Size at 120 quarters not discussed. "18 to 95 percent" in the abstract is at 304 quarters and its top values are a variant (wage floor 0.96) and a design that is ours (demand shocks); at baseline calibrations 0.71, 0.18, 0.32, 0.23, 0.40. One-sided p-value has no experiment. | **partly**. Standard errors computed (resampling series and bootstrap series): up to 0.02 in symmetric designs, 0.04 in the median skewed design, up to 0.10. Reported in 8.2; Table 10 note reconciles the two tables. Open: rerun with 2,000 series and a full bootstrap at 120, 200, 240, 304 quarters (a few hours); abstract range at baseline calibrations. |
| F4 | G7 to 2019Q4: the gap rejects nowhere, the one rejection (UK triples) has the other sign, the US result is gone from 1961. One-sided p-values chosen after seeing the sign. 84 p-values without adjustment. "14 to 85 percent at 200 quarters" in no table. No series where the literature finds asymmetry. | **open**. First look on data already on disk (1960Q1 on, not in the paper): US unemployment to 2019Q4 has two-sided p-values of 0.52 (gap), 0.06 (triples), 0.12 (skewness); industrial production 0.20, 0.31, 0.14; payrolls 0.88, 0.64, 0.69. With 2020 in the sample all three series reject with the gap. Longer samples (unemployment from 1948, industrial production from 1919) need a download. |
| F5 | Three models match only at parameters that differ from the printed ones. Schmitt-Grohé-Uribe: the check is on the grid wage (11.3 against 11.7), the designs use the exact wage (13.1). Dupraz et al. 5.82 under a convention read from code. Garga-Singh lower-bound experiment not reproduced, only linear impulse responses checked. Kim-Nelson not checked. The demand-shock design misses the Aiyar-Voigts mean gap and supplies the headline "up to 15 percent" and 0.94 power. | **open** (Bruno decided no letters to authors; the wording "published models that we rebuild and check" and which designs feed headline numbers are his call). |
| F6 | Finding 1 is the identity that the cycle sums to zero; finding 4 follows from Section 2; "Shift" = 1.00 in panel B is by construction; finding 2 is Psaradakis-Sola and Donayre; finding 3 is Orphanides-van Norden plus the identity. Compress Sections 4 to 7 to about four pages and lead with the diagnostic. | **open** (structure). |

### Referee-level

| # | Point | Status |
| --- | --- | --- |
| 1 | Scoring target: deviation from the path without shocks mixes risky-steady-state effects with asymmetry; the plucking gap at 3 and 4 percent inflation is nearly a constant. Make the model gap the main target where one exists. | open |
| 2 | "The constant is 63 percent" mislabels the level share: mean squared over MSE gives 60.5, 55.4 and 2.6; symmetric designs have 9 to 10 by sampling alone. | **fixed** (level share defined as the per-series quantity in the introduction and Section 4; the 10 percent baseline of a symmetric persistent cycle is stated) |
| 3 | Hamilton: scoring his residual by RMSE against the cycle is a definition; his RMSE exceeds the s.d. of the true cycle in most designs; last-quarter ratios on other trends are in no table. Split his error and add correlation. | open |
| 4 | Clark's model nests the calibrated process at kappa = 0 and has 1.92 against 1.81 for HP: "either maximum likelihood is failing or the code is wrong". Add the smoother at true parameters and a zero estimate. "Optimal linear smoother" is false for a persistent cycle. | **partly**. Checked on 60 series (not tracked): smoother at the true parameters 1.56, HP 1.80, estimated UC 1.98, zero 2.28; UC is worse than HP in 48 percent of series and the excess comes from samples where the likelihood piles up. Not a bug. Wording on the optimal smoother fixed. Open: put the two benchmarks in Table 3 from a tracked run. |
| 5 | The repair is not evaluated as test-then-repair; since it costs about 1 percent the test has no role in the decision; at the last quarter it is at or above 1.00 in 7 of 11 skewed designs; it overshoots the shape. Say "interior only". | open |
| 6 | "Our reading, which we have not tested" twice. Keeping the absolute residual at its date treats volatility clustering that an asymmetric cycle generates as a nuisance. No sensitivity to the autoregressive order. Cite Gonçalves-Kilian (2004) and Davidson-Flachaire (2008). | open |
| 7 | Calibration values and the list of the 32 + 17 designs are never given. Counts such as "14 of the 17" treat variants of seven models as independent. | open |
| 8 | G depends on a data-chosen smoothing parameter; show it with both trends at 1600. | open |
| 9 | The correlations of Section 8.3 are for HP skewness, not the gap. | open |
| 10 | Section 8.4: the benchmark is the resampled skewness test; "the ten statistics" are undefined; 0.68 is in no table. | open |
| 11 | Section 9.3: best quantile chosen in sample; the bootstrap-disciplined rule has no table. | open |
| 12 | Sections 10.1 and 10.2 are unrelated to the diagnostic. | open (cut candidate) |
| 13 | Literature: McKay-Reis (2008), DeLong-Summers (1986), Koenker-Ng-Portnoy (1994), Eilers on asymmetric Whittaker smoothing; Psaradakis-Vávra has a journal version. | **partly** (Psaradakis-Vávra now cited as published, 2019; the others open) |

### Number and consistency checks

| # | Point | Status |
| --- | --- | --- |
| 1 | Table 9 against Table 10, same design, other numbers | **fixed** (other draws; note added; standard errors reported) |
| 2 | HP skewness of plucking at 2 percent: -1.54 (Table 6) against -1.63 (Table 25) | **fixed** (1,000 against the first 500 series; said in Appendix E) |
| 3 | Level share against the squared constant | **fixed** (see referee-level 2) |
| 4 | "14 to 85 percent at 200 quarters" in no table | open |
| 6 | Appendix E "largest difference is 0" against 3.56 / 3.60 | **fixed** |
| 8 | Table 7 "again close to the mean with the sign changed" does not hold in three designs | **fixed** (restricted to designs with a displaced cycle) |
| 14 | Garga-Singh and Abbritti-Fahr both carry pages 871-886 | not changed. The two entries (Journal of Monetary Economics 60, 2013, and 117, 2021) look like a coincidence of page numbers and not an error; not compared again with a listing in this pass |
| polish | "not revised" against "revised only through its coefficients"; cycle superscripts read as powers | **fixed** |

Tables the referee checked against the text and found consistent: 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13
to 17, 18 to 21, 23, 25, 26.

### What the referee would cut (46 to about 25 pages plus an online appendix)

Appendix C and Section 11 to one sentence (6.5 pages). Sections 10.1 and 10.2 online (3 pages).
Section 8.4 to a paragraph. Section 9.3 to half a page, Tables 23 and 24 online. Sections 4 to 7:
merge Tables 5 and 6, drop panel B of Tables 7 and 8, Table 4 and Appendix E online (5 pages). Keep
and expand Appendix B. Add two pages: a size and power table by sample length with a full bootstrap,
and the comparison with the mean-minus-median statistic.

## 2. JEDC guide for authors and prior art

Read on 13 December 2026. The guide:
https://www.sciencedirect.com/journal/journal-of-economic-dynamics-and-control/publish/guide-for-authors

- Abstract at most 250 words (draft 6 had about 260; now 248). One to seven keywords (added). JEL codes are
  not mentioned in the guide (added anyway).
- No page limit stated. Highlights encouraged, three to five bullets of at most 85 characters.
- Any consistent reference style at submission. Where a preprint has since been published, the
  published version is to be cited.
- Use of generative AI in preparing the manuscript must be declared in a section before the
  references ("Declaration of generative AI and AI-assisted technologies in the manuscript preparation
  process"). An AI cannot be an author.
- Code and data: a repository link at submission, or a statement of why not.
- Submission fee USD 125. Preprints are allowed.
- Recent JEDC papers on the subject: Kamber, Morley and Wong (2025, vol. 173, 105066), Grant and Chan
  (2017, vol. 75, 114-121); older: Cogley and Nason (1995), Pedersen (2001). Nothing recent on Hamilton's
  filter, the boosted filter or plucking.

Aiyar and Voigts. Working paper: IMF WP 19/183, August 2019. A draft of 14 February 2022 is on the
file server of the 2022 EEA congress and has no series number. Published: "The Negative Mean Output Gap
and the Symmetry Bias of Statistical Filters", IMF Economic Review 73(4), 1365-1397, 2025 (online
October 2024), doi 10.1057/s41308-024-00257-8. The bibliography entry was already right. The account in
the paper follows the working-paper versions, as its footnote says.

The diagnostic.
- Cabilio and Masaro (1996), Canadian Journal of Statistics 24(3), 349-361: sqrt(n)(mean - median)/s.d.
  Related: Miao, Gel and Gastwirth (2006); Mira (1999), Journal of Applied Statistics 26(8), 959-972.
- Psaradakis and Vávra, "Bootstrap-assisted tests of symmetry for dependent data", Journal of Statistical
  Computation and Simulation 89(7), 1203-1226, 2019 (the working papers are Birkbeck 1806 and National
  Bank of Slovakia 5/2018). It compares 19 tests with a symmetrised sieve bootstrap, the three
  mean-minus-median tests among them. They have the right size and middling power, and the triples test
  is the best. Their "Using triples..." paper (JBES 40(4), 2022) uses subsampling.
- Yamada (2023), Empirical Economics 64(4), 1631-1645: its equation (10) is the trend with an absolute
  fit, and Theorem 3.1 gives the median-zero property. No test, no comparison with the HP cycle.
- No paper was found that uses the distance between an absolute-fit and a squared-fit trend as a test
  of asymmetry. That is from web searches, not from a full-text search.
- Not yet cited and worth a look: Schüler (2024, Review of Economic Dynamics 54, 101237), Franke,
  Kukacka and Sacht (2025, Macroeconomic Dynamics 29), Kohlscheen, Moessner and Rees (2024, Kyklos
  77(2), 351-370), DeLong and Summers (1986), Koenker, Ng and Portnoy (1994).

## 3. Numerical attacks

| Attack | Result |
| --- | --- |
| Is the gap the Cabilio-Masaro statistic of the HP cycle? (tracked `raw_*.csv.gz`, which already hold `medgap_hp`) | Correlation across series 0.78 in the median design, 0.45 to 0.82. Related, not the same. The gap has slightly more power (0.48 against 0.43 over the skewed designs). In the paper. |
| Is the gap the best of the three? | No. Group means with the second bootstrap: 0.48 / 0.51 / 0.45 on skewed simulated designs (gap, triples, skewness), 0.51 / 0.55 / 0.59 on skewed published ones, 0.27 / 0.34 / 0.33 at 120 quarters. Differences are of the size of the standard errors. |
| Symmetric cycle, asymmetric trend (Hamilton 1989 switching growth; rare permanent losses) | No false alarms: 0.04 to 0.07 for the three statistics. New Table "Rejection rates when the trend is asymmetric or one quarter is an outlier". |
| Fully asymmetric cycle behind the same trends | Switching growth hides it: 0.04 (gap), 0.03, 0.01. Rare losses: 0.20, 0.27, 0.34. In the paper. |
| One quarter 8 percent lower, symmetric cycle | Skewness with resampled residuals rejects in 0.61; with residuals at their dates 0.10; triples 0.08; gap 0.02. In the paper. |
| Diagnostic on US unemployment, industrial production, payrolls (1960Q1 on, file of the dissertation pipeline) | See F4. Not in the paper. |
| Estimated UC against the smoother at the true parameters | See referee-level 4. Not in the paper. |
