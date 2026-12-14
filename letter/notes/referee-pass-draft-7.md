# Hostile pass on draft 7 (14 December 2026)

One cold reader, briefed as a hostile referee for a journal at the level of JEDC, who saw the PDF of
commit `f2dc87d` (53 pages) and was allowed read-only checks of the result files. It did not see the
notes, the change log or the handoff file. Working notes, not a public statement of results.

The last column says what we checked ourselves. **confirmed** means we recomputed it or found the
sentence; **partly** means the fact holds and the reading is stronger than the fact; **not checked** is
what it says. Four points were errors of the fix pass on draft 7 itself and were corrected at once
(marked **fixed**). Everything else waits for the next plan (`fix-plan-draft-8.md`) and for Bruno.

## Judgement of the referee

- Desk rejection at a journal like JEDC: about 75 percent as the draft stands, about 50 percent once the
  open-point boxes are gone and the paper is cut to 30 pages.
- Conditional on review: reject 55, major revision 40, minor revision 5.
- Three reasons: (1) statements 1 to 4 are identities or already published, and the paper says so;
  (2) the one new object, the gap, has less power than a statistic of 1980 in every cell of the paper's
  best table, and most of the evidence on it comes from a shortcut the paper shows to fail; (3) the
  manuscript is visibly unfinished (six open-point boxes, a run in progress, replications unconfirmed,
  the closest predecessor read only as a working paper).
- Tier as it stands, in the referee's view: B.E. Journal of Macroeconomics, Empirical Economics, Studies
  in Nonlinear Dynamics and Econometrics, Journal of Business Cycle Research. Macroeconomic Dynamics
  after a hard cut.

## Fatal

| # | Point | Our check |
| --- | --- | --- |
| F1 | Statements 1 to 4 are identities or known. Statement 1 is the first-order condition of Section 2; statement 4 follows from it, and the tuning of the other penalties to the HP cycle's standard deviation makes "within 1 percent" partly by construction; statement 2 is Psaradakis-Sola and Donayre; statement 3 is the identity at the end point plus Orphanides-van Norden. Aiyar-Voigts have the level point, the real-time point and the policy consequence. What is new is "a count of models". | **partly**. The facts are right and the paper concedes them. The same point was F6 on draft 6. What is new and not an identity: how much of the error the level is, model by model; the shape; Hamilton's score; the bootstrap; the negative results on repairs. |
| F2 | The absolute-fit cycle has median zero, so the gap is the mean-minus-median statistic of that cycle over the s.d. of the HP cycle. It has less power than the triples test in all 16 cells of the full-bootstrap table (0.09 on average, 0.18 at most). The mean-minus-median statistic of the plain HP cycle has about the same power as the gap (0.34 / 0.60 / 0.20 against 0.33 / 0.63 / 0.22 at 304 quarters). Page 26 still said "a few points less power ... the experiments do not resolve". | **confirmed**, with one correction: over the 16 cells the gap is above the mean-minus-median statistic in 14 (0.36 against 0.32 on average), so it is a little better than its classical relative and below the triples test (0.45) and skewness (0.48). The sentence on page 26 is **fixed**. |
| F3 | Tables 11, 13, 14, 15 and 17 and every average of Section 8 use the fast method, which the paper shows to fail. With it the skewness test in the plucking model rejects in 0.48, 0.22 and 0.70 of series at 120, 200 and 304 quarters of the same samples (not monotone); the full bootstrap gives 0.50, 0.72 and 0.87. Table 17 (testing before repairing) uses the pooled critical value, so no user can run the procedure it scores: its rejections are 85 and 40 percent where the feasible one-sided test gives 0.74 and 0.33. Size under the feasible test is shown for four designs, all linear with symmetric shocks, where the null is true by construction; the designs that would test size (nonlinear models with a symmetric cycle, straight and broken lines) exist only under the fast method, and "Hysteresis, no bound" shows 0.09 and 0.10 at 120 quarters without comment. | **confirmed** (the three rates and the code of `qhp/pretest.py`). This is the most useful finding of the pass. |
| F4 | The diagnostic does not test the problem the paper is about (the level). A rejection occurs in 20 to 34 percent of series when the true cycle has a skewness of 0.01, occurs in the lower-bound model where the mean is positive, and has power 0.04 behind a Markov-switching trend. The claim that no statistic says how far the level is displaced rests on a Pearson correlation of 0.21 with the raw mean over 49 designs whose scales differ by a factor of six, while the gap is scale-free. For the 17 published designs: 0.39 with the raw mean, 0.67 with the mean over the s.d., 0.78 in ranks. | **confirmed** (0.39, 0.67, 0.78 recomputed). One thing the referee did not compute: in the same 17 designs the true skewness and the mean over the s.d. have a correlation of 0.69, so part of the 0.67 is the shape. Section 8.3 has to be redone with standardised means, ranks and a partial correlation. |
| F5 | Not in a submittable state: six open-point boxes, "Draft 6" in the footnote, 53 pages, 32 tables, an abstract that says each model was "rebuilt and checked against its own paper" while Appendix B says no point was confirmed with the authors. | **confirmed**. The footnote is **fixed** (draft 7). The boxes are open points by design at this stage. |

## Referee level

| # | Point | Our check |
| --- | --- | --- |
| R1 | Replications. Three of six checked models match only at a parameter that differs from the printed one; the note on Dupraz et al. says their code differs from their equations; "no equilibrium on a grid much wider than theirs" has no number. Abbritti-Fahr is at the working-paper calibration and misses the journal moments. "Wage rigidity, demand shocks" is our own design and gives the headline gain of the median trend. The Schmitt-Grohé-Uribe designs use the exact wage, not the grid on which the check matches. "Hysteresis, strong" is never defined. Kim-Nelson has no check. Wants one table of the 17 designs that marks published calibrations and variants, and wants us to write to the authors. | **partly**. The facts are as in Appendix B. Writing to the authors about discrepancies is ruled out by Bruno. The table of 17 designs with variants marked is right and missing. |
| R2 | Bootstrap. No theory for a sieve on the difference followed by HP and a data-chosen parameter. With a straight-line trend the difference is over-differenced; fast-method false alarms of the gap are 0.078 on a straight line and 0.066 on a broken line, not in Table 11. Drift, initial values and the p-value formula are not stated. The failure of resampling with fat tails is the known failure of the n-out-of-n bootstrap without enough moments (Athreya 1987; Knight 1989), and sign changes are a randomisation test. | **not checked** (the two rates and the two references). |
| R3 | "The ten statistics we computed"; three are reported. Skewness of the first difference needs no filter. Report all ten under the full bootstrap. | **confirmed** that ten are computed and stored by the fast run. |
| R4 | Fairness. The main tables use the trend HP was derived for, and the reversal on a straight line is in an appendix. Hamilton is scored by RMSE against an object he does not estimate. The introduction quotes the two largest level shares (63, 57) of 17, and the median is 36. The lower-bound model has a positive mean (0.19), which contradicts "the cycle has a negative mean" on page 2. The three hysteresis cycles are I(1). No standard symmetric medium-scale model. | **confirmed** for the sentence on page 2 and the positive mean. The rest **not checked**. |
| R5 | "RMSE" is the mean over series of the RMSE of each series, not the pooled root mean squared error (3.60 against 3.75 in the plucking design); level share is pooled; ratios are ratios of means; none of this is stated. Skewness columns have no standard errors (s.d. across series 1.06 in the plucking design). | **not checked**. |
| R6 | The median trend as "a cheap partial repair of the shape": no gain at the last quarter, overshoots the skewness (-2.01 against -1.16 true and -1.54 HP), revised a little more in real time, changes nothing on US data. | **not checked**; the numbers quoted are the paper's own. |
| R7 | Empirical section. GDP gives nothing robust. The unemployment finding is De Long-Summers and Sichel. About 100 p-values without adjustment. Unemployment is bounded and filtered in levels. Sections 10.1 and 10.2 are not about asymmetry. The conclusion's "all three reject" for unemployment holds only to 2019Q4 (skewness p = 0.227 to 2024Q4). | The last point **confirmed** and **fixed**. |
| R8 | Cut the learned filter (Section 11, Appendix C) and the classifier (8.4). Keep Table 5. | A choice for Bruno. He has kept the appendix "for now". |
| R9 | Missing: De Long-Summers (1988), Morley-Piger (2012), Sinclair (2010), Kim-Morley-Piger (2005), Cogley-Nason (1995), Harvey-Jaeger (1993), de Jong-Sakarya (2016), Ramsey-Rothman (1996), Clements-Krolzig (2003), Jensen et al. (2020), Benigno-Ricci (2011), Zheng-Gastwirth (2010), Bastianin-Manera (a bootstrap symmetry test on L-moments for G7 cycles, read by the referee as an abstract only). | **not checked**. Some of these are in the literature notes of the kit. |
| R10 | "In the manner of Hamilton (2018)": his paper has propositions and no Monte Carlo over structural models. | A wording point. |

## Polish

P1 forward references in Tables 9 and 10. P2 labels never explained ("Plucking, inflation 2/3/4", "no
bound", "Collateral, linear", "Hysteresis, strong"). P3 two naming schemes for the bootstraps, "fast
method" used before it is named. P4 the header "Skewness" means two things in Tables 11 and 15. P5 Table
11 shows 28 of 49 designs without saying so. P6 "the exception to the first statement" on page 12. P7
about 40 numbers in the text with no table. P8 implementation details not given (Huber threshold,
elastic-net mix, mode estimator, UC starting values, aggregation of the monthly model). P9 "we" with one
author. P10 the two page ranges 871-886 in the bibliography; the attribution of 13.5 and 11.7 for
Schmitt-Grohé-Uribe (the referee recalls otherwise, unverified; we read 13.5 in the article and 11.7 in
the book, and keep it). P11 `results/models/summary.csv` holds 29 designs and the paper uses 17; say
that none was dropped on results. P12 the note of Table 21.

## Mismatches between text and tables

The referee checked about 250 numbers by eye and a dozen against the result files. Almost all agree.

| # | Mismatch | Status |
| --- | --- | --- |
| 1 | Page 14: HP skewness in the plucking model is -1.63 in the text (1,000 series, Table 31) and -1.54 in Table 8 (500). | open |
| 2 | Note of Table 12: "the first of the series of Table 11", which has 300 series for the published designs. | **fixed** |
| 3 | Page 22: "the three lengths that the two tables share", where Table 11 shows two; the 0.22 is in no table. | open |
| 4 | Page 26 "a few points" against 16 of 16 cells. | **fixed** |
| 5 | A quantile of 0.8 everywhere: "0.67 to 1.68" on page 27 and "0.67 to 1.66" on page 30 (different samples). | open |
| 6 | Table 17 (85 and 40 percent) against Table 12, panel B (0.74 and 0.33): the same test with two methods. | open (F3) |
| 7 | Page 2 and the abstract: a lower bound implies a negative mean; Table 7 has +0.19. | open |
| 8 | Conclusion: "all three reject" for unemployment. | **fixed** |
| 9 | Page 20: "the highest rates ... 0.08, 0.07 and 0.07" are not in Table 11, whose 120-quarter columns show 0.09 and 0.10 for a symmetric design. | open |
| 10 | True skewness differs across Tables 7, 8 and 11 for the same design (sampling), not flagged. | open |
| 11 | "Draft 6" in the footnote. | **fixed** |

One more, ours: the title on the PDF is "Business Cycle Filters and Asymmetric Cycles". Bruno's brief
gives "Business cycle filters and asymmetry". Which one stands is his call.

## What the referee would do first

1. Finish the full bootstrap for every design used for size or power, including the nonlinear symmetric
   designs and the straight and broken lines. Rebuild Tables 11, 13, 14 and 17 on it. Delete the fast
   method.
2. Decide what the paper is and cut to 30 pages. One section for the identities and the accounting by
   model; the bootstrap and the diagnostic as the core; repairs short; drop Section 11, Appendix C, 8.4,
   10.1 and 10.2.
3. Settle the statistic. Say that the gap is the mean-minus-median of the absolute-fit cycle. Put the
   mean-minus-median of the HP cycle, the skewness of growth and the other statistics in the
   full-bootstrap table. Lead with the one that wins, most likely the triples statistic.
4. Redo the claim on the level with standardised means and ranks. Rewrite statement 5 and the last
   sentence of the abstract. Reconcile the sign for the lower bound. Say what a rejection licenses.
5. Close the replication points, define the 17 designs in one table with the variants marked, remove the
   boxes, define RMSE, add standard errors to the skewness and mean-error columns.
