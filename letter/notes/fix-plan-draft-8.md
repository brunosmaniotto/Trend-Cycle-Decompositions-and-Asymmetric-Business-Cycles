# Plan for draft 8 (14 December 2026, second version)

Sources: the hostile pass on draft 7 (`referee-pass-draft-7.md`) and Bruno's outline of the paper, given
in conversation the same day. The first version of this plan made the bootstrap test the contribution of
the last third. Bruno ruled that out: "This shouldn't become a paper about diagnosing asymmetry." Nothing
below is started. It waits for his go.

## What the paper is (Bruno)

The subject is business cycle asymmetry seen through filters. Parts of it come from other papers, and
that is fine: a paper can assemble results that exist and add to them, and it says who has which piece.
The paper goes in four steps.

1. **Filters and asymmetry.** The standard filters assume a symmetric cycle. People have discussed this.
   We take it and add a systematic analysis on simulated series and on published models that have the
   asymmetry built in, where the true cycle is known.
2. **Is it the loss function, and can the loss function improve it?** The results with the absolute fit
   (the l1 versions of the filters) against the squared fit.
3. **The comparison of the l2 and l1 results as a way to tell that a series is asymmetric,** with a
   diagnostic around it. Shown first on series where we know whether the cycle is asymmetric, then
   applied to actual data.
4. **Away from these filters.** Something more complicated, to close.

## How the draft maps onto the four steps

| Step | Sections of draft 7 | What changes |
| --- | --- | --- |
| 1 | 2 (what each filter assumes), 3 (experiments), 4 (level), 5 (shape), 6 (end of sample) | The introduction credits each known piece once and plainly (Aiyar-Voigts for the level in one model and two filters; Psaradakis-Sola and Donayre for the shape; Orphanides-van Norden for the end of the sample) and says what we add: the same accounting across four filters, 32 simulated designs and seven models, the share of the error that is level, Hamilton's score. No apology for the known parts. Sections 4 to 6 lose about a third. |
| 2 | 7 (the penalty is not the problem), 9.1 to 9.3 (absolute fit, asymmetric fit, rules) | Becomes one section, placed **before** the diagnostic: the fit sets the centre, the penalty does not; what the absolute fit buys; what an asymmetric fit buys and when it hurts. Add the absolute-fit version of Hamilton's regression, which is in the repository from the letter stage and not in the paper (`qhp/hamilton_mc.py`, `results/hamilton_*.csv`). |
| 3 | 8 (diagnostic), 9.4 (testing before repairing), 10 (US GDP and other series) | The diagnostic is the l2-l1 comparison itself: the gap between the two trends, with the bootstrap as the way to read it. One section on series where the truth is known (one table, full bootstrap), then the actual data. Shorter than now. The triples statistic and skewness stay beside the gap as benchmarks, with the plain statement that they reject more often. |
| 4 | 11 (a way forward), Appendix C | Kept as the close, short. |

## Three things the results say that the outline has to carry (for Bruno to react to)

1. **The answer to step 2 is "a little".** The absolute fit lowers the error by 0 to 15 percent in the
   designs with a skewed cycle, costs about 1 percent when the cycle is symmetric, and does nothing for
   the level. For Hamilton's regression the absolute fit does not help at all in the calibrated design
   (RMSE 2.34 against 2.32 at kappa = 0.5). An asymmetric fit repairs the level only if one knows it is
   displaced. So step 2 is a question with a mostly negative answer, and that is what hands over to step
   3: the l1 fit is worth more as a detector than as a repair.
2. **Step 3 detects the shape, with modest power.** With the full bootstrap the gap has the right false
   alarms (3 to 6 percent) at 30 to 76 years. At 76 years it rejects in 22 percent of series from the
   lower-bound model and 63 percent from the plucking model; one-sided, 33 and 74. A rejection is
   evidence of an asymmetric cycle. No rejection says little. On actual data it rejects for US
   unemployment and finds little in GDP.
3. **It is not the most powerful statistic, and combining does not help.** The triples statistic rejects
   more often in all 16 cells (0.09 more on average). A joint test of the gap and the triples statistic
   does no better than the triples statistic alone. In the outline this is not a problem to hide: the
   gap is the diagnostic because it is the l2-l1 comparison the paper is about, in the units of the
   filter, and the older statistics are the benchmark it is measured against.

## Choices still open for Bruno

| # | Choice | Recommendation |
| --- | --- | --- |
| Q1 | **The fast method.** Most tables of the diagnostic use the shortcut that the paper shows to fail for skewness. | Out of the paper. With a shorter step 3 this needs little beyond the run now going (eight designs, then the fourteen other published ones): one table on the full bootstrap, the others dropped or moved to the appendix with their limits stated. |
| Q2 | **Length.** 53 pages, 32 tables. You set 30 to 40 pages. | Main text 35 pages. One or two tables per step in the text, the rest in the appendix. |
| Q3 | **Step 4.** The referee would cut the learned filter and its seven-page appendix. Your outline keeps it as the close, and you kept the appendix "for now". | Three or four paragraphs in the text and one table. Appendix C shortened to what those paragraphs need. |
| Q4 | **The title.** The PDF says "Business Cycle Filters and Asymmetric Cycles". Your brief says "Business cycle filters and asymmetry". | Yours. |

## Work, by step

### Step 1
| # | Item |
| --- | --- |
| S1.1 | Introduction rewritten on the four steps. Credits stated once. The numbered statements follow the steps. Level shares given as range and median over the 17 designs, in place of the two largest (referee R4). |
| S1.2 | One table of the 17 model designs: published calibration or our variant, shocks, what was changed. "Hysteresis, strong" defined. "Published" dropped from the variants (referee R1). |
| S1.3 | The lower bound: the introduction says the cycle has a negative mean; in the model as we define the cycle it is +0.19. Reword and explain in the model section (referee R4, mismatch 7). |
| S1.4 | RMSE, ratios and level share defined; standard errors for the skewness and mean-error columns (referee R5). |
| S1.5 | Sections 4 to 6 cut by about a third; the straight-line results, where HP is not the best filter, referred to from the main text (referee R4). |
| S1.6 | The published Aiyar and Voigts (2025) read and the paper placed against it. Waits for the article. |

### Step 2
| # | Item |
| --- | --- |
| S2.1 | Sections 7 and 9.1 to 9.3 merged into one section before the diagnostic. |
| S2.2 | The absolute-fit and quantile versions of Hamilton's regression brought into the paper from the existing runs, and run on the 17 model designs if they are only on the simulated ones. Baxter-King has no loss function and the unobserved-components model has a likelihood; one sentence each. |
| S2.3 | The repair stated as the results have it: what the absolute fit gains in the interior, that it gains nothing at the last quarter, that it overshoots the skewness (referee R6). |

### Step 3
| # | Item |
| --- | --- |
| S3.1 | The section rebuilt on the full bootstrap: one table (size and power by length, the gap with the triples statistic, skewness and the mean-minus-median statistic beside it). The fast method leaves the text (referee F3). |
| S3.2 | Say that the gap is the mean-minus-median statistic of the absolute-fit cycle over the s.d. of the HP cycle, and what it adds to the classical one (referee F2). |
| S3.3 | What a rejection licenses, in one paragraph: the shape, not the level. Section 8.3 redone with the mean over the s.d., ranks and the partial correlation given the skewness (in the 17 model designs: 0.39 with the raw mean, 0.67 standardised, 0.78 in ranks, and skewness and standardised mean are correlated at 0.69). Statement and abstract follow (referee F4). |
| S3.4 | Testing before repairing with the test a user can run (each series' own p-value), from the full bootstrap on the 17 model designs. Short, inside this section. |
| S3.5 | Actual data kept to what serves the step: US GDP, unemployment and industrial production, the G7 in one paragraph and one table. The two real-time subsections go to the appendix with one paragraph in the text. The unemployment result credited as a known fact that the comparison recovers (referee R7). |
| S3.6 | The classifier (8.4) cut to one paragraph, or moved to step 4. |
| S3.7 | The bootstrap described so that it can be replicated (drift, initial values, p-value formula) (referee R2). |

### Step 4
| # | Item |
| --- | --- |
| S4.1 | The close rewritten as the fourth step, per Q3. |

### Across the paper
| # | Item |
| --- | --- |
| X1 | The open mismatches of the referee's list; one sample per quantity or a note. |
| X2 | Labels explained where designs are introduced; one name for each bootstrap; forward references in Tables 9 and 10. |
| X3 | Literature of referee R9, fetched and read first, cited only if read. |
| X4 | Replication notes in neutral words; no letter to authors about discrepancies (Bruno's rule). A sentence that no design was dropped on results, after checking. |
| X5 | Open-point boxes closed, turned into stated limitations, or removed, before any version leaves the repository. |

## Order

1. Bruno's go, his reaction to the three points above, and Q1 to Q4.
2. S1.2, S1.3, S1.4, S2.2, S3.3, X1 to X4 while the run finishes (none needs it).
3. S3.1, S3.4 when the fourteen other model designs are in (about 17:30 ET on 14 December).
4. The restructuring (S1.1, S1.5, S2.1, S3.5, S3.6, S4.1) and the cuts. Draft 8. A new cold reader.
