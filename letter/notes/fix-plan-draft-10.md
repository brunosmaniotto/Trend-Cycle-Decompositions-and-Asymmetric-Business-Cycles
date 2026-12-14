# Plan for draft 10 (14 December 2026)

**Superseded in part, same day.** Bruno did not take decision D1 (a re-framing around one message). He set
the scope instead: three parts and no more (CHANGELOG item 38, and the head of `HANDOFF.md`). Draft 10 was
cut to that scope. The list "Work that needs no decision" below still stands where it concerns what is left
in the paper.

For Bruno. Nothing here starts before his go, except the runs listed under "Runs", which change no
text. The report this answers is `referee-pass-draft-9.md`.

## Where we are

The second cold reader in a row puts the paper below JEDC, and this one puts it lower than the last:
desk rejection about 70 percent with the unfinished parts cleaned (45 for draft 8), reject 55 and major
revision 40 if it is reviewed. Readers differ and a few points are noise. The direction is not.
Draft 9 made the paper more exact about what is known, and the reader used our own sentences to say
that no step has a positive result of its own.

That is a true description. The four steps each end on a limit: the centring is a property; another
fit helps a little; the new statistic is valid and not the best; the network is level with a linear
filter on models it has not seen. More fix passes of the kind we have run (tighter, more exact, more
checks) will not change that judgement. Only a change in what the paper claims as its one result can,
and it may not be enough for JEDC.

## Decisions

**D1. One message, and the weight of the steps.** Recommended: **(b)**.

- (a) Keep four steps of equal standing, as now.
- (b) One message, which the paper already has and does not lead with: *the level of the cycle is not
  identified from one series, the published models say how much that costs, and no change of the loss
  function, no test and no trained filter recovers it, because each reads the shape and the lower-bound
  model has a skewed cycle that is not displaced.* Steps 1 and 2 are the paper. Step 3 becomes one
  short section: the three tests under the wild bootstrap, one table, what a rejection says, the US
  series (now about 4,100 words of 14,400; target 1,500). Testing before repairing and the G7 go to
  the appendix. Step 4 stays at three paragraphs. This is the four-step outline with the weights
  changed, and it fits "this shouldn't become a paper about diagnosing asymmetry".
- (c) Split: steps 1, 2 and 4 as the paper, and step 3 as a separate short note on tests of symmetry
  after filtering (the wild bootstrap, the bootstrap for every series against the fast method, which
  the reader called "a real methodological observation").

**D2. Headline numbers on the published calibrations.** Recommended: **yes**. The abstract and the
three statements quote ranges over the 17 designs, and several extremes ("up to 15 percent", "45
percent of the mean error", rejection in 98 and 100 percent) come from our demand-shock variant of
the wage-rigidity model. State the headline ranges on the eight published calibrations and give the
variants and twins beside them, named as ours. The tables keep all 17.

**D3. The recommendation of a test.** Recommended: **none of the three alone**. The evidence does not
single one out: skewness has the most power on average (0.64, 0.54, 0.49 at 304 quarters), the fit
difference is moved least by one quarter (7 percent on US GDP with 2020 added, against 33 for triples
and 109 for skewness), and triples is in between on both. Say that, advise reporting skewness and the
triples statistic together under the wild bootstrap, and drop "the one to use". One run (below) tests
the argument where it matters, with an asymmetric cycle and an outlying quarter in the same series,
and the wording follows its result.

**D4. The open-point boxes.** Recommended: **out of the PDF now**. Their content goes to
`letter/notes/sources-read.md`. In the paper, a claim stays only if its source was read in a form
that supports it: Sichel (1993) and Sinclair (2009) are read in full or their sentences are cut to
what the abstract says; Aiyar and Voigts keeps one footnote on the version read. Did the copies of
Morley and Panovska, Morley and Piger (2012) and the published Aiyar and Voigts come? If not, the
paper cites the working papers and says nothing about the articles.

Not a decision, but said plainly: the reader's tier is Macroeconomic Dynamics, Studies in Nonlinear
Dynamics and Econometrics, Empirical Economics or the Journal of Business Cycle Research. With (b) and
the cleaning below I would expect a cleaner preprint and a fair chance at that tier. I would not
expect JEDC.

## Work that needs no decision, in order

1. **Unfinished state** (F1). No paths, module names or "tracked files" in the text; one statement on
   code and data. The footnote loses the folder. An abstract of at most 150 words (it has over 400).
2. **The replications** (F3). The table of checks shows the wage floor as the designs use it (exact
   wage) beside the grid. One neutral sentence on the three parameters, once. Appendix B says for each
   design whether it is the paper's calibration, a variant or a twin, in one column.
3. **The target** (F4). A column with the RMSE of an estimate of zero in Table 2, for both targets
   (needs a small tracked run). Say that against the model gap the plucking gap is close to a
   constant and the filter does worse than zero there, and that the rejections in the wage-rigidity
   model with the paper's shocks are detections on the model's own gap. Mark the moments of the
   hysteresis cycle as sample moments of a series with a unit root.
4. **Statements stronger than their numbers.** "At the nominal rate" (R1); "repairs part of the
   shape" when the absolute fit moves skewness away from the truth in 5 of 11 designs (R4); the norm
   of the penalty (R4); Hamilton "close to symmetric whatever the truth" in the abstract, Section 4.2
   and the conclusion (R5); "little in output" and "find asymmetry in unemployment" (R6); "large
   shocks" (R2).
5. **Hamilton's filter at the last quarter** (R2). A tracked check and two sentences: on a trend whose
   growth wanders, the residual of a regression with fixed coefficients has a mean error at the last
   quarter (-0.76 in the symmetric calibrated design) that is not there on a random walk or a line.
6. **The trend** (R2). Its calibration in the text, with what it implies (growth with an s.d. of 0.75
   by the last quarter). The G7 result read with the power behind other trends beside it.
7. **Step 4** (R8, R9). A linear filter at the last quarter beside the one-sided network. Appendix D
   in means of runs, as the text. The best linear smoother of Table 29 with the mean given.
8. **The list of inconsistencies** (C5, C7, C10 to C13, C16 to C18, C21, C22, C24 to C28): one set of
   series named for each number that appears twice; every number cited to a table that has it.
9. **Terms** (P3): one name for each object, fixed in Section 2 and held. "Size" beside "false alarms"
   once.
10. **Literature** (R10): read and place Morley and Piger (2012), Morley and Panovska (2020), Jensen
    et al. (2020), Beaudry and Koop (1993), from working-paper versions where the article is closed;
    an exact sentence on what differs from Psaradakis and Sola (2003).
11. **Length** (R11, and D5 of the last plan, done by half). The paper with Appendices A to C and the
    parts of F that the text cites; everything else in a separate supplementary file.

## Runs (no text changes; started or queued)

- Second 125 series of the fourteen model designs (`python -m qhp.fullboot broad 250 399 6 125`),
  started 4:02 pm ET.
- Queued: the nine symmetric designs of Table 20 to 500 series, so the size statement rests on the
  same number as the first four.
- Queued, for D3: the calibrated process at kappa = 0.5 and 1 with one quarter 8 percent lower, 500
  series, the three tests with a bootstrap for every series.

## Still open, not for this pass

Title. "We" with one author, and how the paper states Claude's part (deferred by Bruno).
