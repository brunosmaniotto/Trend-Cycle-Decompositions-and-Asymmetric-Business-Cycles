# Cold reading of draft 16 (20 December 2026)

A sixth reader, new to the paper, read the 44-page PDF of draft 16 and nothing else. It was
asked first whether anything is wrong or would embarrass us in a preprint. This note has its
report in short, what we checked, the slips corrected at once, and what is left for Bruno.
No fix pass was started.

## The report in short

- **Fatal problems: none.** The reader recomputed about 150 counts, ranges, medians and
  averages against the tables and found no wrong number that a claim rests on. The abstract,
  the introduction and the conclusion agree with the body. This is the second reader in a row
  with no contradiction between text and tables.
- **Fit to post as a preprint as it stands**, in its words, after three small things (the
  symbols, the column numbering, the spelling of 1,600), which are done below, and after
  reading the published Aiyar-Voigts article so that footnote 1 can go, which is with Bruno.
- **Journals, unchanged from the fifth reader.** JEDC: reject after review, with a risk of a
  desk reject. Macroeconomic Dynamics: major revision. SNDE: major revision.
- **Its one sentence on the paper:** every claim is hedged until it is safe, and what is left
  is small.
- **The single change it names:** run the authors' own code for the models, first the three
  not built as printed and the lower-bound model. That decision is already with Bruno.

## Referee-level points

Needing new computation:

| | Point | Where it stands |
|---|---|---|
| C1 | The magnitudes of Part 1 are properties of our rebuilds; no author code was run; "matches" has no tolerance | With Bruno (the authors' code) |
| C2 | The lower-bound model is the counterexample and rests on a coefficient that is not printed; no row with consumption as the cycle | With Bruno |
| C3 | Part 3 has no Hodrick-Prescott filter with a tuned smoothing parameter and no model-based smoother beside the network | With Bruno |
| C4 | 250 to 500 series and 399 draws: several "more often" counts are within noise; the over-rejection with fat tails is not explained, and Student-t with four degrees of freedom has no fourth moment | New runs, not proposed |
| C5 | Three designs have a null "false by an amount we have not measured", with mean skewness of the filtered cycle of 0.003, -0.011 and -0.007 | A cheap run on simulated designs would measure it |
| C6 | The training of the network is outside the build, run once on another machine | Known; said in Appendix A |
| C7 | The G7 paragraph has no table | The paragraph is Bruno's call (cut or keep) |

Needing only text:

| | Point | Our reading |
|---|---|---|
| R1 | No positive result in any of the three parts | Bruno's scope of 14 December: the paper says what it measured and where the absolute fit stops |
| R2 | The wild bootstrap fits an autoregression to the change of trend plus cycle, and the change of a stationary cycle has a moving-average unit root | Right for the straight-line trend, close to it for a smooth trend. One sentence in Section 6.2 would say it. Not added without Bruno |
| R3 | The null is stated for the Hodrick-Prescott cycle, and the fit difference depends on two cycles | Right. One sentence |
| R4 | 28 or 54 percent is a choice of definition | Both are given together everywhere; the abstract has no digits |
| R5 | Three sources read before publication (Aiyar-Voigts, Abbritti-Fahr, the appendices of Garga-Singh) | With Bruno |
| R6 | Four sentences say that we have not found, separated, tested or measured something | Each is true. C5 would remove one |

## The mismatches and our checks

| | The reader's point | Our check | Action |
|---|---|---|---|
| D1 | rho and phi are the fit and the penalty in equation (2) and coefficients in Table 14 | Right | Slip, corrected: the tables say "persistence" |
| D2 | Section 7 sets ratios of Table 7 beside ratios of Table 4, which use another interior and another number of series | Right; the text says "on the 1,000 series of Table 4" | Left |
| D3 | "Symmetric" has four senses | Right in part: Table 7's "Symm." is the six other designs | Left for a pass |
| D4 | The linear statistical model is a model design in Section 3 and a simulated one in Table 5 | Right | Left for a pass |
| D5 | "Level" is the mean error of a series and also the part common to all series | Right; Section 3.3 defines both | Left for a pass |
| D6 | RMSE is three things in three tables | Each table says which | Left |
| D7 | The notes of Tables 2 and 4 do not count the Design column and the note of Table 10 does | Right | Slip, corrected |
| D8 | 1600 and 1,600 | Right | Slip, corrected |
| D9 | "The two plucking models" on page 8 includes Kim-Nelson | Right | Left for a pass |
| D10 | The wage-rigidity model uses 0.7 where the parameter table prints 0.3, so "three of six" is four | The sentence says so itself | None |
| D11 | Table 3 note: differences of 2.3 and 3 standard errors | The errors are right: 0.228 over 0.102 and 0.085 over 0.034, 2.2 and 2.5, each the largest of fifteen, on series that are not correlated | None |
| D12 | Footnote 3 gives the boosted filter 0.92 and the text says it is never below one in a model design | Both hold: the four ratios below one are simulated designs with Markov switching | Slip, corrected: the footnote says so |
| D13 | 0.72 to 0.74 against the reader's 0.71 | 0.72 and 0.74 from the files; the reader's figure is from rounded columns | None |
| D14 | Appendix C: "a rejection is read in the text as evidence on the cycle" against Section 6.2 | Right, the sentence was loose | Slip, corrected |
| D15 | "4 of the seven models, where the interior has 8 and 7" | Right; a slip of draft 16 | Slip, corrected: the clause is back beside its count |
| D16 | The network is "small" and has 256 and 128 units | Wording | Left |
| D17 | Two references with pages 871 to 886 | Both right (checked for draft 16) | None |

Also corrected: the entry of Sinclair (2009) has its article number (volume 14, issue 1,
article 3, read from the RePEc listing through a web search).

## Length

The reader would move the comparison of the two bootstraps and the paragraph on the
outlying quarter (Section 6.3) to Appendix C, merge Section 5.2 with Section 7.3, cut the
G7 paragraph and the two extra rows of Table 6, and bring Section 6 to three pages. It
would not cut Section 2, Tables 2, 4, 7 and 9, or the statement of the null. None of this
was done. The comparison of the two bootstraps is the answer to the fourth reader, and
moving it would undo draft 14.

## What is left, for Bruno

1. **Post or one more pass.** Our recommendation: post draft 16. Two readers in a row found
   no wrong number, and what is left is a referee's list and not errors. A text-only pass
   for the journal version would take R2, R3, D3 to D5, D9 and D16, and the small run of C5.
2. **Before posting, three things only Bruno can settle:** the published Aiyar-Voigts
   article (footnote 1), the title, and how the paper says "we" with one author.
3. **For the journal, unchanged:** the authors' code, consumption as the cycle in the
   lower-bound model, the benchmarks of Part 3, US data to 2026, the tier.
