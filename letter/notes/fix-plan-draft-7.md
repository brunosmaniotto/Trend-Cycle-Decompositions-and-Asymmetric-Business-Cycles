# Fix plan for draft 7

Written 13 December 2026, after the hostile pass on draft 6 (`referee-pass-draft-6.md`), the setup kit
and the papers fetched that day. Bruno's go: "fix the plan and continue working on the other issues", and later the same evening: "The goal is to build as much as possible. We can then pick what is best."
Status words: **done** (in the branch), **running**, **next** (this plan, not started), **waits** (needs
something named).

## What changed in the plan after the kit

- Journal: not chosen. JEDC was the draft-4 referee's suggestion. Nothing in the paper depends on it.
- Length: the decision is 30 to 40 pages. The body of draft 6 is 33 pages and the appendices 15. No cut
  of the body is planned. The appendices are trimmed last, as decided.
- Structure: the order of the thesis stays (models, simulated series, actual series, penalty, results).
  The diagnostic is not moved to the front. The introduction says earlier that it is the contribution.
- The gap stays the lead statistic. The contribution is stated as the procedure (three statistics and a
  null that a user can run), not as a claim that the gap is the most powerful.
- No limit on the number of break-then-fix cycles.
- How the paper states Claude's part: deferred by Bruno. Not raised again until he does.

## A. Evidence for the diagnostic (referee F3, F4)

| # | Item | Status |
|---|---|---|
| A1 | Full bootstrap for every series (399 draws) instead of the warp-speed shortcut, at 120, 200, 240 and 304 quarters, 1,000 series, eight designs (four symmetric, four not), two-sided and one-sided, 5 and 10 percent, binomial standard errors. `qhp/fullboot.py`. About 20 hours on six cores. All 49 designs at 2,000 series would take about a week and is not planned. | running: 375 of 1,000 series per design are in and in the paper |
| A2 | Section 8.2 rewritten around A1: one table by length, the warp-speed table kept for the 49 designs, the two compared on the eight designs they share. | done for eight designs (third part); the fourteen other published designs are running |
| A3 | The diagnostic on US unemployment (from 1948) and industrial production (from 1948 and from 1919), samples to 2019Q4 and 2024Q4. Data from the BLS and the Board of Governors, since FRED refuses scripted downloads from this machine. `qhp/usother.py`. | done (first part) |
| A4 | Section 10 gains a table and a paragraph from A3. The G7 subsection says that Psaradakis and Sola (2003) ran symmetry tests on detrended G7 GDP to 1997 and rejected for four countries on at least one detrending, the United States not among them on the skewness test, and says how our samples and tests differ. | done (first part) |
| A5 | Test-then-repair: what a user gets who applies the absolute fit only when the test rejects. | done (second part) |
| A6 | The gap with both trends at 1600 instead of matched roughness; the correlations of Section 8.3 for the gap. | done (third part): the correlations, and the gap without the search in place of a fixed 1600, which is not invariant to scale |

## B. Credit and literature (referee F2, point 13)

| # | Item | Status |
|---|---|---|
| B1 | The sieve bootstrap with symmetrised residuals is credited to Psaradakis (2003) and Psaradakis and Sola (2003), with Psaradakis and Vávra (2019) as the comparison of tests. The draft credits only the last. | done (first part) |
| B2 | The wild version: cite Gonçalves and Kilian (2004) and Davidson and Flachaire (2008), and say what ours shares with them. | done (first part) |
| B3 | Asymmetry literature: DeLong and Summers (1986), McKay and Reis (2008), Kohlscheen, Moessner and Rees (2024). Filters: Schüler (2024), Franke, Kukacka and Sacht (2025), Kamber, Morley and Wong (2025). Smoothing with an asymmetric or absolute loss: Koenker, Ng and Portnoy (1994), Schnabel and Eilers (2009). Each cited only for what its text says; a reader extracts the facts with page numbers first. | done (first part) |
| B4 | Bibliography: DeLong and Summers pages 166 to 178; Psaradakis (2003) 32(1), 113 to 126; Verbrugge pages 15 to 22; Whittaker's volume is dated 1922 by the publisher and the draft has 1923; Henderson's last page is not confirmed. | done (first part) |

## C. Replication notes

| # | Item | Status |
|---|---|---|
| C1 | Abbritti and Fahr: the journal text gives the elasticity as 0.7, as our code has it. The remark on a parameter table printing 0.3 is about the working paper and is reworded. The moments quoted from "the paper" are checked against the journal's table. | done (first part) |
| C2 | Aiyar and Voigts: the published article's footnotes give a headline mean gap of -0.51 percent, where the 2019 working paper has -1.02 and our code -0.6. The note that we do not reproduce their number is reworded once the article has been read. | waits for the article (Bruno is asking) |
| C3 | Garga and Singh: the manuscript refers to Appendices A to E that we have not seen. The sentence "which has no appendix" is wrong and goes. The two open points (rule coefficient, lower-bound experiment) are checked against the appendix. | waits for the appendix |
| C4 | Schmitt-Grohé and Uribe, Hills, Nakata and Schmidt: sources now on disk (journal text; FEDS September 2019). The notes are checked against them. | done (first part) |
| C5 | The open-point box at the end of Appendix B is closed where C1 to C4 settle it. | done (first part) |

## D. Text

| # | Item | Status |
|---|---|---|
| D1 | Abstract by the rules of `Bruno_writing_style.md`: approach first, no specific numbers. | done (first part) |
| D2 | Statement 5 and the abstract say what the test can and cannot do in the same words as Section 8.3. | done (third part) |
| D3 | The two "our reading, which we have not tested" sentences: test or cut. | done: both readings tested and replaced |
| D4 | The list of designs and how each was calibrated, in one table in Section 3. | done (third part) |
| D5 | "14 to 85 percent at 200 quarters" comes from a table or goes. | done (third part) |
| D6 | Style pass on the whole text against the full style file (paragraph openers, no "We" openers, numbers woven in, interpretation in a separate sentence). | done (third part), mechanical rules; the next reader checks the rest |
| D7 | `HANDOFF.md`, `letter/README.md`, `letter/CLAIMS.md` brought up to date; "JEDC is the target journal" removed. | done (first part) |

## E. Table 3 benchmarks and Hamilton

| # | Item | Status |
|---|---|---|
| E1 | The smoother at the true parameters and the zero estimate as two reference rows, from a tracked run. | done (first part) |
| E2 | Hamilton's error split into level, timing and noise, so that "highest error everywhere" is explained. | done: zero estimate and correlation, calibrated design (first part) and published designs (third part); no split into level, timing and noise |

## Order

1. A1 and A3 run in the background. B1 to B4, C1, C4, C5, D1, D2, D7 are done while they run.
2. A4 when A3 is in. Rebuild, tests, commit, push, check in with Bruno.
3. A2, A5, D5 when A1 is in. Then A6, D3, D4, E1, E2.
4. A new hostile pass on draft 7 by a reader who has seen nothing, then the next plan.
