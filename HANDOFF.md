# Handoff: business cycle filters and asymmetric cycles

State on 19 December 2026, branch `claude/project-thread-ma1ajv`. This file says
where the work stands and what comes next. The full record of every change is
`letter/CHANGELOG.md`. These are working notes, not a public statement of results.

## What the paper is

A numerical-experiment paper in the manner of Hamilton (2018), with no lemmas or
propositions, on business cycle asymmetry studied through filters. Since the evening of 14 December
it has three parts, set by Bruno, and no more. (1) The usual filters (Hodrick-Prescott, Baxter-King,
Hamilton, an unobserved-components model) against versions with an absolute fit, on simulated series,
on seven published models with asymmetry and on US data: the filters miss the level and lose part of
the shape, and the absolute fit helps without being enough. (2) A test of symmetry from the distance
between the absolute-fit and the squared-fit trend, with skewness and the triples statistic beside it,
measured on series whose cycle is known and applied to data. (3) A filter trained on the models, as
the constructive ending. It is not a paper about diagnosing asymmetry (Bruno's words), and it does
not need a "positive headline" hunt: it says what was done, what could be quantified, that L1 helps
and is not enough, and then gives the trained filter.

The draft is `letter/paper/paper.pdf`: **draft 16, 44 pages, main text about 30** (the short last pass on the cold reading of draft 15, items 77 to 79 of the change log, 99 tests; the table of what was and was not done is at the end of `letter/notes/referee-pass-draft-15.md`). A sixth cold reader read draft 16 on 20 December: no fatal problem, no wrong number, fit to post as it stands; its slips are corrected (item 80) and what is left for Bruno is in `letter/notes/referee-pass-draft-16.md`. **No fix pass is open.** Before it: draft 15, 45 pages (the fix pass on the cold reading of draft 14, item 75 of the change log; 98 tests; the table of what was and was not done is at the end of `letter/notes/referee-pass-draft-14.md`). A fifth cold reader has read draft 15 (`letter/notes/referee-pass-draft-15.md`): no fatal problem, no number that contradicts a table, the same judgement on the journal, slips corrected, and a short plan with decisions that wait for Bruno. What follows in this paragraph describes draft 14. Draft 14 is the fix pass on the cold reading of draft 13 (`letter/notes/referee-pass-draft-13.md`, last section; items 65 to 72 of the change log): one null with a column in the tables, the bootstrap of the cycle on the unemployment rate and industrial production, baseline designs of our versions of the models, a first page that says the paper is a measurement. The length was not brought down, and the notes say why. A fourth cold reader has read draft 14 (`letter/notes/referee-pass-draft-14.md`): no fatal numerical error, reject at JEDC as it stands, slips corrected, and a plan of seven items with four decisions that wait for Bruno.

**Where it stands on 19 December.** Draft 12 is the fix pass on the cold reading of draft 11
(`letter/notes/referee-pass-draft-11.md`: the report, our checks, and what was done with each point;
items 51 to 59 of the change log). That reader recommended rejection at JEDC or JAE: no part with a
new result at that level, and models that are reconstructions. The structure of three parts stayed
(scope of 14 December). What changed: the models are "rebuilt from published papers", with the three
departures in the introduction; the level is said to be the larger part of the error in 3 of 17
designs only; the tests have one null, the symmetry of the filtered cycle; the paper says that the
triples test is the one Psaradakis and Vavra (2019) already rank first, that the wild bootstrap
costs the skewness test power, and that the mean minus the median of the Hodrick-Prescott cycle does
nearly what the fit difference does; counts of Table 7 are at its two decimals; the eleven designs
outside the null of the bootstrap have 500 series each, and the tests reject above the nominal rate
with fat tails and with one outlying quarter. A cold reader has read draft 12 (`letter/notes/referee-pass-draft-12.md`): the same verdict, eight
slips corrected, and a plan of eight items. Draft 13 is that plan carried out, with the one run Bruno approved on 19 December: the existing
bootstrap of Psaradakis and Vavra (2019) on the Hodrick-Prescott cycle of the same series (`qhp/cycleboot.py`, items 61 to 63 of the
change log). For the triples test it does as well as ours unless one quarter stands out, and the paper now says that what Part 2 adds to
the existing tests is small. An explanation in Appendix E that rested on the faster method was wrong and is replaced
(`qhp/resampleboot.py`). A cold reader has read draft 13 (`letter/notes/referee-pass-draft-13.md`): no fatal numerical error, reject at JEDC
as it stands and attainable after a major revision, slips corrected, and a plan of eight items that waits for Bruno's go. Still open: the journal tier, the published Aiyar and Voigts
article (read only in its working paper and abstract), "we" with one author and how the paper states
Claude's part (deferred by Bruno), the title. The sections headed "Structure of draft 6" and "What
draft 6 added" below describe an older order; the current order is in the last sections of
`letter/CHANGELOG.md`.

## How to build and test

From `letter/`, Python 3.13, `pip install -r requirements.txt`, TeX Live for the PDF.

```bash
python -m pytest tests -q                      # 97 tests, about two minutes
PYTHONPATH=. python paper/make_paper.py        # numbers.tex, tables, figures
cd paper && pdflatex paper && bibtex paper && pdflatex paper && pdflatex paper
```

Every number in the text is a `\N{key}` macro that `paper/make_paper.py` resolves
from a file in `results/`. An unknown key or a missing value stops the build, and
the test `every_number_in_the_paper_comes_from_a_result_file` checks it. No number
is typed into the text. Open points are `\gap{}` boxes that show in the PDF.

The runs behind `results/` and their commands are in the docstring of each module
in `qhp/` and in the CHANGELOG. The long ones (set `OMP_NUM_THREADS=1` first):

| Run | Command (from `letter/`) | Time on 4 cores |
| --- | --- | --- |
| Diagnostic, all designs | `python -m qhp.asymtest 500 300 4` (add `all wild` for the second bootstrap) | 40 and 15 minutes |
| Other trends | `python -m qhp.modeltrend 500 4` | roughly half an hour, not timed |
| Three more filters | `python -m qhp.morefilters 500 4` | roughly half an hour, not timed |
| G7 diagnostic | `python -m qhp.countries 999 4` | about 6 minutes |
| US vintages | `python -m qhp.usvintages 4` | a few minutes |

`letter/README.md` and `letter/CLAIMS.md` still describe the first, short version
of the paper and are out of date. `config.json` (not tracked) is never needed by
`letter/`.

## Structure of draft 6

1. Introduction with five numbered statements
2. What each filter assumes about the centre of the cycle (text only)
3. The experiments: a calibrated process, seven published models rebuilt in Python, how series are built and scored
4. Every filter misses the level by the mean of the cycle
5. The shape is not recovered either
6. The end of the sample is no better
7. The penalty is not the problem
8. A diagnostic for asymmetry (gap between the absolute-fit and the squared-fit trend, with the triples statistic and skewness beside it; two bootstraps)
9. A simple repair and its limits
10. US GDP: diagnostic, estimates, quasi real time, the data of the time, six other countries
11. A way forward (three paragraphs)
12. Conclusion

Appendices: A derivations, B replication notes, C the learned filter, D tables
against the model gap, E other trends and other filters.

## Decisions taken by Bruno

- Full paper, not a letter. Goal: a preprint that can be submitted and is not a desk reject. Journal not chosen yet.
- No lemmas or propositions; numerical experiments like Hamilton (2018).
- Models are replicated as published, in Python, not stylised.
- The ending has three tiers: diagnostic (the main direction), absolute fit as the simple repair, learned filter as about three closing paragraphs.
- The diagnostic leads with the gap between the absolute-fit and squared-fit trends. A diagnostic of shape, not of level, is enough.
- Aiyar and Voigts: the published article could not be obtained; the account follows the working-paper versions, said in a footnote.
- Learned-filter appendix: keep all of it for now, trim later.
- No letters to the authors of the replicated models. The replication notes stay neutral ("our code matches only at ...").
- How the paper states the part of an AI co-author, the journal, and a pull request: all later.
- Agreed next step: a fresh hostile referee pass on the draft once the four additions of draft 6 are in. They are in. The pass has not been started.

## What draft 6 added (this round)

1. **Other trends.** The level result holds on every trend. The ranking does not: HP has the lowest error in 9 of 15 structural designs on the paper's trend, 5 on a random walk, none on a straight line (the unobserved-components model wins all 15 there). Hamilton's filter has the highest error in every design on every trend.
2. **Level removed.** Each table of ratios to HP now also shows the ratio with the mean error taken out. Much of what the median and quantile trends gain in the wage-floor and plucking models is level.
3. **Three more filters** (Kamber-Morley-Wong, Phillips-Shi, Quast-Wolters). All centre the cycle on zero, none beats HP in the published designs, none keeps more skewness than HP on average.
4. **US first-release vintages.** The revision of the HP cycle comes mostly from the filter, not the data; the quantile trend at 0.8 is still revised less relative to its size.
5. **G7.** From 1961 to 2019 the gap rejects symmetry in no G7 country at 10 percent, the United States included. The US evidence in the sample from 1949 does not survive dropping the first twelve years. The paper states this as it is. It weakens the empirical motivation and a referee will press on it.

## Open points

In the PDF as boxes:
- Three reference details rest on the usual citation and not on a listing we saw (last page of Henderson 1924 and of Randles et al. 1980, the year of Whittaker's paper).
- Journal texts of Schmitt-Grohé and Uribe, Garga and Singh, Abbritti and Fahr were not seen (slides and working papers were). Three discrepancies with printed parameters are reported in Appendix B and are not confirmed by the authors.
- The diagnostic is applied to GDP only. Unemployment and industrial production are missing. Real-time data are for one country.
- The learned filter is small, and its appendix may be cut.

Not in the PDF:
- Read only as working paper or through an abstract: Aiyar and Voigts (published article unread), Psaradakis and Vavra (2018, no published version found).
- The boosted HP stopping rule follows the authors' R function as we read it; it was not run against R. The step of the Kamber-Morley-Wong search (0.01) is our choice; the check is that the code returns their 0.24 on US GDP to 2016Q2.
- The second bootstrap at 120 and 200 quarters and the classifier results are from single runs with fixed seeds.
- The wide tables of Appendix E and Section 10.3 are shrunk to the page and are hard to read; they need a landscape page or a split.
- 48 pages is long. Candidates to cut: Appendix C, Appendix D, parts of Section 9.3.
- The referee report on draft 4 is in `letter/notes/referee-report-draft-4.md`. Its fatal points were addressed in drafts 5 and 6; nobody has refereed draft 5 or 6.

## Wave 1 on draft 6 and the fix pass on draft 7 (13 December, after the text above was written)

The hostile pass on draft 6 was run: a cold referee on the PDF, a check of prior art, and numerical
attacks. Findings and their status are in `letter/notes/referee-pass-draft-6.md`. The fix plan that
followed is `letter/notes/fix-plan-draft-7.md`, and the last two sections of `letter/CHANGELOG.md`
say what was changed.

Decisions by Bruno since the text above:
- No journal is chosen. JEDC was the suggestion of the referee on draft 4.
- A full paper of 30 to 40 pages, in the order of the thesis. The diagnostic stays at the end.
- Seven published models. No limit on the number of break-then-fix cycles.
- Papers are searched for and fetched before he is asked. Publisher PDFs are kept in `.papers/` at
  the root of the clone, which git ignores, and are never committed.
- "The goal is to build as much as possible. We can then pick what is best."

State: see the last section of the change log. A long run in three stages may still be going or may
have been interrupted. From `letter/`, each of these resumes where it stopped (it skips the blocks
already in `results/asymtest/full/`), and they are meant to run in this order:

    python -m qhp.fullboot 500 399 6 125          eight designs to 500 series each
    python -m qhp.fullboot broad 250 399 6 125    the fourteen other published designs, 250 each
    python -m qhp.fullboot 1000 399 6 125         eight designs to 1,000

`python -m qhp.fullboot summary` rewrites `results/asymtest/full_summary.csv` from the finished
rounds, and `paper/make_paper.py` reads the number of series from it. The run rewrites the summary
at the end of each round, so run `paper/make_paper.py` again before the tests or a build. When the second stage is in,
the table of Section 8.2 and the statements of power in statement 5 and the conclusion are to cover
all seventeen published designs (an open-point box in Section 8.2 says so).

Waiting for Bruno or for others:
- The published article of Aiyar and Voigts (2025) and the online appendix of Garga and Singh.
- Whether the gap stays the lead statistic. The full bootstrap is in for eight designs: the gap has the
  right false alarms and is the least powerful of the three statistics in most cells. The draft says
  so and has not been reorganised around another statistic, which is Bruno's choice.
- How the paper states the part of Claude in the work. Deferred by Bruno.

## Next step

Draft 9 is the fix pass on the hostile reading of draft 8 (`letter/notes/referee-pass-draft-8.md`),
on the plan `letter/notes/fix-plan-draft-9.md`. Bruno said go on 14 December and took all six
decisions as recommended: (D1) the centring is stated once as a property of the filters, and step 1
reports what it costs by model; (D2) the path without shocks stays the definition of trend, argued by
its use, with the scores against the model's own gap beside it; (D3) step 3 asks whether the
difference between the two fits is enough to infer asymmetry, answers that it gives a valid test and
not the best one, and recommends the triples test; (D4) step 4 stays three paragraphs and one table,
with means over the three training runs and a linear filter beside the network; (D5) about 25 pages
of text, 8 tables, 4 figures ("no worries if it is a bit longer"); (D6) Bruno asks for copies of Morley
and Panovska (Macroeconomic Dynamics), Morley and Piger (2012) and the published Aiyar and Voigts.

What draft 9 has (items 23 onward of `letter/CHANGELOG.md`):
- Three statements in the introduction. The statistic of step 3 is called the fit difference.
- Table 2 (`tables/models_text`) with the level share split into a systematic part and the rest, and
  with the model gap beside the main target. Table 3 (`tables/fits`) for the absolute fit in the
  Hodrick-Prescott filter and in Hamilton's regression. Table 5 (`tables/pretest_stats`) for testing
  before repairing with three tests and paired standard errors. One table for the US series.
- Two new figures: one series with its true and estimated cycles, and power by length of sample.
- A new module `letter/qhp/extras.py` with the small tracked runs of this pass: `example`,
  `reversibility`, `unrate`, `hns`, `linear`, `rwtrend` (its docstring says what each writes).
- Appendices in a new order, with a supplementary part at the end (tables against the model gap, the
  trained classifier, the US estimates in real time).
- Step 4 now has a linear filter beside the network, fitted to the same training series. It has most of
  the network's gain over Hodrick-Prescott, and on a model that neither has seen the network is not
  ahead of it. The abstract says so.
- The recommendation of the triples test rests on one argument, that one quarter does not move it. The
  skewness test rejects more often in six of the eleven skewed model designs.
- Three open-point boxes remain (sources read, versions read, Appendix B).

Runs: `python -m qhp.fullboot extra 125 399 6 125` finished its first round on 14 December (size on
lines, fat tails, a variance break, an asymmetric trend, one outlying quarter; Appendix F). `python -m
qhp.extras rwtrend 125 399 5` puts two model cycles on a random-walk trend with a bootstrap for every
series (Appendix F). Next
stage of the model designs, not started: `python -m qhp.fullboot broad 250 399 6 125`, then
`python -m qhp.pretest full` and `paper/make_paper.py`. The tests with `draft8` and `draft9` in their
names name the designs that the text names, so they say which sentences to reread when numbers move.

Each run resumes where it stopped and rewrites `results/asymtest/full_summary.csv` at the end of a
round, so run `paper/make_paper.py` before the tests or a build.

**Scope, set by Bruno on 14 December 2026 and binding.** The paper does three things: (1) the usual
filters against versions with an absolute fit (L1), on simulated processes, the published models and US
data, with the result that L1 helps and is not enough; (2) a test from the difference between the two
fits, with a few additional statistics; (3) a filter trained on the models, as the constructive ending.
Nothing is added that does not serve one of the three, and the structure is not re-opened after a referee
report. Quantile trends, rules that choose a quantile, testing before repairing, the classifier, the
model-gap tables and the real-time tables are out of the paper (code and results stay).

Draft 10 is the paper cut to that scope (CHANGELOG item 38): 51 pages, text 27. The cold reader's report
on draft 9 is `letter/notes/referee-pass-draft-9.md`; its points that concern what is left in the paper
are listed under "Work that needs no decision" in `letter/notes/fix-plan-draft-10.md` and are not done
yet (zero-estimate column, Hamilton's bias at the last quarter, headline numbers by published calibration,
literature, the list of inconsistencies). Next: Bruno reads draft 10; then those items, then a new cold
reader.

Runs that change no text: the second 125 series of the model designs (started 14 December, 4:02 pm
ET); queued are the nine symmetric designs of Table 20 to 500 series and a design with an asymmetric
cycle and one outlying quarter.

Still open: the title (the PDF has "Business Cycle Filters and Asymmetric Cycles"); how the paper
states Claude's part (Bruno deferred it); "we" with one author; the journal (not chosen).

Papers: no open copy was found of Morley and Piger (2012) or Athreya (1987); neither is cited.

## Working rules used so far

- Nothing in the dissertation folders is edited. `letter/` was written from zero.
- No number, table or figure enters the paper by hand. Each regenerates from a tracked run.
- Prose: plain declarative sentences, no em dashes, no statement followed by a colon, "percent" spelled out, problems stated directly.
- Data files with a vintage are committed with their source and date in `letter/data/README.md`.
