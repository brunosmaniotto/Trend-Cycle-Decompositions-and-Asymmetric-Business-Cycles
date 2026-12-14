# Handoff: business cycle filters and asymmetric cycles

State on 13 December 2026, branch `claude/project-thread-ma1ajv`. This file says
where the work stands and what comes next. The full record of every change is
`letter/CHANGELOG.md`. These are working notes, not a public statement of results.

## What the paper is

A numerical-experiment paper in the manner of Hamilton (2018), with no lemmas or
propositions. Filters that are called theory-free (Hodrick-Prescott, Baxter-King,
Hamilton, an unobserved-components model) centre the cycle on zero. In published
models with wage floors, lower bounds, plucking and hysteresis the cycle is not
centred on zero. The paper shows what the filters then get wrong (level, shape,
end of sample), shows that the norm of the penalty is not the cause, and ends with
three things: a diagnostic a user can run on one series, a simple repair with its
limits, and three paragraphs on a learned filter as a way forward.

The draft is `letter/paper/paper.pdf`: **draft 6, 46 pages**. Everything lives in
`letter/`. The folders `code/` and `manuscript/` are the dissertation version and
are not used or changed.

## How to build and test

From `letter/`, Python 3.13, `pip install -r requirements.txt`, TeX Live for the PDF.

```bash
python -m pytest tests -q                      # 58 tests, under a minute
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
- 46 pages is long. Candidates to cut: Appendix C, Appendix D, parts of Section 9.3.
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

The fix plan on draft 7 is done except for what waits on the long run and on two papers. The hostile
pass on draft 7 is done (`letter/notes/referee-pass-draft-7.md`), and the plan that follows it is
`letter/notes/fix-plan-draft-8.md`. That plan is not started and waits for Bruno's go. Its second version follows his outline of the
paper in four steps (filters and asymmetry; the loss function; the l2-l1 comparison as a diagnostic;
away from the filters), given after he ruled out a paper "about diagnosing asymmetry". Four choices
in it are still his (the fast method, the length, the size of the last step, the title).

## Working rules used so far

- Nothing in the dissertation folders is edited. `letter/` was written from zero.
- No number, table or figure enters the paper by hand. Each regenerates from a tracked run.
- Prose: plain declarative sentences, no em dashes, no statement followed by a colon, "percent" spelled out, problems stated directly.
- Data files with a vintage are committed with their source and date in `letter/data/README.md`.
