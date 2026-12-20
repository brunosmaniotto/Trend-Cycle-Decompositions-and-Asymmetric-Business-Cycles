# Business cycle filters and asymmetric cycles: code, results and paper

This folder holds everything behind the paper. It was written from zero in December 2026 and
imports nothing from `../code`, the dissertation pipeline, which is left as it was. The folder
is called `letter` because the first plan was a short note. The paper is in `paper/`.

## What is here

| Path | Content |
| --- | --- |
| `paper/` | `paper.tex`, `references.bib`, `make_paper.py` (resolves every `\N{key}` in the text from a result file and writes `numbers.tex` and `tables/`), `figures/`, `paper.pdf` |
| `qhp/filters.py`, `hamilton.py`, `uc.py`, `morefilters.py` | The filters: fit term by penalty term, Hamilton's regression, the unobserved-components model, and three later filters |
| `qhp/dgp.py`, `calibration.py`, `simsection.py`, `smoother.py`, `benchmark.py` | The calibrated process, the four filters on it, and the best achievable estimate |
| `qhp/dns.py`, `abbritti_fahr.py`, `sgu.py`, `hns.py`, `gi.py`, `gs.py`, `kn.py` | The seven published models, with `perturb.py` and `occbin.py` as solvers |
| `qhp/replication.py` | Each model against numbers printed in its own paper |
| `qhp/modelsection.py`, `modeltable.py`, `modeltrend.py`, `modelrealtime.py` | The filters on the models: whole sample, other trends, end of sample |
| `qhp/modelrepairs.py`, `montecarlo.py`, `feasible.py` | Changing the fit term and the penalty |
| `qhp/asymtest.py`, `fullboot.py`, `cycleboot.py`, `resampleboot.py`, `usparts.py`, `permanent.py`, `asymlearn.py` | The diagnostic: statistics, the bootstrap null, size and power with one bootstrap series per series and with a full bootstrap, asymmetry in the trend, a trained classifier as benchmark |
| `qhp/us.py`, `usrepairs.py`, `usrealtime.py`, `usvintages.py`, `usother.py`, `countries.py` | US GDP, its vintages, unemployment and industrial production, and the G7 |
| `qhp/learned.py`, `learnedrealtime.py` | The filter trained on the models |
| `qhp/diagnostics.py`, `modal.py`, `hamilton_mc.py`, `nk.py`, `dnwr.py`, `plucking.py` | Exploratory runs of 12 December that the paper does not read |
| `tests/` | The checks, among them that every number in the paper comes from a result file |
| `data/` | Data files with their source and date (`data/README.md`) |
| `results/` | Every result the paper reads |
| `notes/` | Referee reports on the drafts and the fix plans |
| `CHANGELOG.md` | Each change and the reason for it |

## Running it

```bash
pip install -r requirements.txt                  # Python 3.13
export OMP_NUM_THREADS=1                         # before any long run
python -m pytest tests -q                        # about one minute
PYTHONPATH=. python paper/make_paper.py          # numbers.tex and tables from results/
cd paper && pdflatex paper && bibtex paper && pdflatex paper && pdflatex paper
```

The long runs, each resumable, from this folder: `python -m qhp.asymtest 500 300 4` (and with
`all wild`), `python -m qhp.fullboot 1000 399 6`, `python -m qhp.cycleboot 399 6 125` (the existing bootstrap of the cycle on the same series), `python -m qhp.resampleboot 500 399 6`, `python -m qhp.permanent 500 6`,
`python -m qhp.modelrepairs`, `python -m qhp.modeltrend 500 4`, `python -m qhp.morefilters 500 4`,
`python -m qhp.countries 999 4`, `python -m qhp.usvintages 4`, `python -m qhp.usother 999`.
Simulations are seeded by replication, so results do not depend on the number of cores.

## Conventions

- Series are 100 times the log level, so cycles are in percent.
- The check loss is rho_tau(u) = u (tau - 1{u < 0}). At tau = 0.5 it is half the absolute value.
- No number is typed into the paper. The text has `\N{key}`, and an unknown key stops the build.
- A solver that does not report an optimum raises `FilterError`. Nothing is replaced by a missing value without a count.
