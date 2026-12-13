# Referee report: Business Cycle Filters and Asymmetric Cycles (draft 4)

Dec 13, 2026

## Verdict

Draft 4 would be desk rejected at all four journals as it stands, and it should not go to arXiv yet. The computations are sound and reproducible. The problems are in what the paper claims, how it describes its own experiment, and how it positions itself against one paper it cites in an outdated version.

The report has 5 fatal findings, 12 referee-level findings and 12 polish items. The fatal ones are all fixable in a text-and-framing pass plus one robustness run. None of them requires throwing results away.

After a fix pass, my judgement of the desk is: JEDC is the best fit and a plausible pass, JAE is possible, JMCB is a long shot without a policy section, and JBES is unlikely in any form. These are judgements, not measurements.

Material reviewed: branch `claude/project-thread-ma1ajv` at commit 13e47df, folder `letter/`, and the 29-page PDF. No file on the branch was changed.

## What was checked and what holds up

The numbers in the paper are what the code produces. The findings below are about interpretation, design and literature, not arithmetic.

| Check | Result |
| --- | --- |
| Test suite (`letter/tests`, pinned requirements, Python 3.13) | 52 of 52 pass in 45 seconds |
| Text against tables | Every number in the text is generated from a result file by `paper/make_paper.py`. I read each claim against its table and found three wording errors (P1, P2, R1), no wrong number |
| Simulated series re-run | 4 replications of the calibrated design: match the stored file to 5e-7 |
| Published models re-run | 2 replications each of six designs (Kim-Nelson, Garga-Singh, Schmitt-Grohé-Uribe, Hills-Nakata-Schmidt, Abbritti-Fahr, Guerrieri-Iacoviello): match to 5e-7 |
| Repairs re-run | 1 replication each of three designs, all 34 estimates and both rules: match to 5e-6 |
| Proposition 1 | Proof correct |
| Proposition 2 | Proof correct. Identity confirmed numerically on 200 series to machine precision |
| Hills-Nakata-Schmidt coefficient | The working paper (FEDS 2019-077) prints 1.5 in Table 1, and Table 2 has wedges of -0.41 and -0.82, a ratio of 2. The paper's inference is sound for that version |
| Citations verified online | Yamada (2023) and its Theorem 3.1, Garga-Singh (2021), Canova (2025), Dupraz-Nakamura-Steinsson (2025), Aiyar-Voigts (see F1) |

Not checked: the learned-filter runs were not repeated, because scikit-learn is not in the requirements file (R7). The plucking, wage-floor and collateral solvers were not audited line by line. I did not have the journal texts of the seven model papers.

Results that survive a hostile read:

- The norm of the penalty is irrelevant once the cycle size is matched (ratios 1.000 to 1.012).
- Most of the gain of a quantile fit is a change of level. The paper says so and the files agree.
- A smaller gain is real after the level is removed. With each series' mean error taken out, the best fixed quantile lowers the error by 7 to 32 percent in the eleven skewed designs. This number is in the result files (`sd_err`) and not in the paper.
- The two rules disagree across models and on US GDP, and both findings are stable.

## Fatal findings

Each of these would sink the paper at the desk or embarrass the author after posting. All five can be fixed.

### F1. The closest paper is cited in a superseded version and its content is understated

Aiyar and Voigts is published: "The Negative Mean Output Gap and the Symmetry Bias of Statistical Filters", IMF Economic Review 73(4), 1365-1397, 2025. The draft cites the 2019 working paper and says the published version has not been seen. The published title is this paper's thesis.

A February 2022 version, which I could open, already goes beyond what the draft credits. It applies the two-sided Hodrick-Prescott filter, the IMF multivariate filter and a one-sided Hodrick-Prescott filter in real time. It says the argument extends to band-pass and production-function estimates. It proves the zero mean of the Hodrick-Prescott cycle in an appendix. It says filters "embed a symmetric view of fluctuations and constrain the estimated series average to zero". The draft says they "make this point for the Hodrick-Prescott filter".

The same version reports a mean gap of -0.46 percent after subtracting a constant from potential to remove the effect of uncertainty. The draft's Appendix B says their -1.02 "is not reproduced (-0.6 here)". Against -0.46 the draft's -0.6 is close, and the appendix statement is out of date.

I could not open the published article itself (the publisher's page failed). The fix pass must read it before any claim about it is written.

Fix: cite the 2025 article, state exactly what it covers, and rebuild the contribution paragraph around what is left: seven models in place of one, the split of the error into level and shape, the repairs and why they fail, and the end of the sample.

### F2. Propositions 1 and 2 are presented as contributions and are known results

The abstract says "This paper shows that the fit function of a penalised filter sets the centre of its cycle for any penalty, and that the Hodrick-Prescott filter enforces it window by window". The introduction calls the window result "new to our knowledge". Neither will survive a referee who knows the smoothing literature. The detail is in the section on the propositions below. In short:

- Proposition 1 with a squared fit is the moment-preservation property of Whittaker-Henderson graduation, about a century old. With a check function it is Theorem 3.1 of Yamada (2023), as the draft says. The general case is one first-order condition.
- Proposition 2 for the Hodrick-Prescott filter is the sum over a window of the identity that the cycle equals the smoothing parameter times the fourth difference of the trend. That identity is equation (7) of Hamilton (2018), which the draft cites, and goes back to King and Rebelo (1993).
- As stated, Proposition 2 has no quantitative content. The boundary term is the running sum of the cycle itself, so the statement says a window sum is the difference of two running sums. That the boundary terms are small is asserted, not proved.

Fix: restate both as lemmas or remarks with attribution, remove "this paper shows" from the abstract, and present them as the organising observation of the paper, not as its result.

### F3. Section 4 does not say how the series are built

The paper says the first target is "the deviation of output from its trend, where the trend is the path that output would follow without the shocks that drive the cycle". The code does something the text never states. Every structural design adds one artificial trend to the model's stationary output: the integrated-of-order-two process of Section 3, with the same parameters (`qhp/modelsection.py`, last lines of the header). The exceptions are the two Kim-Nelson designs, which have their own trend.

Three consequences follow, and a referee cannot see any of them from the text.

- The models supply only a stationary cycle. Trend and cycle are independent and additive by construction, so trend plus a constant is observationally equivalent and no univariate method could recover the level. The level error is built into the design.
- All 15 structural designs share one trend process, and replication r uses the same seed in every design, so the trend path of series r is identical across designs. Counts such as "17 of the 17" are far from 17 independent experiments.
- The filter ranking is conditional on that trend. See R2 for how much.

Fix: one paragraph in Section 4.1 that states the construction, and a robustness run on at least one other trend process for the structural designs.

### F4. The paper alleges errors in four published papers and in one replication package without the journal texts

Section 4.1 leads with "three of the papers do not reproduce their reported numbers at their printed parameters". The appendix adds a fourth (a parameter of Abbritti and Fahr) and a claim that the simulation code of Dupraz, Nakamura and Steinsson values a match in a way that "differs from the equations of the paper". The draft's own boxes say the Garga-Singh model is from the working paper, the Schmitt-Grohé-Uribe numbers are from book slides, the Abbritti-Fahr journal text has not been seen, the authors' code was read and not run, and nothing was confirmed with any author.

One of the claims I could check holds in the working-paper version (Hills, Nakata and Schmidt). That is not the same as holding in the journal. If one of the others is a working-paper typo corrected in print, the paper opens with a false statement about a named colleague's work. Two of the authors concerned are at Bruno's own university, so asking them is cheap and not asking would be noticed.

Fix: get the journal versions, write to the authors before posting, move the material to the appendix, and word it as "we use X, which reproduces their Table Y" in place of "the paper does not reproduce its numbers".

### F5. The PDF is visibly unfinished

Six grey "Open point" boxes are printed in the text. The title footnote says "First draft" and "Boxes mark open points". There are no keywords or JEL codes. The footnote sends the reader to a folder `letter/` that does not exist on the repository's default branch. An editor sees this on page one and page three.

Fix: close or delete every box, and merge the branch before the link is public.

## Referee-level findings

A referee would raise each of these in a first-round report. Several change what the abstract can say.

### R1. The level of the cycle is not one object across the designs, and the main score rewards guessing it

This is the objection I would lead with as a referee.

- The level is measured against the path without shocks. In a nonlinear model that mixes asymmetry with risk and steady-state wedges. In the lower-bound model the cycle has a mean of +0.19 with the bound and +0.23 without it. The code's own note says 0.17 of this is the effect of 2 percent trend inflation and "has nothing to do with the bound" (`qhp/hns.py`). The bound moves the mean by -0.04.
- The text contradicts this. The introduction says that with "a lower bound on the interest rate" the cycle "has a negative mean", and it quotes a level share of 11 percent "in the lower-bound model" as part of the main finding. Table 5 shows a positive mean, and a share of 14 percent in the twin without the bound.
- In the hysteresis designs the deviation from the no-shock path is not stationary. With the bound it drifts. In the strong-hysteresis design its mean across 300 series is -0.33 in the first quarter and -1.75 in quarter 304 (my computation). The "mean of the cycle" and the level share of 55 percent are functions of the sample length.
- Against the model gap, two plucking designs have a target that is nearly a constant (mean -1.28 with standard deviation 0.19, and -0.78 with 0.08). Relative errors there measure almost nothing but the constant.
- The later versions of Aiyar and Voigts subtract a constant from potential to remove the effect of uncertainty. The draft does not, and does not discuss it.

Because the level cannot be identified from one series in these designs (F3), an error measure that includes it ranks the repairs largely on a constant they cannot know. Fix: report the error with each series' mean error removed next to every relative error (the column exists as `sd_err`), define the level against the ergodic mean of the unconstrained twin where there is one, and drop or reword the lower-bound claims.

### R2. One trend process drives the filter ranking, and it is hard on Hamilton's filter

On the trend used for all structural designs, Hamilton's residual has a systematic profile over the sample. On 4,000 fresh symmetric series its mean error is -0.57 in the last quarter (standard error 0.05) and +0.24 in the middle. The stored results show the same in every design, including the symmetric ones (-0.54 in the linear collateral design, -0.58 in hysteresis without the bound).

Section 3's own designs show how much the trend matters at the end of the sample. The ratio of Hamilton's last-quarter error to that of the Hodrick-Prescott filter is 1.42 with this trend (3.34 against 2.35), 1.15 with a random-walk trend (2.78 against 2.42) and 1.00 with a straight line (2.34 against 2.33).

So "Hamilton's filter, which is not revised, is no more accurate than the others" (abstract) and "more than 10 percent above it in 14 of the 17 designs" are statements about one trend process, in 15 designs that share it. Hamilton (2018) argues for his filter on exactly the ground that the trend process is unknown.

Two smaller points. The claim that this trend is "the process under which the Hodrick-Prescott filter is the optimal linear smoother" needs a white-noise cycle and a smoothing parameter equal to the variance ratio. Here the cycle has persistence 0.92 and the ratio is about 2,800. And the error is scored against a cycle whose size Hamilton's filter does not target (his cycle has 1.1 to 2.3 times the true standard deviation), so correlation should be reported beside it.

### R3. The rules that choose the quantile are searched on one side only, and their false-alarm rate depends on the model

Both rules search quantiles of 0.5 and above. The code comment says this "presumes that slumps are the deep side". The paper states the grid and not the presumption. The two-sided version is in the result files and is worse where it matters:

| Design | Likelihood rule, 0.5 and above | Likelihood rule, both sides | Share of series with a choice below 0.5 |
| --- | --- | --- | --- |
| Collateral constraint | 1.09 | 1.17 | 33 percent |
| Collateral, linear | 1.10 | 1.17 | 35 percent |
| Statistical, linear | 1.09 | 1.16 | 38 percent |
| Lower bound, no bound | 1.01 | 1.06 | 64 percent |

Under symmetry the likelihood rule picks 0.8 or more in 2 to 4 percent of series of the calibrated design of Section 3 (`results/us/us_rule_null.csv`, not used in the paper), in 17 percent of the linear statistical design and in 29 percent of the linear collateral design. A rule whose size moves from 2 to 29 percent across symmetric models is not a test.

This undercuts the US result that the introduction advertises ("about three times as likely under plucking"). It is one likelihood ratio (31 against 11 percent), for an event defined after seeing what the rules did on the data, against one alternative. Against the paper's own calibrated symmetric design the ratio would be several times larger, which shows that the number is a property of the alternative chosen. The paper says the evidence is weak. It should then not be in the introduction.

The likelihood rule is the estimator of Bera, Galvao, Montes-Rojas and Park (2016) applied to a penalised fit. It should be cited, and the fact that it ignores serial dependence should be stated.

### R4. "A median fit helps at almost no cost" is oversold

In three skewed designs the median fit is worse than the Hodrick-Prescott filter once the mean error is removed: 1.02 and 1.015 in two wage-floor designs and 1.005 in statistical plucking. Its gain in those designs is a small shift of level (mean error 7.42 against 7.80). The mechanism the text gives ("the slump is measured as deeper") does not hold there. The paper itself reports that the median overstates skewness and that its gain disappears at the end of the sample (0.89 to 1.06). The abstract keeps only the good half.

### R5. "Rebuilt as published and checked" is stronger than Table 4 supports

- Several checks are loose: durations of 24.5 and 16.8 months against 27.4 and 18.3, a slope of 0.29 against 0.35, mean unemployment of 16.4 against 19.5, investment volatility of 3.43 against 3.81.
- The designs used are not the versions checked. The wage-floor designs use the exact wage, which gives mean unemployment of 13.1 percent where the source has 11.7. Table 4 shows the grid version.
- The wage-floor checks are against Table 9.4 of the authors' textbook (per `results/replication/checks.csv`). The paper cites the 2016 article.
- Shock processes are the author's own in the demand-shock wage-rigidity design, all three hysteresis designs, and the wage-floor transition matrix. The plucking designs at 3 and 4 percent inflation are the author's variants unless the source reports them.
- Two models are checked against figures "read by eye".
- The lower-bound solution finds no equilibrium on a wider grid and extrapolates in 1.6 percent of quarters (code note). A referee from that literature will want this in the text.

Fix: say "rebuilt from" and give one table of deviations from the source by design.

### R6. Filters and benchmarks a referee will ask for

- The Beveridge-Nelson filter of Kamber, Morley and Wong (2018), the boosted filter of Phillips and Shi (2021) and the modified Hamilton filter of Quast and Wolters (2022) are the current alternatives and are absent.
- The conclusion is that the level "cannot be repaired without a model", yet no model-based estimate is run. The Kim-Nelson filter on Kim-Nelson data, or the model average of Morley and Piger, is the natural benchmark.
- Every repair inherits a smoothing parameter of 1600 through the roughness match. Section 2.3 argues that the filter centres every decade on zero. The obvious first repair for that is a larger smoothing parameter, and it is never tried.

### R7. Section 8 reads as a pilot for another paper and cannot be reproduced from the repository

- scikit-learn is imported by `qhp/learned.py` and is not in `requirements.txt`. It is not pinned, so the three "training runs" may not reproduce.
- The paper gives "two hidden layers". The code has 256 and 128 units, 12 epochs, no validation set and no tuning record.
- Training and test series share the trend family. The training roughness is drawn from 0.02 to 0.09 and the test value is 0.043. Beating a Hodrick-Prescott filter fixed at 1600 is then partly knowing the trend and the persistence of the cycle. The fair benchmark is the unobserved-components filter or the optimal linear filter over the same quarters. It is missing from Table 12.
- With the model left out, the "13 of 17" includes ratios of 0.97, 0.98 and 0.99 with a standard error up to 0.04 and a run-to-run range of 0.10. The filter fails in four designs.
- On US data there is no truth, and the two networks disagree on the level (-0.88 against -0.39).
- Related work is missing, starting with Goulet Coulombe, "A Neural Phillips Curve and a Deep Output Gap" (JBES 2025), and the literature on inference trained on simulated models.

An editor short of space will ask for this section to be cut. Whether to keep it is Bruno's call. If it stays it needs the benchmark, the specification and a statement of what it adds to the argument.

### R8. The application is one series from one country on one data vintage

Section 6 ends without a conclusion and with an open-point box listing what is missing. For JAE and JMCB the application is the paper. Table 9 also contains an unremarked instability: the unobserved-components cycle has a standard deviation of 2.15 on the sample to 2019 and 0.89 on the sample to 2024.

### R9. What Proposition 2 is used for

Section 7.2 says recession depth is revised away "as the local centring of Proposition 2 implies". The identity implies no magnitude. The revision is the ordinary end-point problem of a two-sided filter. Section 2.3 says "Hamilton's filter is centred over the whole sample only", which my check supports, but it is silent on the Baxter-King filter, which centres windows about as tightly as the Hodrick-Prescott filter (see the propositions section).

### R10. Related literature is thin for a paper whose claim is about what filters assume

Missing and expected by a referee, from memory unless marked: King and Rebelo (1993), Cogley and Nason (1995), Harvey and Jaeger (1993), Ravn and Uhlig (2002), de Jong and Sakarya (2016), Sakarya and de Jong (2020, verified), Phillips and Shi (2021), Kamber, Morley and Wong (2018), Schüler (2018), Quast and Wolters (2022), Koenker, Ng and Portnoy (1994), Eilers (2003), Whittaker (1923), Bera et al. (2016), DeLong and Summers (1988), Sinclair (2010), Morley and Panovska (2020), Coibion, Gorodnichenko and Ulate (2018), Kohlscheen, Moessner and Rees (2024, verified), Goulet Coulombe (2025, verified). The docstring of `qhp/filters.py` already credits Whittaker, Koenker-Ng-Portnoy and Eilers. The paper does not.

The idea that output is at or below potential, so that gaps are negative on average, is old (Okun's potential, trend-through-peaks measures, DeLong and Summers). The sentence that a displaced level "is a third kind of asymmetry and falls outside" Sichel's taxonomy will draw an objection: a non-zero mean is a normalisation of the trend, not a property of the shape of the distribution.

### R11. Reporting of simulation uncertainty

- Interior errors are means of per-series root mean squared errors. End-of-sample errors are pooled. The paper does not say so, and Table 10 divides one by the other.
- Standard errors appear only as a maximum per table. Counts such as "13 of 17" and "8 of 17" carry no statement of how many differences exceed two standard errors.
- Table 10 rests on 300 series with standard errors up to 0.07 and 0.11. One entry shows the noise: the mean error in the linear statistical design is 0.54, where the 1,000-series file gives 0.22 with a standard error of 0.10. The last-quarter errors of the four filters are already stored for 1,000 series in `results/models/`.

### R12. The Hodrick-Prescott cycle is more skewed than the truth in several designs, with no explanation

Section 3 presents the loss of skewness after filtering as the finding of Psaradakis and Sola. Table 6 then shows the opposite in four designs: -1.54 against -1.16, -0.90 against -0.83, -1.83 against -1.56, and -0.40 against a true -0.04. The text notes "more skewed in others" and moves on. A referee will ask why. The likely answer is that the filter removes part of the persistent symmetric component and leaves the skewed one, and that deserves a sentence and a check.

## Polish

| No. | Where | Item |
| --- | --- | --- |
| P1 | Section 3, last paragraph | "The exception to the first statement is a straight-line trend" is wrong. The Hodrick-Prescott filter is not the lowest in 8 of 32 designs, including a Markov-switching row of Table 2 (5.79 against 5.95). The straight line is the exception to the "within 3 percent" statement |
| P2 | Introduction | Hamilton's filter "keeps the least of the skewness of the cycle in every published model" is not meaningful where the true skewness is zero. Section 4 restricts it to the skewed designs. Do the same here |
| P3 | Abstract | "to within 0.05 percentage points" reports an identity as a finding. Say that it holds by construction, exactly for the Hodrick-Prescott filter on the full sample |
| P4 | Sections 2.4 and 5 | Orphans: the expectile trend is introduced and never reported. The column "Abs.-abs. 300" comes from the dissertation and has no motivation in the paper |
| P5 | New appendix | Undocumented choices: Huber threshold (1.345 robust standard deviations of the Hodrick-Prescott cycle), elastic-net weights (squared part fixed at 800), the kernel estimate behind the mode rule, the two starting points and the rejection of unit-root fits in the unobserved-components filter (10 failed fits, undisclosed), and that the local-centring numbers come from 200 series |
| P6 | Repository | `letter/README.md` describes "the short version of the paper", lists 22 tests and none of the model or paper code. scikit-learn and the TeX build are not in the requirements |
| P7 | Appendix B | The two Aiyar-Voigts numbers are typed by hand, as the draft's own box says. They are also out of date (F1) |
| P8 | References | Aiyar and Voigts to the 2025 article. Cite the Schmitt-Grohé and Uribe textbook if its table is the check. The Abbritti-Fahr and Garga-Singh entries both carry pages 871-886. The second is confirmed. Look at the first again |
| P9 | Section 6 | The Kim-Nelson designs have 304 quarters. The sample to 2019Q4 has 284. "They have the length of our sample" holds only for the sample to 2024Q4 |
| P10 | Whole paper | 18 tables and 2 figures. There is no picture of the main point: a plucked series with the filter's trend running through it, and the window means of Section 2.3. Tables 5 to 8 could be two figures |
| P11 | Front matter | Keywords, JEL codes, acknowledgements. "We" with a single author is acceptable but check the journal's style |
| P12 | `qhp/filters.py` | The module text says a solver status other than "Solved" raises an error. The code also accepts "AlmostSolved" |

## Propositions 1 and 2: correctness and novelty

Both propositions are correct. Neither is new in a sense a journal would credit.

### Proposition 1 (centre)

The proof is right, including the two one-sided derivatives for the check function. The argument needs only that the penalty ignores a straight line, so it does not even need a convex penalty.

| Case | Where it already is |
| --- | --- |
| Squared fit, any smoothing parameter | Moment preservation of Whittaker-Henderson graduation: with differences of order two, the fitted values keep the sum and the first moment of the data. The Hodrick-Prescott filter is that method at order two |
| Squared fit, zero mean only | Appendix of Aiyar and Voigts (2019, 2025) |
| Check function, squared penalty | Theorem 3.1 of Yamada (2023), by the same argument: the intercept is not penalised. The draft says so |
| Check function, absolute penalty | Quantile smoothing splines, Koenker, Ng and Portnoy (1994). From memory, to be checked |
| General convex fit | One first-order condition. Standard for penalised M-estimation with an unpenalised null space |

What the draft can claim: nobody seems to have put the family in one statement for the business-cycle reader, and it organises the paper well. That is a lemma with credits, not "this paper shows".

### Proposition 2 (local centring)

The algebra is right. I checked the identity on 200 simulated series and it holds to machine precision.

For the Hodrick-Prescott filter it is one line from a known identity. The first-order condition gives, for interior dates,

```latex
\hat c_t = \lambda (1-L)^2 (1-L^{-1})^2 \hat x_t = \lambda (1-L)^4 \hat x_{t+2}
```

This is equation (7) of Hamilton (2018) rearranged, and it is in King and Rebelo (1993). Summing a fourth difference over a window leaves a third difference at each end. That is Proposition 2.

The statement has less content than it appears to. Set the window to start at the first quarter. The proposition then says that the smoothing parameter times the third difference of the trend at a date equals the running sum of the cycle up to that date. So for any window the proposition reads: the sum over the window is the running sum at its end minus the running sum before its start. That is true of every series.

The substance is whether the running sum stays small. The draft asserts it ("since the trend is smooth, its third differences are small"), but they are multiplied by 1600. The real reason is that the filter contains four differences, so its running sum is stationary for inputs integrated up to order three. That is the King-Rebelo and Cogley-Nason result. It is also simply what a high-pass filter does: a 40-quarter mean is a low frequency.

My numbers on the calibrated plucking design, largest absolute mean over any 40-quarter window, average over 200 series:

| Series | Largest 40-quarter mean |
| --- | --- |
| Hodrick-Prescott cycle | 0.26 |
| Baxter-King cycle | 0.38 |
| Hamilton cycle | 2.00 |
| True cycle, sample mean removed | 1.61 |

Two things follow. The Baxter-King filter centres windows almost as tightly, so the property is not special to the Hodrick-Prescott filter as the abstract and conclusion imply. And the text compares 0.26 with the uncentred range of the true cycle (-2.54 to -0.05). The fair comparison is with 1.61.

The proposition assumes a differentiable penalty, which rules out the one case where it has teeth. With an absolute-value penalty the same algebra with subgradients bounds every window sum by twice the smoothing parameter, for any data. That is the dual characterisation of the l1 trend filter in Kim, Koh, Boyd and Gorinevsky (2009), so it is not new either, but it is a real statement.

On novelty: I found no paper that writes the window identity in this form. Sakarya and de Jong (2020, Econometric Theory 36, 840-870) prove a neighbouring property (the cycle equals the filtered trend of the fourth difference of the series). The absence of a prior statement reflects how immediate the corollary is. "New to our knowledge" should go.

A version that would be a contribution: a bound on the variance of the window mean of the filtered cycle as a function of the smoothing parameter and the window length, set against the same quantity for a plucking process. That turns the remark into a result about how long a slump the filter can see.

## Desk prospects

As it stands the draft does not pass the desk at any of the four. The table gives my judgement after a fix pass that closes F1 to F5 and answers R1 to R3. The odds are my estimates from what each journal publishes, not data.

| Journal | After the fix pass | What decides it |
| --- | --- | --- |
| JEDC | Plausible, about even or a little better | Best fit. The journal publishes filter studies and work on nonlinear models, and seven models solved in one code base is an asset there. Needs the trend robustness of R2 and an honest replication table (R5) |
| JAE | Possible, below even | It published Psaradakis and Sola (2003), the closest methodological ancestor. It will want a real application (R8), the Beveridge-Nelson and model-based benchmarks (R6), and a data and code archive that runs. A likely referee works on asymmetric trend-cycle models and will press R1 and R6 |
| JMCB | Long shot, perhaps one in three | It published Hodrick-Prescott and Kim-Nelson, so the topic fits. It wants a short paper with a monetary-policy point. Aiyar and Voigts already made the policy-cost argument, and this paper has none |
| JBES | Unlikely, under one in six | It wants a method with properties. The propositions are known, the two rules are ad hoc and fail in several models, and there is no theory for them. Section 8 would have to become the paper, against Goulet Coulombe (2025) in the same journal |

The contribution that survives the literature is narrower than the abstract and is still a paper: across seven models of asymmetric fluctuations, how much of the filter error is level and how much is shape, which changes to the filter touch which part, and why the data in one series cannot choose. JEDC is where I would send that. If JEDC declines, Macroeconomic Dynamics and Studies in Nonlinear Dynamics and Econometrics are natural next stops, and the IMF Economic Review is the direct follow-up venue to Aiyar and Voigts.

Length and shape matter at the desk. Twenty-nine pages with 18 tables and a neural-network section that ends in an open-point box reads as a research log. A version of about 30 pages with 6 to 8 exhibits, one application section and Section 8 either cut to a page or developed properly would read as a paper.

## Suggested order for the fix pass

1. Read the published Aiyar and Voigts (2025) and rewrite the contribution paragraph, the related-work paragraph and Appendix B around it (F1).
2. Restate Propositions 1 and 2 as attributed lemmas, add the Baxter-King comparison, and remove the novelty claims from the abstract, introduction and conclusion (F2, R9).
3. Describe the construction of the series in Section 4.1 and run the structural designs on a second trend process, a random walk with drift at least, with fresh seeds per design (F3, R2).
4. Add the error with the mean removed beside every relative error, settle the definition of the level, and correct the lower-bound and hysteresis statements (R1, R4).
5. Report the rules on the two-sided grid, give their false-alarm rates under each symmetric design, and move the US likelihood ratio out of the introduction (R3).
6. Get the journal texts of the model papers, write to the authors about each discrepancy, and reword the replication findings (F4, R5).
7. Decide the fate of Section 8 (R7). This is a decision for Bruno.
8. Add the missing filters and one model-based benchmark, or state why they are out of scope (R6).
9. Literature, exhibits, appendix of implementation choices, repository clean-up, open-point boxes (R10 to R12, P1 to P12, F5).

Steps 1, 2, 4 and 5 need no new long runs: the columns are already in the result files. Step 3 is the only expensive one.

## Sources

Pages opened for this report:

- [Aiyar and Voigts (2025), IMF Economic Review 73(4), 1365-1397, RePEc record](https://ideas.repec.org/a/pal/imfecr/v73y2025i4d10.1057_s41308-024-00257-8.html)
- [Aiyar and Voigts, version of February 2022](https://congress-files.s3.amazonaws.com/2022-07/Negative_Mean_Output_Gap.pdf)
- [Aiyar and Voigts (2019), IMF Working Paper 19/183](https://www.imf.org/-/media/files/publications/wp/2019/wpiea2019183-print-pdf.pdf.md)
- [Yamada (2023), Empirical Economics 64, 1631-1645](https://link.springer.com/article/10.1007/s00181-022-02292-8)
- [Hamilton (2018), author's copy](https://econweb.ucsd.edu/%7Ejhamilto/hp.pdf)
- [Sakarya and de Jong (2020), Econometric Theory 36(5), 840-870](https://www.cambridge.org/core/journals/econometric-theory/article/abs/property-of-the-hodrickprescott-filter-and-its-application/41632EE575ECD4BC8D913C85113C7799)
- [Hills, Nakata and Schmidt, FEDS 2019-077](https://www.federalreserve.gov/econres/feds/files/2019077pap.pdf)
- [Whittaker-Henderson smoothing, Wikipedia](https://en.wikipedia.org/wiki/Whittaker%E2%80%93Henderson_smoothing) (moment preservation; a primary reference is still needed)

Search listings only, not opened: [Garga and Singh (2021), JME 117, 871-886](https://econpapers.repec.org/RePEc:eee:moneco:v:117:y:2021:i:c:p:871-886), [Canova (2025), Economic Journal 135(665), 59-80](https://ideas.repec.org/a/oup/econjl/v135y2025i665p59-80..html), [Dupraz, Nakamura and Steinsson (2025), JME 152](https://ideas.repec.org/a/eee/moneco/v152y2025ics0304393225000376.html), [Goulet Coulombe (2025), JBES 43(3), 669-683](https://ideas.repec.org/a/taf/jnlbes/v43y2025i3p669-683.html), [Kohlscheen, Moessner and Rees (2024), Kyklos 77(2), 351-370](https://ideas.repec.org/a/bla/kyklos/v77y2024i2p351-370.html).

The published Aiyar-Voigts article could not be opened. Other references named in this report without a link are from memory and need checking before they enter the bibliography.
