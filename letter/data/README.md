# Data

`us_gdp_cbo.csv`, quarterly, 1949Q1 to 2024Q4, 304 observations.

| Column | FRED series | Content |
| --- | --- | --- |
| `gdpc1` | GDPC1 | Real GDP, billions of chained 2017 dollars, seasonally adjusted annual rate (BEA) |
| `gdppot` | GDPPOT | Real potential GDP, billions of chained 2017 dollars (CBO) |
| `usrec` | USREC | NBER recession indicator in the last month of the quarter |

Vintage: downloaded from FRED on 2026-03-06 by `code/empirical_analysis/cbo_comparison.py`
of the dissertation pipeline. The three columns are copied without change from that run's
`output/results/cbo_comparison_gaps.csv`. `gdpc1` agrees exactly with the `GDPC1` column of
the same run's `data/processed/fred_data_processed.csv` on the 260 quarters the two share.

The file is committed so that the letter's U.S. numbers do not depend on the day FRED is
queried. To update it, download the three series again and record the new date here.

`g7_gdp_oecd.csv`, quarterly, 1947Q1 to 2026Q3 (the United States; the United Kingdom from
1955Q1, Germany, France, Italy and Japan from 1960Q1, Canada from 1961Q1).

Real GDP from the OECD Quarterly National Accounts, expenditure approach: gross domestic
product (B1GQ), chain-linked volume rebased, US dollars at fixed purchasing-power parities,
seasonally adjusted, annual levels, millions. Germany before 1991 is the OECD's own linked
series. Downloaded on 2026-12-13 with

    curl -H "Accept: application/vnd.sdmx.data+csv; charset=utf-8" -o g7_usd.csv "<URL in qhp/countries.py>"

and turned into the tracked file by `qhp.countries.build("g7_usd.csv")`. The growth rate of
the US column agrees with `gdpc1` above to seven decimals over 1961Q1 to 2019Q4.

`us_gdp_vintages.csv`, quarterly, 292 rows (1947Q1 to 2019Q4) by 113 columns.

Each column is the first vintage of real GDP (ALFRED series GDPC1) that contains a given
quarter, for the quarters 1991Q4 to 2019Q4. The column name is `<last quarter>_<vintage date>`,
and the vintage date is the month-end ALFRED date at which that quarter first appears. The
levels are in the chained dollars of each vintage, so columns are not comparable in level and
enter the code as logs. 101 vintages start in 1947Q1 and twelve (dated between January 1992 and
January 2000) in 1959Q1 or 1959Q3. Downloaded on 2026-12-13 from the
public ALFRED graph download (`alfredgraph.csv` with a `vintage_date`, no key), one month-end
vintage at a time from 1991-12 to 2020-01, and turned into the tracked file by
`qhp.usvintages.build(<folder with the downloads>)`.

`us_unrate_indpro.csv`, quarterly, 1919Q1 to 2026Q4 (industrial production to 2026Q3, the
unemployment rate from 1948Q1 to 2026Q3 with 2025Q4 empty).

| Column | Source series | Content |
| --- | --- | --- |
| `unrate` | BLS LNS14000000 (FRED: UNRATE) | Unemployment rate, percent, seasonally adjusted, average of the three months |
| `indpro` | Board of Governors G.17, B50001 (FRED: INDPRO) | Industrial production, total index, 2017 = 100, seasonally adjusted, average of the three months |

Downloaded on 2026-12-13 from the two agencies, because FRED refused scripted requests from the
machine that day: industrial production from
`https://www.federalreserve.gov/releases/g17/ipdisk/ip_sa.txt`, and the unemployment rate from the
public BLS interface (`https://api.bls.gov/publicAPI/v1/timeseries/data/`, eight requests of ten years,
no key). `python -m qhp.usother build <folder>` turns the downloaded files into the tracked file. A
quarter with a month missing is left empty, which is the case of 2025Q4 for the unemployment rate.
On the 260 quarters from 1960Q1 to 2024Q4 both columns agree with the `UNRATE` and `INDPRO` columns of
the dissertation's `data/processed/fred_data_processed.csv` (downloaded from FRED on 2026-03-06): the
unemployment rate exactly, and the log change of industrial production to four decimals.
