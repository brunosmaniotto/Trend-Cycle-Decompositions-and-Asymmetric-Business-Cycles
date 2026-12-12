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
