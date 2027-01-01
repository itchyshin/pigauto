# Coverage of the 95% intervals by number of species

Two traits with lambda 0.90 and 0.15, correlation 0.5, 25% missing at random (31 December 2026, development version after 0.15.0).
"Exact" uses the true lambda and variances. Monte Carlo standard errors are by table.

| Species | Tables | Exact | `impute()` | Mean width relative to exact |
|--:|--:|--:|--:|--:|
| 64 | 1,500 | 95.13% (0.10) | 94.56% (0.12) | 1.031 |
| 128 | 1,500 | 94.93% (0.07) | 94.89% (0.08) | 1.021 |
| 256 | 1,000 | 95.10% (0.06) | 95.13% (0.07) | 1.014 |
| 512 | 500 | 95.03% (0.06) | 95.08% (0.06) | 1.008 |

With 64 species, intervals from 100 draws of `multi_impute()` (mean plus or minus 1.96 standard deviations) held 94.18% (0.13), so they do not remove the shortfall.
An independent test of 0.15.0 (2,000 tables, 64 species) found 94.60%. With the exact filled values it was 95.10%, and with the exact widths 94.64%.
So the shortfall comes mostly from estimating the model from few species, and it is gone by about 128 species. The intervals were not widened.

A follow-up by the same tester (0.15.0, 2,000 tables, 64 species, one trait with gaps) fixed groups of parameters at their true values and refitted the rest, keeping pigauto's widths.
Coverage rose from 94.60% to 94.80% with both lambdas known, to 94.74% with both covariances known, to 95.00% with both groups, and to 95.06% with the means known too.
No single parameter explains the shortfall. An independent fit of the same likelihood gave the same filled values, so this is no sign of a coding error.
