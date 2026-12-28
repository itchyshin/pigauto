# pigauto 0.14.0: what is better than 0.13.0 (draft, 28 December 2026)

## `impute()`, same simulated tables, defaults of each version

200 tables of 100 species per row (8 tables of 3,000 species in the last), three measured traits, one core. Script: `compare_0.13.0.R`.
The values have a standard deviation of about 1.

| Kind of table | Error (RMSE) 0.13.0 | 0.14.0 | 95% intervals hold, 0.13.0 | 0.14.0 |
|:--|--:|--:|--:|--:|
| Gaps at random | 0.490 | 0.475 | 90.9% | 95.2% |
| Gaps depend on a related trait | 0.521 | 0.479 | 81.7% | 95.0% |
| A whole clade missing | 0.686 | 0.686 | 79.7% | 95.1% |
| Traits follow the tree differently | 0.586 | 0.532 | 89.2% | 95.0% |
| With a yes/no trait and classes | 0.495 | 0.469 | 90.1% | 95.5% |
| Three rows per species, a covariate | 0.834 | 0.607 | 96.7% | 94.7% |
| 3,000 species | 0.439 | 0.439 | 96.2% | 94.8% |

- Shift when gaps depend on a related trait: -0.064 before, 0.007 now.
- Correct classes in the fifth row: 65.5% before, 66.9% now.
- Time with 3,000 species: 22 s before, 1.3 s now. With 100 species about 1 s before and 0.7 s now; with a yes/no trait and classes 2.0 s before and 2.7 s now.

## `multi_impute()`, 40 completed data sets, one row per species, 3 traits, 2 cores

| Species | MCMC (default of 0.13.0) | AI-REML (default of 0.14.0) |
|--:|--:|--:|
| 200 | 240 s | 0.3 s |
| 1,000 | 737 s | 0.7 s |
| 5,000 | 4,545 s | 3.4 s |

Before release: repeat both tables with the final version.
