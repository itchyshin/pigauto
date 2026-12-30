# pigauto 0.14.0: what is better than 0.13.0 (28 December 2026)

## `impute()`, same simulated tables, defaults of each version

200 tables of 100 species per row (8 tables of 3,000 species in the last), three measured traits, one core. Script: `compare_0.13.0.R`.
The values have a standard deviation of about 1.

| Kind of table | Error (RMSE) 0.13.0 | 0.14.0 | 95% intervals hold, 0.13.0 | 0.14.0 |
|:--|--:|--:|--:|--:|
| Gaps at random | 0.490 | 0.475 | 90.9% | 95.2% |
| Gaps depend on a related trait | 0.521 | 0.479 | 81.7% | 95.0% |
| A whole clade missing | 0.686 | 0.686 | 79.7% | 95.1% |
| Traits follow the tree differently | 0.586 | 0.532 | 89.2% | 95.0% |
| With a yes/no trait and classes | 0.495 | 0.468 | 90.1% | 95.7% |
| Three rows per species, a covariate | 0.834 | 0.607 | 96.7% | 94.7% |
| 3,000 species | 0.439 | 0.439 | 96.2% | 94.8% |

- Shift when gaps depend on a related trait: -0.064 before, 0.007 now.
- Correct classes in the fifth row: 65.5% before, 66.9% now.
- Time per table, same script on a busy server, so only a guide: 3,000 species 22 s before and 1.1 s now; 100 species about 1 s before and
  0.5 s now; with a yes/no trait and classes 2.0 s before and 1.9 s now.
- Repeated on 28 December with the final code: the same errors and coverage, except for the row with classes, which shows the new values (K - 1 columns).

## AI-REML and MCMC times in both functions (final code, 28 December 2026)

Seconds, 2 threads, simulated numbers with 25% missing; `multi_impute()` makes 40 completed data sets. Totoro, few other jobs. Script:
`tmg.R` in the Totoro folder `rowsreml/tmfinal`.

Four rows per species:

| Species x traits (covariates) | `impute()` AI-REML | `impute()` MCMC | `multi_impute()` AI-REML | `multi_impute()` MCMC |
|:--|--:|--:|--:|--:|
| 200 x 3 | 0.4 | 1.3 | 0.4 | 1.2 |
| 200 x 5 | 0.9 | 4.3 | 0.7 | 4.1 |
| 200 x 5 (4) | 1.9 | 20.9 | 1.4 | 20.3 |
| 200 x 8 | 3.3 | 25.6 | 2.8 | 25.1 |
| 1,000 x 3 | 1.3 | 5.4 | 1.4 | 5.3 |
| 1,000 x 5 | 3.3 | 15.5 | 3.2 | 15.4 |
| 1,000 x 8 | 11.8 | 61.5 | 11.4 | 67.8 |

One row per species, three traits (`multi_impute()`; MCMC was the default of 0.13.0; the MCMC times for 1,000 and 5,000 species are from
an earlier run with the same design):

| Species | AI-REML | MCMC |
|--:|--:|--:|
| 200 | 0.2 | 239 |
| 1,000 | 0.7 | 737 |
| 5,000 | 3.5 | 4,545 |

Twenty completed data sets for 100,000 species: two numbers 28 s; two numbers, a count and a three-class trait 3 minutes (measured before the draws with classes used chains; 23 minutes in 0.14.0 as released).

Class traits, AI-REML only (two numbers and one class trait, 2 threads, 40 completed data sets, final code):

| Species, rows each | Class trait | `impute()` | `multi_impute()` |
|:--|:--|--:|--:|
| 200, 1 | yes/no | 0.6 | 0.5 |
| 200, 1 | three classes | 1.2 | 0.8 |
| 1,000, 1 | yes/no | 1.1 | 1.3 |
| 1,000, 1 | three classes | 1.8 | 1.8 |
| 200, 3 | yes/no | 2.8 | 0.9 |
| 200, 3 | three classes | 5.6 | 1.4 |
| 1,000, 3 | yes/no | 12.8 | 3.9 |
| 1,000, 3 | three classes | 26.9 | 7.7 |

With 100 species or fewer and class traits, `multi_impute()` uses exact steps and is slower: 12 to 41 s for 80 species with 10 or more
columns, against 3 to 7 s for `impute()`.

## Classic, Sparse Joint and the new model

- "Classic" was the model of 0.13.0 and earlier. It is now `trait_model = "older"`, gives a warning, and goes in the next version.
- "Sparse Joint" was a separate preview build for large trees. It is no longer needed.
- 0.14.0 has one joint model for every size of tree. It works along the branches of the tree, so it never builds the full
  species-by-species matrix. Nothing has to be switched on, and it does not change method when a tree gets large.

## New in 0.14.0

- `impute()` and `multi_impute()` use the same model for every table.
- Yes/no, ordered and unordered classes and zero-heavy counts work with several rows per species, in both functions.
- Compositions are part of the joint model.
- By default, each gap in a number, count, proportion or ordered class has its own 95% interval. Before, all gaps of a trait had the same width.
- `threads` limits the processor cores (2 unless you ask for more).
