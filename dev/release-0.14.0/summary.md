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
| With a yes/no trait and classes | 0.495 | 0.469 | 90.1% | 95.5% |
| Three rows per species, a covariate | 0.834 | 0.607 | 96.7% | 94.7% |
| 3,000 species | 0.439 | 0.439 | 96.2% | 94.8% |

- Shift when gaps depend on a related trait: -0.064 before, 0.007 now.
- Correct classes in the fifth row: 65.5% before, 66.9% now.
- Time per table, same script on a busy server, so only a guide: 3,000 species 22 s before and 1.1 s now; 100 species about 1 s before and
  0.5 s now; with a yes/no trait and classes 2.0 s before and 1.9 s now.
- Repeated on 28 December with the final code: the same errors and coverage to three decimals.

## `multi_impute()`, 40 completed data sets, one row per species, 3 traits, 2 cores

| Species | MCMC (default of 0.13.0) | AI-REML (default of 0.14.0) |
|--:|--:|--:|
| 200 | 240 s | 0.3 s |
| 1,000 | 737 s | 0.7 s |
| 5,000 | 4,545 s | 3.4 s |

Before release: repeat this second table with the final version on a quiet server.

## Classic, Sparse Joint and the new model

- "Classic" was the model of 0.13.0 and earlier. It is now `trait_model = "older"`, gives a warning, and goes in the next version.
- "Sparse Joint" was a separate preview build for large trees. It is no longer needed.
- 0.14.0 has one joint model for every size of tree. It works along the branches of the tree, so it never builds the full
  species-by-species matrix. Nothing has to be switched on, and it does not change method when a tree gets large.

## New in 0.14.0

- `impute()` and `multi_impute()` use the same model for every table.
- Yes/no, ordered and unordered classes and zero-heavy counts work with several rows per species, in both functions.
- Compositions are part of the joint model.
- Each gap has its own 95% interval. Before, all gaps of a trait had the same width.
- `threads` limits the processor cores (2 unless you ask for more).
