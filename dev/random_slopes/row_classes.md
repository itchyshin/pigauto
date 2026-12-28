# Classes and zero-heavy counts in several rows per species

Code: `R/row_classes.R`; noise on single cells in `src/row_model.cpp`; tests in `tests/testthat/test-row-classes.R`.

## Model

The model of `R/row_model.R` (effects, species value on the tree, species value off the tree, row) for latent values.

| trait | column(s) | rule |
|---|---|---|
| yes/no | 1 | yes when the latent value is above 0 |
| ordered | 1 | cut points; the first is 0, the others are free (log gaps, prior N(0, 1)) |
| unordered | one per class (1 with two classes) | exactly one column above 0 |
| zero-heavy count | yes/no for "not zero", and the log count, not measured at zero | |

The row SD of a class column is 1. Only classes that were measured are modelled. The limit is 24 columns.
Priors of the variances as for numeric traits, with scale 1 for a class column (prior SD of a level 2.5).

`impute()` and `multi_impute()` share `.cl_data()`, `.cl_fit()` or `.cl_run()`, and `.cl_walk()`.
The evidence comes from expectation propagation (EP), the draws of the covariances from the normal distribution
fitted to that target (`.fit_sampler()`), and the latent values from Gibbs sampling. Weighted draws as a fallback
were dropped: they passed in none of the tables where the fitted draws failed.
`impute()` averages over 500 draws with a fixed seed. The fit on the held-out check split uses the best values only.

When the draws with unordered classes do not settle, `.cl_run()` tries once more without the row correlations
among the columns of each unordered trait. If that fails too, `multi_impute()` stops and `impute()` returns the
fills with a warning.

`species_slopes` and `row_group` with these traits are refused. `gnn = TRUE` keeps the earlier route.

## Pilot: prior SD of the variances among species (100 tables per setting; 200 species unless said)

Brier score of the classes, lower is better. SD 2.5 against SD 1.

| setting | SD 2.5 | SD 1 | difference (SE) |
|---|---|---|---|
| base | .1575 | .1573 | -.0002 (.0001) |
| 50 species | .1750 | .1733 | -.0018 (.0005) |
| mostly one row | .1766 | .1757 | -.0008 (.0003) |
| 4% yes | .0455 | .0450 | -.0005 (.0001) |
| tree share near 0 | .1984 | .1984 | .0000 (.0001) |
| two yes/no | .1616 | .1616 | .0000 (.0001) |
| 3 unordered | .5134 | .5139 | +.0005 (.0002) |
| yes/no constant within species | .0327 | .0549 | +.0221 (.0016) |

Chosen before the final simulation: SD 2.5.

## Pilot: row correlations among the columns of an unordered trait

| 200 species | free | fixed at 0 |
|---|---|---|
| 3 classes, share right / Brier | .611 / .513 | .600 / .562 |
| 5 classes, share right / Brier | .499 / .643 | .496 / .665 |
| no tables made, 3 classes | 4 of 100 | 0 of 100 |
| no tables made, 5 classes | 6 of 100 | 4 of 100 |

So they stay free, and fixing them is the second attempt only.

The share of right classes is the check against the rules; the final numbers follow below.
