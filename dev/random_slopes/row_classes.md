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

## First verdict (2026-12-28, code of commit c4163250)

200 tables per setting (60 with 1,000 species, about 100 with 5 classes), 200 species unless said, against the
earlier `impute()`. Missing cells depend on the numeric trait.

| trait | share of gaps right, new / earlier | Brier, new / earlier |
|---|---|---|
| yes/no (200 species) | .761 / .751 | .160 / .166 |
| ordered, 3 levels | .615 / .601 | no probabilities from `impute()` |
| 3 unordered classes | .610 / .602 | .513 / .527 |
| 5 unordered classes | .498 / .496 | .644 / .645 |
| zero-heavy: zero or not | .776 / .766 | log RMSE of the count .855 / .841 (worse, SE of the difference .007) |

Calibration of the class probabilities is within .02 in every bin (earlier: .05). `impute()` and `multi_impute()`
differ by what 20 tables explain.

95% intervals of the draws hold the value of the simulation (x, yes/no, ordered): 92 to 98% at 200 species;
91 to 99% at 50 species; 84 to 98% at 1,000 species (50 tables only).

Fixed after this verdict (2026-12-28, commit 52e258ff): `multi_impute()` stopped in 40 of 199 tables (1 in 5)
where a yes/no trait never differs within a species. Such a trait holds its row SD and correlations fixed, but the
slope of the target treated them as free. With the held values taken out of the free parameters, tables are made
in 200 of 200.

Not met:

- Against long chains of data augmentation, tree shares and cut points differ by more than the .1 SD asked
  for, most with mostly one row per species (cut point: .25 SD beyond the chains' own difference, SD ratio .81).
  Only 17 of 32 pairs of those chains passed their own check.
- The numeric trait is filled a little worse beside unordered classes (RMSE +.003, SE .001).

Not checked: whether a regression on the filled tables has the right coverage. The interval holds the
estimate from the same table's full data in 98 to 100%, but that regression ignores the tree.
