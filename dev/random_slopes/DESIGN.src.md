# Random slopes in pigauto: design

Status: for a decision (G1). No package code has been changed. Numbers in this file are filled in by `render.R` from the simulation files.

@@SUMMARY@@

## 1. The model

One table, many rows per species. Row j of species i, trait k. A covariate x is split into its species mean xbar and the rest, w = x - xbar.

    y_ijk = mu_k + g_k xbar_i + beta_k w_ij + a_ik + b_ik z_ij + c_group(ij),k + e_ijk

    u_i = (a_i1 .. a_iK, b_i1 .. b_iK)                    levels and slopes of all traits of species i
    vec(U) ~ N(0, Sigma_tree %x% R + Sigma_non %x% I)     R: tree correlation, I: independent species
    c_g ~ N(0, Sigma_group),   e_ij ~ N(0, W)             W: covariance of traits within a row

A species slope is one more latent column of the species. Everything the joint model does for levels (tree part, non-tree part, correlation with other columns) then holds for slopes.

| Type | Term |
|---|---|
| 1. Common within-species slope, apart from the between-species slope | `beta_k` and `g_k` |
| 2. Slopes that follow the tree | slope block of `Sigma_tree` |
| 3. Slopes that differ among species without the tree | slope block of `Sigma_non` |
| 4. Slopes that go with levels | off-diagonal blocks of `Sigma_tree` and `Sigma_non` |
| 5. The covariate has gaps | see section 7; not built |

**z is w or x.** With z = w, `a_i` is the level of a species at its own mean of x. With z = x it is the level at x = 0. These are different models when species differ in xbar. Ed's model uses x. The user names one.

### General form for more levels

Split x into one part per level: species, population, individual, row. Each part gets its own fixed slope. Units nested in a species (populations, individuals) hang under the species as extra tips of the tree, each with its own covariance matrix for levels and slopes. The same pass then covers them. This follows from the algebra; it has not been coded.

A slope can be estimated well only for units above the level at which its x varies. A species has one xbar, so a non-tree slope on xbar shows up only as level variance that changes with xbar; we do not rely on that. A tree slope on xbar can be estimated in principle, because relatives share it.

## 2. How it is computed

With W given, all that the rows of species i say about u_i is

    Lambda_i = sum_j Z_j' W^-1 Z_j        eta_i = sum_j Z_j' W^-1 (y_j - fixed effects)

where Z_j uses only the traits measured in row j. A species with no row has Lambda_i = 0. One pass from the tips to the root and back gives the exact restricted likelihood, the fills and one exact draw. The time grows in proportion to the number of species.

- **W** is estimated together with everything else. If it were fixed first, the spread of slopes would be counted as row scatter.
- **Group effect.** Group columns are added next to the fixed effects, with a penalty 1/variance. This is the exact crossed random effect. It replaces the separate, approximate step in the plan.
- **Checks.** Likelihood against brute force: gate A1 (levels, slopes, one and two traits, species with 0 and 1 row). `lme4`: gate A1. Group effect: gate A4.

## 3. What can be estimated, and with how much data

Let SS_i be the sum of squares of w in species i, and s2 the row variance.

| Quantity | What it needs |
|---|---|
| Common slope | rows where x varies within species |
| Slope of one species | its own SS_i; it is pulled to the mean (or to relatives) by the factor v / (v + s2 / SS_i) |
| Slope variance | many species with two or more different x. A species with one row, or constant x, says nothing about it |
| Tree against non-tree part of the variance | many species, and long shared branches. The total is known better than the split |
| Slope with level | as slope variance, and more species |

The common slope is less certain when slopes follow the tree, because relatives are not independent. A model without tree slopes then reports an SE that is too small.

**When there is too little data**

| Case | What the package does |
|---|---|
| x varies within fewer than 10 species that have the trait | no species slopes; the common slope is used; a message says so |
| x varies within 10 species or more, estimate of the variance near zero | slopes stay in the model. Draws take values from zero up |
| Tree and non-tree part cannot be separated | both stay; the total is printed first, the split with a note |
| Species without rows | tree part of the slope from relatives; the interval includes the non-tree part |

The limit of 10 species is a choice, not a result. It matches the least degrees of freedom the package already asks for (`.row_se_min_df`).

## 4. Results of the simulation

@@RESULTS@@

## 5. Three routes

@@ROUTES@@

## 6. Filled tables

One draw is: variances from their posterior (zero allowed), fixed and group effects, u for all species in one pass, then every gap in a row given the traits measured in that row. Species values are drawn for measured species too; today's draws keep them fixed. `with_imputations()` and `pool_mi()` stay as they are.

@@TABLES@@

**What filled tables can and cannot do for Ed.** If only the response has gaps and the covariates are complete, the measured rows already hold all the information about the slope (given the same model, and gaps that depend only on measured values). Filled tables then add noise and no information. They help when another trait in the same row is measured: 3,679 of the 4,093 records without wing length have body mass.

The model used to fill must be at least as rich as the analysis. A table filled with one common slope pulls the slope variance down. A species slope in the analysis needs species slopes in the filling.

## 7. A covariate with gaps (type 5), not built

If x itself has gaps, y contains slope times x, a product of two unknowns. That is not normal, and x cannot simply be one more column of the table with its slope varying by species. Given the slopes it is normal again, so the way in is to alternate: draw the gaps in x given the slopes, then the slopes given x. The package will stop with a clear message when a covariate named for species slopes has gaps.

## 8. How the user asks for it

    options(pigauto.mar_shift = TRUE)                       # the joint model, as now
    impute(traits, tree, species_col = "species", covariates = cov,
           species_slopes = "year", slope_x = "within",     # or "raw"
           row_group = "src")
    multi_impute(..., same arguments)

- All three arguments are off by default. Without them nothing changes.
- With them, but without the joint model, or with a trait that is not numeric, the function stops and says why.
- Printed: the common slope with SE; the slope variance (total, tree, non-tree); its correlation with the level; the number of species that carry information.

## 9. Building it

The model is one new compiled function next to the present engine. It is used only when slopes, a group, or filled tables for repeated rows are asked for. The present engine is not edited, so results without these arguments cannot change (gate C0 tests this).

| Step | What |
|---|---|
| 1 | The pass in C++ with exact gradients; tests against brute force |
| 2 | Filled tables for repeated rows, one common slope |
| 3 | Species slopes in `impute()` and in filled tables |
| 4 | Group effect |
| 5 | Help, article, checks, 2,000 tables in each of six settings |

The parameter count grows with the square of the number of traits (K traits, one slope: 2K(2K+1) + K(K+1)/2). Without exact gradients two traits took up to 16 seconds in the pre-run. Steps 1 to 3 are tested with up to six traits; the limit will be stated in the help.

## 10. Limits

@@LIMITS@@
