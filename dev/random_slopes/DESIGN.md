# Random slopes in pigauto: design

Status: approved by Shinichi, 26 December 2026 (G1). All five steps are to be built. Numbers in this file are filled in by `render.R` from the simulation files.

**In short**

- **Recommended:** add species slopes to the joint model. The test version recovers slopes and their variance, and its fills are better.
- **Not the network, as it is now.** With `gnn = TRUE` the filled species slopes are further from the truth than one common slope for all species.
- **Not BACE for now.** BACE 1.0.6 stops with an error when asked for random slopes. MCMCglmm, which BACE uses, gives the same answers as our test version when called directly, so nothing is wrong with that model.
- **The interval of the common slope comes from draws.** When slopes follow the tree, the plain interval (estimate plus or minus 1.96 SE) holds 89% of the time, because it treats the variances as known. The interval from draws holds 93%. The limit is 93%.
- **Its price:** when slopes do not follow the tree, or do not differ, the interval from draws is too wide (100% and 100%).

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

**z is w or x.** With z = w, `a_i` is the level of a species at its own mean of x. With z = x it is the level at one fixed value of x. These are different models when species differ in xbar. Ed's model uses x. The user names one. For z = x the overall mean of x is subtracted first. The model is the same, but without this step a covariate such as year (about 2000) makes level and slope almost perfectly correlated and the fit fails. Level variance and level-slope correlation are then reported at the mean of x.

**What the common slope means.** `beta` is the value at the root of the tree, not the average of the species in the table. When slopes follow the tree these two differ, and the first is less certain.

### General form for more levels

Split x into one part per level: species, population, individual, row. Each part gets its own fixed slope. Units nested in a species (populations, individuals) hang under the species as extra tips of the tree, each with its own covariance matrix for levels and slopes. The same pass then covers them. This follows from the algebra; it has not been coded.

A slope can be estimated well only for units above the level at which its x varies. A species has one xbar, so a non-tree slope on xbar shows up only as level variance that changes with xbar; we do not rely on that. A tree slope on xbar can be estimated in principle, because relatives share it.

## 2. How it is computed

With W given, all that the rows of species i say about u_i is

    Lambda_i = sum_j Z_j' (W_oo)^-1 Z_j        eta_i = sum_j Z_j' (W_oo)^-1 (y_j - fixed effects)

where o is the set of traits measured in row j, Z_j has only those traits, and W_oo is that block of W. A species with no row has Lambda_i = 0. One pass from the tips to the root and back gives the exact restricted likelihood, the fills and one exact draw. R is the correlation matrix from the tree, scaled by the depth of each tip as in the present engine, so trees with tips of different depth keep one slope variance. The time grows in proportion to the number of species, and with the square of the number of fixed-effect and group columns.

- **W** is estimated together with everything else. If it were fixed first, the spread of slopes would be counted as row scatter.
- **Group effect.** Group columns are added next to the fixed effects, with the penalty `Sigma_group^-1` for each group (1/variance for one trait). The likelihood also gets the matching determinant term, and a group variance of zero is allowed. For one trait, likelihood and fills equal brute force. Not yet shown: recovery of the group variance, and two traits with gaps. Step 4 tests both. It replaces the separate, approximate step in the plan. Ed has 47 groups; the help will state a limit for the number of groups.
- **Checks.** Likelihood against brute force: gate A1 (levels, slopes, one and two traits, species with 0 and 1 row). `lme4`: gate A1. Group effect: gate A4.

## 3. What can be estimated, and with how much data

For species i, let SS_i be the sum of squares of x around its mean, over the rows in which the trait is measured. Let s2 be the row variance and v the slope variance that relatives do not explain.

| Quantity | What it needs |
|---|---|
| Common slope | rows where x varies within species |
| Slope of one species | its own SS_i; it is pulled to the mean (or to relatives) by about v / (v + s2 / SS_i) |
| Slope variance | many species in which x varies. To tell a non-tree slope variance from row noise, some species need three or more measured rows, or the spacing of x must differ among species. A tree part can also be learned from relatives that resemble each other |
| Tree against non-tree part of the variance | many species, and long shared branches. The total is known better than the split |
| Slope with level | as slope variance, and more species |

The common slope is less certain when slopes follow the tree, because relatives are not independent. A model without tree slopes then reports an SE that is too small.

**When there is too little data**

| Case | What the package does |
|---|---|
| x varies in fewer than 10 species, or slope variance and row noise cannot be told apart (all species have two rows with the same spacing) | no species slopes; the present joint model with one common slope is used; a message says so |
| Otherwise, estimate of the variance near zero | slopes stay in the model. Draws take values from zero up |
| Tree and non-tree part cannot be separated | both stay; the total is printed first, the split with a note |
| Species without rows | tree part of the slope from relatives; the interval includes the non-tree part |

We chose the limit of 10 species; the simulation did not set it. Below 50 species in which x varies, a caution is printed.

## 4. Results of the simulation

56 settings; 120 tables each (100 for MCMCglmm, about 20 to 30 for the network and BACE). The true common slope is 0.5. All tables: `results/tables.md`.

**Slope variance 0.20, following the tree (8 settings)**

| | Joint model now, one common slope | `lme4` random slopes | Joint model with slopes | MCMCglmm |
|---|---|---|---|---|
| Error of species slopes, measured species | 0.39 | 0.30 | 0.24 | 0.24 |
| Error of species slopes, species without rows | 0.39 | 0.39 | 0.28 | 0.28 |
| Error of fills, measured species | 0.94 | 0.91 | 0.87 | 0.87 |
| Error of fills far from the species mean of x | 1.15 | 1.06 | 0.97 | 0.96 |
| 95% intervals of fills hold, measured species | 94.6% | 94.3% | 94.1% | 94.8% |
| Common slope, mean | 0.51 | 0.50 | 0.51 | 0.51 |
| Common slope, 95% interval holds | 39% (SE worked out here) | 49% | 89% | 92% |
| Slope variance, mean | none | not comparable | 0.20 | 0.22 |

**The gain depends on how slopes differ**

| Slopes of species | Error of fills, measured species: one common slope, then with slopes | Error of fills, species without rows | Error of species slopes, measured species |
|---|---|---|---|
| Differ, follow the tree | 0.945, then 0.870 | 1.148, then 1.114 | 0.39, then 0.24 |
| Differ, do not follow the tree | 0.971, then 0.915 | 1.166, then 1.171 (no gain) | 0.45, then 0.33 |
| Do not differ | 0.808, then 0.814 | 1.073, then 1.076 | 0.04, then 0.08 (worse) |

**Tree part and non-tree part are both fitted.** With only a tree part, slopes that do not follow the tree get a variance of 0.40 instead of 0.20. With only a non-tree part, the plain interval of the common slope holds 48% when slopes follow the tree. With both parts nothing goes badly wrong.

**Interval of the common slope**

| Slope variance 0.20 | Estimate plus or minus 1.96 SE | From draws |
|---|---|---|
| Follows the tree, 50 species | 86% | 93% |
| Follows the tree, 200 species | 91% | 94% |
| Does not follow the tree | 97% | 100% |

Four chains per table. They agreed and were long enough in 99% of the tables in the first two rows, and in 84% of the tables with 50 species and one or two rows. About 4 to 10 seconds per table.

**Network** (12 settings with 200 species and slope variance 0.20; each method over its own tables, from the same settings):

| | One common slope | `gnn = TRUE` | `gnn = TRUE`, given w and xbar | Joint model + network | `lme4` |
|---|---|---|---|---|---|
| Error of species slopes, measured species | 0.42 | 0.50 | 0.45 | 0.41 | 0.30 |
| Mean filled slope (truth about 0.49) | | 0.22 | 0.33 | 0.50 | 0.49 |

The network missed its limits in all three versions (gate N1). It trains on three quarters of the measured values, which lowers what it could reach.

**Little data**

| Setting | True slope variance | Joint model with slopes, mean |
|---|---|---|
| 20 species, 3 rows | 0.20 | 0.31 |
| 20 species, 8 rows | 0.20 | 0.22 |
| 50 species, 1 or 2 rows | 0.20 | 0.37 |
| 200 species, 1 or 2 rows | 0.20 | 0.21 |

With few species and few rows the variance comes out too high. Below 50 informative species the package will print a caution.

**Table shaped like Ed's** (200 species, uneven rows, raw x, two traits, 20 groups):

| | Joint model now | Joint model with slopes |
|---|---|---|
| Error of species slopes | 0.42 | 0.22 |
| Error of fills, other trait measured in that row | 0.71 | 0.63 |
| Error of fills, other trait not measured in that row | 0.87 | 0.76 |
| Error of fills, species with no value of either trait | 1.32 | 1.25 |

Groups were fixed effects here. The random group effect has been tested for exactness only.

## 5. Three routes

| Route | What we found | Verdict |
|---|---|---|
| Joint model with slope columns | Recovers slopes and variance; exact and fast (0.7 s for 200 species with 8 rows; 30 s for the table like Ed's) | **Build this** |
| Network | Does not capture species slopes, takes about 289 s, gives no slope or SE | Do not use for slopes |
| BACE | Refuses random slopes today. The model itself works in MCMCglmm | Useful later as an outside check |

## 6. Filled tables

One draw is: variances from their posterior (zero allowed), fixed and group effects, u for all species in one pass, then every gap in a row given the traits measured in that row. Species values are drawn for measured species too; today's draws keep them fixed. The draws come from four chains. They are released only if the chains agree (R-hat below 1.05) and are worth at least 200 independent draws for the slope variance and the common slope. If not, the function runs longer and then stops with a message. The code of `with_imputations()` and `pool_mi()` stays; their help changes. They pool the common slope. They do not pool the slope variance: for that the user takes the values printed by `impute()`.

20 filled tables per data set, slope variance 0.20 following the tree (8 settings). Each table was analysed with estimate plus or minus 1.96 SE and pooled:

| | Full data | Measured rows | Filled with species slopes | Filled with one common slope |
|---|---|---|---|---|
| Common slope, mean | 0.50 | 0.51 | 0.50 | 0.51 |
| 95% interval holds | 91% | 89% | 90% | 73% |
| Slope variance, mean (truth 0.20) | 0.19 | 0.20 | 0.21 | 0.09 |

Filling with one common slope loses about half of the slope variance. Filling with species slopes does as well as the analysis allows: the full data without gaps have the same short interval. So for the common slope the help will point to the interval printed by `impute()`, which comes from draws.

**What filled tables can and cannot do for Ed.** The first advice is to fit the joint model to the measured rows; `impute()` prints the common slope and its interval. Filled tables carry the information of the joint model into another analysis. If only the response has gaps and the covariates are complete, the measured rows already hold all the information about the slope (given the same model, and gaps that depend only on measured values). Filled tables then add noise and no information. They help when another trait measured in the same row is **not itself in the analysis**. Of the 4,093 records without wing length, 3,679 have body mass (counts from issue #315). These records help Ed's model of wing length without mass, and the joint model of wing and mass. They add nothing to the model that has mass as a predictor of wing length.

The model used to fill must be at least as rich as the analysis. A table filled with one common slope pulls the slope variance down. A species slope in the analysis needs species slopes in the filling.

## 7. A covariate with gaps (type 5), not built

Decision (Shinichi, 26 December 2026): a covariate with species slopes, such as year, is assumed to be complete. In Ed's data sex, year and latitude are complete. The rest of this section says why the assumption is needed.

If x itself has gaps, y contains slope times x, a product of two unknowns. That is not normal, and x cannot simply be one more column of the table with its slope varying by species. Given the slopes it is normal again, so the way in is to alternate: draw the gaps in x given the slopes, then the slopes given x. The package will stop with a clear message when a covariate named for species slopes has gaps.

## 8. How the user asks for it

    impute(traits, tree, species_col = "species", covariates = cov,
           species_slopes = "year", slope_x = "within",     # or "raw"
           row_group = "src")
    multi_impute(..., same arguments)

- `species_slopes` names one covariate (decision, Shinichi, 26 December 2026). Every numeric trait gets its own species slope on it. Other covariates keep one common slope. With two names the function stops and says that one is supported.
- The user asks for slopes; repeated rows alone do not switch them on.
- `row_group` names a column of `covariates`. That column is then taken out of the fixed covariates.
- All three arguments are off by default. Without them `impute()` does not change. `multi_impute()` gives tables for repeated rows and covariates, where it stops with an error today. No result that exists today changes.
- The joint model is needed. Another branch (`claude/new-defaults`) is making it the default (`trait_model = "joint"`). This work starts from the main branch after that one is merged.
- With these arguments, but with the older model, or with a trait that is not numeric, the function stops and says why.
- Printed: the common slope with its interval from draws; the slope variance (total, tree, non-tree); its correlation with the level; the number of species that carry information.

## 9. Building it

The model is one new function next to the present engine, used by both `impute()` and `multi_impute()`, and only when slopes, a group, or filled tables for repeated rows are asked for. The present engine is not edited, so results that exist today do not change (gate C0). It starts from the main branch after the joint model has become the default.

One difference between the two engines is kept open and shown to the user: today the species mean of a covariate is a further latent column, so its slope can differ between the tree and non-tree part. The new function has one fixed slope for it. Fills for species without rows can differ for this reason. A test compares the two with the slope variance fixed at zero.

| Step | What |
|---|---|
| 1 | The model for one covariate, first as a slow and simple reference, then in C++. Tests against brute force, also with tips of different depth and shuffled rows |
| 2 | Filled tables in `multi_impute()` for repeated rows, with one common slope: the two stops for repeated rows and covariates go, the new draws come in, and gaps are filled given the other traits of the row |
| 3 | Species slopes: fills and their SE in `impute()`, the common slope with an interval from the draws, and filled tables with species slopes |
| 4 | Group effect |
| 5 | Help, article, package check, 2,000 tables in each of six settings |

When fills are scored on held-out cells, the model is fitted again without those cells, as now.

The parameter count grows with the square of the number of traits (K traits, one slope, no group: 2K(2K+1) + K(K+1)/2). Exact gradients are added only if the run times need them. The help will state how many traits are practical.

## 10. Limits

- **Pooled filled tables can miss the 93% limit** when slopes follow the tree (90% here; 91% for the full data). This comes from the analysis run on each table. If it fails again in the final test, it will be reported and the help will say so.
- **The interval from draws** was tested with one trait only. With 50 species and 3 rows it held 92.5%, just under the limit.
- **Curved responses.** If the true response is curved, the slope variance is too high and its interval holds 80%.
- **Filled tables with little data.** With few species or few rows the slope variance is too high in the filled tables too.
- Numeric traits only. The covariate must be complete. Straight-line slopes only.
- The split between tree and non-tree slope variance is less certain than the total.
- MCMCglmm was not run with two traits. 50 of 21840 fits of the test version stopped before they had fully settled; they are included.
