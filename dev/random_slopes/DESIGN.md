# Random slopes in pigauto: design

Status: for a decision (G1). No package code has been changed. Numbers in this file are filled in by `render.R` from the simulation files.

**In short**

- **Recommended:** add species slopes to the joint model. The test version recovers slopes and their variance, and its fills are better.
- **Not the network.** With `gnn = TRUE` the filled species slopes are further from the truth than one common slope for all species.
- **Not BACE for now.** BACE 1.0.6 stops with an error when asked for random slopes. MCMCglmm, which BACE uses, gives the same answers as our test version when called directly, so nothing is wrong with that model.
- **Still to solve:** when slopes follow the tree, the 95% interval of the common slope holds 89% of the time, not 95%. The same analysis of the full data without gaps holds 91%, so the cause is the interval and not the filling.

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

where o are the traits measured in row j, Z_j has only those traits, and W_oo is that block of W. A species with no row has Lambda_i = 0. One pass from the tips to the root and back gives the exact restricted likelihood, the fills and one exact draw. The time grows in proportion to the number of species, and with the square of the number of fixed-effect and group columns.

- **W** is estimated together with everything else. If it were fixed first, the spread of slopes would be counted as row scatter.
- **Group effect.** Group columns are added next to the fixed effects, with the penalty `Sigma_group^-1` for each group (1/variance for one trait). For one trait this is shown to be the exact crossed random effect; two traits with gaps are tested in step 4. It replaces the separate, approximate step in the plan. Ed has 47 groups; the help will state a limit for the number of groups.
- **Checks.** Likelihood against brute force: gate A1 (levels, slopes, one and two traits, species with 0 and 1 row). `lme4`: gate A1. Group effect: gate A4.

## 3. What can be estimated, and with how much data

For species i, let SS_i be the sum of squares of x around its mean, over the rows in which the trait is measured. Let s2 be the row variance and v the slope variance that relatives do not explain.

| Quantity | What it needs |
|---|---|
| Common slope | rows where x varies within species |
| Slope of one species | its own SS_i; it is pulled to the mean (or to relatives) by about v / (v + s2 / SS_i) |
| Slope variance | many species with three or more rows and at least two different x. With two rows each it works only if the spacing of x differs among species; otherwise slope variance and row variance cannot be told apart. A species with one row, or constant x, says next to nothing |
| Tree against non-tree part of the variance | many species, and long shared branches. The total is known better than the split |
| Slope with level | as slope variance, and more species |

The common slope is less certain when slopes follow the tree, because relatives are not independent. A model without tree slopes then reports an SE that is too small.

**When there is too little data**

| Case | What the package does |
|---|---|
| Fewer than 10 species have three or more measured rows with different x | no species slopes; the present joint model with one common slope is used; a message says so |
| 10 such species or more, estimate of the variance near zero | slopes stay in the model. Draws take values from zero up |
| Tree and non-tree part cannot be separated | both stay; the total is printed first, the split with a note |
| Species without rows | tree part of the slope from relatives; the interval includes the non-tree part |

We chose the limit of 10 species; the simulation did not set it. Two rows with unequal spacing also carry information, so the rule is on the safe side.

## 4. Results of the simulation

56 settings; 120 tables each (100 for MCMCglmm, about 20 to 30 for the network and BACE). The true common slope is 0.5. All tables: `results/tables.md`.

**Slope variance 0.20, following the tree (8 settings)**

| | Joint model now (one slope) | `lme4` random slopes | New model | MCMCglmm |
|---|---|---|---|---|
| Error of species slopes, measured species | 0.39 | 0.30 | 0.24 | 0.24 |
| Error of species slopes, species without rows | 0.39 | 0.39 | 0.28 | 0.28 |
| Error of fills, measured species | 0.94 | 0.91 | 0.87 | 0.87 |
| Error of fills far from the species mean of x | 1.15 | 1.06 | 0.97 | 0.96 |
| 95% intervals of fills hold, measured species | 94.6% | 94.3% | 94.1% | 94.8% |
| Common slope, mean | 0.51 | 0.50 | 0.51 | 0.51 |
| Common slope, 95% interval holds | 39% (SE worked out here) | 49% | 89% | 92% |
| Slope variance, mean | none | not comparable | 0.20 | 0.22 |

**Slope variance 0.20, not following the tree:** the interval of the common slope holds 79% for the joint model now, 95% for `lme4` and 97% for the new model. Error of species slopes: 0.45, 0.32 and 0.33. Species without rows gain nothing here (0.45 against 0.46), as expected.

**No slope variance:** asking for species slopes that are not there costs little. The error of fills is 0.814 against 0.808 with one slope.

**Network** (12 settings with 200 species and slope variance 0.20; each method over its own tables, from the same settings):

| | One common slope | `gnn = TRUE` | `gnn = TRUE`, given w and xbar | Joint model + network | `lme4` |
|---|---|---|---|---|---|
| Error of species slopes, measured species | 0.42 | 0.50 | 0.45 | 0.41 | 0.30 |
| Mean filled slope (truth about 0.49) | | 0.22 | 0.33 | 0.50 | 0.49 |

The network missed its limits in all three versions (gate N1). It trains on three quarters of the measured values, which lowers what it could reach.

**Little data**

| Setting | True slope variance | New model, mean |
|---|---|---|
| 20 species, 3 rows | 0.20 | 0.31 |
| 20 species, 8 rows | 0.20 | 0.22 |
| 50 species, 1 or 2 rows | 0.20 | 0.37 |
| 200 species, 1 or 2 rows | 0.20 | 0.21 |

With few species and few rows the variance comes out too high. Below 50 informative species the package will print a caution.

**Table shaped like Ed's** (200 species, uneven rows, raw x, two traits, 20 groups): error of species slopes 0.42 for the joint model now and 0.22 for the new one; error of fills 0.71 and 0.63. Groups were fixed effects here. The random group effect has been tested for exactness only.

## 5. Three routes

| Route | What we found | Verdict |
|---|---|---|
| Joint model with slope columns | Recovers slopes and variance; exact and fast (0.7 s for 200 species with 8 rows; 25 s for the table like Ed's) | **Build this** |
| Network | Does not capture species slopes, takes about 289 s, gives no slope or SE | Do not use for slopes |
| BACE | Refuses random slopes today. The model itself works in MCMCglmm | Useful later as an outside check |

## 6. Filled tables

One draw is: variances from their posterior (zero allowed), fixed and group effects, u for all species in one pass, then every gap in a row given the traits measured in that row. Species values are drawn for measured species too; today's draws keep them fixed. The code of `with_imputations()` and `pool_mi()` stays; their help changes. They pool the common slope. They do not pool the slope variance: for that the user takes the values printed by `impute()`.

20 filled tables per data set, slope variance 0.20 following the tree (8 settings):

| | Full data | Measured rows | Filled with species slopes | Filled with one common slope |
|---|---|---|---|---|
| Common slope, mean | 0.50 | 0.51 | 0.50 | 0.51 |
| 95% interval holds | 91% | 89% | 90% | 73% |
| Slope variance, mean (truth 0.20) | 0.19 | 0.20 | 0.21 | 0.09 |

Filling with one common slope loses about half of the slope variance.

**What filled tables can and cannot do for Ed.** If only the response has gaps and the covariates are complete, the measured rows already hold all the information about the slope (given the same model, and gaps that depend only on measured values). Filled tables then add noise and no information. They help when another trait measured in the same row is **not itself in the analysis**. Of the 4,093 records without wing length, 3,679 have body mass (counts from issue #315). These records help Ed's model of wing length without mass, and the joint model of wing and mass. They add nothing to the model that has mass as a predictor of wing length.

The model used to fill must be at least as rich as the analysis. A table filled with one common slope pulls the slope variance down. A species slope in the analysis needs species slopes in the filling.

## 7. A covariate with gaps (type 5), not built

Decision (Shinichi, 26 December 2026): a covariate with species slopes, such as year, is assumed to be complete. In Ed's data sex, year and latitude are complete. The rest of this section says why the assumption is needed.

If x itself has gaps, y contains slope times x, a product of two unknowns. That is not normal, and x cannot simply be one more column of the table with its slope varying by species. Given the slopes it is normal again, so the way in is to alternate: draw the gaps in x given the slopes, then the slopes given x. The package will stop with a clear message when a covariate named for species slopes has gaps.

## 8. How the user asks for it

    impute(traits, tree, species_col = "species", covariates = cov,
           species_slopes = "year", slope_x = "within",     # or "raw"
           row_group = "src")
    multi_impute(..., same arguments)

- `row_group` names a column of `covariates`. That column is then taken out of the fixed covariates.
- All three arguments are off by default. Without them `impute()` does not change. `multi_impute()` gives tables for repeated rows and covariates, where it stops with an error today. No result that exists today changes.
- The joint model is needed. Another branch (`claude/new-defaults`) is making it the default (`trait_model = "joint"`). This work starts from the main branch after that one is merged.
- With these arguments, but with the older model, or with a trait that is not numeric, the function stops and says why.
- Printed: the common slope with SE; the slope variance (total, tree, non-tree); its correlation with the level; the number of species that carry information.

## 9. Building it

The model is one new compiled function next to the present engine. It is used only when slopes, a group, or filled tables for repeated rows are asked for. The present engine is not edited, so results without these arguments cannot change (gate C0 tests this for `impute()` and for the `multi_impute()` calls that work today).

One difference between the two engines is kept open and shown to the user: today the species mean of a covariate is a further latent column, so its slope can differ between the tree and non-tree part. The new function has one fixed slope for it. Fills for species without rows can differ for this reason. A test compares the two with the slope variance fixed at zero.

| Step | What |
|---|---|
| 1 | The pass in C++ with exact gradients; tests against brute force |
| 2 | Filled tables for repeated rows, one common slope |
| 3 | Species slopes in `impute()` and in filled tables |
| 4 | Group effect |
| 5 | Help, article, checks, 2,000 tables in each of six settings |

The parameter count grows with the square of the number of traits (K traits, one slope, no group: 2K(2K+1) + K(K+1)/2). Without exact gradients two traits took up to 16 seconds in the pre-run. Steps 1 to 3 are tested with up to six traits; the limit will be stated in the help.

## 10. Limits

- **Interval of the common slope when slopes follow the tree.** The limit set before the study is 93%. The full data without gaps do not reach it, so we cannot expect filled tables to. A likely cause is that the SE treats the estimated variances as known. MCMCglmm lets them vary and reached 92%, so this helps but may not be enough. Step 3 will test intervals from the draws and intervals with fewer degrees of freedom. If they fall short, the help will say so and you will be told.
- **Filled tables with little data.** With few species or few rows the slope variance is too high in the filled tables too.
- Numeric traits only. The covariate must be complete. Straight-line slopes only.
- The split between tree and non-tree slope variance is less certain than the total.
- MCMCglmm was not run with two traits. 36 of 13440 fits of the test version stopped before they had fully settled; they are included.
