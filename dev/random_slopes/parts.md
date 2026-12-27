@@SUMMARY@@
**In short**

- **Recommended:** add species slopes to the joint model. The test version recovers slopes and their variance, and its fills are better.
- **Not the network, as it is now.** With `gnn = TRUE` the filled species slopes are further from the truth than one common slope for all species.
- **Not BACE for now.** BACE 1.0.6 stops with an error when asked for random slopes. MCMCglmm, which BACE uses, gives the same answers as our test version when called directly, so nothing is wrong with that model.
- **The interval of the common slope comes from draws.** When slopes follow the tree, the plain interval (estimate plus or minus 1.96 SE) holds {{P("cc", kind="main", ty="tree", v=.2, method="proto", dg=0)}}% of the time, because it treats the variances as known. The interval from draws holds {{P("cc", kind="main", ty="tree", v=.2, method="draws", dg=0)}}%. The limit is 93%.
- **Its price:** when slopes do not follow the tree, or do not differ, the interval from draws is too wide ({{P("cc", kind="main", ty="non", v=.2, method="draws", dg=0)}}% and {{P("cc", kind="main", ty="none", method="draws", dg=0)}}%).
@@RESULTS@@
56 settings; 120 tables each (100 for MCMCglmm, about 20 to 30 for the network and BACE). The true common slope is 0.5. All tables: `results/tables.md`.

**Slope variance 0.20, following the tree (8 settings)**

| | Joint model now, one common slope | `lme4` random slopes | Joint model with slopes | MCMCglmm |
|---|---|---|---|---|
| Error of species slopes, measured species | {{M("fslope_rmse_old", kind="main", ty="tree", v=.2, method="joint")}} | {{M("fslope_rmse_old", kind="main", ty="tree", v=.2, method="lmer")}} | {{M("fslope_rmse_old", kind="main", ty="tree", v=.2, method="proto")}} | {{M("fslope_rmse_old", kind="main", ty="tree", v=.2, method="mcmc")}} |
| Error of species slopes, species without rows | {{M("fslope_rmse_new", kind="main", ty="tree", v=.2, method="joint")}} | {{M("fslope_rmse_new", kind="main", ty="tree", v=.2, method="lmer")}} | {{M("fslope_rmse_new", kind="main", ty="tree", v=.2, method="proto")}} | {{M("fslope_rmse_new", kind="main", ty="tree", v=.2, method="mcmc")}} |
| Error of fills, measured species | {{M("rmse_old", kind="main", ty="tree", v=.2, method="joint")}} | {{M("rmse_old", kind="main", ty="tree", v=.2, method="lmer")}} | {{M("rmse_old", kind="main", ty="tree", v=.2, method="proto")}} | {{M("rmse_old", kind="main", ty="tree", v=.2, method="mcmc")}} |
| Error of fills far from the species mean of x | {{M("rmse_far", kind="main", ty="tree", v=.2, method="joint")}} | {{M("rmse_far", kind="main", ty="tree", v=.2, method="lmer")}} | {{M("rmse_far", kind="main", ty="tree", v=.2, method="proto")}} | {{M("rmse_far", kind="main", ty="tree", v=.2, method="mcmc")}} |
| 95% intervals of fills hold, measured species | {{P("cov_old", kind="main", ty="tree", v=.2, method="joint")}}% | {{P("cov_old", kind="main", ty="tree", v=.2, method="lmer")}}% | {{P("cov_old", kind="main", ty="tree", v=.2, method="proto")}}% | {{P("cov_old", kind="main", ty="tree", v=.2, method="mcmc")}}% |
| Common slope, mean | {{M("b", kind="main", ty="tree", v=.2, method="joint")}} | {{M("b", kind="main", ty="tree", v=.2, method="lmer")}} | {{M("b", kind="main", ty="tree", v=.2, method="proto")}} | {{M("b", kind="main", ty="tree", v=.2, method="mcmc")}} |
| Common slope, 95% interval holds | {{P("cc", kind="main", ty="tree", v=.2, method="joint", dg=0)}}% (SE worked out here) | {{P("cc", kind="main", ty="tree", v=.2, method="lmer", dg=0)}}% | {{P("cc", kind="main", ty="tree", v=.2, method="proto", dg=0)}}% | {{P("cc", kind="main", ty="tree", v=.2, method="mcmc", dg=0)}}% |
| Slope variance, mean | none | not comparable | {{M("v_tot", kind="main", ty="tree", v=.2, method="proto")}} | {{M("v_tot", kind="main", ty="tree", v=.2, method="mcmc")}} |

**The gain depends on how slopes differ**

| Slopes of species | Error of fills, measured species: one common slope, then with slopes | Error of fills, species without rows | Error of species slopes, measured species |
|---|---|---|---|
| Differ, follow the tree | {{M("rmse_old", 3, kind="main", ty="tree", v=.2, method="joint")}}, then {{M("rmse_old", 3, kind="main", ty="tree", v=.2, method="proto")}} | {{M("rmse_new", 3, kind="main", ty="tree", v=.2, method="joint")}}, then {{M("rmse_new", 3, kind="main", ty="tree", v=.2, method="proto")}} | {{M("fslope_rmse_old", 2, kind="main", ty="tree", v=.2, method="joint")}}, then {{M("fslope_rmse_old", 2, kind="main", ty="tree", v=.2, method="proto")}} |
| Differ, do not follow the tree | {{M("rmse_old", 3, kind="main", ty="non", v=.2, method="joint")}}, then {{M("rmse_old", 3, kind="main", ty="non", v=.2, method="proto")}} | {{M("rmse_new", 3, kind="main", ty="non", v=.2, method="joint")}}, then {{M("rmse_new", 3, kind="main", ty="non", v=.2, method="proto")}} (no gain) | {{M("fslope_rmse_old", 2, kind="main", ty="non", v=.2, method="joint")}}, then {{M("fslope_rmse_old", 2, kind="main", ty="non", v=.2, method="proto")}} |
| Do not differ | {{M("rmse_old", 3, kind="main", ty="none", method="joint")}}, then {{M("rmse_old", 3, kind="main", ty="none", method="proto")}} | {{M("rmse_new", 3, kind="main", ty="none", method="joint")}}, then {{M("rmse_new", 3, kind="main", ty="none", method="proto")}} | {{M("fslope_rmse_old", 2, kind="main", ty="none", method="joint")}}, then {{M("fslope_rmse_old", 2, kind="main", ty="none", method="proto")}} (worse) |

**Tree part and non-tree part are both fitted.** With only a tree part, slopes that do not follow the tree get a variance of {{M("v_tot", 2, kind="main", ty="non", v=.2, method="proto_tree")}} instead of 0.20. With only a non-tree part, the plain interval of the common slope holds {{P("cc", kind="main", ty="tree", v=.2, method="proto_non", dg=0)}}% when slopes follow the tree. With both parts nothing goes badly wrong.

**Interval of the common slope**

| Slope variance 0.20 | Estimate plus or minus 1.96 SE | From draws |
|---|---|---|
| Follows the tree, 50 species | {{P("cc", kind="main", ty="tree", v=.2, S=50, method="proto", dg=0)}}% | {{P("cc", kind="main", ty="tree", v=.2, S=50, method="draws", dg=0)}}% |
| Follows the tree, 200 species | {{P("cc", kind="main", ty="tree", v=.2, S=200, method="proto", dg=0)}}% | {{P("cc", kind="main", ty="tree", v=.2, S=200, method="draws", dg=0)}}% |
| Does not follow the tree | {{P("cc", kind="main", ty="non", v=.2, method="proto", dg=0)}}% | {{P("cc", kind="main", ty="non", v=.2, method="draws", dg=0)}}% |

Four chains per table. They agreed and were long enough in {{P("ok", kind="main", ty="tree", v=.2, method="draws", dg=0)}}% of the tables in the first two rows, and in {{P("ok", kind="rows12", S=50, method="draws", dg=0)}}% of the tables with 50 species and one or two rows. About 4 to 10 seconds per table.

**Network** (12 settings with 200 species and slope variance 0.20; each method over its own tables, from the same settings):

| | One common slope | `gnn = TRUE` | `gnn = TRUE`, given w and xbar | Joint model + network | `lme4` |
|---|---|---|---|---|---|
| Error of species slopes, measured species | {{N("const_rmse_old", "gnn_split")}} | {{N("fslope_rmse_old", "gnn")}} | {{N("fslope_rmse_old", "gnn_split")}} | {{N("fslope_rmse_old", "jointgnn")}} | {{N("fslope_rmse_old", "lmer", with="gnn_split")}} |
| Mean filled slope (truth about {{N("tslope_mean", "gnn_split")}}) | | {{N("fslope", "gnn")}} | {{N("fslope", "gnn_split")}} | {{N("fslope", "jointgnn")}} | {{N("fslope", "lmer", with="gnn_split")}} |

The network missed its limits in all three versions (gate N1). It trains on three quarters of the measured values, which lowers what it could reach.

**Little data**

| Setting | True slope variance | Joint model with slopes, mean |
|---|---|---|
| 20 species, 3 rows | 0.20 | {{M("v_tot", kind="small", v=.2, n=3, method="proto")}} |
| 20 species, 8 rows | 0.20 | {{M("v_tot", kind="small", v=.2, n=8, method="proto")}} |
| 50 species, 1 or 2 rows | 0.20 | {{M("v_tot", kind="rows12", S=50, method="proto")}} |
| 200 species, 1 or 2 rows | 0.20 | {{M("v_tot", kind="rows12", S=200, method="proto")}} |

With few species and few rows the variance comes out too high. Below 50 informative species the package will print a caution.

**Table shaped like Ed's** (200 species, uneven rows, raw x, two traits, 20 groups):

| | Joint model now | Joint model with slopes |
|---|---|---|
| Error of species slopes | {{M("fslope_rmse_old", 2, kind="ed", method="joint")}} | {{M("fslope_rmse_old", 2, kind="ed", method="proto")}} |
| Error of fills, other trait measured in that row | {{M("rmse_with", 2, kind="ed", method="joint")}} | {{M("rmse_with", 2, kind="ed", method="proto")}} |
| Error of fills, other trait not measured in that row | {{M("rmse_without", 2, kind="ed", method="joint")}} | {{M("rmse_without", 2, kind="ed", method="proto")}} |
| Error of fills, species with no value of either trait | {{M("rmse_none", 2, kind="ed", method="joint")}} | {{M("rmse_none", 2, kind="ed", method="proto")}} |

Groups were fixed effects here. The random group effect has been tested for exactness only.
@@ROUTES@@
| Route | What we found | Verdict |
|---|---|---|
| Joint model with slope columns | Recovers slopes and variance; exact and fast ({{M("secs", 1, kind="main", S=200, n=8, method="proto")}} s for 200 species with 8 rows; {{M("secs", 0, kind="ed", method="proto")}} s for the table like Ed's) | **Build this** |
| Network | Does not capture species slopes, takes about {{M("secs", 0, kind="main", v=.2, method="gnn")}} s, gives no slope or SE | Do not use for slopes |
| BACE | Refuses random slopes today. The model itself works in MCMCglmm | Useful later as an outside check |
@@TABLES@@
20 filled tables per data set, slope variance 0.20 following the tree (8 settings). Each table was analysed with estimate plus or minus 1.96 SE and pooled:

| | Full data | Measured rows | Filled with species slopes | Filled with one common slope |
|---|---|---|---|---|
| Common slope, mean | {{M("b", kind="main", ty="tree", v=.2, method="full")}} | {{M("b", kind="main", ty="tree", v=.2, method="rows")}} | {{M("b", kind="main", ty="tree", v=.2, method="mi_slopes")}} | {{M("b", kind="main", ty="tree", v=.2, method="mi_common")}} |
| 95% interval holds | {{P("cc", kind="main", ty="tree", v=.2, method="full", dg=0)}}% | {{P("cc", kind="main", ty="tree", v=.2, method="rows", dg=0)}}% | {{P("cc", kind="main", ty="tree", v=.2, method="mi_slopes", dg=0)}}% | {{P("cc", kind="main", ty="tree", v=.2, method="mi_common", dg=0)}}% |
| Slope variance, mean (truth 0.20) | {{M("v_tot", kind="main", ty="tree", v=.2, method="full")}} | {{M("v_tot", kind="main", ty="tree", v=.2, method="rows")}} | {{M("v_tot", kind="main", ty="tree", v=.2, method="mi_slopes")}} | {{M("v_tot", kind="main", ty="tree", v=.2, method="mi_common")}} |

Filling with one common slope loses about half of the slope variance. Filling with species slopes does as well as the analysis allows: the full data without gaps have the same short interval. So for the common slope the help will point to the interval printed by `impute()`, which comes from draws.
@@LIMITS@@
- **Pooled filled tables can miss the 93% limit** when slopes follow the tree ({{P("cc", kind="main", ty="tree", v=.2, method="mi_slopes", dg=0)}}% here; {{P("cc", kind="main", ty="tree", v=.2, method="full", dg=0)}}% for the full data). This comes from the analysis run on each table. If it fails again in the final test, it will be reported and the help will say so.
- **The interval from draws** was tested with one trait only. With 50 species and 3 rows it held {{P("cc", kind="main", ty="tree", v=.2, S=50, n=3, method="draws", dg=1)}}%, just under the limit.
- **Curved responses.** If the true response is curved, the slope variance is too high and its interval holds {{P("v_cov", kind="curved", method="draws", dg=0)}}%.
- **Filled tables with little data.** With few species or few rows the slope variance is too high in the filled tables too.
- Numeric traits only. The covariate must be complete. Straight-line slopes only.
- The split between tree and non-tree slope variance is less certain than the total.
- MCMCglmm was not run with two traits. {{sum(x$conv != 0, na.rm = TRUE)}} of {{sum(!is.na(x$conv))}} fits of the test version stopped before they had fully settled; they are included.
