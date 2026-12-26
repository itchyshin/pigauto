@@SUMMARY@@
**In short**

- **Recommended:** add species slopes to the joint model. The test version recovers slopes and their variance, and its fills are better.
- **Not the network.** With `gnn = TRUE` the filled species slopes are further from the truth than one common slope for all species.
- **Not BACE for now.** BACE 1.0.6 stops with an error when asked for random slopes. MCMCglmm, which BACE uses, gives the same answers as our test version when called directly, so nothing is wrong with that model.
- **Still to solve:** when slopes follow the tree, the 95% interval of the common slope holds {{P("cc", kind="main", ty="tree", v=.2, method="proto", dg=0)}}% of the time, not 95%. The same analysis of the full data without gaps holds {{P("cc", kind="main", ty="tree", v=.2, method="full", dg=0)}}%, so the cause is the interval and not the filling.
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

**Slope variance 0.20, not following the tree:** the interval of the common slope holds {{P("cc", kind="main", ty="non", v=.2, method="joint", dg=0)}}% for the joint model now, {{P("cc", kind="main", ty="non", v=.2, method="lmer", dg=0)}}% for `lme4` and {{P("cc", kind="main", ty="non", v=.2, method="proto", dg=0)}}% for the joint model with slopes. Error of species slopes: {{M("fslope_rmse_old", kind="main", ty="non", v=.2, method="joint")}}, {{M("fslope_rmse_old", kind="main", ty="non", v=.2, method="lmer")}} and {{M("fslope_rmse_old", kind="main", ty="non", v=.2, method="proto")}}. Species without rows gain nothing here ({{M("fslope_rmse_new", kind="main", ty="non", v=.2, method="joint")}} against {{M("fslope_rmse_new", kind="main", ty="non", v=.2, method="proto")}}), as expected.

**No slope variance:** asking for species slopes that are not there costs little. The error of fills is {{M("rmse_old", dg=3, kind="main", ty="none", method="proto")}} against {{M("rmse_old", dg=3, kind="main", ty="none", method="common")}} with one slope.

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

**Table shaped like Ed's** (200 species, uneven rows, raw x, two traits, 20 groups): error of species slopes {{M("fslope_rmse_old", kind="ed", method="joint")}} for the joint model now and {{M("fslope_rmse_old", kind="ed", method="proto")}} for the joint model with slopes; error of fills {{M("rmse_old", kind="ed", method="joint")}} and {{M("rmse_old", kind="ed", method="proto")}}. Groups were fixed effects here. The random group effect has been tested for exactness only.
@@ROUTES@@
| Route | What we found | Verdict |
|---|---|---|
| Joint model with slope columns | Recovers slopes and variance; exact and fast ({{M("secs", 1, kind="main", S=200, n=8, method="proto")}} s for 200 species with 8 rows; {{M("secs", 0, kind="ed", method="proto")}} s for the table like Ed's) | **Build this** |
| Network | Does not capture species slopes, takes about {{M("secs", 0, kind="main", v=.2, method="gnn")}} s, gives no slope or SE | Do not use for slopes |
| BACE | Refuses random slopes today. The model itself works in MCMCglmm | Useful later as an outside check |
@@TABLES@@
20 filled tables per data set, slope variance 0.20 following the tree (8 settings):

| | Full data | Measured rows | Filled with species slopes | Filled with one common slope |
|---|---|---|---|---|
| Common slope, mean | {{M("b", kind="main", ty="tree", v=.2, method="full")}} | {{M("b", kind="main", ty="tree", v=.2, method="rows")}} | {{M("b", kind="main", ty="tree", v=.2, method="mi_slopes")}} | {{M("b", kind="main", ty="tree", v=.2, method="mi_common")}} |
| 95% interval holds | {{P("cc", kind="main", ty="tree", v=.2, method="full", dg=0)}}% | {{P("cc", kind="main", ty="tree", v=.2, method="rows", dg=0)}}% | {{P("cc", kind="main", ty="tree", v=.2, method="mi_slopes", dg=0)}}% | {{P("cc", kind="main", ty="tree", v=.2, method="mi_common", dg=0)}}% |
| Slope variance, mean (truth 0.20) | {{M("v_tot", kind="main", ty="tree", v=.2, method="full")}} | {{M("v_tot", kind="main", ty="tree", v=.2, method="rows")}} | {{M("v_tot", kind="main", ty="tree", v=.2, method="mi_slopes")}} | {{M("v_tot", kind="main", ty="tree", v=.2, method="mi_common")}} |

Filling with one common slope loses about half of the slope variance.
@@LIMITS@@
- **Interval of the common slope when slopes follow the tree.** The limit set before the study is 93%. The full data without gaps do not reach it, so we cannot expect filled tables to. A likely cause is that the SE treats the estimated variances as known. MCMCglmm lets them vary and reached {{P("cc", kind="main", ty="tree", v=.2, method="mcmc", dg=0)}}%, so this helps but may not be enough. Step 3 will test intervals from the draws and intervals with fewer degrees of freedom. If they fall short, the help will say so and you will be told.
- **Filled tables with little data.** With few species or few rows the slope variance is too high in the filled tables too.
- Numeric traits only. The covariate must be complete. Straight-line slopes only.
- The split between tree and non-tree slope variance is less certain than the total.
- MCMCglmm was not run with two traits. {{sum(x$conv != 0, na.rm = TRUE)}} of {{sum(!is.na(x$conv))}} fits of the test version stopped before they had fully settled; they are included.
