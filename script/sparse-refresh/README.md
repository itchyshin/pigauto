# Sparse Joint continuous-trait refresh

The opt-in refresh is available for shared covariance with two columns ordered continuous, binary. Use `posterior_control = list(refresh_every = 3L)` with `multi_impute(..., engine = "sparse_joint")`. Zero uses the original transition. The update draws the missing continuous cells jointly given the augmented binary column and the current phylogenetic signal. It integrates over the conditional regression coefficients and variance, then samples the missing values by a tree pass.

Install this checkout into a clean R library and run the verification scripts from the repository root:

```sh
Rscript script/sparse-refresh/verify-reference.R
Rscript script/sparse-refresh/benchmark.R results.csv
```

The reference script uses a 14-tip synthetic tree and compares sample moments against a dense conditional multivariate Student distribution. With 60,000 draws, maximum standardized mean and covariance discrepancies were 0.0038 and 0.0159. It also verifies that disabling refresh reproduces the prerelease traces, draws and acceptance rate exactly.

## Synthetic mixing comparison

Each panel had 750 simulated tips, Pagel's lambda 0.9 and latent cross-trait correlation 0.55. We masked 15% of the binary observations and either 40% or 80% of the continuous measurements. Each missingness setting used three matched panels, four chains per sampler, 600 warmup sweeps and 2,400 retained sweeps per chain. Times are the sum of elapsed times for four sequential chains on one Mac Studio.

| Continuous missing | Correlation ESS/s ratio, refresh to release | Lowest-parameter ESS/s ratio | Panels passing the diagnostic gate, release and refresh |
|---|---:|---:|---:|
| 40% | 0.62, 0.87, 1.32 | 0.62, 1.11, 1.32 | 3/3 and 2/3 |
| 80% | 2.87, 3.89, 2.96 | 1.37, 1.41, 1.51 | 0/3 and 0/3 |

The diagnostic gate requires bulk ESS above 400 and R-hat below 1.05 for every parameter. At 80% missingness, the refresh improved correlation mixing on all three panels, and the slowest parameter still needed more draws. At 40%, gains depended on the panel. These checks address the transition and mixing under this synthetic design. Prediction coverage and downstream pooling accuracy require their own held-out checks.

## Prediction intervals for large held-out values

We tested a fixed upper-endpoint extension on six fresh synthetic panels using
the same 750-tip design, with 80% continuous and 15% binary missingness. All fits
used the opt-in refresh every third sweep. Each used four chains of 1,200 warmup
and 12,000 retained sweeps. We saved every tenth retained draw and used the 2.5%
and 97.5% predictive quantiles on the original simulated trait scale.

Within each panel, rank the 600 missing continuous values by their predicted
upper endpoints. For the highest-ranked 120, raise the upper endpoint by 20%
of the original interval width. Keep all lower endpoints. The rule uses only
the predicted intervals. To score coverage of extremes, select the 30 largest
true held-out values per panel after applying the rule.

| Panel seed index | All held-out values covered, original → extended | Largest values covered, original → extended |
|---|---:|---:|
| 101 | 559/600 → 562/600 | 24/30 → 27/30 |
| 102 | 548/600 → 549/600 | 22/30 → 23/30 |
| 103 | 565/600 → 566/600 | 27/30 → 28/30 |
| 104 | 553/600 → 554/600 | 15/30 → 16/30 |
| 105 | 574/600 → 575/600 | 26/30 → 27/30 |
| 106 | 557/600 → 563/600 | 17/30 → 23/30 |
| **Combined** | **3,356/3,600 (93.2%) → 3,369/3,600 (93.6%)** | **131/180 (72.8%) → 144/180 (80.0%)** |

All six fits passed the chain diagnostics. The extension left both endpoints
identical for 2,880 of 3,600 intervals. Mean width across all intervals increased
by 4.2%. Coverage of the largest values improved in each panel, with gains of
one to six values out of 30. That subset is selected by the true values, so its
coverage is a descriptive stress test. The extension is experimental and lives
in the scoring script. The package's sampler refresh remains opt-in.

Run from the repository root with this checkout installed:

```sh
Rscript script/sparse-refresh/fresh-coverage.R fresh-coverage.csv
python3 script/sparse-refresh/score-fresh-coverage.py fresh-coverage.csv adjusted-intervals.csv
```

## Experimental REML bootstrap

How uncertain is one missing measurement? Use `impute()` for its point
estimate and predictive standard deviation. For several plausible completed
datasets, use `multi_impute()`. The Sparse Joint preview still defaults to
four posterior chains. This branch also lets you choose a parametric
bootstrap by setting `draws_method = "reml_bootstrap"`.

```r
library(pigauto)
set.seed(451)
tree <- ape::rtree(75)
x <- ape::rTraitCont(tree)
plants <- data.frame(size = x + rnorm(75, sd = 0.08),
                     state = x + rnorm(75, sd = 0.18) > median(x),
                     row.names = tree$tip.label)
plants$size[1:15] <- NA_real_
plants$state[12:20] <- NA

point <- impute(plants, tree, engine = "sparse_joint", log_transform = FALSE)
subset(point$predictions, species == tree$tip.label[1] & trait == "size",
       select = c(estimate, predictive_sd))

mi <- multi_impute(plants, tree, engine = "sparse_joint", log_transform = FALSE,
                   draws_method = "reml_bootstrap", m = 40L, seed = 19L, verbose = FALSE)
table(mi$bootstrap$refits$at_bound)
draws <- vapply(mi$datasets, function(d) d$size[1], numeric(1))
c(mean = mean(draws), sd = sd(draws))
```

The predictive SD in `point` conditions on the fitted covariance. The SD
across completed datasets also reflects changes in that covariance across
bootstrap refits. Both depend on the model. For a logged measurement,
`impute()` back-transforms the log-scale estimate. The mean across
back-transformed draws can differ substantially from that value.

For each completion, the bootstrap simulates a Gaussian sample along the
branches of the same tree, masks the same cells and refits the shared
covariance and lambda by restricted maximum likelihood. A second,
independent simulation supplies the variation for the joint draw. The tree
solver predicts the observed differences between the real and simulated
traits. Adding those predictions to the simulated missing values preserves
conditional dependence across traits and tips and includes intercept
uncertainty. The tests compare the full joint covariance to dense Gaussian
conditioning on a small tree. A failed refit stops the run. Inspect lambda
boundary flags and hold out similar species before interpreting predictions.

For a binary trait the bootstrap works with standardized Gaussian scores
and converts missing scores to states with a noisy threshold. This
approximation differs from the posterior sampler's latent binary model.
Use these mixed-trait bootstrap draws only for prediction.
`with_imputations()` refuses them. For continuous traits it accepts the
experimental bootstrap, and `pool_mi()` warns to check coverage for your
analysis. A successful refit does not validate downstream intervals.

The bootstrap fits one model per completed dataset. Its only supported
`posterior_control` entry is `targets`, which limits the rows returned
while retaining the full training data. Large-tree runtime and coverage
under selective missingness still need testing.
