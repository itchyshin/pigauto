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
