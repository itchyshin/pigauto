# Validation ledger

Evidence tiers follow the package validation-harness convention:
`validated` means known-DGP recovery has passed; `experimental` means the path is
implemented but recovery is pending; `assumed` marks an unverified
parameterization.

| Claim | Evidence | Tier | Date |
|---|---|---|---|
| Species- and clade-held-out CV evaluates imputation with grouped test and validation species | Group assignment, held-out-value perturbation, mixed-type, repeated-observation, optional-GNN and one 64-species Brownian-motion smoke in `tests/testthat/test-grouped-cv.R`; this is not a coverage or general performance campaign | experimental | 2026-11-08 |
| Rubin pooling for downstream `lm`/`glm` fixed effects has calibrated bias, SE, and 95% coverage after pigauto MI | Full 500-replicate-per-cell campaign at `800e0cb` failed every conformal and MC-dropout core cell; see `script/mi-validation-v010/FULL_RESULTS_2026-07-11.md` | experimental | 2026-07-11 |
| Slopes pooled from the default draws of `multi_impute()` (REML joint model, continuous traits, one row per species) have 95% intervals that hold the true slope | 11,520 simulated tables, 192 settings, 2 to 5 traits, 60 to 300 species, `m = 20`: 96.0% (92% to 100% by setting, none clearly below 95%), mean error -0.004; correlations behind the draws 93.6%, but 84.9% with two traits and lambda 0.1 and 1. Generated from the model itself. See `dev/reml_profile/prior.md` | simulation, correct model only | 2026-12-27 |
| Rubin pooling for downstream random-intercept `lmer` fixed effects has calibrated bias, SE, and 95% coverage after pigauto MI | Full 500-replicate-per-cell campaign at `800e0cb` failed the joint fixed-effect gate; variance components were diagnostic only and showed no boundary/singularity flags | experimental | 2026-07-11 |
| Conformal-width Normal draws form an inferentially valid imputation distribution | Full paired campaign: 0/12 core cells passed; coverage 35.4% to 93.6% | experimental | 2026-07-11 |
| Brownian-posterior/MC-dropout draws form an inferentially valid imputation distribution | Full paired campaign: 0/12 core cells passed; coverage 52.2% to 93.6% | experimental | 2026-07-11 |
| Stochastic predictive mean matching repairs the failed downstream fixed-effect behavior | Exploratory 60-task paired pilot on `568e0e2`: all six `x` cells retained standardized bias above 0.10; not promoted to the public API | experimental | 2026-07-11 |
| The frozen downstream MI gate is attainable with proper outcome-compatible draws | Controls-only 3,000-task campaign at `3c0e413`: exact DGP conditional draws had negligible added bias and 11/12 coverage cells in range; one cell was 92.4%, so this remains a near-pass rather than validated | experimental | 2026-07-11 |
| Off-the-shelf substantive-compatible MI is calibrated for all frozen `lm`/logit `glm`/`lmer` cells | `smcfcs`/`jomo.smc` campaign at `3c0e413`: all added-bias and SE-ratio cells passed, but 3/12 coverage cells were 92.0–92.2%; see `script/mi-validation-v010/CONTROL_RESULTS_2026-07-11.md` | experimental | 2026-07-11 |
| Analysis-aware MI is an attainable target for one incomplete continuous covariate under MAR with Gaussian `lm`, binomial-logit `glm`, and one-random-intercept Gaussian `lmer` | Warning-free 6,000-task controls-only campaign at clean SHA `430b2c9` passed all 24 method-by-term cells using proper Bayesian normal MI, SMCFCS, and jomo; this validates the target, not the package implementation | experimental | 2026-07-11 |
| `multi_impute_analysis()` package implementation passes the analysis-aware fixed-effect gate | Warning-free 6,000-task package campaign at clean SHA `2e3809d` passed all 24 method-by-term cells; added bias 0.00086-0.05042 oracle SD, SE ratio 0.942-1.030, coverage 93.9%-96.3%, 100% finite results | experimental | 2026-07-11 |
| `multi_impute_analysis()` meets the October 2026 support criteria | Campaign in `docs/dev-log/validation-20261018/` (version 0.11.0): 0 of 24 results supported, 1 failed (`analysis_008`, binomial `glm`), 23 indeterminate; 12 of the 24 are complete-data controls. This supersedes the July gate as the public status | experimental | 2026-10-18 |
| Slopes pooled from `multi_impute(draws_method = "posterior")` have calibrated bias, SE and 95% coverage | Same campaign: 0 of 8 settings supported, 5 failed, 3 indeterminate; coverage 86.2% to 95.2%, SE ratio 0.750 to 1.039; 4 of the 8 complete-data controls also failed | experimental | 2026-10-18 |
| Slopes pooled from the default draws of `multi_impute()` (joint model, REML, covariances drawn along the profile) have calibrated bias, SE and 95% coverage | No result recorded here yet. The row above is about another method | experimental | 2026-12-27 |
| Random-effect variances, correlations, and BLUPs can be pooled by `pool_mi()` | Explicitly outside v0.10.0 scope; variance components are diagnostic only | experimental | 2026-07-10 |

The July 2026 package campaign passed its own gate for the narrow fixed-effect
backend. The October 2026 campaign, which used different criteria, did not
support it, so the public documents call it experimental. The v0.10.0 CRAN gate now depends on package checks
and cross-platform release engineering. Legacy conformal-width,
Brownian/MC-dropout, PMM, and posterior-tree draws remain unsupported for
downstream inference.
