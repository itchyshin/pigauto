# Repeated-observation posterior MI: remaining work after #315

Status: design only; no new sampler or inferential validation is shipped by the
#315 reporting repair. Related observations: GitHub #260 and #315.

The existing continuous posterior sampler requires one row per species and no
user covariates. The separate analysis-aware random-intercept backend permits
only one incomplete continuous predictor and does not model phylogeny. Neither
is a replacement for the six-trait, 12,571-record, 73-species case in #315.

## Required model and targets

Start with continuous Gaussian traits on a declared analysis scale. Represent
record covariates, phylogenetically correlated species effects, optional
nonphylogenetic species effects, and within-species residual covariance. Distinguish
within-species covariate effects from between-species effects when required by
the analysis. Missing predictors need a compatible joint/conditional model;
missing responses alone do not justify imputing once and treating fills as data.

Each completion must draw model parameters and species effects, then missing
record values conditional on observed values, preserving relevant between-trait
and within-species dependence. Predictive variance includes residual variation,
uncertainty in species effects, and parameter uncertainty. Do not obtain it by
blindly adding a sample variance to the current species-summary SE or by drawing
independent noise around fixed means.

Report predictive SD/quantiles for missing records separately from Rubin-pooled
fixed-effect SEs/CIs. Bayesian downstream analyses need an appropriate posterior
combination workflow, not pool_mi's frequentist fixed-effect adapters.

## Implementation scope to settle before building

- R/mi_posterior.R: add an observation mapping and hierarchical conditional
  sampler, or delegate to a separately named multilevel backend. Avoid a dense
  12,571 by 12,571 covariance construction; use species-level structure.
- R/multi_impute.R: explicit eligibility and output provenance; no diagnostic
  fallback. Preserve the current single-observation posterior route.
- R/with_imputations.R and R/pool_mi.R: admit the new provenance only after
  validation against the supported downstream models. Do not imply support for
  pooled variances, correlations, BLUPs, or mixed trait types.
- tests/testthat/: model invariants, observation preservation, mapping,
  all-missing species, singleton species, unbalanced groups, and joint draws.
- vignettes/multiple-imputation.Rmd: runnable record-level workflow, convergence
  checks, target-specific intervals and supported-model restrictions.

The prediction baseline, GNN, r_cal = 0 fallback, and mixed-type point prediction
remain separate capabilities; an initial Gaussian inferential route must not
remove them or claim inferential support for all eight trait types.

## Validation before inference claims

Read the existing registered posterior validation and #250/#251 first. Agreement
with another fitted model is useful but does not replace recovery of known truth.
Use an independent hierarchical reference model and a size/seed ladder covering:

- balanced and strongly unbalanced repeats, singleton species, and species with
  no observed values of a trait;
- low/high phylogenetic signal, cross-trait covariance, and within-species noise;
- MCAR, covariate-dependent MAR, and held-out research groups/clades;
- missing response vs missing predictor, observed sex/year effects, and
  congenial vs deliberately incompatible downstream analyses.

Measure record-level predictive coverage and widths separately from coefficient
bias, empirical SD vs pooled SE, 95% coefficient coverage, variance/correlation
recovery, convergence, failure rates, and runtime. Prespecify Monte Carlo
precision and two-sided calibration tolerances. Existing conformal diagnostics
are comparison outputs, never inferential acceptance evidence.

Compute: Totoro for the CPU feasibility pilot; a replicated campaign needs an
explicit Totoro/DRAC allocation, pilot timings and a runtime estimate before
launch. No campaign has been launched and no runtime has been measured for this
unimplemented sampler. The #315 repair's small local regression tests establish
reporting/routing behaviour only.
