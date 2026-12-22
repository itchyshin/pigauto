# P2 sparse MI review (codex/sparse-joint-preview at c61940ac)

Scope result: clean. No confirmed or plausible defects found. No P2- findings.

## Files read fully
R/sparse_mi.R, R/sparse_profile.R, R/sparse_profile_continuous.R, R/sparse_bootstrap.R,
R/reml_fit_reuse.R, R/impute_auto.R. Also read R/impute_sparse.R (.sparse_input, .impute_sparse_joint)
because the scope files call it.

## Diffs read (origin/main..HEAD)
R/impute.R, R/multi_impute.R (code and docs), R/pool_mi.R, R/with_imputations.R, R/result_accessors.R.

## Checked and found correct
- engine = "auto" routing: Classic stays the default. Sparse is chosen only for 1,000-10,000 tips, one named
  row per tip, two double columns (one complete, one with 1 to 30% missing), log_transform = FALSE,
  gnn = FALSE, no covariates/species_col/targets, n_imputations == 1, and no extra arguments. Anything else
  falls through to Classic, which records requested_engine = "auto". Code matches the roxygen description.
  Run (n = 1000, 30% missing): sparse_joint with requested_engine "auto"; n = 40: classic.
- Pooling guard: classic_* and sparse profile/fit-once/binary-bootstrap workflows are refused by
  with_imputations(); only continuous sparse bootstrap gets "sparse_reml_bootstrap_v1" and pool_mi warns.
  Profile draws are labelled prediction-only. Confirmed by running with_imputations() on a profile object.
- Seed handling: impute() and multi_impute() call withr::local_preserve_seed() before .sparse_mi() calls
  set.seed(); caller RNG state is identical afterwards for sparse and classic profile, and for fit reuse.
- Column order in .sparse_profile_draws (order = c(incomplete, 3 - incomplete)): the re-indexing is an
  involution for two columns, so draws land in the right columns. Checked with the response in column 1
  and column 2: identical pooled values.
- Stored REML fit reuse (fit_once, reml_bootstrap) gives the same result as a direct call for both engines
  on traits with means 50 and 1000 (no scale mismatch).
- Profile arithmetic (information terms, Gauss-Legendre nodes and weights, region splitting, quadrature
  change of variable, Cholesky precision draw) read through; no error found.

Scripts used (scratch, not in the repository): P2-1.R (column order), P2-2.R (fit reuse), auto.R, rng.R.
No finding, so none is referenced as a repro.
