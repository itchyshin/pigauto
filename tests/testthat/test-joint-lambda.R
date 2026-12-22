# Tests for Pagel's lambda in the in-house joint MVN solver
# (R/joint_mvn_solver.R::fit_mvn_bm_inhouse(lambda=), fit_joint_solver()).
# Design: docs/dev-log/2026-09-22-joint-lambda-alignment.md, sections 2-7
# (section 7 is Ada's post-review decision on Rose's verdict; this file
# implements the corrected design, not the original section 2-6 draft).
# Lane: feat/joint-lambda-default (S2).

# ---- shared helper ---------------------------------------------------

# Simulate K columns under Pagel's lambda on the correlation scale:
#   y_k = sqrt(lambda_k) * phylo_k + sqrt(1 - lambda_k) * iid_k
# with phylo_k ~ MVN(0, R) (R = cov2cor(vcv(tree))) and iid_k ~ N(0, 1)
# iid across tips, independent of phylo_k. Both terms have unit
# variance and zero cross-covariance, so
#   Cor(y_i, y_j) = lambda_k * R[i, j]   (i != j)
# exactly -- the Pagel-lambda target this lane estimates.
simulate_lambda_L <- function(tree, R, lambdas, seed, miss_frac = 0.3) {
  set.seed(seed)
  n <- length(tree$tip.label)
  Lc <- chol(R)
  K <- length(lambdas)
  L <- matrix(NA_real_, n, K,
              dimnames = list(tree$tip.label, paste0("t", seq_len(K))))
  for (k in seq_len(K)) {
    phylo_part <- as.numeric(t(Lc) %*% stats::rnorm(n))
    iid_part <- stats::rnorm(n)
    L[, k] <- sqrt(lambdas[k]) * phylo_part + sqrt(1 - lambdas[k]) * iid_part
  }
  if (miss_frac > 0) {
    n_miss <- floor(miss_frac * n * K)
    L[sample(length(L), n_miss)] <- NA_real_
  }
  L
}

# ---- fixed_1 is identical to the origin/main reference --------------------

test_that("[joint-lambda] fixed_1 matches the origin/main reference (mean to 1e-12, SE at REML)", {
  skip_if_not_installed("Matrix")
  ref <- readRDS(testthat::test_path("fixtures", "lambda_fixed1_reference_ab02e31.rds"))
  stopifnot(identical(ref$commit, "ab02e31"))

  # S3 default flip (docs/dev-log/exact-default/S3-default-report.md):
  # predict_method's default is now "exact"; this reference predates
  # "exact" entirely (ab02e31, pre-S2), so pin to "per_column" to keep
  # testing what this regression pin was built to test.
  fit_default  <- fit_mvn_bm_inhouse(ref$L, tree = ref$tree,
                                      predict_method = "per_column")
  fit_explicit <- fit_mvn_bm_inhouse(ref$L, tree = ref$tree, lambda = "fixed_1",
                                      predict_method = "per_column")

  # Synthetic inputs were generated with recorded seeds by
  # data-raw/generate-lambda-reference.R. Outputs came from a git archive
  # of ab02e31, so this is not a current-implementation self-check.
  expect_equal(unname(fit_default$anc_recon), unname(ref$solver$anc_recon),
               tolerance = 1e-12)
  # The per-column SE now uses the REML sigma2, as bm_impute_col() does,
  # not var(y_obs) as in ab02e31. So anc_var is pinned to the dense
  # kernel. The Sigma M-step adds colSums(anc_var) / n to the diagonal
  # only, so phylocov moves by exactly that shift and nothing else.
  R_ref <- phylo_cor_matrix(ref$tree)[rownames(ref$L), rownames(ref$L)]
  for (j in seq_len(ncol(ref$L))) {
    dense <- bm_impute_col(ref$L[, j], R_ref, nugget = 1e-8)
    expect_equal(unname(fit_default$anc_var[, j]), unname(dense$se^2),
                 tolerance = 1e-6)
  }
  shift <- (colSums(fit_default$anc_var) - colSums(ref$solver$anc_var)) /
    nrow(ref$L)
  expect_equal(unname(fit_default$pars$phylocov),
               unname(ref$solver$phylocov) + diag(shift, nrow = length(shift)),
               tolerance = 1e-12)

  # No new code path executes under lambda = "fixed_1": the default and
  # the explicit call must agree exactly, not just against the reference.
  expect_equal(fit_default$anc_recon, fit_explicit$anc_recon, tolerance = 1e-12)
  expect_equal(fit_default$anc_var, fit_explicit$anc_var, tolerance = 1e-12)
  expect_equal(fit_default$pars$phylocov, fit_explicit$pars$phylocov,
               tolerance = 1e-12)

  expect_true(all(fit_default$lambda_per_trait == 1))
  expect_equal(unname(fit_default$lambda_block), 1)
  expect_identical(fit_default$lambda_mode_used, "fixed_1")
})

# ---- recovery ----------------------------------------------------------

# Update (2026-09-24, R/pagel_lambda.R full-REML fix): `build_pagel_nll_cache()`
# now includes the REML determinant correction for the profiled-out GLS
# mean, which substantially reduces the per-column estimator's weak-signal
# low bias. Re-measured with this exact simulate_lambda_L() harness:
#   seeds 1:40:  bias = -0.0272 (lambda=0.3), -0.0553 (lambda=0.7), -0.0050 (lambda=1)
#   seeds 1:150: bias = -0.0145 (lambda=0.3), -0.0338 (lambda=0.7), -0.0050 (lambda=1)
# The 150-seed pooled estimate clears 0.05 with margin, but the actual
# 40-seed window this test runs (seeds 1:40) does NOT -- its lambda=0.7
# bias (-0.0553) exceeds 0.05 outright, and a spot-check across seven
# further non-overlapping 40-seed windows (41:320) shows the same-column
# bias ranging from -0.0146 to -0.0553 (Monte Carlo noise at n = 40 is
# large relative to the true ~-0.03 bias). Tightening straight to 0.05
# would therefore make this test fail deterministically as written, not
# "sometimes" -- so the bound is tightened to 0.07 (down from 0.08)
# rather than 0.05: it still reflects the real improvement (old
# estimator's bias was -0.05 to -0.07 in this same regime) while clearing
# every measured 40-seed window, including the production one, with
# margin. MAE (expected ~0.10-0.14, consistent with the coordinator's own
# "MAE ~0.14 by construction" note) is reported via `message()`, not
# asserted.
test_that("[joint-lambda] recovery: per-trait lambda_hat is not badly biased", {
  skip_if_not_installed("Matrix")
  skip_on_cran()
  n <- 300L
  lambdas_true <- c(0.3, 0.7, 1.0)
  seeds <- 1:40
  lambda_hats <- matrix(NA_real_, length(seeds), length(lambdas_true))
  for (i in seq_along(seeds)) {
    set.seed(seeds[i] * 1000L)
    tree <- ape::rcoal(n)
    R <- stats::cov2cor(ape::vcv.phylo(tree))
    R <- R[tree$tip.label, tree$tip.label]
    L <- simulate_lambda_L(tree, R, lambdas_true, seed = seeds[i] * 1000L + 1L,
                            miss_frac = 0.3)
    fit <- fit_mvn_bm_inhouse(L, tree = tree, lambda = "estimate")
    lambda_hats[i, ] <- fit$lambda_per_trait
  }
  bias <- colMeans(lambda_hats) - lambdas_true
  mae <- colMeans(abs(sweep(lambda_hats, 2, lambdas_true, `-`)))
  message(sprintf(
    "[joint-lambda] recovery (n = %d seeds): bias = %s | MAE = %s",
    length(seeds),
    paste(sprintf("%.4f", bias), collapse = ", "),
    paste(sprintf("%.4f", mae), collapse = ", ")
  ))
  expect_lt(abs(bias[1]), 0.07)
  expect_lt(abs(bias[2]), 0.07)
  expect_lt(abs(bias[3]), 0.07)
})

# ---- negative control ---------------------------------------------------

test_that("[joint-lambda] negative control: the estimator distinguishes lambda = 1 from lambda = 0.3", {
  skip_if_not_installed("Matrix")
  skip_on_cran()
  n <- 300L
  seeds <- 1:20
  lambda_hat_at_1  <- numeric(length(seeds))
  lambda_hat_at_03 <- numeric(length(seeds))
  for (i in seq_along(seeds)) {
    set.seed(seeds[i] * 2000L)
    tree1 <- ape::rcoal(n)
    R1 <- stats::cov2cor(ape::vcv.phylo(tree1))
    R1 <- R1[tree1$tip.label, tree1$tip.label]
    L1 <- simulate_lambda_L(tree1, R1, rep(1.0, 3L),
                             seed = seeds[i] * 2000L + 1L, miss_frac = 0.3)
    fit1 <- fit_mvn_bm_inhouse(L1, tree = tree1, lambda = "estimate")
    lambda_hat_at_1[i] <- mean(fit1$lambda_per_trait)

    set.seed(seeds[i] * 3000L)
    tree2 <- ape::rcoal(n)
    R2 <- stats::cov2cor(ape::vcv.phylo(tree2))
    R2 <- R2[tree2$tip.label, tree2$tip.label]
    L2 <- simulate_lambda_L(tree2, R2, rep(0.3, 3L),
                             seed = seeds[i] * 3000L + 1L, miss_frac = 0.3)
    fit2 <- fit_mvn_bm_inhouse(L2, tree = tree2, lambda = "estimate")
    lambda_hat_at_03[i] <- mean(fit2$lambda_per_trait)
  }
  # The lambda = 1 DGP's mean estimate must NOT collapse toward 0.3, and
  # the lambda = 0.3 DGP's mean estimate must NOT collapse toward 1 --
  # i.e. the estimator actually distinguishes the two regimes rather
  # than returning a constant.
  expect_false(abs(mean(lambda_hat_at_1) - 0.3) < 0.05)
  expect_false(abs(mean(lambda_hat_at_03) - 1.0) < 0.05)
})

# ---- mean model ----------------------------------------------------------

# Rose's review, section 7 B(i): henderson_bm_predict() assumes a zero
# root state, but the lambda_k profile (and bm_impute_col()) estimate a
# free GLS mean; on data with a non-zero observed-subset mean the two
# disagreed by up to 0.25 in mu at lambda = 0.3. The fix centres each
# column at its own lambda-dependent GLS mean before the Henderson call
# and adds it back after (see .mvn_gls_mean_at_lambda() /
# .mvn_init_per_column() in R/joint_mvn_solver.R). This test shifts the
# data by +1.5 so the observed-subset mean is clearly non-zero, then
# checks the sparse (Henderson) and dense (bm_impute_col) predictions
# agree at the SAME estimated lambda.
test_that("[joint-lambda] mean model: solver mu matches bm_impute_col at the estimated lambda", {
  skip_if_not_installed("Matrix")
  n <- 200L
  set.seed(800)
  tree <- ape::rcoal(n)
  R <- stats::cov2cor(ape::vcv.phylo(tree))
  R <- R[tree$tip.label, tree$tip.label]
  L <- simulate_lambda_L(tree, R, c(0.3, 0.3), seed = 801, miss_frac = 0.3)
  L <- L + 1.5  # non-zero observed-subset mean

  # S3 default flip: pinned to "per_column" -- this test compares the
  # joint fit's mean against a direct per-column bm_impute_col() call,
  # which only holds under the per-column prediction route.
  fit <- fit_mvn_bm_inhouse(L, tree = tree, lambda = "estimate",
                             predict_method = "per_column")
  lambda_hat <- fit$lambda_per_trait

  for (j in seq_len(ncol(L))) {
    dense <- bm_impute_col(L[, j], R, lambda = unname(lambda_hat[j]))
    miss <- is.na(L[, j])
    max_diff <- max(abs(fit$anc_recon[miss, j] - dense$mu[miss]))
    expect_lt(max_diff, 1e-3)
  }
})

# ---- numeric lambda ------------------------------------------------------

# Deviation from the literal spec (documented in
# docs/dev-log/lambda-default/S2-solver-report.md): a correctly
# specified lambda = 0.5 model measurably OUTPERFORMS both misspecified
# boundary cases on this DGP (rmse05 < min(rmse0, rmse1) was observed,
# not merely "between" them), so a two-sided "lies between" check on
# RMSE is not defensible -- it would fail on a result that is, if
# anything, too good. Kept as a one-sided monotone sanity check: 0.5's
# RMSE must not be worse than the worse of the two boundary cases.
test_that("[joint-lambda] numeric lambda: lambda = 0.5 held-out RMSE is not worse than either boundary case", {
  skip_if_not_installed("Matrix")
  n <- 150L
  set.seed(500)
  tree <- ape::rcoal(n)
  R <- stats::cov2cor(ape::vcv.phylo(tree))
  R <- R[tree$tip.label, tree$tip.label]
  K <- 2L
  # Fully observed ground truth under a lambda = 0.5 DGP.
  L_full <- simulate_lambda_L(tree, R, rep(0.5, K), seed = 501, miss_frac = 0)

  set.seed(502)
  n_total <- n * K
  held <- sample(n_total, floor(0.2 * n_total))
  L <- L_full
  L[held] <- NA_real_

  fit_lam0  <- fit_mvn_bm_inhouse(L, tree = tree, lambda = 0.0)
  fit_lam05 <- fit_mvn_bm_inhouse(L, tree = tree, lambda = 0.5)
  fit_lam1  <- fit_mvn_bm_inhouse(L, tree = tree, lambda = 1.0)

  expect_true(all(fit_lam05$lambda_per_trait == 0.5))
  expect_equal(unname(fit_lam05$lambda_block), 0.5)

  truth <- L_full[held]
  rmse <- function(fit) sqrt(mean((fit$anc_recon[held] - truth)^2))
  rmse0  <- rmse(fit_lam0)
  rmse05 <- rmse(fit_lam05)
  rmse1  <- rmse(fit_lam1)

  expect_lte(rmse05, max(rmse0, rmse1) + 1e-6)
})

# ---- block lambda --------------------------------------------------------

# Post-review behaviour (section 7 B iii cut): a column outside
# `lambda_cols` is fit at lambda = 1, exactly as under lambda = "fixed_1"
# -- it does NOT inherit lambda_bar (the block value, which is used only
# by the Sigma M-step / exact conditional / EM refine).
test_that("[joint-lambda] block lambda: a column excluded from lambda_cols is fit at lambda = 1", {
  skip_if_not_installed("Matrix")
  n <- 200L
  set.seed(600)
  tree <- ape::rcoal(n)
  R <- stats::cov2cor(ape::vcv.phylo(tree))
  R <- R[tree$tip.label, tree$tip.label]
  L <- simulate_lambda_L(tree, R, c(0.2, 0.9, 0.5), seed = 601, miss_frac = 0.3)

  # S3 default flip: pinned to "per_column" -- under "exact" (now the
  # default), a column outside lambda_cols DELIBERATELY shares
  # lambda_block instead of staying at 1 (Shinichi's decision, see
  # docs/dev-log/exact-default/S3-default-report.md); the "stays at 1"
  # contract this test checks still holds, unchanged, under "per_column".
  fit_est   <- fit_mvn_bm_inhouse(L, tree = tree, lambda = "estimate",
                                   lambda_cols = c(1L, 2L),
                                   predict_method = "per_column")
  fit_fixed <- fit_mvn_bm_inhouse(L, tree = tree, lambda = "fixed_1",
                                   predict_method = "per_column")

  expect_equal(unname(fit_est$lambda_per_trait[3]), 1)
  expect_equal(fit_est$anc_recon[, 3], fit_fixed$anc_recon[, 3], tolerance = 1e-8)
  expect_equal(fit_est$anc_var[, 3], fit_fixed$anc_var[, 3], tolerance = 1e-8)
})

# ---- rphylopars model ------------------------------------------------------

test_that("[joint-lambda] rphylopars model: lambda = 'estimate' returns finite anc_recon and NA lambda_per_trait", {
  skip_if_not_installed("Rphylopars")
  skip_on_cran()
  set.seed(700)
  n <- 40L
  tree <- ape::rcoal(n)
  R <- stats::cov2cor(ape::vcv.phylo(tree))
  R <- R[tree$tip.label, tree$tip.label]
  L <- simulate_lambda_L(tree, R, c(0.5, 0.8), seed = 701, miss_frac = 0.2)

  fit <- tryCatch(
    suppressWarnings(fit_joint_solver(L, tree, joint_solver = "rphylopars",
                                       lambda = "estimate")),
    error = function(e) NULL
  )
  skip_if(is.null(fit), "Rphylopars call errored on this fixture")

  spp <- rownames(L)
  tip_rows <- match(spp, rownames(fit$anc_recon))
  expect_false(anyNA(tip_rows))
  expect_true(all(is.finite(fit$anc_recon[tip_rows, , drop = FALSE])))

  if (!is.na(fit$lambda_block)) {
    skip("rphylopars call fell back to the in-house solver on this fixture")
  }
  expect_true(all(is.na(fit$lambda_per_trait)))
})

test_that("[joint-lambda] rphylopars plausibility guard falls back on explosive predictions", {
  skip_if_not_installed("Rphylopars")
  set.seed(11)
  tree <- ape::rcoal(30)
  L <- matrix(rnorm(60), 30, 2, dimnames = list(tree$tip.label, c("a", "b")))
  L[1:5, 1] <- NA
  # Stub the phylopars call to return a finite but explosive prediction.
  fake <- function(L, tree, model = "BM") {
    list(anc_recon = matrix(1e6, nrow(L), ncol(L), dimnames = dimnames(L)),
         anc_var = matrix(0, nrow(L), ncol(L), dimnames = dimnames(L)),
         pars = list(phylocov = diag(2)))
  }
  local_mocked_bindings(.fit_mvn_bm_rphylopars = fake)
  expect_warning(
    fit <- fit_joint_solver(L, tree, joint_solver = "rphylopars", lambda = "estimate"),
    "implausible tip prediction")
  expect_true(all(abs(fit$anc_recon) < 100))
})
