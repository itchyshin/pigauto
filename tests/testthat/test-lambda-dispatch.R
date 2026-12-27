# Tests for the S4 dispatcher slice (feat/joint-lambda-default):
# fit_baseline()'s lambda_mode = "estimate" default now keeps
# continuous-family columns on the joint MVN / threshold-joint path
# (lambda-aware via R/joint_mvn_solver.R's lambda_cols), instead of
# discarding that fit's continuous output for a separate per-column
# re-fit. Design: docs/dev-log/2026-09-22-joint-lambda-alignment.md
# section 7; dispatch changes: R/fit_baseline.R, R/joint_mvn_baseline.R,
# R/joint_threshold_baseline.R.

# ---- shared fixture --------------------------------------------------

# 3 continuous BM(lambda = 0.3) traits + 1 binary + 1 three-level
# categorical, all correlated with the SAME tree, 30% NA per column.
make_lambda_dispatch_fixture <- function(seed = 900L, n = 80L,
                                          lambda_true = 0.3,
                                          miss_frac = 0.3) {
  set.seed(seed)
  tree <- ape::rcoal(n)
  R <- stats::cov2cor(ape::vcv.phylo(tree))
  R <- R[tree$tip.label, tree$tip.label]
  Lc <- chol(R)
  gen_bm_lambda <- function(lam) {
    phylo_part <- as.numeric(t(Lc) %*% stats::rnorm(n))
    iid_part <- stats::rnorm(n)
    sqrt(lam) * phylo_part + sqrt(1 - lam) * iid_part
  }
  c1 <- gen_bm_lambda(lambda_true)
  c2 <- gen_bm_lambda(lambda_true)
  c3 <- gen_bm_lambda(lambda_true)

  # Binary + categorical: threshold a phylo-correlated latent for some
  # signal. lambda has no meaning for these types (B iii cut); this is
  # for realism only.
  lat_b <- as.numeric(t(Lc) %*% stats::rnorm(n))
  b1 <- factor(ifelse(lat_b > stats::median(lat_b), "yes", "no"))
  lat_k <- as.numeric(t(Lc) %*% stats::rnorm(n))
  brks <- stats::quantile(lat_k, c(0, 1 / 3, 2 / 3, 1))
  k1 <- factor(cut(lat_k, brks, labels = c("A", "B", "C"),
                   include.lowest = TRUE))

  df <- data.frame(c1 = c1, c2 = c2, c3 = c3, b1 = b1, k1 = k1,
                    row.names = tree$tip.label)
  for (col in c("c1", "c2", "c3", "b1", "k1")) {
    df[sample(n, round(miss_frac * n)), col] <- NA
  }
  list(tree = tree, df = df)
}

fit_dispatch_baseline <- function(fx, ..., splits_seed = 1L) {
  pd <- preprocess_traits(fx$df, fx$tree)
  spl <- make_missing_splits(pd$X_scaled, seed = splits_seed,
                              trait_map = pd$trait_map)
  list(pd = pd, splits = spl,
       bl = fit_baseline(pd, fx$tree, splits = spl, ...))
}

# ---- joint path under estimate --------------------------------------

test_that("[lambda-dispatch] joint path under estimate", {
  withr::local_options(pigauto.joint_model = "shared")   # about the older model
  fx <- make_lambda_dispatch_fixture()
  fit <- NULL
  expect_no_warning(
    fit <- fit_dispatch_baseline(fx, lambda_mode = "estimate")
  )
  bl <- fit$bl
  cont_names <- c("c1", "c2", "c3")
  expect_true(all(bl$path[cont_names] %in% c("joint_mvn", "threshold_joint")))
})

# ---- lambda_per_trait populated ---------------------------------------

test_that("[lambda-dispatch] lambda_per_trait populated", {
  fx <- make_lambda_dispatch_fixture()
  # S5c (rose-review.md, required change 5): this test's b1/lambda_block
  # assertion below is specifically about the "exact" route's own
  # exact-route exception (S3) -- it is not about what "auto" happens to
  # pick for b1 on this particular fixture/seed. Force the route explicitly
  # instead of relying on "auto" (the default) to land on "exact".
  # discrete_lambda = "fixed_1": the new default estimates b1's own lambda,
  # so the lambda_block / lambda = 1 assertions below test the old path.
  fit <- fit_dispatch_baseline(fx, lambda_mode = "estimate",
                                predict_method = "exact",
                                discrete_lambda = "fixed_1")
  pd <- fit$pd; bl <- fit$bl

  expect_true(is.numeric(bl$lambda_per_trait))
  expect_length(bl$lambda_per_trait, ncol(pd$X_scaled))
  expect_identical(names(bl$lambda_per_trait), colnames(pd$X_scaled))

  cont_names <- colnames(pd$X_scaled)[c(pd$trait_map$c1$latent_cols,
                                         pd$trait_map$c2$latent_cols,
                                         pd$trait_map$c3$latent_cols)]
  # Per-trait lambda comes from ml_lambda_for_col() (R/bm_internal.R),
  # whose grid spans [0.005, 0.999] -- not [0.01, 0.999] (that
  # interval is the SOLVER's own block-lambda optimize() range, a
  # different estimator; see R/joint_mvn_solver.R's .mvn_resolve_lambda()).
  lam_cont <- bl$lambda_per_trait[cont_names]
  expect_true(all(lam_cont >= 0.005 & lam_cont <= 0.999))
  expect_false(all(lam_cont == 1))

  disc_names <- setdiff(colnames(pd$X_scaled), cont_names)
  # b1 (binary) is fit IN THE SAME threshold-joint call as c1/c2/c3, so it
  # is subject to .mvn_resolve_lambda()'s exact-route exception (S3):
  # under predict_method = "exact" (the default) it deliberately shares
  # lambda_block rather than staying fixed at 1 -- the exact conditional
  # needs one internally-consistent R(lambda) shared across every column
  # in that fit. k1 (categorical, 3 levels) never goes through that
  # call at all: R/ovr_categorical.R runs K independent binary fits, each
  # deliberately pinned to lambda_mode = "fixed_1" regardless of the
  # caller's lambda_mode/predict_method (see its own header comment), so
  # its latent columns stay at 1 in EVERY route. See
  # docs/dev-log/exact-default/S4-fixes-report.md.
  bin_names <- colnames(pd$X_scaled)[pd$trait_map$b1$latent_cols]
  cat_names <- setdiff(disc_names, bin_names)

  expect_true(is.finite(bl$lambda_block))
  expect_equal(unname(bl$lambda_per_trait[bin_names]),
               rep(bl$lambda_block, length(bin_names)))
  expect_true(all(bl$lambda_per_trait[cat_names] == 1))

  bl_pc <- fit_dispatch_baseline(fx, lambda_mode = "estimate",
                                  predict_method = "per_column",
                                  discrete_lambda = "fixed_1")$bl
  expect_true(all(bl_pc$lambda_per_trait[disc_names] == 1))
})

# New default (discrete_lambda = "estimate"): the binary column carries its own
# estimated lambda, in [0, 1] and below 1 at this fixture's low signal.
test_that("[lambda-dispatch] discrete_lambda = 'estimate' (default) gives the binary column its own lambda", {
  fx <- make_lambda_dispatch_fixture()
  for (pm in c("exact", "per_column")) {
    bl <- fit_dispatch_baseline(fx, lambda_mode = "estimate",
                                 predict_method = pm)$bl
    expect_identical(bl$discrete_lambda, "estimate")
    lam_b <- unname(bl$lambda_per_trait["b1=yes"])
    if (is.na(lam_b)) lam_b <- unname(bl$lambda_per_trait[grep("^b1", names(bl$lambda_per_trait))[1]])
    expect_true(is.finite(lam_b) && lam_b >= 0 && lam_b <= 1, info = pm)
  }
  bl_pc <- fit_dispatch_baseline(fx, lambda_mode = "estimate",
                                  predict_method = "per_column")$bl
  bn <- grep("^b1", names(bl_pc$lambda_per_trait), value = TRUE)
  expect_true(any(bl_pc$lambda_per_trait[bn] < 1))
})

# ---- covariates keep lambda --------------------------------------------

test_that("[lambda-dispatch] covariates keep lambda", {
  # Isolate the per-column covariate path (bm_impute_col_with_cov()): a
  # single continuous trait keeps bm_cols == 1, which is below
  # use_continuous_joint's >= 2 threshold and has no binary/ordinal for
  # use_threshold_joint, so no joint dispatch fires and no P1-8
  # "covariates ignored by the joint baseline" warning competes with the
  # assertion below.
  set.seed(902L)
  n <- 80L
  tree <- ape::rcoal(n)
  R <- stats::cov2cor(ape::vcv.phylo(tree))
  R <- R[tree$tip.label, tree$tip.label]
  Lc <- chol(R)
  phylo_part <- as.numeric(t(Lc) %*% stats::rnorm(n))
  iid_part <- stats::rnorm(n)
  y <- sqrt(0.3) * phylo_part + sqrt(0.7) * iid_part
  df <- data.frame(c1 = y, row.names = tree$tip.label)
  df$c1[sample(n, round(0.3 * n))] <- NA
  covs <- data.frame(env1 = stats::rnorm(n), env2 = stats::rnorm(n),
                      row.names = tree$tip.label)
  pd <- preprocess_traits(df, tree, covariates = covs)
  spl <- make_missing_splits(pd$X_scaled, seed = 1, trait_map = pd$trait_map)

  bl <- NULL
  expect_no_warning(
    bl <- fit_baseline(pd, tree, splits = spl, lambda_mode = "estimate")
  )
  cont_name <- colnames(pd$X_scaled)[pd$trait_map$c1$latent_cols]
  expect_false(isTRUE(unname(bl$lambda_per_trait[cont_name]) == 1))
})

# ---- lambda_fixed rebuild -----------------------------------------------

test_that("[lambda-dispatch] lambda_fixed rebuild", {
  withr::local_options(pigauto.joint_model = "shared")   # about the older model
  fx <- make_lambda_dispatch_fixture()
  fit <- fit_dispatch_baseline(fx, lambda_mode = "estimate")
  pd <- fit$pd; spl <- fit$splits; bl <- fit$bl

  bl_rebuilt <- fit_baseline(pd, fx$tree, splits = spl,
                              lambda_mode = "estimate",
                              lambda_fixed = bl$lambda_per_trait)
  expect_equal(bl_rebuilt$mu, bl$mu, tolerance = 1e-8)
  expect_equal(bl_rebuilt$se, bl$se, tolerance = 1e-8)
})

# ---- partial lambda_fixed defaults missing columns to 1 (Rose review) -----

# Required change 2 from docs/dev-log/lambda-default/rose-final-review.md:
# `fit_baseline()`'s roxygen for `lambda_fixed` says "Columns not present
# in `lambda_fixed` keep their lambda = 1 default", but a PARTIAL vector
# used to error ("numeric 'lambda' vector must have all entries in [0,
# 1]") because R/joint_mvn_baseline.R and R/joint_threshold_baseline.R
# both subset `lambda_fixed` by column name without filling in the
# missing names first, leaving NA. Threshold-joint variant (this fixture
# has a binary + categorical column, so `use_threshold_joint` fires):
test_that("[lambda-dispatch] partial lambda_fixed defaults missing columns to 1 (threshold-joint)", {
  # per-column contract; under the exact default this does not hold
  # because the exact conditional couples every joint column through one
  # shared Sigma / R(lambda_block) -- fixing ONE column's lambda still
  # changes the OTHER columns' predictions (they are not independent), so
  # "other columns match a fixed_1 fit" is a per-column-only property. See
  # docs/dev-log/exact-default/S4-fixes-report.md.
  fx <- make_lambda_dispatch_fixture()
  fit <- fit_dispatch_baseline(fx, lambda_mode = "estimate",
                                predict_method = "per_column")
  pd <- fit$pd; spl <- fit$splits; bl <- fit$bl

  partial <- bl$lambda_per_trait["c1"]  # names only ONE of the three continuous columns

  # discrete_lambda = "fixed_1" on both fits: under the new default the
  # categorical one-vs-rest fits would estimate their own lambda and differ.
  bl_partial <- NULL
  expect_no_error(
    bl_partial <- fit_baseline(pd, fx$tree, splits = spl,
                                lambda_fixed = partial,
                                predict_method = "per_column",
                                discrete_lambda = "fixed_1")
  )
  bl_fixed1 <- fit_baseline(pd, fx$tree, splits = spl, lambda_mode = "fixed_1",
                             predict_method = "per_column",
                             discrete_lambda = "fixed_1")

  other_cols <- setdiff(colnames(pd$X_scaled), names(partial))
  expect_equal(bl_partial$mu[, other_cols], bl_fixed1$mu[, other_cols],
               tolerance = 1e-8)
  expect_equal(bl_partial$se[, other_cols], bl_fixed1$se[, other_cols],
               tolerance = 1e-8)
})

# Exact-route counterpart (S4): a partial lambda_fixed still runs under the
# default and the NAMED column is fit at exactly the given lambda, even
# though (per the per-column-contract test above) the other columns are
# allowed to move because they are coupled through the shared exact
# conditional.
test_that("[lambda-dispatch] partial lambda_fixed runs under exact and uses the named lambda (threshold-joint)", {
  fx <- make_lambda_dispatch_fixture()
  fit <- fit_dispatch_baseline(fx, lambda_mode = "estimate")
  pd <- fit$pd; spl <- fit$splits; bl <- fit$bl

  partial <- bl$lambda_per_trait["c1"]

  bl_partial <- NULL
  expect_no_error(
    bl_partial <- fit_baseline(pd, fx$tree, splits = spl,
                                lambda_fixed = partial)
  )
  expect_true(all(is.finite(bl_partial$mu)))
  expect_equal(unname(bl_partial$lambda_per_trait["c1"]), unname(partial))
})

# Continuous-only variant (>= 2 continuous columns, no binary/ordinal),
# which dispatches to `use_continuous_joint` / `fit_joint_mvn_baseline()`
# instead -- the OTHER call site the review flagged
# (R/joint_mvn_baseline.R:~129).
#
# per-column contract; under the exact default this does not hold because
# the exact conditional couples every joint column through one shared
# Sigma / R(lambda_block), so fixing c1's lambda still moves c2's
# prediction. See docs/dev-log/exact-default/S4-fixes-report.md.
test_that("[lambda-dispatch] partial lambda_fixed defaults missing columns to 1 (joint MVN)", {
  set.seed(903L)
  n <- 80L
  tree <- ape::rcoal(n)
  R <- stats::cov2cor(ape::vcv.phylo(tree))
  R <- R[tree$tip.label, tree$tip.label]
  Lc <- chol(R)
  gen_bm_lambda <- function(lam) {
    phylo_part <- as.numeric(t(Lc) %*% stats::rnorm(n))
    iid_part <- stats::rnorm(n)
    sqrt(lam) * phylo_part + sqrt(1 - lam) * iid_part
  }
  df <- data.frame(c1 = gen_bm_lambda(0.3), c2 = gen_bm_lambda(0.3),
                    row.names = tree$tip.label)
  df$c1[sample(n, round(0.3 * n))] <- NA
  df$c2[sample(n, round(0.3 * n))] <- NA

  pd  <- preprocess_traits(df, tree)
  spl <- make_missing_splits(pd$X_scaled, seed = 1, trait_map = pd$trait_map)

  bl <- fit_baseline(pd, tree, splits = spl, lambda_mode = "estimate",
                      predict_method = "per_column")
  expect_identical(unname(bl$path[c("c1", "c2")]), c("joint_mvn", "joint_mvn"))

  partial <- bl$lambda_per_trait["c1"]

  bl_partial <- NULL
  expect_no_error(
    bl_partial <- fit_baseline(pd, tree, splits = spl, lambda_fixed = partial,
                                predict_method = "per_column")
  )
  bl_fixed1 <- fit_baseline(pd, tree, splits = spl, lambda_mode = "fixed_1",
                             predict_method = "per_column")

  expect_equal(unname(bl_partial$mu[, "c2"]), unname(bl_fixed1$mu[, "c2"]),
               tolerance = 1e-8)
  expect_equal(unname(bl_partial$se[, "c2"]), unname(bl_fixed1$se[, "c2"]),
               tolerance = 1e-8)
})

# Exact-route counterpart (S4): the partial call still runs under the
# default and c1 is fit at exactly the given lambda (see the
# threshold-joint counterpart above for the same reasoning).
test_that("[lambda-dispatch] partial lambda_fixed runs under exact and uses the named lambda (joint MVN)", {
  set.seed(903L)
  n <- 80L
  tree <- ape::rcoal(n)
  R <- stats::cov2cor(ape::vcv.phylo(tree))
  R <- R[tree$tip.label, tree$tip.label]
  Lc <- chol(R)
  gen_bm_lambda <- function(lam) {
    phylo_part <- as.numeric(t(Lc) %*% stats::rnorm(n))
    iid_part <- stats::rnorm(n)
    sqrt(lam) * phylo_part + sqrt(1 - lam) * iid_part
  }
  df <- data.frame(c1 = gen_bm_lambda(0.3), c2 = gen_bm_lambda(0.3),
                    row.names = tree$tip.label)
  df$c1[sample(n, round(0.3 * n))] <- NA
  df$c2[sample(n, round(0.3 * n))] <- NA

  pd  <- preprocess_traits(df, tree)
  spl <- make_missing_splits(pd$X_scaled, seed = 1, trait_map = pd$trait_map)

  bl <- fit_baseline(pd, tree, splits = spl, lambda_mode = "estimate")
  partial <- bl$lambda_per_trait["c1"]

  bl_partial <- NULL
  expect_no_error(
    bl_partial <- fit_baseline(pd, tree, splits = spl, lambda_fixed = partial)
  )
  expect_true(all(is.finite(bl_partial$mu)))
  expect_equal(unname(bl_partial$lambda_per_trait["c1"]), unname(partial))
})

# ---- cv and bayes still per-column --------------------------------------

test_that("[lambda-dispatch] cv and bayes still per-column", {
  skip_on_cran()
  fx <- make_lambda_dispatch_fixture()
  fit_cv <- fit_dispatch_baseline(fx, lambda_mode = "cv")
  cont_names <- c("c1", "c2", "c3")
  expect_true(all(fit_cv$bl$path[cont_names] == "per_column_bm"))
})

# ---- fixed_1 dispatcher reference ---------------------------------------

# per-column contract; under the exact default this does not hold because
# `ref` was captured (ab02e31) before predict_method = "exact" existed as
# the default -- the exact conditional legitimately produces different
# imputed-cell numbers even at lambda = 1. See
# docs/dev-log/exact-default/S4-fixes-report.md.
test_that("[lambda-dispatch] fixed_1 dispatcher reference", {
  # Pins the decoding rule used before issue 379.
  withr::local_options(pigauto.binary_decode = "probit")
  ref <- readRDS(testthat::test_path("fixtures",
                                      "lambda_fixed1_reference_ab02e31.rds"))
  pd <- preprocess_traits(ref$df, ref$tree)
  # discrete_lambda = "fixed_1": the reference predates estimated discrete lambda.
  bl <- fit_baseline(pd, ref$tree, splits = ref$splits, lambda_mode = "fixed_1",
                      predict_method = "per_column", discrete_lambda = "fixed_1")

  # The per-column SE now uses the REML sigma2, as bm_impute_col() does,
  # not var(y_obs) as in ab02e31. So:
  # - continuous means (c1, c2, c3) still match the reference to 1e-12;
  # - continuous SEs are pinned to the dense kernel on the split-masked
  #   latent columns, not to the reference;
  # - discrete SEs are still 0, as in the reference;
  # - binary and categorical probabilities move, because they are decoded
  #   through pnorm(mu / sqrt(1 + se^2)). The class does not change here.
  #   sum(mu[, "b1"]) moved from 5.03773544230246 and sum(mu[, k1]) from
  #   -223.561906998323. The largest cell change is 0.213 (b1, logit
  #   scale) and 0.101 (k1, log-probability scale).
  cont <- c("c1", "c2", "c3")
  disc <- setdiff(colnames(ref$baseline$mu), cont)
  expect_equal(bl$mu[, cont], ref$baseline$mu[, cont], tolerance = 1e-12)
  expect_equal(bl$se[, disc], ref$baseline$se[, disc], tolerance = 1e-12)

  X <- pd$X_scaled
  X[c(ref$splits$val_idx, ref$splits$test_idx)] <- NA
  R_ref <- phylo_cor_matrix(ref$tree)[rownames(X), rownames(X)]
  for (j in cont) {
    dense <- bm_impute_col(X[, j], R_ref, nugget = 1e-8)
    expect_equal(unname(bl$se[, j]), unname(dense$se), tolerance = 1e-6)
  }

  expect_identical(sign(bl$mu[, "b1"]), sign(ref$baseline$mu[, "b1"]))
  k_cols <- grep("^k1=", colnames(bl$mu), value = TRUE)
  expect_identical(max.col(bl$mu[, k_cols], ties.method = "first"),
                   max.col(ref$baseline$mu[, k_cols], ties.method = "first"))
  expect_equal(sum(bl$mu[, "b1"]), 5.4827988569328, tolerance = 1e-6)
  expect_equal(sum(bl$mu[, k_cols]), -222.418307548236, tolerance = 1e-6)
  expect_identical(bl$path, ref$baseline$path)
})

# ---- ordinal stays at lambda = 1 under estimate (Rose review, 2026-09-23) --

# 2 continuous BM(lambda = 0.3) traits + 1 three-level ordinal trait, all
# correlated with the SAME tree, 30% NA per column. Small enough (K = 3)
# that R/fit_baseline.R's "Per-trait ordinal path selection" block
# (~line 606) exercises all three candidates (threshold_joint, the
# BM-via-MVN alternative, and the K-class-OVR LP alternative) across
# seeds, matching the regime Rose's review reproduced the leak in
# (docs/dev-log/lambda-default/rose-final-review.md, section 2, "ord.R").
make_ordinal_lambda_fixture <- function(seed, n = 100L, lambda_true = 0.3,
                                          miss_frac = 0.3) {
  set.seed(seed)
  tree <- ape::rcoal(n)
  R <- stats::cov2cor(ape::vcv.phylo(tree))
  R <- R[tree$tip.label, tree$tip.label]
  Lc <- chol(R)
  gen_bm_lambda <- function(lam) {
    phylo_part <- as.numeric(t(Lc) %*% stats::rnorm(n))
    iid_part <- stats::rnorm(n)
    sqrt(lam) * phylo_part + sqrt(1 - lam) * iid_part
  }
  c1 <- gen_bm_lambda(lambda_true)
  c2 <- gen_bm_lambda(lambda_true)

  lat_o <- as.numeric(t(Lc) %*% stats::rnorm(n))
  brks  <- stats::quantile(lat_o, c(0, 1 / 3, 2 / 3, 1))
  o1 <- factor(cut(lat_o, brks, labels = c("1", "2", "3"),
                    include.lowest = TRUE), ordered = TRUE)

  df <- data.frame(c1 = c1, c2 = c2, o1 = o1, row.names = tree$tip.label)
  for (col in c("c1", "c2", "o1")) {
    df[sample(n, round(miss_frac * n)), col] <- NA
  }
  list(tree = tree, df = df)
}

# per-column contract; under the exact default this does not hold because
# S3 (docs/dev-log/exact-default/S3-default-report.md) deliberately moves
# discrete liability columns (ordinal-via-OVR synthetic columns included)
# to lambda_block, not 1, so the exact conditional has one
# internally-consistent R(lambda) across every joint column. See
# docs/dev-log/exact-default/S4-fixes-report.md.
test_that("[lambda-dispatch] ordinal stays at lambda = 1 under estimate", {
  for (seed in 900:905) {
    fx <- make_ordinal_lambda_fixture(seed)
    pd <- preprocess_traits(fx$df, fx$tree)
    spl <- make_missing_splits(pd$X_scaled, seed = seed,
                                trait_map = pd$trait_map)

    # discrete_lambda = "fixed_1": the new default estimates the ordinal
    # liability's lambda; this test pins the old ordinal-at-1 contract.
    bl_fixed <- fit_baseline(pd, fx$tree, splits = spl, lambda_mode = "fixed_1",
                              predict_method = "per_column",
                              discrete_lambda = "fixed_1")
    bl_est   <- fit_baseline(pd, fx$tree, splits = spl, lambda_mode = "estimate",
                              predict_method = "per_column",
                              discrete_lambda = "fixed_1")

    o1_col <- colnames(pd$X_scaled)[pd$trait_map$o1$latent_cols]

    # Documented contract (R/fit_baseline.R roxygen, "Per-type lambda
    # dispatch"): ordinal columns stay at lambda = 1 in EVERY per_column
    # path under "estimate", so their mu/se must be bit-identical to the
    # fixed_1 fit -- not just close, and `lambda_per_trait["o1"]` must
    # actually equal the lambda that was used (1), not just report 1 while
    # a different lambda leaked into mu (the bug this test guards against).
    expect_identical(unname(bl_fixed$mu[, o1_col]), unname(bl_est$mu[, o1_col]),
                      info = paste("seed", seed))
    expect_identical(unname(bl_fixed$se[, o1_col]), unname(bl_est$se[, o1_col]),
                      info = paste("seed", seed))
    expect_true(unname(bl_est$lambda_per_trait[o1_col]) == 1,
                info = paste("seed", seed))
  }
})

# Exact-route counterpart (S4): under the default, the ordinal column's mu
# is finite and reports lambda_block (not 1), matching the joint fit it
# was actually solved in.
test_that("[lambda-dispatch] ordinal mu is finite and reports lambda_block under exact estimate", {
  for (seed in 900:902) {
    fx <- make_ordinal_lambda_fixture(seed)
    pd <- preprocess_traits(fx$df, fx$tree)
    spl <- make_missing_splits(pd$X_scaled, seed = seed,
                                trait_map = pd$trait_map)

    # S5c (rose-review.md, required change 5): this test is about the
    # EXACT route's OWN ordinal-lambda contract (see title), not about
    # what "auto" (the default since S5b) happens to pick. Force it
    # explicitly. Before S5c's fix 3 (predict_method_by_trait is now
    # genuinely per-trait, reading the ordinal path-selection block's
    # OWN per-column override), a fit_exact whose ordinal column
    # internally chose bm_mvn/lp over threshold_joint was still
    # mislabelled "exact" in aggregate, so "auto" defaulting to that
    # label on a tie accidentally reproduced this test's old
    # (unforced) expectation. That mislabelling is exactly what fix 3
    # corrects; pinning here keeps this test about the exact route's
    # contract instead of re-encoding the bug it fixed.
    # discrete_lambda = "fixed_1": under the new default the ordinal column
    # carries its own estimated lambda instead of lambda_block.
    bl_est <- fit_baseline(pd, fx$tree, splits = spl, lambda_mode = "estimate",
                            predict_method = "exact", discrete_lambda = "fixed_1")
    o1_col <- colnames(pd$X_scaled)[pd$trait_map$o1$latent_cols]

    expect_true(all(is.finite(bl_est$mu[, o1_col])), info = paste("seed", seed))
    if (is.finite(bl_est$lambda_block)) {
      expect_equal(unname(bl_est$lambda_per_trait[o1_col]),
                   # (the per-column fill, when the validation cells prefer it, has lambda 1)
                   if (bl_est$path[["o1"]] == "per_column_bm") 1 else bl_est$lambda_block,
                   info = paste("seed", seed))
    }
  }
})

# New default (discrete_lambda = "estimate"): the ordinal liability column is in
# the estimated set; its lambda is finite, in [0, 1], and mu stays finite.
test_that("[lambda-dispatch] discrete_lambda = 'estimate' (default) estimates the ordinal lambda", {
  for (seed in 900:902) {
    fx <- make_ordinal_lambda_fixture(seed)
    pd <- preprocess_traits(fx$df, fx$tree)
    spl <- make_missing_splits(pd$X_scaled, seed = seed,
                                trait_map = pd$trait_map)
    bl <- fit_baseline(pd, fx$tree, splits = spl, lambda_mode = "estimate",
                        predict_method = "exact")
    o1_col <- colnames(pd$X_scaled)[pd$trait_map$o1$latent_cols]
    lam <- unname(bl$lambda_per_trait[o1_col])
    expect_true(all(is.finite(bl$mu[, o1_col])), info = paste("seed", seed))
    expect_true(is.finite(lam) && lam >= 0 && lam <= 1, info = paste("seed", seed))
  }
})

test_that("[lambda-dispatch] a fully observed column reports its estimated lambda, not 1", {
  set.seed(3)
  tr <- ape::rcoal(60)
  P <- matrix(rexp(180), 60, 3); P <- P / rowSums(P)
  df <- data.frame(a = P[, 1], b = P[, 2], c = P[, 3], x = rnorm(60),
                   row.names = tr$tip.label)
  df[1:8, c("a", "b", "c")] <- NA
  pd <- preprocess_traits(df, tr, multi_proportion_groups = list(comp = c("a", "b", "c")))
  bl <- fit_baseline(pd, tr, lambda_mode = "estimate")
  # x is iid noise with no missing cells: its lambda estimate sits at the lower bound
  expect_lt(unname(bl$lambda_per_trait["x"]), 0.5)
  bl1 <- fit_baseline(pd, tr, lambda_mode = "fixed_1")
  expect_equal(unname(bl1$lambda_per_trait["x"]), 1)
})
