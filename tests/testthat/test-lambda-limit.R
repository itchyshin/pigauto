# The upper limit on estimated lambda (0.999), and lambda values that differ past the third decimal.

make_limit_data <- function(n = 120L, noise = 0.02, lambda = 1, seed = 1L) {
  withr::local_seed(seed)
  tree <- ape::rcoal(n, tip.label = paste0("sp", seq_len(n)))
  tree$edge.length <- tree$edge.length / max(ape::node.depth.edgelength(tree))
  R <- ape::vcv(tree)
  Rl <- lambda * R; diag(Rl) <- 1
  L <- t(chol(Rl)) %*% matrix(stats::rnorm(2L * n), n) + noise * stats::rnorm(2L * n)
  dimnames(L) <- list(tree$tip.label, c("a", "b"))
  # hide the largest clade with at most a third of the species, so hidden cells are far from measured ones
  clades <- ape::prop.part(tree); size <- lengths(clades)
  hide <- clades[[which(size == max(size[size <= n / 3]))[1L]]]
  L[hide, ] <- NA
  list(L = L, tree = tree, R = R, hide = hide)
}

test_that("lambda can be estimated above 0.995 but not above 0.999", {
  d <- make_limit_data()
  for (method in c("exact", "per_column")) {
    fit <- fit_mvn_bm_inhouse(d$L, tree = d$tree, lambda = "estimate", lambda_cols = 1:2,
                              predict_method = method)
    expect_true(all(fit$lambda_per_trait > 0.998 & fit$lambda_per_trait <= 0.999))
    expect_gt(fit$lambda_block, 0.998)
    expect_lte(fit$lambda_block, 0.999)
  }
  expect_gt(ml_lambda_for_col(d$L[, "a"], d$R), 0.998)
  expect_gt(ml_lambda_and_mu_for_col(d$L[, "a"], d$R)$lambda_hat, 0.998)
  X <- cbind(1, seq_len(nrow(d$L)) / 100)
  cov_fit <- bm_impute_col_with_cov(d$L[, "a"], X, d$R, lambda = "estimate", lrt_threshold = 0)
  expect_gt(cov_fit$lambda_hat, 0.998)
  expect_lte(cov_fit$lambda_hat, 0.999)
})

test_that("a lambda well below the limit is not moved by it", {
  d <- make_limit_data(lambda = 0.6, noise = 0)
  cache <- build_pagel_nll_cache(d$L[, "a"], d$R)
  expect_identical(.pagel_lambda_from_cache(cache), .pagel_lambda_from_cache(cache, c(0.005, 0.995)))
})

test_that("traits whose lambdas agree to three decimals each keep their own lambda", {
  skip_if_not_installed("Matrix")
  d <- make_limit_data()
  lam <- c(a = 0.9986, b = 0.9994)
  fit <- fit_mvn_bm_inhouse(d$L, tree = d$tree, lambda = lam, lambda_cols = 1:2,
                            predict_method = "per_column")
  for (k in names(lam)) {
    dense <- bm_impute_col(d$L[, k], d$R, nugget = 1e-8, lambda = lam[[k]])
    expect_equal(unname(sqrt(fit$anc_var[d$hide, k])), unname(dense$se[d$hide]), tolerance = 1e-3)
  }
})
