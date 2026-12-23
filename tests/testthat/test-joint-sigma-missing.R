# The trait covariance used by the exact joint route, when cells are missing.
#
# The M-step for vec(L) ~ MVN(0, Sigma %x% R) needs, for each pair of traits,
# the sum over hidden tips a, b of R^{-1}_ab Cov(L_aj, L_bk | observed). Before
# this fix the exact route added only the unweighted cell variances, so Sigma
# was too small whenever cells were missing (about 0.70 of the right value with
# 30% missing at lambda 1), and every standard error with it.

sigma_missing_fixture <- function(seed, n = 60L, K = 3L, rho = 0.5,
                                  miss = 0.3, ultrametric = TRUE) {
  set.seed(seed)
  tree <- if (ultrametric) ape::rcoal(n) else ape::rtree(n)
  R <- stats::cov2cor(ape::vcv(tree))
  C <- matrix(rho, K, K); diag(C) <- 1
  L <- t(chol(R)) %*% matrix(stats::rnorm(n * K), n) %*% chol(C)
  dimnames(L) <- list(tree$tip.label, paste0("t", seq_len(K)))
  for (j in seq_len(K)) L[sample(n, floor(miss * n)), j] <- NA
  list(L = L, tree = tree, R = R)
}

# Dense EM on the same centred data: an independent route to the same estimate.
dense_reference <- function(d, lambda) {
  R_lam <- lambda * d$R
  diag(R_lam) <- 1
  mu <- vapply(seq_len(ncol(d$L)), function(j) {
    .mvn_gls_mean_at_lambda(d$L[, j], d$R, lambda, nugget = 1e-8)
  }, numeric(1L))
  .dcb_sigma_em(sweep(d$L, 2L, mu), R_lam, max_iter = 2000L, tol = 1e-10)
}

test_that("exact-route Sigma with missing cells equals the dense EM estimate", {
  skip_if_not_installed("Matrix")
  for (lambda in c(1, 0.5)) {
    d <- sigma_missing_fixture(seed = 11)
    fit <- fit_mvn_bm_inhouse(d$L, tree = d$tree, lambda = lambda,
                              predict_method = "exact")
    expect_identical(fit$predict_method_used, "exact")
    expect_equal(unname(fit$pars$phylocov), unname(dense_reference(d, lambda)),
                 tolerance = 1e-3, info = paste("lambda", lambda))
  }
})

test_that("exact-route Sigma is right on a tree with unequal tip depths", {
  skip_if_not_installed("Matrix")
  d <- sigma_missing_fixture(seed = 12, ultrametric = FALSE)
  fit <- fit_mvn_bm_inhouse(d$L, tree = d$tree, lambda = 1,
                            predict_method = "exact")
  expect_equal(unname(fit$pars$phylocov), unname(dense_reference(d, 1)),
               tolerance = 1e-3)
})

test_that("missing cells do not shrink the exact-route variance or correlation", {
  skip_if_not_installed("Matrix")
  got <- vapply(1:12, function(s) {
    d <- sigma_missing_fixture(seed = 100 + s, n = 150L, K = 2L, rho = 0.6)
    S <- fit_mvn_bm_inhouse(d$L, tree = d$tree, lambda = 1,
                            predict_method = "exact")$pars$phylocov
    c(mean(diag(S)), stats::cov2cor(S)[1, 2])
  }, numeric(2L))
  # True variance 1 and correlation 0.6. Before the fix: about 0.70 and 0.44.
  expect_gt(mean(got[1, ]), 0.90)
  expect_lt(mean(got[1, ]), 1.10)
  expect_gt(mean(got[2, ]), 0.50)
  expect_lt(mean(got[2, ]), 0.70)
})
