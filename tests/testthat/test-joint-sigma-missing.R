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

centred <- function(d, lambda) {
  mu <- vapply(seq_len(ncol(d$L)), function(j) {
    .mvn_gls_mean_at_lambda(d$L[, j], d$R, lambda, nugget = 1e-8)
  }, numeric(1L))
  sweep(d$L, 2L, mu)
}

lambda_cor <- function(d, lambda) {
  R <- lambda * d$R
  diag(R) <- 1
  R
}

# One textbook M-step from Sigma with dense matrices, written out here so that
# it shares no code with the package. The right estimate is its fixed point.
dense_m_step <- function(L, Sigma, R, nu = 0, prior_var = rep(1, ncol(L))) {
  n <- nrow(L); K <- ncol(L)
  C <- kronecker(Sigma, R)
  y <- as.vector(L); m <- is.na(y)
  B <- C[m, !m] %*% solve(C[!m, !m])
  y[m] <- B %*% y[!m]
  V <- matrix(0, n * K, n * K)
  V[m, m] <- C[m, m] - B %*% C[!m, m]
  M <- V + tcrossprod(y)
  R_inv <- solve(R)
  out <- matrix(0, K, K)
  for (j in seq_len(K)) for (k in seq_len(K)) {
    out[j, k] <- sum(R_inv * M[(j - 1) * n + seq_len(n), (k - 1) * n + seq_len(n)])
  }
  (out + nu * diag(prior_var, K)) / (n + nu)
}

reml_var <- function(L, R) {
  vapply(seq_len(ncol(L)), function(j) {
    o <- !is.na(L[, j])
    W <- solve(R[o, o] + diag(1e-8, sum(o)))
    e <- L[o, j] - sum(W %*% L[o, j]) / sum(W)
    sum(e * (W %*% e)) / (sum(o) - 1)
  }, numeric(1L))
}

test_that("without shrinkage the sparse EM gives the ML covariance", {
  skip_if_not_installed("Matrix")
  for (ultrametric in c(TRUE, FALSE)) {
    d <- sigma_missing_fixture(seed = 11, ultrametric = ultrametric)
    L <- centred(d, 1)
    S <- .joint_sigma_em(L, diag(3), build_henderson_S_inv(d$tree), tol = 1e-8)
    expect_true(S$converged)
    expect_equal(unname(S$Sigma), unname(.dcb_sigma_em(L, d$R, 2000L, 1e-10)),
                 tolerance = 1e-5)
    expect_equal(unname(S$Sigma), dense_m_step(L, S$Sigma, d$R), tolerance = 1e-5)
  }
})

test_that("the exact route uses the lightly shrunk covariance of its own model", {
  skip_if_not_installed("Matrix")
  for (K in 2:3) for (lambda in c(1, 0.5)) {
    d <- sigma_missing_fixture(seed = 11, K = K)
    fit <- fit_mvn_bm_inhouse(d$L, tree = d$tree, lambda = lambda,
                              predict_method = "exact")
    expect_identical(fit$predict_method_used, "exact")
    expect_true(fit$converged)
    S <- fit$pars$phylocov
    R <- lambda_cor(d, lambda)
    # The route estimates the means together with S, so centre at its means.
    expect_equal(unname(S), dense_m_step(sweep(d$L, 2L, fit$mu_exact), S, R, nu = K + 2,
                                         prior_var = reml_var(d$L, R)),
                 tolerance = 1e-3, info = paste("K", K, "lambda", lambda))
  }
})

test_that("a trait with few observed cells keeps sensible correlations and SEs", {
  skip_if_not_installed("Matrix")
  got <- vapply(1:15, function(s) {
    d <- sigma_missing_fixture(seed = 300 + s)
    seen <- which(!is.na(d$L[, 3]))
    d$L[seen[-(1:3)], 3] <- NA
    S <- .joint_sigma_em(centred(d, 1), diag(3), build_henderson_S_inv(d$tree))$Sigma
    fit <- fit_mvn_bm_inhouse(d$L, tree = d$tree, lambda = 1, predict_method = "exact")
    top <- function(S) max(abs(stats::cov2cor(S)[3, 1:2]))
    c(ml = top(S), used = top(fit$pars$phylocov))
  }, numeric(2L))
  # Plain ML runs to a correlation of 1 in some of these; the route must not.
  expect_gt(max(got["ml", ]), 0.99)
  expect_lt(max(got["used", ]), 0.97)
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
