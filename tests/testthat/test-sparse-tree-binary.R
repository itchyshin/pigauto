# Dense oracle on the tip correlation scale, optimizing the random effect
# directly. This code does not use tree messages or sparse site algebra.
dense_binary_reference <- function(topology, y, intercept, phy_var) {
  covariance <- phy_var * stats::cov2cor(ape::vcv.phylo(topology$tree))
  tips <- topology$tree$tip.label
  covariance <- covariance[tips, tips, drop = FALSE]
  prior_factor <- chol(covariance)
  prior_precision <- chol2inv(prior_factor)
  observed <- which(!is.na(y))
  sign_y <- 2 * y[observed] - 1
  state <- function(x) {
    z <- sign_y * (intercept + x[observed])
    lp <- stats::pnorm(z, log.p = TRUE)
    list(lp = lp, ratio = exp(stats::dnorm(z, log = TRUE) - lp), z = z)
  }
  objective <- function(x) {
    0.5 * sum(x * drop(prior_precision %*% x)) - sum(state(x)$lp)
  }
  gradient <- function(x) {
    g <- drop(prior_precision %*% x)
    g[observed] <- g[observed] - sign_y * state(x)$ratio
    g
  }
  fit <- stats::optim(rep(0, length(y)), objective, gradient, method = "BFGS",
                      control = list(reltol = 1e-14, maxit = 500L))
  stopifnot(fit$convergence == 0L, max(abs(gradient(fit$par))) < 1e-6)
  terms <- state(fit$par)
  posterior_precision <- prior_precision
  posterior_precision[cbind(observed, observed)] <-
    diag(prior_precision)[observed] + terms$ratio * (terms$ratio + terms$z)
  posterior_factor <- chol(posterior_precision)
  list(
    mean = intercept + fit$par,
    variance = diag(chol2inv(posterior_factor)),
    log_likelihood = -fit$value -
      sum(log(diag(posterior_factor))) - sum(log(diag(prior_factor)))
  )
}

test_that("sparse probit Laplace mode and variances match a dense tip oracle", {
  # Unequal tip depths exercise the conversion from raw branch lengths.
  tree <- ape::read.tree(text = "(((a:0.2,b:0.9):0.3,c:0.1):0.2,(d:1.1,e:0.6):0.5);")
  topo <- .sparse_tree_topology(tree)
  y <- c(1, 0, NA, 1, NA)
  intercept <- -0.7
  phy_var <- 1.4
  fit <- .sparse_tree_binary_mode(topo, y, intercept, phy_var, variance = TRUE)
  oracle <- dense_binary_reference(topo, y, intercept, phy_var)
  expect_false(is.null(fit))
  expect_equal(fit$latent_mean, oracle$mean, tolerance = 2e-7)
  expect_equal(fit$latent_variance, oracle$variance, tolerance = 2e-7)
  expect_equal(fit$log_likelihood, oracle$log_likelihood, tolerance = 1e-9)
  expected <- vapply(which(is.na(y)), function(i) {
    m <- oracle$mean[i]
    s <- sqrt(oracle$variance[i])
    stats::integrate(function(z) stats::pnorm(m + s * z) * stats::dnorm(z),
                     -Inf, Inf, rel.tol = 1e-10)$value
  }, numeric(1))
  expect_equal(.sparse_tree_probit_predict(fit$latent_mean[is.na(y)],
                                          fit$latent_variance[is.na(y)]),
               expected, tolerance = 2e-7)
})

test_that("the Bernoulli site remains finite for extreme probit arguments", {
  x <- c(-1000, -60, -21, -20, -1, 0, 1, 20, 1000)
  terms <- .sparse_tree_probit_site(x, rep(1, length(x)))
  expect_true(all(is.finite(terms$gradient)))
  expect_true(all(is.finite(terms$weight)))
  expect_true(all(terms$weight >= 0 & terms$weight <= 1))
  expect_equal(terms$gradient[7], exp(stats::dnorm(1, log = TRUE) -
                                       stats::pnorm(1, log.p = TRUE)))
  expect_equal(terms$weight[1], 1, tolerance = 2e-6)
})

test_that("binary fit preserves target order and refuses unsupported classes", {
  tree <- ape::read.tree(text = "(((a:0.2,b:0.9):0.3,c:0.1):0.2,(d:1.1,e:0.6):0.5);")
  topo <- .sparse_tree_topology(tree)
  rows <- c(3L, 1L, 5L)
  y <- c(1, 1, NA, 1, NA)
  unsupported <- .sparse_tree_binary(topo, y, rows)
  expect_identical(unsupported$status, "one_class")
  expect_identical(unsupported$rows, rows)
  expect_identical(unsupported$predicted, c(NA_real_, 1, NA_real_))
  expect_identical(unsupported$variance, c(NA_real_, 0, NA_real_))
  empty <- .sparse_tree_binary(topo, rep(NA_real_, 5L), rows)
  expect_identical(empty$status, "no_observations")
  expect_true(all(is.na(empty$predicted)))
  expect_error(.sparse_tree_binary(topo, c(1, 2, NA, 1, NA), rows), "0 or 1")
})

test_that("fitted probabilities can score rare-state holdouts without claiming calibration", {
  tree <- withr::with_seed(14, ape::rtree(32L))
  topo <- .sparse_tree_topology(tree)
  truth <- numeric(32L)
  truth[c(3L, 4L, 5L, 16L, 24L)] <- 1
  scored <- c(16L, 30L, 22L, 11L, 7L)
  rows <- c(scored[1L], 3L, scored[-1L])
  y <- replace(truth, scored, NA_real_)
  fit <- .sparse_tree_binary(topo, y, rows)
  expect_identical(fit$status, "ok")
  expect_identical(fit$rows, rows)
  expect_identical(fit$predicted[2L], 1)
  expect_identical(fit$variance[2L], 0)
  expected <- dense_binary_reference(topo, y, fit$parameters$intercept,
                                      fit$parameters$phy_var)
  expect_equal(fit$latent_variance, expected$variance[rows], tolerance = 2e-6)
  expect_equal(fit$parameters$log_likelihood, expected$log_likelihood, tolerance = 1e-7)
  p <- fit$predicted[match(scored, rows)]
  expect_true(all(is.finite(p) & p >= 0 & p <= 1))
  expect_equal(fit$variance[match(scored, rows)], p * (1 - p))
  brier <- mean((p - truth[scored])^2)
  eps <- .Machine$double.eps
  log_loss <- -mean(log(pmax(eps, ifelse(truth[scored] == 1, p, 1 - p))))
  calibration_bias <- mean(p) - mean(truth[scored])
  expect_true(all(is.finite(c(brier, log_loss, calibration_bias))))
  message(sprintf("Synthetic rare-state smoke: %d/%d finite; Brier %.3f; log loss %.3f; mean probability minus event rate %.3f",
                  sum(is.finite(p)), length(scored), brier, log_loss, calibration_bias))
})

test_that("one observed binary tip per root branch leaves variance unidentified", {
  tree <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1):1,e:2);")
  topology <- .sparse_tree_topology(tree)
  fit <- .sparse_tree_binary(topology, c(0, NA, 1, NA, 0), c(2L, 1L, 4L))
  expect_identical(fit$status, "unidentified_variance_components")
  expect_equal(fit$predicted, c(NA, 0, NA))
  expect_equal(fit$variance, c(NA, 0, NA))
})
