# P1-001: a failed inward restart must not abort a first REML fit that had
# already converged at a lambda limit.

restart_fallback_data <- function(seed = 9138L, n = 32L, noise = 0.02) {
  set.seed(seed)
  tree <- ape::rtree(n)
  x <- matrix(stats::rnorm(n * 2L), n, 2L)
  x[, 2] <- 0.8 * x[, 1] + stats::rnorm(n, sd = noise)
  x[sample(n, 5L), 2] <- NA
  list(tree = tree, x = x)
}

test_that("a failed inward restart keeps the converged first fit", {
  ns <- asNamespace("pigauto")
  d <- restart_fallback_data()
  top <- ns$.sparse_tree_topology(d$tree)
  fit <- expect_no_error(ns$.tree_reml(scale(d$x), top))
  expect_equal(fit$lambda, 1e-4)
  expect_false(fit$boundary)
  expect_equal(fit$nll, -10.69537, tolerance = 1e-5)
  expect_true(all(is.finite(fit$mu)))
  expect_true(all(fit$var[is.na(scale(d$x))] > 0))
  # The failed restart still counts its evaluations.
  expect_gt(fit$evaluations, 0)
})

test_that("the fallback reaches the public Sparse Joint path", {
  d <- restart_fallback_data()
  df <- data.frame(a = d$x[, 1], b = d$x[, 2], row.names = d$tree$tip.label)
  result <- expect_no_error(
    impute(df, d$tree, engine = "sparse_joint", log_transform = FALSE,
           verbose = FALSE)
  )
  expect_false(anyNA(completed_data(result)))
})

test_that("near-redundant traits keep the first fit and still warn about the bound", {
  ns <- asNamespace("pigauto")
  set.seed(7701L)
  tree <- ape::rtree(34L)
  p <- stats::rexp(34L)
  q <- 0.5 * p + 3 + stats::rnorm(34L, sd = 5e-4)
  df <- data.frame(q = q, p = p, row.names = tree$tip.label)
  df$q[sample(34L, 4L)] <- NA
  top <- ns$.sparse_tree_topology(tree)
  rows <- match(top$tree$tip.label, rownames(df))
  fit_it <- function() {
    ns$.sparse_joint_fit(df, top, rows, c(q = "continuous", p = "continuous"))
  }
  expect_warning(fit_it(), "numerical bound")
  fit <- suppressWarnings(fit_it())
  expect_true(fit$parameters$boundary)
  expect_true(fit$parameters$lambda %in% c(1e-4, 0.9999))
  expect_true(all(is.finite(fit$predicted)))
})
