# Independent dense oracle used only on small fixtures.
dense_tree_gaussian <- function(topology, y, rows, lambda, total_var = NULL,
                                mu = NULL) {
  R <- stats::cov2cor(ape::vcv(topology$tree))
  obs <- which(!is.na(y))
  V <- lambda * R[obs, obs, drop = FALSE] + diag(1 - lambda, length(obs))
  cross <- lambda * R[rows, obs, drop = FALSE]
  ch <- chol(V)
  solve_v <- function(x) backsolve(ch, forwardsolve(t(ch), x))
  inv_y <- solve_v(y[obs])
  inv_1 <- solve_v(rep(1, length(obs)))
  info <- sum(inv_1)
  estimate_mean <- is.null(mu)
  if (estimate_mean) mu <- sum(inv_y) / info
  residual <- y[obs] - mu
  inv_residual <- solve_v(residual)
  df <- length(obs) - 1
  if (is.null(total_var)) total_var <- sum(residual * inv_residual) / df
  loglik <- -0.5 * (df * log(2 * pi * total_var) +
    sum(residual * inv_residual) / total_var +
    2 * sum(log(diag(ch))) + log(info))
  variance <- 1 - rowSums(cross * t(solve_v(t(cross))))
  if (estimate_mean) variance <- variance + (1 - drop(cross %*% inv_1))^2 / info
  list(mean = mu, total_var = total_var, loglik = loglik,
       predicted = unname(mu + drop(cross %*% inv_residual)),
       variance = unname(total_var * variance))
}

test_that("fixed Gaussian parameters match dense point and measurement variances", {
  tree <- ape::read.tree(text = "(((a:1,b:0):1,c:1):2,((d:2,e:1):1,(f:1,g:2):2):1);")
  topology <- .sparse_tree_topology(tree)
  y <- c(1.5, NA, 2.0, 1.9, NA, 0.7, NA)
  rows <- c(7L, 2L, 5L)
  for (lambda in c(0, 0.35, 0.85, 1 - 1e-6)) {
    for (mu in list(2, NULL)) {
      sparse <- .sparse_tree_gaussian_at(topology, y, rows, lambda,
                                         total_var = 1.3, mu = mu)
      dense <- dense_tree_gaussian(topology, y, rows, lambda, 1.3, mu = mu)
      expect_equal(sparse$mean, dense$mean, tolerance = 1e-8)
      expect_equal(sparse$predicted, dense$predicted, tolerance = 1e-8)
      expect_equal(sparse$variance, dense$variance, tolerance = 1e-8)
      if (is.null(mu)) expect_equal(sparse$loglik, dense$loglik, tolerance = 1e-8)
    }
  }
})

test_that("Gaussian REML matches independent dense fitted outputs", {
  tree <- ape::read.tree(text = "(((a:.4,b:.4):2,(c:.3,d:.3):1):1,((e:.3,f:.3):2,(g:.4,h:.4):1):1);")
  topology <- .sparse_tree_topology(tree)
  y <- c(-1.2, -0.2, NA, -1.0, 2, 2.4, NA, 1.3)
  rows <- c(7L, 2L, 3L)
  result <- .sparse_tree_gaussian(topology, y, rows)
  missing <- c(7L, 3L)
  dense_obj <- function(lambda) dense_tree_gaussian(topology, y, missing, lambda)$loglik
  upper <- 1 - 1e-6
  dense_opt <- stats::optimize(dense_obj, c(0, upper), maximum = TRUE, tol = 1e-9)
  candidates <- c(0, upper, dense_opt$maximum)
  expected_lambda <- candidates[which.max(vapply(candidates, dense_obj, numeric(1L)))]
  expected <- dense_tree_gaussian(topology, y, missing, expected_lambda)
  expect_identical(result$status, "ok")
  expect_identical(result$rows, rows)
  expect_identical(result$predicted[2L], y[2L])
  expect_identical(result$variance[2L], 0)
  expect_equal(result$parameters[["lambda"]], expected_lambda, tolerance = 1e-6)
  expect_equal(result$parameters[["mean"]], expected$mean, tolerance = 1e-6)
  expect_equal(result$parameters[["total_var"]], expected$total_var, tolerance = 1e-6)
  expect_equal(result$reml_loglik, expected$loglik, tolerance = 1e-8)
  expect_equal(result$predicted[c(1L, 3L)], expected$predicted, tolerance = 1e-6)
  expect_equal(result$variance[c(1L, 3L)], expected$variance, tolerance = 1e-6)
})

test_that("failed fits preserve requested observed values", {
  tree <- ape::read.tree(text = "((a:1,b:2):1,(c:3,d:4):0.5,e:1);")
  topology <- .sparse_tree_topology(tree)
  rows <- c(1L, 4L)
  insufficient <- .sparse_tree_gaussian(topology, c(2, 3, NA, NA, NA), rows)
  expect_identical(insufficient$status, "insufficient_observations")
  expect_identical(insufficient$rows, rows)
  expect_identical(insufficient$predicted, c(2, NA_real_))
  expect_identical(insufficient$variance, c(0, NA_real_))
  constant <- .sparse_tree_gaussian(topology, c(2, 2, 2, NA, NA), rows)
  expect_identical(constant$status, "constant_observations")
  expect_identical(constant$predicted, c(2, NA_real_))
  star <- .sparse_tree_topology(ape::read.tree(text = "(a:1,b:1,c:1,d:1,e:1);"))
  flat <- .sparse_tree_gaussian(star, c(2, 1, 3, NA, 2), rows)
  expect_identical(flat$status, "unidentified_variance_components")
})
