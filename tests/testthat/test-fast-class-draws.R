# Draws of the covariances with class traits: a normal distribution at the fit (.fit_normal()) in place of exact steps.

test_that("a normal target is drawn as it is, and few points are asked for", {
  set.seed(1); p <- 6L; P <- crossprod(matrix(rnorm(p * p), p)) + diag(40, p); mid <- seq(-1, 1, length.out = p)
  at <- function(v) list(lp = -sum((v - mid) * (P %*% (v - mid))) / 2, g = -drop(P %*% (v - mid)))
  f <- .fit_normal(at, numeric(p), function(v) P)
  expect_equal(f$m, mid, tolerance = 1e-6)
  expect_true(all(f$up == 1 & f$down == 1))                # all directions are well known
  expect_lt(f$points(), 10L)
  v <- f$draw(20000L)
  expect_equal(unname(cov(v)), unname(solve(P)), tolerance = 0.05)
  v <- f$checked(40L)
  expect_identical(dim(v), c(40L, p)); expect_identical(f$redone(), 0L)
})

test_that("the width of a weakly known direction comes from the target, on each side", {
  # one coordinate with SD 0.5 below its peak and 1.2 above, where the curvature says 1; one well-known coordinate
  at <- function(v) {
    s <- if (v[1] > 0) 1.2 else 0.5
    list(lp = -(v[1] / s)^2 / 2 - 100 * v[2]^2 / 2, g = c(-v[1] / s^2, -100 * v[2]))
  }
  f <- .fit_normal(at, c(0, 0.3), function(v) diag(c(1, 100)))
  k <- which(f$info < 32); one <- sign(f$A[1, k])
  expect_length(k, 1L)
  expect_equal(sort(c(f$up[k], f$down[k])), c(0.5, 1.2), tolerance = 1e-6)
  set.seed(1); v <- f$draw(40000L)[, 1]
  expect_equal(mean(v > 0), 1.2 / 1.7, tolerance = 0.02)
  expect_equal(sqrt(mean(v[v > 0]^2)), 1.2, tolerance = 0.02)
  expect_equal(sqrt(mean(v[v < 0]^2)), 0.5, tolerance = 0.02)
})

test_that("draws in places the data rule out are made again, and given up when common", {
  wall <- function(edge) function(v) if (v[1] > edge) list(lp = -Inf) else list(lp = -100 * sum(v^2) / 2, g = -100 * v)
  curve <- function(v) diag(100, 2L)
  set.seed(1)
  f <- .fit_normal(wall(0.15), c(0, 0), curve)             # 7% of the draws are beyond 1.5 SD
  v <- f$checked(60L)
  expect_true(all(v[, 1] <= 0.15)); expect_gt(f$redone(), 0L)
  g <- .fit_normal(wall(1e-3), c(0, 0), curve)
  expect_null(g$checked(60L))
  # not at the highest point of the target: no draws
  expect_null(.fit_normal(function(v) list(lp = v[1], g = c(1, 0)), c(0, 0), function(v) diag(2)))
})

test_that("the fast draws of multi_impute() come from a normal distribution at the fit, with the exact steps as the way out", {
  skip_on_cran()
  set.seed(1); n <- 130L; tree <- ape::rcoal(n)
  bm <- function() as.numeric(scale(ape::rTraitCont(tree)[tree$tip.label])); x <- bm()
  d <- data.frame(a = x, b = 0.6 * x + 0.8 * bm(), yn = 0.6 * x + 0.8 * bm() > 0,
                  k = factor(c("u", "v", "w")[max.col(cbind(x, bm(), bm()))]), row.names = tree$tip.label)
  gaps <- lapply(d, function(z) sample(n, 25L)); for (j in names(d)) d[[j]][gaps[[j]]] <- NA
  run <- function(...) suppressMessages(multi_impute(d, tree, m = 6L, seed = 1, log_transform = FALSE, verbose = FALSE,
                                                 profile_precision = "fast", ...))
  mi <- run(); s <- mi$posterior$sampling
  expect_identical(s$from, "normal"); expect_true(s$ok); expect_lt(s$points, 250L)
  expect_false(anyNA(do.call(rbind, mi$datasets)))
  for (j in names(d)) expect_identical(mi$datasets[[3]][[j]][-gaps[[j]]], mi$datasets[[1]][[j]][-gaps[[j]]])
  expect_identical(run()$datasets, mi$datasets)            # the same seed, the same data sets
  # when a normal distribution does not do, exact steps are taken as before
  local_mocked_bindings(.fit_normal = function(...) NULL)
  s <- run()$posterior$sampling
  expect_null(s$from); expect_identical(s$way, "fitted"); expect_gt(s$taken, 0.15)
})
