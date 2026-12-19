test_that("Sparse Joint bootstrap preserves data, RNG, targets and provenance", {
  set.seed(751)
  tree <- ape::rtree(50)
  x <- data.frame(size = exp(rnorm(49)), state = factor(rep(c("a", "b"), length.out = 49)),
                  row.names = rev(tree$tip.label[-50]))
  x$size[1:6] <- NA_real_
  x$state[4:9] <- NA
  ids <- c(tree$tip.label[50], rownames(x)[c(1, 6, 12)])
  run <- function(control = list(), m = 8L) pigauto::multi_impute(
    x, tree, engine = "sparse_joint", draws_method = "reml_bootstrap",
    posterior_control = control, seed = 42L, m = m, verbose = FALSE)
  point <- pigauto::impute(x, tree, engine = "sparse_joint", targets = ids)
  p <- point$predictions
  expect_true(all(is.finite(p$predictive_sd) & p$predictive_sd >= 0))
  expect_true(all(p$predictive_sd[p$status == "imputed"] > 0))
  expect_equal(p$predictive_sd^2, p$variance)
  before <- .Random.seed
  f <- run(list(targets = ids))
  expect_identical(before, .Random.seed)
  expect_identical(f$datasets, run(list(targets = ids))$datasets)
  expect_identical(f$draws_method, "reml_bootstrap")
  expect_null(f$posterior)
  expect_equal(f$bootstrap$lambda, point$diagnostics$size$parameters$lambda)
  expect_equal(nrow(f$bootstrap$refits), 8L)
  expect_identical(rownames(f$pooled_point), ids)
  expect_true(all(vapply(f$datasets, function(d) {
    !anyNA(d) && is.factor(d$state) && all(d$size > 0) &&
      identical(d[4, ], x[12, ]) && identical(d$state[2], x$state[1])
  }, TRUE)))
  expect_equal(unname(f$se[1,1]), sd(vapply(f$datasets, function(d) d$size[1], 0)))
  expect_error(pigauto::with_imputations(f, identity), "binary")
  expect_error(run(list(n_iter = 100L)), "targets")
  expect_error(run(m = 1), "m >=")
  expect_error(pigauto::multi_impute(x, tree, draws_method = "reml_bootstrap"), "sparse_joint")
})

test_that("continuous bootstrap supplies experimental pooled slope fits", {
  set.seed(145)
  tree <- ape::rtree(70)
  x <- data.frame(y = rnorm(70), a = rnorm(70), row.names = tree$tip.label)
  x$y[1:15] <- NA
  f <- pigauto::multi_impute(x, tree, m = 10L, seed = 15L, engine = "sparse_joint",
                             draws_method = "reml_bootstrap", verbose = FALSE)
  expect_true(all(vapply(f$datasets, function(d) identical(d$a, x$a), TRUE)))
  fits <- pigauto::with_imputations(f, function(d) lm(y ~ a, d))
  expect_warning(out <- pigauto::pool_mi(fits), "experimental")
  expect_true(all(is.finite(out$std.error)))
  expect_identical(attr(out, "mi_workflow"), "sparse_reml_bootstrap_v1")
})

test_that("tree simulation and joint adjustment recover dense Gaussian moments", {
  ns <- asNamespace("pigauto")
  set.seed(641)
  n <- 12L
  top <- ns$.sparse_tree_topology(ape::rtree(n))
  x <- matrix(rnorm(n * 2), n, 2)
  x[c(2, 4, 5, 16, 18)] <- NA
  S <- matrix(c(1, .6, .6, 1.5), 2)
  V <- kronecker(S, .85 * cov2cor(ape::vcv(top$tree)) + .15 * diag(n))
  X <- kronecker(diag(2), matrix(1, n, 1))
  o <- which(!is.na(x))
  u <- which(is.na(x))
  W <- solve(V[o,o])
  A <- V[u,o] %*% W
  D <- X[u,] - A %*% X[o,]
  G <- solve(crossprod(X[o,], W %*% X[o,]))
  mu <- A %*% x[o] + D %*% G %*% crossprod(X[o,], W %*% x[o])
  C <- V[u,u] - A %*% V[o,u] + D %*% G %*% t(D)
  # Apply each unit innovation in turn. Its outer product contributes
  # exactly one term to the conditional covariance, without simulation error.
  innov <- matrix(0, length(top$child), 2)
  mean_draw <- ns$.sparse_adjust(x, top, S, .85, matrix(0, n, 2))
  expect_equal(mean_draw[u], as.vector(mu), tolerance = 1e-9)
  H <- vapply(seq_along(innov), function(i) {
    innov[i] <- 1
    z <- ns$.sparse_simulate(top, S, .85, innov)
    d <- ns$.sparse_adjust(x, top, S, .85, z)
    c(z, d[u] - mean_draw[u])
  }, numeric(length(x) + length(u)))
  expect_equal(tcrossprod(H[seq_along(x),]), unname(V), tolerance = 1e-9)
  expect_equal(tcrossprod(H[length(x) + seq_along(u),]), unname(C), tolerance = 1e-9)
  expect_error(ns$.sparse_refit(x, top, 7L, function(...) stop("forced failure")),
               "refit 7.*forced failure")
})

test_that("stationary boundary restarts complete the original bootstrap draws", {
  for (panel in c(34L, 74L)) {
    set.seed(6700 + panel)
    tree <- ape::rtree(100L)
    top <- pigauto:::.sparse_tree_topology(tree)
    truth <- pigauto:::.sparse_simulate(
      top, matrix(c(1, .6, .6, 1), 2), .99
    )
    x <- data.frame(response = truth[, 1], predictor = truth[, 2],
                    row.names = tree$tip.label)
    hidden <- sample.int(100L, 20L)
    x$response[hidden] <- NA_real_
    fit <- multi_impute(x, tree, engine = "sparse_joint",
                        draws_method = "reml_bootstrap", log_transform = FALSE,
                        m = 40L, seed = 809L, verbose = FALSE)
    expect_length(fit$datasets, 40L)
    expect_equal(nrow(fit$bootstrap$refits), 40L)
    expect_true(all(vapply(fit$datasets, function(dataset) {
      identical(dataset$response[-hidden], x$response[-hidden]) &&
        all(is.finite(dataset$response[hidden]))
    }, logical(1))))
  }
})
