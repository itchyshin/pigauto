test_that("an interior REML optimum beats the secondary peak at the lambda limit", {
  # Five-trait synthetic panel 278. A single joint fit can converge to the
  # upper limit even though the derivative there really does point outward.
  ns <- asNamespace("pigauto")
  set.seed(460278)
  n <- 150L
  k <- 5L
  tree <- ape::rtree(n)
  top <- ns$.sparse_tree_topology(tree)
  sigma <- .6^abs(outer(seq_len(k), seq_len(k), "-"))
  y <- ns$.sparse_simulate(top, sigma, .99)
  p <- seq(.5, .2, length.out = k)
  for (j in seq_len(k)) y[sample.int(n, round(n * p[j])), j] <- NA
  y <- scale(y)
  fit <- ns$.tree_reml(y, top)
  expect_true(abs(fit$lambda - .9937037) < 2e-5)
  # Independently profiled NLL at .9999 is 401.00697697.
  expect_true(abs(fit$nll - 400.98662490) < 1e-5)

  # Direct dense REML on observed cells with one intercept per trait.
  obs <- which(is.finite(y))
  X <- kronecker(diag(k), matrix(1, n, 1))[obs, ]
  R <- cov2cor(ape::vcv(top$tree)[tree$tip.label, tree$tip.label])
  dense <- function(lambda) {
    V <- kronecker(fit$Sigma, lambda * R + (1 - lambda) * diag(n))
    U <- chol(V[obs, obs])
    H <- forwardsolve(t(U), X)
    Y <- forwardsolve(t(U), y[obs])
    G <- crossprod(H)
    e <- Y - H %*% solve(G, crossprod(H, Y))
    sum(log(diag(U))) + sum(log(diag(chol(G)))) +
      .5 * (sum(e^2) + (length(obs) - k) * log(2 * pi))
  }
  expect_true(abs(fit$nll - dense(fit$lambda)) < 1e-7)
  derivative <- (dense(fit$lambda + 1e-6) - dense(fit$lambda - 1e-6)) / 2e-6
  expect_true(abs(derivative) < .01)
  expect_false(fit$boundary)
})

test_that("valid lower and upper lambda optima remain at their limits", {
  ns <- asNamespace("pigauto")
  for (i in 1:2) {
    set.seed(813000 + i)
    top <- ns$.sparse_tree_topology(ape::rtree(60))
    y <- ns$.sparse_simulate(top, diag(3), i - 1)
    for (j in 1:3) y[sample.int(60, 15), j] <- NA
    fit <- ns$.tree_reml(scale(y), top)
    expect_equal(fit$lambda, c(.0001, .9999)[i], tolerance = 1e-9)
    expect_true(if (i == 1) fit$lambda_grad > 0 else fit$lambda_grad < 0)
    expect_false(fit$boundary)
  }
})
