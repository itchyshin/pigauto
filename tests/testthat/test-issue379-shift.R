# Issue 379, point 5: gaps in one trait that depend on another trait.
# The joint model for all traits against the older one, with a tree part and a non-tree part per trait
# (helper-reference-models.R), and a margin in the automatic route choice.

sim379 <- function(n, lam, rho, seed, mar = TRUE) {
  set.seed(seed)
  tree <- ape::rphylo(n, 1, 0)
  C0 <- stats::cov2cor(ape::vcv(tree))
  half <- function(l) { R <- l * C0; diag(R) <- 1; t(chol(R)) }
  z <- matrix(stats::rnorm(2 * n), n)
  y1 <- drop(half(lam[1]) %*% z[, 1])
  y2 <- drop(half(lam[2]) %*% (rho * z[, 1] + sqrt(1 - rho^2) * z[, 2]))
  miss <- if (mar) stats::runif(n) < stats::plogis(-0.4 + 2 * y1) else stats::runif(n) < 0.3
  d <- data.frame(y1 = y1, y2 = y2, row.names = tree$tip.label)
  d$y2[miss] <- NA
  list(d = d, tree = tree, miss = miss, truth = y2, R = C0)
}
local_shift_opts <- function(..., .env = parent.frame()) {
  withr::local_options(list(pigauto.mar_shift = NULL, pigauto.joint_model = "shared",
                            pigauto.route_margin_se = NULL,
                            pigauto.route_curve_guard = NULL), .local_envir = .env)
  withr::local_options(list(...), .local_envir = .env)
}

test_that("the per-trait-signal route is the exact conditional of its own model", {
  s <- sim379(120, c(0.1, 1), 0.7, 1)
  L <- as.matrix(s$d)
  f <- .joint_pmm(L, s$R, stats::cov(L, use = "pairwise"), c(0.5, 0.5))
  expect_true(f$converged)
  n <- nrow(L)
  V <- kronecker(f$Sigma_phy, s$R) + kronecker(f$Sigma_res, diag(n))
  o <- which(!is.na(L)); m <- which(is.na(L))
  mu <- rep(f$mean, each = n)
  brute <- mu[m] + drop(V[m, o] %*% solve(V[o, o], L[o] - mu[o]))
  expect_equal(f$mu[m], brute, tolerance = 1e-8, ignore_attr = TRUE)
  v_known <- diag(V[m, m] - V[m, o] %*% solve(V[o, o], V[o, m]))
  expect_true(all(f$var[m] >= v_known - 1e-10))   # plus the variance of the means
  expect_equal(f$mu[o], L[o], ignore_attr = TRUE)
  expect_true(all(f$var[o] == 0))
  # Traits with very different tree signal get different lambdas.
  expect_lt(f$lambda[["y1"]], 0.4)
  expect_gt(f$lambda[["y2"]], 0.6)
})

test_that("proportional tree and non-tree parts give the present exact route", {
  s <- sim379(100, c(0.5, 0.5), 0.6, 7)
  L <- as.matrix(s$d); m <- which(is.na(L)); lam <- 0.4
  S <- .mvn_ensure_pd(stats::cov(L, use = "pairwise"))
  g <- .joint_pmm(L, s$R, S, c(lam, lam), max_iter = 0L)
  expect_equal(g$Sigma_phy, lam * S, ignore_attr = TRUE)
  expect_equal(g$Sigma_res, (1 - lam) * S, ignore_attr = TRUE)
  h <- build_henderson_S_inv(transform_tree_pagel(s$tree, lam))
  ec <- exact_conditional_mvn(sweep(L, 2, g$mean), S, h, cor_scale = TRUE)
  expect_equal(g$mu[m], (sweep(ec$mu, 2, g$mean, `+`))[m], tolerance = 1e-6)
  expect_true(all(g$var[m] >= ec$var[m] - 1e-8))   # plus the variance of the means
  expect_equal(g$var[m], ec$var[m], tolerance = 0.1)
})

test_that("the two-part route agrees with the package's sparse two-part code", {
  s <- sim379(90, c(0.1, 1), 0.7, 8)
  L <- as.matrix(s$d); m <- which(is.na(L))
  f <- .joint_pmm(L, s$R, stats::cov(L, use = "pairwise"), c(0.5, 0.5))
  prob <- .mip_problem(L, s$tree)
  expect_equal(.mip_cond_mean(prob, f$Sigma_phy, f$Sigma_res, mu = f$mean), f$mu[m],
               tolerance = 1e-6)
})

test_that("the sparse quasi-Newton fit is the dense EM fit, and has no size limit", {
  s <- sim379(150, c(0.1, 1), 0.7, 9)
  L <- as.matrix(s$d); m <- which(is.na(L))
  S0 <- stats::cov(L, use = "pairwise")
  d <- .joint_pmm(L, s$R, S0, c(0.5, 0.5), nu = 2, diag_target = TRUE, tol = 1e-6,
                  max_iter = 2000L)
  # Same parameters: the same fills and the same variances.
  g <- .joint_pmm_sparse(L, s$tree, S0, c(0.5, 0.5), iter_max = 0L, start = d)
  expect_equal(g$mu[m], d$mu[m], tolerance = 1e-7, ignore_attr = TRUE)
  expect_equal(g$var[m], d$var[m], tolerance = 1e-6, ignore_attr = TRUE)
  # Own search: the penalised restricted likelihood is not lower than the
  # dense EM's, and the fills agree to 0.01 SD.
  f <- .joint_pmm_sparse(L, s$tree, S0, c(0.5, 0.5), par_var = FALSE)
  expect_true(f$converged)
  expect_gte(f$objective, g$objective - 1e-3)
  expect_lt(max(abs(f$mu[m] - d$mu[m])), 0.02)
  expect_equal(sqrt(f$var[m]), sqrt(d$var[m]), tolerance = 0.02, ignore_attr = TRUE)
  # Uncertainty of the covariance parameters only adds variance.
  fv <- .joint_pmm_sparse(L, s$tree, S0, c(0.5, 0.5))
  expect_true(fv$par_var_used)
  expect_equal(fv$mu[m], f$mu[m], tolerance = 1e-6, ignore_attr = TRUE)
  expect_true(all(fv$var[m] > f$var[m]))
  expect_identical(fv$cov_keep, 1)        # K = 2: no shrinkage
  # More than 2000 observed cells: the dense fit declines, this one runs.
  set.seed(10)
  tree <- ape::rphylo(700, 1, 0)
  Y <- matrix(stats::rnorm(2800), 700, dimnames = list(tree$tip.label, paste0("y", 1:4)))
  Y[, 2] <- 0.6 * Y[, 1] + 0.8 * Y[, 2]
  Y[stats::runif(700) < stats::plogis(-0.4 + 2 * Y[, 1]), 2] <- NA
  expect_null(.joint_pmm(Y, diag(700), diag(4), rep(0.5, 4)))
  big <- .joint_pmm_sparse(Y, tree, stats::cov(Y, use = "pairwise"), rep(0.5, 4))
  expect_false(is.null(big))
  expect_true(all(is.finite(big$mu)) && all(big$var[is.na(Y)] > 0))
})

test_that("unrelated traits: between-trait covariances are shrunk; related traits: kept", {
  one <- function(rho, seed) {
    set.seed(seed)
    tree <- ape::rphylo(100, 1, 0)
    R <- 0.4 * stats::cov2cor(ape::vcv(tree)); diag(R) <- 1
    S <- matrix(rho, 5, 5); diag(S) <- 1
    Y <- t(chol(R)) %*% matrix(stats::rnorm(500), 100) %*% chol(S)
    dimnames(Y) <- list(tree$tip.label, paste0("y", 1:5))
    Y[stats::runif(100) < stats::plogis(-0.4 + 2 * Y[, 1]), 2] <- NA
    .joint_pmm_sparse(Y, tree, stats::cov(Y, use = "pairwise"), rep(0.5, 5))$cov_keep
  }
  expect_lt(mean(vapply(1:3, function(i) one(0, 20 + i), numeric(1))), 0.5)
  expect_gt(mean(vapply(1:3, function(i) one(0.7, 30 + i), numeric(1))), 0.8)
})

test_that("the per-trait-signal route declines what it cannot do", {
  s <- sim379(60, c(0.5, 0.5), 0.5, 2)
  L <- as.matrix(s$d)
  expect_null(.joint_pmm(L, s$R, diag(2), c(0.5, 0.5), max_obs = 10L))
  L2 <- L; L2[-(1:2), "y1"] <- NA
  expect_null(.joint_pmm(L2, s$R, diag(2), c(0.5, 0.5)))
  L3 <- L; L3[is.na(L3)] <- 0
  expect_null(.joint_pmm(L3, s$R, diag(2), c(0.5, 0.5)))          # nothing hidden
  expect_null(.joint_pmm(L[, 1, drop = FALSE], s$R, diag(1), 0.5))  # K = 1
})

test_that("the margin keeps the joint route unless per-column is clearly better", {
  s <- sim379(80, c(0.5, 0.5), 0.5, 3, mar = FALSE)
  data <- preprocess_traits(s$d, s$tree, log_transform = FALSE)
  X <- data$X_scaled
  rows <- which(!is.na(X[, "y2"]))[1:20]
  splits <- list(val_idx = (2L - 1L) * nrow(X) + rows, test_idx = integer(0))
  noise <- rep(c(-1, 1), 10)
  mu_ex <- X; mu_ex[rows, "y2"] <- X[rows, "y2"] + 0.50 + 0.3 * noise
  mu_pc <- X; mu_pc[rows, "y2"] <- X[rows, "y2"] + 0.48 - 0.3 * noise
  lam <- stats::setNames(c(0.5, 0.5), colnames(X))
  fe <- list(mu = mu_ex, lambda_per_trait = lam)
  fp <- list(mu = mu_pc, lambda_per_trait = lam)
  expect_identical(
    unname(.pigauto_choose_predict_route(data, splits, fe, fp)[["y2"]]), "per_column")
  r2 <- .pigauto_choose_predict_route(data, splits, fe, fp, margin_se = 2)
  expect_identical(r2[["y2"]], "exact")
  # A clear win for the per-column route is still taken.
  fp$mu[rows, "y2"] <- X[rows, "y2"] + 0.01 * noise
  r3 <- .pigauto_choose_predict_route(data, splits, fe, fp, margin_se = 2)
  expect_identical(r3[["y2"]], "per_column")
})

test_that("a curved relation is flagged and a straight one is not", {
  set.seed(4)
  tree <- ape::rphylo(150, 1, 0)
  R <- stats::cov2cor(ape::vcv(tree))
  y1 <- stats::rnorm(150)
  X <- cbind(y1 = y1, lin = 0.7 * y1 + stats::rnorm(150, sd = 0.7),
             cur = 0.7 * (y1^2 - 1) / sqrt(2) + stats::rnorm(150, sd = 0.7))
  expect_false(.pigauto_curve_flag(X, 2L, 1L, R, 0))
  expect_true(.pigauto_curve_flag(X, 3L, 1L, R, 0))
  expect_false(.pigauto_curve_flag(X[1:8, ], 3L, 1L, R[1:8, 1:8], 0))  # too few rows
})

test_that("the older model has its extra options off, and lambda_mode = \"fixed_1\" selects it", {
  s <- sim379(100, c(0.1, 1), 0.7, 5)
  run <- function(pm = "auto") {
    r <- suppressWarnings(impute(s$d, s$tree, log_transform = FALSE, seed = 1,
                                 verbose = FALSE, gnn = FALSE, predict_method = pm))
    list(y = r$completed$y2, se = r$prediction$se[, "y2"])
  }
  local_shift_opts()
  base <- run(); base_exact <- run("exact")
  local_shift_opts(pigauto.mar_shift = FALSE, pigauto.joint_model = "shared",
                   pigauto.route_margin_se = 0, pigauto.route_curve_guard = FALSE)
  expect_identical(run(), base)
  expect_identical(run("exact"), base_exact)
  local_shift_opts(pigauto.joint_model = "two_part")
  on <- run("exact")
  expect_false(isTRUE(all.equal(on$y, base_exact$y)))
  expect_true(all(is.finite(on$y)) && all(is.finite(on$se)))
  # lambda = "fixed_1" has no non-tree part: unchanged.
  fixed <- function() suppressWarnings(impute(
    s$d, s$tree, log_transform = FALSE, seed = 1, verbose = FALSE, gnn = FALSE,
    lambda_mode = "fixed_1"))$completed$y2
  on_fixed <- fixed()
  local_shift_opts()
  expect_identical(on_fixed, fixed())
})

test_that("traits with different tree signal: less shift than the shared-lambda route", {
  # y1 has little tree signal, y2 a lot; gaps in y2 depend on y1.
  err <- vapply(1:6, function(i) {
    s <- sim379(150, c(0.1, 1), 0.7, 100 + i)
    one <- function(...) {
      local_shift_opts(...)
      r <- suppressWarnings(impute(s$d, s$tree, log_transform = FALSE, seed = 1,
                                   verbose = FALSE, gnn = FALSE, predict_method = "exact"))
      sqrt(mean((r$completed$y2[s$miss] - s$truth[s$miss])^2))
    }
    c(shared = one(), two = one(pigauto.joint_model = "two_part"))
  }, numeric(2))
  expect_lt(mean(err["two", ]), 0.95 * mean(err["shared", ]))
})

test_that("binary and ordinal traits still work with the options on (they keep the shared model)", {
  set.seed(6)
  tree <- ape::rphylo(80, 1, 0)
  R <- 0.6 * stats::cov2cor(ape::vcv(tree)); diag(R) <- 1
  S <- matrix(0.5, 4, 4); diag(S) <- 1
  Y <- t(chol(R)) %*% matrix(stats::rnorm(320), 80) %*% chol(S)
  d <- data.frame(y1 = Y[, 1], y2 = Y[, 2],
                  b = factor(ifelse(Y[, 3] > 0, "b", "a")),
                  o = factor(cut(Y[, 4], c(-Inf, -0.5, 0.5, Inf), labels = c("l", "m", "h")),
                             ordered = TRUE),
                  row.names = tree$tip.label)
  d$y2[stats::runif(80) < stats::plogis(-0.4 + 2 * d$y1)] <- NA
  d$b[sample(80, 10)] <- NA; d$o[sample(80, 10)] <- NA
  local_shift_opts(pigauto.mar_shift = TRUE)
  r <- suppressWarnings(impute(d, tree, log_transform = FALSE, seed = 1,
                               verbose = FALSE, gnn = FALSE))
  expect_false(anyNA(r$completed))
  expect_true(all(is.finite(r$prediction$se[, "y2"])))
  expect_setequal(levels(r$completed$b), c("a", "b"))
})

# ---- compiled two-covariance pass on the tree ------------------------------

dense379 <- function(Y, R, Sp, Se) {
  n <- nrow(Y); K <- ncol(Y)
  o <- which(!is.na(Y)); m <- which(is.na(Y))
  V <- kronecker(Sp, R) + kronecker(Se, diag(n))
  X <- kronecker(diag(K), rep(1, n))
  Vi <- solve(V[o, o]); Vb <- solve(crossprod(X[o, ], Vi %*% X[o, ]))
  beta <- drop(Vb %*% crossprod(X[o, ], Vi %*% Y[o]))
  W <- V[m, o] %*% Vi; D <- X[m, ] - W %*% X[o, ]
  list(beta = beta, mu = drop(X[m, ] %*% beta + W %*% (Y[o] - X[o, ] %*% beta)),
       cov = V[m, m] - W %*% V[o, m] + D %*% Vb %*% t(D))
}

test_that("the tree pass gives the dense fills, variances and exact scores", {
  set.seed(31)
  n <- 35; K <- 3
  tree <- ape::rtree(n)                      # unequal depths
  top <- .tree2_topology(tree)
  R <- stats::cov2cor(ape::vcv(top$tree))
  Sp <- crossprod(matrix(rnorm(9), 3)) / 3 + diag(3) * 0.1
  Se <- crossprod(matrix(rnorm(9), 3)) / 3 + diag(3) * 0.1
  Y <- matrix(rnorm(n * K), n); Y[sample(n * K, 30)] <- NA; Y[2, ] <- NA
  A <- t(chol(Sp))
  f <- function(A, Se) tree_reml2_cpp(Y, A, Se, top$parent, top$child,
                                       top$edge_length, top$sqrt_depth, TRUE)
  a <- f(A, Se); d <- dense379(Y, R, Sp, Se); m <- which(is.na(Y))
  expect_equal(drop(a$beta), d$beta, tolerance = 1e-8)
  expect_equal(a$mu[m], d$mu, tolerance = 1e-8)
  expect_equal(a$var[m], diag(d$cov), tolerance = 1e-8)
  h <- 1e-5
  for (i in which(lower.tri(A, diag = TRUE))) {
    Ap <- A; Am <- A; Ap[i] <- Ap[i] + h; Am[i] <- Am[i] - h
    expect_equal(a$grad_A[i], (f(Ap, Se)$nll - f(Am, Se)$nll) / (2 * h), tolerance = 1e-5)
  }
  dE <- matrix(0, K, K); dE[1, 2] <- dE[2, 1] <- h
  expect_equal(2 * a$grad_E[1, 2], (f(A, Se + dE)$nll - f(A, Se - dE)$nll) / (2 * h),
               tolerance = 1e-5)
})

test_that("the tree fit reaches a zero score, in any row order, units and offset", {
  s <- sim379(150, c(0.1, 1), 0.7, 9)
  L <- as.matrix(s$d); m <- which(is.na(L))
  a <- .joint_pmm_tree(L, s$tree)
  expect_true(a$converged)
  expect_lt(a$score, 1e-3)
  expect_true(all(a$var[m] > 0))
  p <- sample(nrow(L))
  a2 <- .joint_pmm_tree(L[p, ], s$tree)
  expect_equal(a2$mu[order(p), ], a$mu, tolerance = 1e-6)
  expect_equal(a2$var[order(p), ], a$var, tolerance = 1e-6)
  # other units and a large offset give the same fills on the original scale
  L3 <- L; L3[, 1] <- 1e-6 * L[, 1]; L3[, 2] <- 1e7 + L[, 2]
  a3 <- .joint_pmm_tree(L3, s$tree)
  expect_equal(a3$mu[, 1] / 1e-6, a$mu[, 1], tolerance = 1e-6)
  expect_equal(a3$mu[, 2] - 1e7, a$mu[, 2], tolerance = 1e-6)
  expect_equal(a3$var[, 1] / 1e-12, a$var[, 1], tolerance = 1e-5)
  expect_equal(a3$lambda, a$lambda, tolerance = 1e-6)
  # a trait taken with the other sign gives mirrored fills
  L4 <- L; L4[, 2] <- -L[, 2]
  a4 <- .joint_pmm_tree(L4, s$tree)
  expect_equal(-a4$mu[, 2], a$mu[, 2], tolerance = 1e-5)
  expect_equal(a4$mu[, 1], a$mu[, 1], tolerance = 1e-5)
})

test_that("the prior of the correlations is estimated from all pairs", {
  skip_on_cran()
  mk <- function(seed, n, C) {
    set.seed(seed); K <- ncol(C)
    tree <- ape::rcoal(n); ch <- t(chol(stats::cov2cor(ape::vcv(tree))))
    Z <- sqrt(0.5) * ch %*% matrix(rnorm(n * K), n) %*% chol(C) +
      sqrt(0.5) * matrix(rnorm(n * K), n) %*% chol(C)
    L <- Z; L[runif(n * K) < 0.3] <- NA
    dimnames(L) <- list(tree$tip.label, paste0("t", seq_len(K)))
    list(L = L, tree = tree, Z = Z)
  }
  err <- function(f, g) sqrt(mean((f$mu - g$Z)[is.na(g$L)]^2))
  # unrelated traits: tight around zero, and no worse than the first prior
  g <- mk(71, 100, diag(6))
  f <- .joint_pmm_tree(g$L, g$tree); f0 <- .joint_pmm_tree(g$L, g$tree, shrink = FALSE)
  expect_lt(f$prior$total[["m"]], 0.15); expect_lt(f$prior$total[["tau"]], 0.15)
  expect_lt(err(f, g), err(f0, g))
  expect_lt(max(abs(stats::cov2cor(f$Sigma_phy + f$Sigma_res)[upper.tri(diag(6))])), 0.15)
  # all traits related: centred near the common value, and much better
  C <- matrix(0.7, 6, 6); diag(C) <- 1
  g <- mk(72, 60, C)
  f <- .joint_pmm_tree(g$L, g$tree); f0 <- .joint_pmm_tree(g$L, g$tree, shrink = FALSE)
  expect_gt(f$prior$total[["m"]], 0.5)
  expect_lt(err(f, g), err(f0, g))
  # one strong pair among unrelated traits is left alone
  C <- diag(6); C[1, 2] <- C[2, 1] <- 0.8
  g <- mk(73, 150, C)
  f <- .joint_pmm_tree(g$L, g$tree); f0 <- .joint_pmm_tree(g$L, g$tree, shrink = FALSE)
  r <- function(x) stats::cov2cor(x$Sigma_phy + x$Sigma_res)[1, 2]
  expect_gt(r(f), 0.95 * r(f0)); expect_gt(r(f), 0.65)
  expect_lt(max(abs(stats::cov2cor(f$Sigma_phy + f$Sigma_res)[upper.tri(diag(6))][-1])), 0.1)
})

test_that("joint draws have the conditional covariance across traits and species", {
  skip_on_covr()   # (minutes with the unoptimised code of a coverage run; the package checks run it)
  set.seed(32)
  n <- 25
  tree <- ape::rphylo(n, 1, 0)
  R <- stats::cov2cor(ape::vcv(tree))
  Y <- cbind(y1 = rnorm(n), y2 = rnorm(n)); rownames(Y) <- tree$tip.label
  Y[, 2] <- 0.7 * Y[, 1] + 0.5 * Y[, 2]
  Y[c(3, 4, 9), 1] <- NA; Y[c(3, 7), 2] <- NA      # species 3 lacks both traits
  f <- .joint_pmm_tree(Y, tree, stats::cov(Y, use = "pairwise"), c(0.5, 0.5))
  dr <- .joint_pmm_tree_draws(f, 4000L, par_draw = FALSE)
  m <- which(is.na(Y))
  D <- vapply(dr, function(d) d[m], numeric(length(m)))
  expect_true(all(vapply(dr[1:5], function(d) identical(unname(d[-m]), unname(Y[-m])), TRUE)))
  d <- dense379(Y, R, f$Sigma_phy, f$Sigma_res)
  expect_equal(rowMeans(D), f$mu[m], tolerance = 0.05)
  expect_lt(max(abs(stats::cov(t(D)) - d$cov)), 0.08)
  # the two hidden traits of species 3 are drawn together
  i <- which(m == 3); j <- which(m == n + 3)
  expect_gt(abs(d$cov[i, j]), 0.1)
  expect_equal(stats::cor(D[i, ], D[j, ]), stats::cov2cor(d$cov)[i, j], tolerance = 0.05)
  # with parameter draws the spread is at least as large
  dp <- .joint_pmm_tree_draws(f, 2000L, par_draw = TRUE)
  Dp <- vapply(dp, function(d) d[m], numeric(length(m)))
  expect_gt(mean(apply(Dp, 1, stats::var)) / mean(apply(D, 1, stats::var)), 0.98)
})

# ---- threshold traits in the same latent normal ----------------------------

test_that("truncated-normal moments are right and finite in the far tails", {
  num <- function(m, s, lo, hi) {
    z <- stats::integrate(function(x) stats::dnorm(x, m, s), lo, hi)$value
    e1 <- stats::integrate(function(x) x * stats::dnorm(x, m, s), lo, hi)$value / z
    e2 <- stats::integrate(function(x) x^2 * stats::dnorm(x, m, s), lo, hi)$value / z
    c(log(z), e1, e2 - e1^2)
  }
  for (a in list(c(0.3, 1.2, 0, Inf), c(-0.5, 0.7, -Inf, 0.2), c(1, 2, -0.4, 0.9), c(0, 1, 2, 3))) {
    t <- .tn_moments(a[1], a[2], a[3], a[4])
    expect_equal(c(t$logZ, t$mean, t$var), num(a[1], a[2], a[3], a[4]), tolerance = 1e-6)
  }
  far <- .tn_moments(c(0, 0, 0, 0), 1, c(40, -Inf, 38, 200), c(Inf, -50, 39, Inf))
  expect_true(all(is.finite(unlist(far))))
  expect_true(all(far$var > 0))
  expect_true(all(far$mean[c(1, 3, 4)] >= c(40, 38, 200)) && far$mean[2] <= -50)
})

sim379mix <- function(n, seed) {
  set.seed(seed)
  tree <- ape::rphylo(n, 1, 0)
  R <- stats::cov2cor(ape::vcv(tree))
  Cp <- matrix(c(1, .6, .5, .6, 1, .4, .5, .4, 1), 3)
  Ce <- matrix(c(1, .5, -.3, .5, 1, .2, -.3, .2, 1), 3)
  lam <- c(.3, .7, .5)
  Z <- t(chol(R)) %*% matrix(stats::rnorm(n * 3), n) %*% chol(Cp * tcrossprod(sqrt(lam))) +
    matrix(stats::rnorm(n * 3), n) %*% chol(Ce * tcrossprod(sqrt(1 - lam)))
  L <- cbind(x = Z[, 1], b = (Z[, 2] > 0.3) + 1, o = findInterval(Z[, 3], c(-0.8, 0, 0.9)) + 1)
  rownames(L) <- tree$tip.label
  hid <- matrix(stats::runif(n * 3) < 0.25, n, 3)
  truth <- L; L[hid] <- NA
  cuts <- list(NULL, 0, stats::qnorm(cumsum(table(factor(L[, 3], 1:4))) / sum(!is.na(L[, 3])))[1:3])
  list(L = L, truth = truth, hid = hid, tree = tree, cuts = cuts, R = R)
}

test_that("a yes/no and an ordered trait join the latent normal with a measured one", {
  g <- sim379mix(500, 41)
  f <- .joint_pmm_tree(g$L, g$tree, cuts = g$cuts)
  expect_true(f$converged)
  # latent scale of the threshold traits is fixed at total variance 1
  expect_equal(unname(diag(f$Sigma_phy + f$Sigma_res)[2:3]), c(1, 1), tolerance = 1e-8)
  Ct <- stats::cov2cor(f$Sigma_phy + f$Sigma_res)
  expect_lt(abs(Ct[1, 2] - 0.50), 0.2)               # truth 0.50
  expect_lt(abs(Ct[2, 3] - 0.31), 0.2)               # truth 0.31
  expect_gt(f$lambda[["b"]], f$lambda[["x"]])        # truth 0.7 against 0.3
  h <- g$hid[, 2]
  acc <- mean((f$prob$b[h, 2] > 0.5) == (g$truth[h, 2] == 2))
  expect_gt(acc, max(mean(g$truth[, 2] == 2), mean(g$truth[, 2] == 1)) + 0.05)
  expect_equal(rowSums(f$prob$o), rep(1, 500), ignore_attr = TRUE)
  expect_gt(mean(max.col(f$prob$o[g$hid[, 3], ]) == g$truth[g$hid[, 3], 3]), 0.35)
  # measured cells keep their class with probability 1
  s <- which(!g$hid[, 2])
  expect_equal(f$prob$b[cbind(s, g$L[s, 2])], rep(1, length(s)))

  # relabelling the classes mirrors the answer
  L2 <- g$L; L2[, 2] <- 3 - L2[, 2]; L2[, 3] <- 5 - L2[, 3]
  f2 <- .joint_pmm_tree(L2, g$tree, cuts = list(NULL, 0, -rev(g$cuts[[3]])))
  expect_equal(f2$prob$b[, 1], f$prob$b[, 2], tolerance = 1e-3)
  expect_equal(f2$prob$o[, 4:1], f$prob$o, tolerance = 1e-3, ignore_attr = TRUE)
  expect_equal(f2$mu[, 1], f$mu[, 1], tolerance = 1e-3)
})

test_that("the site approximation matches a long exact sampler", {
  skip_on_cran()
  set.seed(77)
  n <- 12
  tree <- ape::rphylo(n, 1, 0)
  tree <- .tree2_topology(tree)$tree
  R <- stats::cov2cor(ape::vcv(tree))
  Sp <- matrix(c(.5, .45, .45, .7), 2); Se <- matrix(c(.5, .2, .2, .3), 2)
  Z <- t(chol(R)) %*% matrix(stats::rnorm(n * 2), n) %*% chol(Sp) +
    matrix(stats::rnorm(n * 2), n) %*% chol(Se)
  L <- cbind(x = Z[, 1], b = (Z[, 2] > 0.4) + 1); rownames(L) <- tree$tip.label
  L[c(2, 5), 1] <- NA; L[c(2, 7, 9), 2] <- NA
  sx <- stats::sd(L[, 1], na.rm = TRUE)
  f <- .joint_pmm_tree(L, tree, iter_max = 0L, cuts = list(NULL, 0), shrink = FALSE,
                       par_var = FALSE,
                       start = list(Sigma_phy = Sp, Sigma_res = Se))
  expect_equal(f$Sigma_phy, Sp, ignore_attr = TRUE)
  # Gibbs sampler of the exact model: flat means, truncated latent values
  V <- kronecker(Sp, R) + kronecker(Se, diag(n)); Vi <- solve(V)
  X <- kronecker(diag(2), rep(1, n))
  lat <- c(ifelse(is.na(L[, 1]), 0, L[, 1]), ifelse(is.na(L[, 2]), 0, L[, 2] - 1.5))
  free <- which(c(is.na(L[, 1]), rep(TRUE, n)))
  lo <- c(rep(-Inf, n), ifelse(!is.na(L[, 2]) & L[, 2] == 2, 0, -Inf))
  hi <- c(rep(Inf, n), ifelse(!is.na(L[, 2]) & L[, 2] == 1, 0, Inf))
  Vb <- solve(t(X) %*% Vi %*% X); cb <- t(chol(Vb)); P <- Vb %*% t(X) %*% Vi
  S <- 12000L; keep <- matrix(NA_real_, S, 2 * n)
  for (it in seq_len(S)) {
    m0 <- drop(X %*% (P %*% lat + cb %*% stats::rnorm(2)))
    r <- lat - m0
    for (i in free) {
      cs <- 1 / sqrt(Vi[i, i]); cm <- m0[i] - sum(Vi[i, -i] * r[-i]) / Vi[i, i]
      a <- stats::pnorm((lo[i] - cm) / cs); b <- stats::pnorm((hi[i] - cm) / cs)
      r[i] <- cm + cs * stats::qnorm(a + stats::runif(1) * (b - a)) - m0[i]
    }
    lat <- m0 + r; keep[it, ] <- lat
  }
  keep <- keep[-(1:2000), ]
  expect_equal(unname(f$mu[c(2, 5), 1]), colMeans(keep[, c(2, 5)]), tolerance = 0.05)
  expect_equal(unname(sqrt(f$var[c(2, 5), 1])), apply(keep[, c(2, 5)], 2, stats::sd),
               tolerance = 0.05)
  expect_lt(max(abs(f$prob$b[c(2, 7, 9), 2] - colMeans(keep[, n + c(2, 7, 9)] > 0))), 0.03)
})

test_that("joint draws cut threshold traits from the same latent draw", {
  set.seed(43)
  n <- 120
  tree <- ape::rphylo(n, 1, 0)
  z <- stats::rnorm(n)
  L <- cbind(a = (z > 0) + 1, b = (z + stats::rnorm(n, 0, 0.3) > 0) + 1, x = z + stats::rnorm(n, 0, 0.5))
  rownames(L) <- tree$tip.label
  both <- 1:25; L[both, 1:2] <- NA
  f <- .joint_pmm_tree(L, tree, cuts = list(0, 0, NULL))
  dr <- .joint_pmm_tree_draws(f, 300L, par_draw = FALSE)
  expect_true(all(vapply(dr, function(d) all(d[, 1:2] %in% 1:2), TRUE)))
  expect_true(all(vapply(dr[1:5], function(d) identical(d[!is.na(L)], L[!is.na(L)]), TRUE)))
  agree <- mean(vapply(dr, function(d) mean(d[both, 1] == d[both, 2]), 0))
  # drawn one by one from their probabilities the two would agree less often
  pa <- f$prob$a[both, 2]; pb <- f$prob$b[both, 2]
  expect_gt(agree, mean(pa * pb + (1 - pa) * (1 - pb)) + 0.03)
})

# ---- all trait types through impute() --------------------------------------

mix379 <- function(seed, n = 200) {
  set.seed(seed)
  tree <- ape::rcoal(n)
  tree$edge.length <- tree$edge.length / max(ape::node.depth.edgelength(tree))
  list(tree = tree, C = t(chol(ape::vcv(tree))), n = n)
}
lv379 <- function(k, K) factor(paste0("L", k), levels = paste0("L", seq_len(K)))
imp379 <- function(d, tree, ...) {
  suppressWarnings(suppressMessages(impute(d, tree, verbose = FALSE, seed = 1, ...)))
}

test_that("a 3-class trait informs a measured trait (audit item 1)", {
  skip_on_cran()
  g <- mix379(51); n <- g$n
  k <- sample(rep_len(1:3, n))
  d <- data.frame(y = c(-1.5, 0, 1.5)[k] + 0.5 * drop(g$C %*% rnorm(n)) + rnorm(n, 0, 0.2),
                  x = drop(g$C %*% rnorm(n)), g = lv379(k, 3), row.names = g$tree$tip.label)
  i <- sample(n, n / 4); truth <- d$y[i]; d$y[i] <- NA
  rm <- function(r) sqrt(mean((r$completed[rownames(d)[i], "y"] - truth)^2))
  local_shift_opts()
  old <- rm(imp379(d, g$tree, predict_method = "exact"))
  local_shift_opts(pigauto.joint_model = "two_part")
  r <- imp379(d, g$tree, predict_method = "exact")
  expect_identical(r$baseline$joint_model, "two_part")
  expect_lt(rm(r), 0.5 * old)
})

test_that("twin class traits are filled from each other, with no numeric trait (audit item 2)", {
  skip_on_covr()   # (minutes with the unoptimised code of a coverage run; the package checks run it)
  skip_on_cran()
  for (K in 2:3) {
    g <- mix379(52 + K); n <- g$n
    k <- sample(rep_len(seq_len(K), n)); cl <- lv379(k, K)
    d <- data.frame(a = cl, b = cl, row.names = g$tree$tip.label)
    s <- sample(n, n / 2); ia <- s[1:(n / 4)]; ib <- s[(n / 4 + 1):(n / 2)]
    d$a[ia] <- NA; d$b[ib] <- NA
    acc <- function(r) {
      cm <- r$completed[rownames(d), ]
      mean(c(as.character(cm$a[ia]) == as.character(cl[ia]),
             as.character(cm$b[ib]) == as.character(cl[ib])))
    }
    local_shift_opts()
    expect_lt(acc(imp379(d, g$tree, predict_method = "exact")), 0.7)   # near chance today
    local_shift_opts(pigauto.joint_model = "two_part")
    expect_gt(acc(imp379(d, g$tree, predict_method = "exact")), 0.95)
  }
})

test_that("every type enters the latent fit and the fills keep their conventions", {
  g <- mix379(55, 150); n <- g$n
  z <- drop(g$C %*% rnorm(n)) * sqrt(0.5) + rnorm(n) * sqrt(0.5)
  cnt <- rpois(n, exp(1 + 0.5 * z)); cnt[runif(n) < 0.3] <- 0L
  d <- data.frame(x = z + rnorm(n, 0, 0.5),
                  b = factor(ifelse(z + rnorm(n, 0, 0.5) > 0, "yes", "no")),
                  o = factor(findInterval(z + rnorm(n, 0, 0.5), c(-0.8, 0, 0.9)), ordered = TRUE),
                  k = lv379(sample(1:3, n, TRUE), 3),
                  zc = as.integer(cnt), row.names = g$tree$tip.label)
  for (v in names(d)) d[[v]][sample(n, 20)] <- NA
  pd <- preprocess_traits(d, g$tree, trait_types = c(zc = "zi_count"))
  f <- .fit_baseline_latent(pd, g$tree)
  expect_false(is.null(f))
  expect_setequal(f$cols, seq_len(ncol(pd$X_scaled)))
  expect_true(all(is.finite(f$mu)) && all(is.finite(f$se)))
  kc <- pd$trait_map[[which(vapply(pd$trait_map, function(t) t$name, "") == "k")]]$latent_cols
  expect_equal(rowSums(exp(f$mu[, kc])), rep(1, n), ignore_attr = TRUE)
  expect_true(all(f$lambda >= 0 & f$lambda <= 1, na.rm = TRUE))
  expect_identical(which(is.na(f$lambda)), stats::setNames(kc[f$steps$k$order[3L]], names(f$lambda)[kc[f$steps$k$order[3L]]]))     # (the last class has no column)
  # same answer whatever the order of the rows
  p <- sample(n)
  pd2 <- preprocess_traits(d[p, ], g$tree, trait_types = c(zc = "zi_count"))
  f2 <- .fit_baseline_latent(pd2, g$tree)
  expect_equal(f2$mu[rownames(f$mu), ], f$mu, tolerance = 1e-3)
})

# ---- version B: covariates and repeated rows --------------------------------

test_that("the tree pass with covariates in the mean agrees with a dense calculation", {
  set.seed(61); n <- 30; K <- 2
  tree <- ape::rtree(n); top <- .tree2_topology(tree)
  R <- stats::cov2cor(ape::vcv(top$tree))
  Sp <- matrix(c(1, 0.3, 0.3, 0.8), 2); Se <- matrix(c(0.5, -0.1, -0.1, 0.4), 2)
  X <- cbind(1, rnorm(n))
  Y <- matrix(rnorm(n * K), n, K) + X %*% matrix(c(0, 1, 2, -1), 2)
  Y[sample(n * K, 12)] <- NA
  o <- which(is.finite(Y)); m <- which(!is.finite(Y))
  V <- kronecker(Sp, R) + kronecker(Se, diag(n)); XX <- kronecker(diag(K), X)
  Vi <- solve(V[o, o]); Xo <- XX[o, ]
  # (the effects of the covariate have the prior N(0, 2.5^2))
  Vb <- solve(t(Xo) %*% Vi %*% Xo + diag(c(0, 1, 0, 1) / 2.5^2)); beta <- drop(Vb %*% t(Xo) %*% Vi %*% Y[o])
  res <- Y[o] - Xo %*% beta
  ll <- -0.5 * (as.numeric(determinant(V[o, o])$modulus) - as.numeric(determinant(Vb)$modulus) +
                  sum(Y[o] * (Vi %*% res)) + (length(o) - 2 * K) * log(2 * pi))
  W <- V[m, o] %*% Vi; D <- XX[m, ] - W %*% Xo
  a <- tree_reml2_design_cpp(Y, t(chol(Sp)), Se, 0 * Y, X, top$parent, top$child,
                             top$edge_length, top$sqrt_depth, TRUE)
  expect_lt(abs(-a$nll - ll), 1e-8)
  expect_lt(max(abs(a$beta - beta)), 1e-8)
  expect_lt(max(abs(a$mu[m] - drop(XX[m, ] %*% beta + W %*% res))), 1e-8)
  expect_lt(max(abs(a$var[m] - diag(V[m, m] - W %*% V[o, m] + D %*% Vb %*% t(D)))), 1e-8)
})

test_that("a species mean of n rows is a measurement with variance within / n", {
  # Fills at given covariances against the dense conditional mean.
  set.seed(62); n <- 25
  tree <- ape::rcoal(n); R <- stats::cov2cor(ape::vcv(tree))
  Sp <- matrix(c(0.6, 0.2, 0.2, 0.5), 2); Se <- matrix(c(0.4, 0.1, 0.1, 0.5), 2)
  L <- matrix(rnorm(2 * n), n, 2, dimnames = list(tree$tip.label, c("a", "b")))
  L[sample(n, 6), 2] <- NA
  nz <- matrix(runif(2 * n, 0.05, 1), n, 2); nz[sample(2 * n, 10)] <- 0
  f <- .joint_pmm_tree(L, tree, iter_max = 0L, start = list(Sigma_phy = Sp, Sigma_res = Se),
                       obs_noise = nz, shrink = FALSE, par_var = FALSE)
  o <- which(!is.na(L))
  G <- kronecker(Sp, R) + kronecker(Se, diag(n))
  Vo <- G[o, o] + diag(nz[o]); X <- kronecker(diag(2), rep(1, n))
  Vi <- solve(Vo); Xo <- X[o, ]
  beta <- solve(t(Xo) %*% Vi %*% Xo, t(Xo) %*% Vi %*% L[o])
  mu <- drop(X %*% beta + G[, o] %*% Vi %*% (L[o] - Xo %*% beta))
  s <- apply(L, 2, sd, na.rm = TRUE)       # the fit works on SD-scaled columns
  expect_lt(max(abs(f$mu - matrix(mu, n, 2))), 1e-6)
  expect_true(all(abs(f$mu - L)[which(nz == 0 & !is.na(L))] < 1e-12))
})

test_that("species with one row are pulled towards relatives, species with many are not", {
  skip_on_cran()
  g <- mix379(63, 120); n <- g$n
  v <- sqrt(0.5) * drop(g$C %*% rnorm(n)) + sqrt(0.5) * rnorm(n)
  w <- 0.5 * v + sqrt(0.75) * (sqrt(0.5) * drop(g$C %*% rnorm(n)) + sqrt(0.5) * rnorm(n))
  nr <- sample(rep(c(1L, 15L), n / 2)); sp <- rep(seq_len(n), nr)
  d <- data.frame(species = g$tree$tip.label[c(sp, seq_len(n))],
                  t1 = c(v[sp] + rnorm(length(sp)), rep(NA, n)),
                  t2 = c(w[sp] + rnorm(length(sp)), rep(NA, n)))
  raw <- rowsum(d$t1[seq_along(sp)], sp)[, 1] / nr
  local_shift_opts(pigauto.joint_model = "two_part")
  cm <- imp379(d, g$tree, species_col = "species")$completed
  fill <- cm$t1[length(sp) + seq_len(n)]
  one <- nr == 1
  expect_gt(mean(abs(fill - raw)[one]), 3 * mean(abs(fill - raw)[!one]))
  expect_lt(mean((fill - v)[one]^2), 0.75 * mean((raw - v)[one]^2))
  expect_lt(mean((fill - v)[!one]^2), 1.05 * mean((raw - v)[!one]^2))
  local_shift_opts()
  cm0 <- imp379(d, g$tree, species_col = "species")$completed
  expect_lt(mean(abs(cm0$t1[length(sp) + seq_len(n)] - raw)[one]), 1e-6)   # today: raw mean
})

test_that("rows of a yes/no trait: the probability follows the share of the species' rows", {
  skip_on_cran()
  g <- mix379(64, 100); n <- g$n
  l <- sqrt(0.6) * drop(g$C %*% rnorm(n)) + sqrt(0.4) * rnorm(n)
  nr <- rep(6L, n); sp <- rep(seq_len(n), nr)
  yes <- l[sp] + rnorm(length(sp), 0, 0.7) > 0
  d <- data.frame(species = g$tree$tip.label[sp], b = factor(ifelse(yes, "y", "n")),
                  x = l[sp] + rnorm(length(sp)))
  pd <- preprocess_traits(d, g$tree, species_col = "species")
  f <- .fit_baseline_latent(pd, g$tree)
  expect_false(is.null(f))
  share <- (rowsum(as.numeric(yes), sp)[, 1] / nr)[match(rownames(f$mu), g$tree$tip.label)]
  p <- stats::plogis(f$mu[, "b"])
  expect_gt(stats::cor(p, share), 0.9)
  expect_lt(mean(abs(p - stats::pnorm(l / 0.7)[match(rownames(f$mu), g$tree$tip.label)])),
            mean(abs(share - stats::pnorm(l / 0.7)[match(rownames(f$mu), g$tree$tip.label)])))
  # the variance of the species value is fitted, not fixed at 1
  expect_gt(sum(diag(f$fit$Sigma_phy + f$fit$Sigma_res)["b"]), 1.2)
})

test_that("covariates enter the latent fit: as a column, in the mean, and within species", {
  skip_on_cran()
  g <- mix379(65, 150); n <- g$n
  u <- sqrt(0.5) * drop(g$C %*% rnorm(n)) + sqrt(0.5) * rnorm(n)
  x <- rnorm(n); grp <- sample(c("a", "b", "c"), n, TRUE)
  d <- data.frame(t1 = u + 1.5 * x + c(a = -1, b = 0, c = 1)[grp],
                  t2 = 0.7 * u + rnorm(n, 0, 0.7), row.names = g$tree$tip.label)
  i <- sample(n, 40); truth <- d$t1[i]; d$t1[i] <- NA
  err <- function(...) sqrt(mean((imp379(d, g$tree, ...)$completed[rownames(d)[i], "t1"] - truth)^2))
  local_shift_opts(pigauto.joint_model = "two_part")
  e0 <- err()
  e1 <- err(covariates = data.frame(x = x, grp = grp))
  expect_lt(e1, 0.5 * e0)
  withr::local_options(pigauto.joint_cov_route = "a")
  expect_lt(err(covariates = data.frame(x = x, grp = grp)), 0.5 * e0)
  withr::local_options(pigauto.joint_cov_route = NULL)
  # rows of one species at different covariate values
  sp <- rep(seq_len(n), each = 4); xr <- rnorm(length(sp), 0, 1.5)
  d2 <- data.frame(species = g$tree$tip.label[sp], t1 = u[sp] + xr + rnorm(length(sp), 0, 0.4),
                   t2 = 0.7 * u[sp] + rnorm(length(sp), 0, 0.7))
  j <- sample(length(sp), 100); truth2 <- u[sp[j]] + xr[j]; d2$t1[j] <- NA
  err2 <- function(...) sqrt(mean((imp379(d2, g$tree, species_col = "species", ...)$completed$t1[j] - truth2)^2))
  expect_lt(err2(covariates = data.frame(x = xr)), 0.4 * err2())
})

test_that("the fit says which model ran, whether it converged, and what it left out", {
  skip_on_cran()
  set.seed(91)
  tree <- ape::rcoal(60)
  d <- data.frame(a = rnorm(60), b = rnorm(60), row.names = tree$tip.label)
  d$b <- d$b + d$a; d$a[1:10] <- NA; d$b[11:20] <- NA
  withr::local_options(pigauto.joint_model = "two_part")
  r <- suppressWarnings(impute(d, tree, gnn = FALSE, verbose = FALSE, seed = 1L))
  expect_identical(r$baseline$joint_model, "two_part")
  expect_true(r$baseline$joint_latent$converged)
  expect_identical(unname(r$baseline$path), c("two_part", "two_part"))

  # not converged: recorded, and said once for the table
  real <- .joint_pmm_tree
  testthat::local_mocked_bindings(.joint_pmm_tree = function(...) {
    f <- real(...); f$converged <- FALSE; f
  })
  w <- character(0)
  r <- withCallingHandlers(impute(d, tree, gnn = FALSE, verbose = FALSE, seed = 1L),
                           warning = function(e) {
                             w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning")
                           })
  expect_false(r$baseline$joint_latent$converged)
  expect_equal(sum(grepl("did not fully converge", w)), 1L)
})

test_that("a trait the joint model cannot take is named, and the rest stay in it", {
  skip_on_cran()
  set.seed(92)
  tree <- ape::rcoal(60)
  d <- data.frame(a = rnorm(60), b = rnorm(60), k = 3, row.names = tree$tip.label)
  d$a[1:10] <- NA; d$k[5:9] <- NA
  withr::local_options(pigauto.joint_model = "two_part")
  w <- character(0)
  r <- withCallingHandlers(impute(d, tree, gnn = FALSE, verbose = FALSE, seed = 1L),
                           message = function(e) {
                             w <<- c(w, conditionMessage(e)); invokeRestart("muffleMessage")
                           })
  expect_equal(sum(grepl("Not in the joint model.*'k'", w)), 1L)
  expect_identical(unname(r$baseline$path[c("a", "b")]), c("two_part", "two_part"))
  expect_false(identical(unname(r$baseline$path[["k"]]), "two_part"))
  expect_identical(unname(r$baseline$joint_latent$traits_not_in_model), "k")
})

test_that("held-out cells do not depend on the order of rows and columns", {
  set.seed(93)
  tree <- ape::rcoal(40)
  d <- data.frame(a = rnorm(40), b = rnorm(40), c = rnorm(40), row.names = tree$tip.label)
  d$a[1:5] <- NA
  withr::local_options(pigauto.joint_model = "two_part")
  cells <- function(d) {
    pd <- suppressMessages(preprocess_traits(d, tree))
    sp <- make_missing_splits(pd$X_scaled, 0.25, 0.5, seed = 7L, trait_map = pd$trait_map)
    nm <- vapply(pd$trait_map, `[[`, "", "name")
    n <- nrow(pd$X_scaled)
    key <- function(i) sort(paste(rownames(pd$X_scaled)[(i - 1L) %% n + 1L], nm[(i - 1L) %/% n + 1L]))
    list(val = key(sp$val_idx_trait), test = key(sp$test_idx_trait))
  }
  expect_identical(cells(d), cells(d[sample(40), c("c", "a", "b")]))
})

test_that("multi_impute() draws all gaps together from the joint model", {
  skip_on_cran()
  skip_on_covr()   # (minutes with the unoptimised code of a coverage run; the package checks run it)
  set.seed(94)
  n <- 80
  tree <- ape::rcoal(n)
  ch <- t(chol(stats::cov2cor(ape::vcv(tree))))
  a <- sqrt(0.5) * drop(ch %*% rnorm(n)) + sqrt(0.5) * rnorm(n)
  d <- data.frame(a = a, b = 0.8 * a + 0.6 * rnorm(n), c = rnorm(n), row.names = tree$tip.label)
  full <- d
  d$a[1:20] <- NA; d$b[11:30] <- NA                 # species 11 to 20 lack both
  withr::local_options(pigauto.mar_shift = NULL, pigauto.joint_model = "two_part")
  t0 <- proc.time()[[3]]
  mi <- multi_impute(d, tree, m = 200L, seed = 5L, verbose = FALSE, log_transform = FALSE,
                     draws_method = "joint")
  expect_lt(proc.time()[[3]] - t0, 60)
  expect_identical(mi$draws_method, "joint")
  expect_s3_class(mi, "pigauto_posterior_mi")
  expect_length(mi$datasets, 200L)
  # measured cells are untouched, hidden cells differ between draws
  expect_equal(mi$datasets[[1]]$c, d$c)
  expect_equal(mi$datasets[[7]]$a[21:80], d$a[21:80])
  expect_gt(stats::sd(vapply(mi$datasets, function(x) x$a[1], 0)), 0.1)
  # the two gaps of one species are drawn together: they keep the link
  A <- vapply(mi$datasets, function(x) x$a[11:20], numeric(10))
  B <- vapply(mi$datasets, function(x) x$b[11:20], numeric(10))
  r <- mean(vapply(1:10, function(i) stats::cor(A[i, ], B[i, ]), 0))
  expect_gt(r, 0.5)
  # and the slope of b on a in the filled tables is that of the full table
  sl <- function(x) stats::coef(stats::lm(b ~ a, x))[[2]]
  expect_lt(abs(mean(vapply(mi$datasets, sl, 0)) - sl(full)), 0.15)
  # same seed, same draws; usable downstream
  mi2 <- multi_impute(d, tree, m = 200L, seed = 5L, verbose = FALSE, log_transform = FALSE,
                      draws_method = "joint")
  expect_identical(mi2$datasets[[3]], mi$datasets[[3]])
  fits <- with_imputations(mi, function(x) stats::lm(b ~ a, data = x))
  expect_s3_class(pool_mi(fits), "pigauto_pooled")
  expect_output(print(mi), "all gaps drawn together")
})

test_that("without the network, filled values do not depend on the seed", {
  skip_on_cran()
  set.seed(95)
  n <- 70
  tree <- ape::rcoal(n)
  ch <- t(chol(stats::cov2cor(ape::vcv(tree))))
  a <- sqrt(0.5) * drop(ch %*% rnorm(n)) + sqrt(0.5) * rnorm(n)
  b <- 0.7 * a + 0.7 * rnorm(n)
  d <- data.frame(a = a, b = b,
                  g = factor(ifelse(a + rnorm(n) > 0, "yes", "no")),
                  k = factor(c("u", "v", "w")[1 + (b > -0.4) + (b > 0.4)]),
                  row.names = tree$tip.label)
  d$a[1:12] <- NA; d$b[8:20] <- NA; d$g[15:30] <- NA; d$k[25:40] <- NA
  withr::local_options(pigauto.joint_model = "two_part")
  run <- function(seed) suppressWarnings(
    impute(d, tree, gnn = FALSE, seed = seed, verbose = FALSE, log_transform = FALSE))
  r1 <- run(1L); r2 <- run(2024L)
  expect_identical(r1$completed, r2$completed)
  expect_identical(r1$prediction$probabilities, r2$prediction$probabilities)
})

test_that("traits measured in the same row inform each other (within-row covariance)", {
  # The message of a species against the dense conditional mean of its value.
  set.seed(81); n <- 8; K <- 3
  W <- matrix(0.8, K, K); diag(W) <- 1; W <- W * tcrossprod(c(1, 0.7, 1.3))
  sp <- rep(seq_len(n), c(1, 2, 5, 1, 3, 2, 4, 1))
  V <- matrix(rnorm(length(sp) * K), length(sp), K); V[sample(length(V), 14)] <- NA
  V[sp == 4, 2] <- NA
  m <- .latent_row_messages(V, sp, n, diag(W))
  expect_null(m)                                   # too few rows to see a correlation
  b <- 3L; r <- which(sp == b)
  # with W known: precision and mean of the product of the rows' normals
  Lam <- matrix(0, K, K); eta <- numeric(K)
  for (i in r) { o <- which(!is.na(V[i, ])); P <- solve(W[o, o]); Lam[o, o] <- Lam[o, o] + P
    eta[o] <- eta[o] + P %*% V[i, o] }
  f <- function(s) sum(vapply(r, function(i) { o <- which(!is.na(V[i, ]))
    d <- V[i, o] - s[o]; -0.5 * sum(d * solve(W[o, o], d)) }, 0))
  best <- stats::optim(rep(0, K), function(s) -f(s), method = "BFGS", control = list(reltol = 1e-14))$par
  expect_equal(drop(solve(Lam, eta)), best, tolerance = 1e-4)

  skip_on_cran()
  # impute(): hidden cells of rows are predicted from the other trait of the row
  withr::local_options(pigauto.row_model = "means")   # (the model for species means, still the way out)
  g <- mix379(82, 80); n <- g$n
  s1 <- sqrt(0.5) * drop(g$C %*% rnorm(n)) + sqrt(0.5) * rnorm(n)
  s2 <- sqrt(0.5) * drop(g$C %*% rnorm(n)) + sqrt(0.5) * rnorm(n)
  sp <- rep(seq_len(n), sample(c(1L, 2L, 5L), n, replace = TRUE))
  e1 <- rnorm(length(sp)); e2 <- 0.8 * e1 + 0.6 * rnorm(length(sp))
  d <- data.frame(species = g$tree$tip.label[sp], t1 = s1[sp] + e1, t2 = s2[sp] + e2)
  truth <- d$t2; hide <- sample(nrow(d), round(0.3 * nrow(d))); d$t2[hide] <- NA
  local_shift_opts(pigauto.joint_model = "two_part")
  err <- function() sqrt(mean((imp379(d, g$tree, species_col = "species")$completed$t2 - truth)[hide]^2))
  with_links <- err()
  testthat::local_mocked_bindings(.latent_row_messages = function(...) NULL)
  expect_lt(with_links, 0.85 * err())
})

# ---- version B: correlations in tables with class traits --------------------

test_that("the centres of the correlations follow one factor, groups of traits, or zero", {
  prior_of <- function(C, way = sign(C[1, ]), v = 0.02) {
    K <- ncol(C); up <- upper.tri(C)
    noise <- sqrt(v) * rep_len(c(1, -1, 0.5, -0.5), sum(up))
    way[way == 0] <- 1
    p <- .z_prior_pairs(atanh(C[up]) + noise, rep(v, sum(up)), rep(TRUE, sum(up)), K, tcrossprod(way)[up])
    c(p, list(far = max(abs(p$centre - atanh(C[up])))))
  }
  # linked by one factor, weakly for the last three: each pair has its own centre
  l <- c(0.8, 0.75, 0.8, 0.7, 0.45, -0.4, -0.35)
  C <- tcrossprod(l); diag(C) <- 1
  p <- prior_of(C)
  expect_length(unique(p$group), 1L); expect_lt(p$far, 0.12)
  # two groups of related traits: the groups are found, and zero is the centre between them
  g <- c(1, 1, 1, 2, 2, 2, 2); C <- 0.6 * outer(g, g, "=="); diag(C) <- 1
  p <- prior_of(C)
  expect_equal(unname(p$group), g); expect_lt(p$far, 0.12)
  # unrelated columns: the centre is zero
  expect_equal(prior_of(diag(7))$centre, numeric(21))
  # one strong pair among unrelated ones keeps its value, the others are pulled to zero
  C <- diag(7); C[1, 2] <- C[2, 1] <- 0.8
  p <- prior_of(C)
  expect_gt(p$spread[1L], 0.4); expect_lt(max(p$spread[-1L]), 0.15)
})

test_that("class columns do not pull the correlation of measured traits down", {
  skip_on_covr()   # (minutes with the unoptimised code of a coverage run; the package checks run it)
  mk <- function(seed, rho, n = 150) {
    set.seed(seed)
    tree <- ape::rphylo(n, 1, 0)
    C <- matrix(rho, 7, 7); diag(C) <- 1
    ch <- t(chol(stats::cov2cor(ape::vcv(tree)))); rn <- function() matrix(rnorm(n * 7), n) %*% chol(C)
    L <- sqrt(0.2) * ch %*% rn() + sqrt(0.8) * rn()
    L[, 3:7] <- (sweep(L[, 3:7], 2L, c(0, 0.4, -0.4, 0.8, -0.8), `-`) > 0) + 1
    gap <- stats::runif(n * 6) < stats::plogis(-1 + 1.5 * L[, 1])
    L[, 2:7][gap] <- NA
    dimnames(L) <- list(tree$tip.label, paste0("t", 1:7))
    f <- .joint_pmm_tree(L, tree, cuts = c(list(NULL, NULL), rep(list(0), 5)), par_var = FALSE)
    stats::cov2cor(f$Sigma_phy + f$Sigma_res)[1, 2]
  }
  expect_gt(mean(c(mk(81, 0.6), mk(82, 0.6))), 0.52)              # truth 0.6 (was 0.49)
  expect_lt(abs(mean(c(mk(83, 0), mk(84, 0)))), 0.12)             # truth 0
})

test_that("the shift of default fills does not grow when gaps depend on another trait", {
  # Known limit: the default is still shifted. This only guards its size.
  local_shift_opts()
  one <- function(seed, method) {
    s <- sim379(100, c(0.1, 0.1), 0.7, seed)
    r <- suppressMessages(suppressWarnings(impute(s$d, s$tree, seed = seed, verbose = FALSE,
                                                  log_transform = FALSE, predict_method = method)))
    mean(r$completed$y2[s$miss] - s$truth[s$miss])
  }
  shift <- function(method) mean(vapply(1:20, one, numeric(1), method = method))
  auto <- shift("auto")
  exact <- shift("exact")
  expect_lt(abs(exact), 0.2)
  expect_lt(abs(auto), 0.45)
})
