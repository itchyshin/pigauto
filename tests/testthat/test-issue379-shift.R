# Issue 379, point 5: gaps in one trait that depend on another trait.
# Opt-in route with a tree part and a non-tree part per trait
# (R/joint_pmm.R), and a margin in the automatic route choice.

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
  withr::local_options(list(pigauto.mar_shift = NULL, pigauto.joint_model = NULL,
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
  withr::local_options(pigauto.joint_model = "two_part")
  r <- fit_mvn_bm_inhouse(Y, tree = tree, lambda = "estimate")
  expect_identical(r$joint_model, "two_part")
  expect_false(is.null(r$pars$phylocov_res))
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

test_that("everything is off by default and on only when asked", {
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

test_that("the tree fit is the sparse fit, at a zero score, in any row order", {
  s <- sim379(150, c(0.1, 1), 0.7, 9)
  L <- as.matrix(s$d); m <- which(is.na(L))
  S0 <- stats::cov(L, use = "pairwise")
  a <- .joint_pmm_tree(L, s$tree, S0, c(0.5, 0.5))
  b <- .joint_pmm_sparse(L, s$tree, S0, c(0.5, 0.5))
  expect_true(a$converged)
  expect_lt(a$score, 1e-5)
  expect_equal(a$mu[m], b$mu[m], tolerance = 1e-3)
  expect_equal(a$var[m], b$var[m], tolerance = 1e-2)
  expect_equal(a$lambda, b$lambda, tolerance = 1e-3)
  p <- sample(nrow(L))
  a2 <- .joint_pmm_tree(L[p, ], s$tree, S0, c(0.5, 0.5))
  expect_equal(a2$mu[order(p), ], a$mu, tolerance = 1e-8)
  expect_equal(a2$var[order(p), ], a$var, tolerance = 1e-8)
})

test_that("joint draws have the conditional covariance across traits and species", {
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
