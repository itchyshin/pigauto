# Issue 379: when gaps in one continuous trait depend on another observed trait
# and phylogenetic signal is weak, the exact route's fills are shifted, because
# each trait is centred at a mean computed from its own observed cells.
# `joint_mean = TRUE` (opt-in; the default is unchanged) estimates the K means
# jointly with Sigma. Derivation and study:
# local-scratch/pigauto-resume-20261222/issue379/d/derivation.md

mar379 <- function(seed, n = 200, lambda = 0.1, rho = 0.7, slope = 2) {
  set.seed(seed)
  tree <- ape::rcoal(n)
  R <- lambda * stats::cov2cor(ape::vcv(tree)); diag(R) <- 1
  z <- t(chol(R)) %*% matrix(stats::rnorm(2 * n), n)
  y1 <- z[, 1]; y2 <- rho * z[, 1] + sqrt(1 - rho^2) * z[, 2]
  miss <- stats::runif(n) < stats::plogis(-0.4 + slope * y1)
  L <- cbind(y1 = y1, y2 = y2); rownames(L) <- tree$tip.label
  truth <- L[, 2]; L[miss, 2] <- NA
  list(L = L, tree = tree, miss = miss, truth = truth, lambda = lambda)
}

test_that("joint means and their variance match a dense calculation", {
  skip_if_not_installed("Matrix")
  d <- mar379(11, n = 30, lambda = 0.5)
  L <- d$L; L[c(3, 9), 1] <- NA
  n <- nrow(L); K <- ncol(L)
  hen <- build_henderson_S_inv(d$tree)
  em <- .joint_sigma_em(L, stats::cov(L, use = "pairwise"), hen, nu = 0,
                        tol = 1e-9, max_iter = 2000L, joint_mean = TRUE)
  expect_true(em$converged)
  R <- stats::cov2cor(ape::vcv(d$tree))
  obs <- which(!is.na(L)); mis <- which(is.na(L))
  X <- kronecker(diag(K), rep(1, n))
  V <- kronecker(em$Sigma, R)
  Ci <- solve(V[obs, obs]); Xo <- X[obs, , drop = FALSE]
  V_mu <- solve(t(Xo) %*% Ci %*% Xo)
  mu <- as.numeric(V_mu %*% t(Xo) %*% Ci %*% L[obs])
  # The means are the GLS means under the covariance of ALL observed cells.
  expect_equal(unname(em$mu), mu, tolerance = 1e-6)
  expect_equal(unname(em$mu_var), unname(V_mu), tolerance = 1e-6)
  # They are a stationary point: one more EM about them leaves Sigma alone.
  em0 <- .joint_sigma_em(sweep(L, 2, em$mu), em$Sigma, hen, nu = 0, tol = 1e-9)
  expect_equal(em0$Sigma, em$Sigma, tolerance = 1e-6)
  # Extra variance of a filled cell from estimating the means.
  A <- V[mis, obs] %*% Ci
  G <- X[mis, , drop = FALSE] - A %*% Xo
  expect_equal(em$var_mean[mis], rowSums((G %*% V_mu) * G), tolerance = 1e-6)
  expect_true(all(em$var_mean[obs] == 0))
})

test_that("joint means remove the shift under trait-dependent gaps at weak signal", {
  skip_if_not_installed("Matrix")
  shift <- vapply(1:8, function(seed) {
    d <- mar379(seed)
    one <- function(jm) {
      f <- fit_mvn_bm_inhouse(d$L, d$tree, lambda = d$lambda, joint_mean = jm)
      expect_identical(f$predict_method_used, "exact")
      mean(f$anc_recon[d$miss, 2] - d$truth[d$miss])
    }
    c(old = one(FALSE), new = one(TRUE))
  }, numeric(2))
  # Per-trait centring: a negative shift (the reported limit; -0.12 here).
  expect_lt(mean(shift["old", ]), -0.05)
  # Joint means: within Monte Carlo error of zero (-0.02, SE 0.05 here), and
  # an improvement in every one of the paired datasets (0.06 to 0.16).
  expect_lt(abs(mean(shift["new", ])), 0.1)
  expect_true(all(shift["new", ] - shift["old", ] > 0.03))
  expect_gt(mean(shift["new", ] - shift["old", ]), 0.08)
})

test_that("the returned variance grows by the variance of the means, and covers", {
  skip_if_not_installed("Matrix")
  d <- mar379(3)
  f0 <- fit_mvn_bm_inhouse(d$L, d$tree, lambda = d$lambda, joint_mean = FALSE)
  f1 <- fit_mvn_bm_inhouse(d$L, d$tree, lambda = d$lambda, joint_mean = TRUE)
  expect_true(all(f1$anc_var[!d$miss, ] == 0))
  expect_true(all(f1$anc_var[d$miss, 2] > 0))
  e <- f1$anc_recon[d$miss, 2] - d$truth[d$miss]
  expect_gt(mean(abs(e) <= 1.96 * sqrt(f1$anc_var[d$miss, 2])), 0.88)
  expect_equal(dim(f1$anc_recon), dim(f0$anc_recon))
})

test_that("the default is unchanged, and complete data are untouched", {
  skip_if_not_installed("Matrix")
  withr::local_options(pigauto.joint_mean = NULL)
  expect_false(eval(formals(fit_mvn_bm_inhouse)$joint_mean))
  d <- mar379(5, n = 80)
  f_def <- fit_mvn_bm_inhouse(d$L, d$tree, lambda = d$lambda)
  f_off <- fit_mvn_bm_inhouse(d$L, d$tree, lambda = d$lambda, joint_mean = FALSE)
  expect_identical(f_def$anc_recon, f_off$anc_recon)
  expect_identical(f_def$anc_var, f_off$anc_var)
  expect_identical(f_def$pars$phylocov, f_off$pars$phylocov)
  # No gaps: nothing to estimate differently.
  full <- d$L; full[d$miss, 2] <- d$truth[d$miss]
  g0 <- fit_mvn_bm_inhouse(full, d$tree, lambda = d$lambda, joint_mean = FALSE)
  g1 <- fit_mvn_bm_inhouse(full, d$tree, lambda = d$lambda, joint_mean = TRUE)
  expect_identical(g0$anc_recon, g1$anc_recon)
  expect_identical(g0$pars$phylocov, g1$pars$phylocov)
  # Gaps completely at random: the two centres agree closely.
  set.seed(9); mc <- full; mc[stats::runif(80) < 0.3, 2] <- NA
  h0 <- fit_mvn_bm_inhouse(mc, d$tree, lambda = d$lambda, joint_mean = FALSE)
  h1 <- fit_mvn_bm_inhouse(mc, d$tree, lambda = d$lambda, joint_mean = TRUE)
  expect_lt(max(abs(h0$anc_recon - h1$anc_recon)), 0.2)
})

test_that("impute() runs with joint means on a mixed table and keeps the gate fallback", {
  skip_if_not_installed("Matrix")
  withr::local_options(pigauto.joint_mean = TRUE)
  set.seed(4)
  n <- 80
  tree <- ape::rcoal(n)
  R <- 0.3 * stats::cov2cor(ape::vcv(tree)); diag(R) <- 1
  S <- matrix(0.6, 4, 4); diag(S) <- 1
  Y <- t(chol(R)) %*% matrix(stats::rnorm(n * 4), n) %*% chol(S)
  df <- data.frame(y1 = Y[, 1], y2 = Y[, 2],
                   b = factor(ifelse(Y[, 3] > 0, "p", "q")),
                   o = factor(cut(Y[, 4], c(-Inf, -0.5, 0.5, Inf), labels = c("a", "b", "c")),
                              ordered = TRUE),
                   row.names = tree$tip.label)
  df$y2[stats::runif(n) < stats::plogis(-0.4 + 2 * df$y1)] <- NA
  df$b[sample(n, 8)] <- NA
  df$o[sample(n, 8)] <- NA
  res <- suppressWarnings(impute(df, tree, log_transform = FALSE, seed = 1,
                                 verbose = FALSE, gnn = FALSE))
  expect_false(anyNA(res$completed))
  expect_true(all(is.finite(res$prediction$se[, "y2"])))
  expect_true(all(res$fit$r_cal == 0))
})

test_that("route margin: per-column must win by more than m standard errors (opt-in)", {
  truth <- c(rep(0, 19), 3)
  data <- list(trait_map = list(list(name = "a", type = "continuous", latent_cols = 1L)),
               X_scaled = matrix(truth, 20, 1), multi_obs = FALSE)
  splits <- list(val_idx = 1:20)
  fit_exact <- list(mu = matrix(c(rep(0.1, 19), 0), 20, 1),
                    predict_method_by_trait = c(a = "exact"))
  # Per-column is worse on 19 cells and wins overall through one cell.
  fit_pc <- list(mu = matrix(c(rep(0.3, 19), 3), 20, 1))
  withr::local_options(pigauto.route_margin_se = NULL)
  expect_identical(.pigauto_choose_predict_route(data, splits, fit_exact, fit_pc)[["a"]],
                   "per_column")
  withr::local_options(pigauto.route_margin_se = 1)
  expect_identical(.pigauto_choose_predict_route(data, splits, fit_exact, fit_pc)[["a"]],
                   "exact")
  # A consistent win is still taken.
  fit_pc2 <- list(mu = matrix(truth + rep(c(0.01, -0.01), 10), 20, 1))
  fit_exact2 <- list(mu = matrix(truth + rep(c(0.5, -0.4), 10), 20, 1),
                     predict_method_by_trait = c(a = "exact"))
  expect_identical(.pigauto_choose_predict_route(data, splits, fit_exact2, fit_pc2)[["a"]],
                   "per_column")
})
