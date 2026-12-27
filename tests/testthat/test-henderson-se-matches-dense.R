# The sparse per-column route (henderson_bm_predict) must report the same
# baseline SE as the dense reference kernel bm_impute_col(). The dense
# kernel scales the unit conditional variance by the REML residual
# variance from the GLS fit. The sparse route used var(y_obs) instead,
# which ignores the phylogenetic correlation among observed tips, so its
# SE was off by a factor of about 0.5 to 1.4.

sim_bm_col <- function(tree, seed, n_miss) {
  set.seed(seed)
  n <- length(tree$tip.label)
  R <- phylo_cor_matrix(tree)
  y <- 2 + 0.7 * as.numeric(t(chol(R)) %*% stats::rnorm(n))
  names(y) <- tree$tip.label
  miss <- sample(n, n_miss)
  y_obs <- y
  y_obs[miss] <- NA
  list(y = y_obs, R = R, miss = miss)
}

test_that("henderson_bm_predict SE equals the dense REML SE at missing tips", {
  skip_if_not_installed("Matrix")
  skip_if_not_installed("ape")
  for (s in 1:4) {
    set.seed(100 + s)
    tree <- if (s %% 2 == 0) ape::rcoal(40L) else ape::rtree(38L)
    tree$tip.label <- paste0("sp", seq_along(tree$tip.label))
    d <- sim_bm_col(tree, seed = 200 + s, n_miss = 10L)
    H <- build_henderson_S_inv(tree)

    dense <- bm_impute_col(d$y, d$R, nugget = 1e-8)
    hen <- henderson_bm_predict(d$y, H, cor_scale = TRUE)

    expect_equal(unname(hen$se[d$miss]), unname(dense$se[d$miss]), tolerance = 1e-6)
    expect_true(all(hen$se[-d$miss] == 0))
  }
})

test_that("the SE fix does not move the henderson_bm_predict mean", {
  skip_if_not_installed("Matrix")
  skip_if_not_installed("ape")
  set.seed(7)
  tree <- ape::rcoal(36L)
  d <- sim_bm_col(tree, seed = 8, n_miss = 9L)
  H <- build_henderson_S_inv(tree)
  hen_default <- henderson_bm_predict(d$y, H, cor_scale = TRUE)
  hen_fixed_s2 <- henderson_bm_predict(d$y, H, sigma2 = 1, cor_scale = TRUE)
  expect_identical(hen_default$mu, hen_fixed_s2$mu)
})

test_that("per-column init at lambda < 1 gives the dense REML variance", {
  skip_if_not_installed("Matrix")
  skip_if_not_installed("ape")
  set.seed(31)
  tree <- ape::rtree(40L)
  tree$tip.label <- paste0("sp", seq_along(tree$tip.label))
  R <- phylo_cor_matrix(tree)
  lam <- 0.6
  L <- cbind(a = sim_bm_col(tree, 41, 10L)$y, b = sim_bm_col(tree, 42, 12L)$y)
  rownames(L) <- tree$tip.label
  H_lam <- build_henderson_S_inv(transform_tree_pagel(tree, lam))

  init <- .mvn_init_per_column(L, R, eps = 1e-8,
                               henderson_for_col = function(j) H_lam,
                               lambda_vec = c(lam, lam))
  for (j in 1:2) {
    dense <- bm_impute_col(L[, j], R, nugget = 1e-8, lambda = lam)
    miss <- is.na(L[, j])
    expect_equal(unname(sqrt(init$L_var[miss, j])), unname(dense$se[miss]), tolerance = 1e-6)
  }
})

test_that("fit_mvn_bm_inhouse per_column anc_var equals the dense REML variance", {
  skip_if_not_installed("Matrix")
  skip_if_not_installed("ape")
  set.seed(51)
  tree <- ape::rcoal(40L)
  R <- phylo_cor_matrix(tree)
  L <- cbind(a = sim_bm_col(tree, 52, 10L)$y, b = sim_bm_col(tree, 53, 10L)$y)
  rownames(L) <- tree$tip.label

  fit <- fit_mvn_bm_inhouse(L, tree = tree, predict_method = "per_column")
  for (j in 1:2) {
    dense <- bm_impute_col(L[, j], R, nugget = 1e-8)
    miss <- is.na(L[, j])
    expect_equal(unname(sqrt(fit$anc_var[miss, j])), unname(dense$se[miss]), tolerance = 1e-6)
  }
})

test_that("the variances solved in blocks are those of one solve of the whole table", {
  skip_if_not_installed("Matrix")
  set.seed(11)
  tree <- ape::rtree(420L)
  y <- stats::rnorm(420L); y[sample(420L, 330L)] <- NA       # more gaps than one block
  H <- build_henderson_S_inv(tree)
  got <- henderson_bm_predict(y, H, sigma2 = 1, cor_scale = TRUE)$se[is.na(y)]
  no <- c(H$tip_idx[is.na(y)], H$int_idx)
  v <- diag(solve(as.matrix(H$Q[no, no])))[seq_len(sum(is.na(y)))]
  expect_equal(unname(got), unname(sqrt(v) / H$tip_sqrt_d[is.na(y)]), tolerance = 1e-10)
})
