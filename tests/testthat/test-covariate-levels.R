# Predictions must not depend on what the levels of a covariate are called, on
# their order, on the order of the covariates or on their units.

lv_fit <- function(d, tree, cv, on = TRUE) {
  withr::local_options(pigauto.mar_shift = on)
  r <- suppressMessages(suppressWarnings(
    impute(d, tree, covariates = cv, seed = 3, gnn = FALSE, verbose = FALSE)))
  c(r$completed[[1]][1], r$prediction$se[1, 1])
}
lv_table <- function() {
  set.seed(10); tr <- ape::rtree(16); g <- c(1, rep(2:3, length.out = 15))
  list(tree = tr, g = g, d = data.frame(x = c(NA, 10 * g[-1] + sin(2:16)), row.names = tr$tip.label))
}

test_that("a group without measurements does not depend on the names of the groups", {
  o <- lv_table()
  run <- function(nm, on, lev = sort(nm)) {
    lv_fit(o$d, o$tree, data.frame(g = factor(nm[o$g], levels = lev)), on)
  }
  for (on in c(FALSE, TRUE)) {
    a <- run(c("a", "b", "c"), on)
    expect_equal(run(c("c", "a", "b"), on), a, tolerance = 1e-5)
    expect_equal(run(c("a", "c", "b"), on), a, tolerance = 1e-5)
    expect_equal(run(c("a", "b", "c"), on, c("b", "c", "a")), a, tolerance = 1e-5)
    # Halfway between the two measured groups (means near 20 and 30).
    expect_equal(a[1], 25, tolerance = 0.03)
  }
})

test_that("a factor has the same prior for every pair of levels", {
  o <- lv_table(); L <- as.matrix(o$d); two <- rep(0:1, 8)
  a <- .joint_pmm_tree(L, o$tree, design = cbind(z = two))
  b <- .joint_pmm_tree(L, o$tree, design = cbind(p = 1 - two, q = two), design_scale = rep(sqrt(2), 2))
  expect_equal(b$mu, a$mu, tolerance = 1e-6)
  expect_equal(b$var, a$var, tolerance = 1e-6)
  expect_equal(b$mean["q", 1] - b$mean["p", 1], a$mean["z", 1], tolerance = 1e-5)
})

test_that("covariates in other units, in another order or depending on each other", {
  for (n in c(16L, 80L)) {                      # in the mean, and as further columns
    set.seed(3); tr <- ape::rtree(n); w <- rnorm(n); q <- rnorm(n)
    d <- data.frame(x = w - q + rnorm(n) / 3, row.names = tr$tip.label); d$x[1:4] <- NA
    a <- lv_fit(d, tr, data.frame(w, q))
    expect_equal(lv_fit(d, tr, data.frame(q = w, w = q)), a, tolerance = 1e-4)
    expect_equal(lv_fit(d, tr, data.frame(w = 1e-14 * w, q = 1e12 * q)), a, tolerance = 1e-4)
    a <- lv_fit(d, tr, data.frame(w, q, s = w + q))
    # (as further columns these three make the covariances singular but for
    # the prior, so the SE is known less exactly)
    b <- lv_fit(d, tr, data.frame(s = w, b = q, a = w + q))
    expect_equal(b[1], a[1], tolerance = 1e-4)
    expect_equal(b[2], a[2], tolerance = 0.01)
    expect_true(all(is.finite(lv_fit(d, tr, data.frame(w, q, w2 = w)))))
  }
})

test_that("a level seen only in unmeasured rows is the average within species too", {
  # Species 1-6 have rows in levels a and b; level c has no measured row.
  sp <- rep(1:7, each = 2); lev <- c(rep(1:2, 6), 1, 3)
  v <- rnorm(14) + 3 * (lev == 2); v[13:14] <- NA
  shift <- function(o) {
    D <- diag(3)[lev, o]; D <- D - (rowsum(D, sp) / 2)[sp, ]
    drop(D %*% .latent_rows(v, sp, 7L, dev = D)$slope)
  }
  expect_equal(shift(c(2, 3, 1)), shift(1:3)); expect_equal(shift(3:1), shift(1:3))
})

test_that("identified effects of the older model stay exactly as they were", {
  set.seed(5); n <- 30; tr <- ape::rtree(n); R <- phylo_cor_matrix(tr)
  g <- factor(rep(c("a", "b", "c"), 10)); y <- rnorm(n) + as.integer(g); y[1:6] <- NA
  full <- cbind(1, model.matrix(~ g - 1)); base <- cbind(1, model.matrix(~ g - 1)[, -3])
  expect_silent(a <- bm_impute_col_with_cov(y, full, R, lambda = "estimate"))
  b <- bm_impute_col_with_cov(y, base, R, lambda = "estimate")
  expect_equal(a$mu, b$mu, tolerance = 1e-7)
})
