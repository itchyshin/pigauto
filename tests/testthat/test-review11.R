# Findings of the eleventh outside review.

on11 <- function(code) { withr::local_options(pigauto.mar_shift = TRUE); code }
quiet11 <- function(...) suppressWarnings(suppressMessages(impute(..., seed = 1, verbose = FALSE)))

test_that("two groups of traits without a link between them stay unlinked", {
  set.seed(12)
  n <- 40; tree <- ape::stree(n); tree$edge.length <- rep(1, n)
  x <- rnorm(n); a <- b <- x; a[21:40] <- NA; b[1:20] <- NA
  d <- data.frame(a, c = a + rnorm(n, sd = .12), b, e = b + rnorm(n, sd = .12),
                  row.names = tree$tip.label)
  fit <- function(d) {
    f <- on11(.fit_baseline_latent(preprocess_traits(d, tree, log_transform = FALSE), tree))$fit
    stats::cov2cor(f$Sigma_phy + f$Sigma_res)
  }
  R <- fit(d)
  expect_gt(R["a", "c"], .8); expect_gt(R["b", "e"], .8)
  expect_lt(max(abs(R[c("a", "c"), c("b", "e")])), .1)
  f1 <- on11(quiet11(d, tree))$completed
  f2 <- on11(quiet11(transform(d, b = -b, e = -e), tree))$completed
  expect_equal(f1$b, -f2$b, tolerance = 1e-3)
  expect_equal(f1$a, f2$a, tolerance = 1e-3)
})

test_that("every slope that is used has its error in the SE", {
  set.seed(142)
  # the model for rows: an untested part of a covariate, 50 or 5,000 times what was measured
  n <- 24; tree <- ape::rtree(n); sp <- rep(1:n, each = 3)
  y0 <- withr::with_seed(5, rnorm(n)[sp] + rnorm(3 * n)); y0[2:3] <- NA
  z0 <- rep(c(1, 1, -2), n)
  far <- vapply(c(1e2, 1e4), function(h) {
    z0[1:3] <- c(0, h, -h)
    quiet11(data.frame(species = tree$tip.label[sp], y = y0), tree, species_col = "species",
            covariates = data.frame(z = z0), log_transform = FALSE)$prediction$se[2, 1] / h
  }, 0)
  expect_gt(far[1], 0.03); expect_lt(far[1], 0.3); expect_equal(far[2], far[1], tolerance = 0.1)
  withr::local_options(pigauto.row_model = "means")   # (the model for species means, still the way out)
  z1 <- rep(c(1, -1, 0), n); z2 <- rep(c(1, 1, -2), n)
  d <- data.frame(species = tree$tip.label[sp], y = rnorm(n)[sp] + rnorm(3 * n)); d$y[2:3] <- NA
  for (h in c(1e2, 1e8, 3e8)) {
    z2[1:3] <- c(0, h, -h)
    a <- on11(quiet11(d, tree, species_col = "species", covariates = data.frame(z1, z2),
                      interval_method = "se"))
    l <- on11(.fit_baseline_latent(a$data, tree))
    own <- h * sqrt(l$within / (23 * 6)) * a$data$trait_map[[1]]$sd
    expect_equal(a$prediction$se[2, 1] / own, 1, tolerance = if (h > 1e3) 1e-3 else .2)
  }
  # the slopes are their map times the data
  v <- d$y; dev <- cbind(z1, z2 / 1e6)
  r <- .latent_rows(v, sp, n, dev)
  expect_equal(unname(drop(crossprod(r$slope_map, ifelse(is.na(v), 0, v)))), unname(r$slope))
})

test_that("numbered SEs in another order are refused", {
  set.seed(42)
  tree <- ape::rtree(24)
  d <- data.frame(species = rep(tree$tip.label, each = 3), a = rnorm(72)); d$a[2:3] <- NA
  a <- quiet11(d, tree, species_col = "species")
  p <- predict(a$fit, evaluation = TRUE); t <- a$data$X_scaled
  i <- a$fit$splits$test_idx
  se <- matrix(1, 72, 1, dimnames = dimnames(t))
  ev <- function(se) evaluate_imputation(p, t, list(test_idx = i, val_idx = integer()), pred_se = se)
  expect_no_error(ev(se))
  expect_error(ev(se[72:1, , drop = FALSE]), "another order")
})

test_that("with one trait the SEs do not depend on the names of the species", {
  set.seed(3)
  tree <- ape::rtree(30); y <- as.numeric(ape::rTraitCont(tree)); y[1:6] <- NA
  se <- function(nm) {
    tree$tip.label <- nm
    unname(on11(quiet11(data.frame(y = y, row.names = nm), tree))$prediction$se[, 1])
  }
  s <- sprintf("s%02d", 1:30)
  expect_equal(se(sample(s)), se(s), tolerance = 1e-4)
  expect_equal({ y <- -y; se(s) }, { y <- -y; se(s) }, tolerance = 1e-4)
})

test_that("a held-out value does not change its own prediction", {
  set.seed(33)
  n <- 30; tree <- ape::rtree(n)
  d <- data.frame(x = rnorm(n), y = rnorm(n), row.names = tree$tip.label)
  sp <- list(val_idx = 2:9, test_idx = 1L, n = n, p = 2L)
  pred <- function(ext) {
    d$x[1] <- ext
    pd <- preprocess_traits(d, tree, log_transform = FALSE)
    f <- suppressWarnings(fit_pigauto(pd, tree, splits = sp, seed = 1, verbose = FALSE))
    p <- predict(f, evaluation = TRUE)
    c(p$imputed$x[1], p$se[1, 1])
  }
  one <- pred(0)
  expect_equal(pred(1e5), one, tolerance = 1e-3)
  expect_equal(pred(1e8), one, tolerance = 1e-3)
})

test_that("names of dependent covariates do not matter", {
  set.seed(42)
  tree <- ape::rtree(32); i <- 1:32; u <- i %% 2; w <- (i %/% 2) %% 2
  d <- data.frame(x = sin(i) + u + 5 * w, row.names = tree$tip.label); d$x[1:3] <- NA
  g <- function(v) on11(quiet11(d, tree, covariates = v, log_transform = FALSE))$completed$x
  one <- g(data.frame(u, w))
  expect_equal(g(data.frame(u, w, z = u + w)), one, tolerance = 1e-6)
  expect_equal(g(data.frame(u, w, b = u + w)), one, tolerance = 1e-6)
  expect_equal(g(data.frame(u, w, b = 10 * u)), one, tolerance = 1e-6)
  expect_equal(g(data.frame(u = factor(u), w, b = 10 * u)), g(data.frame(u = factor(u), w)), tolerance = 1e-6)
})

test_that("a constant covariate changes nothing", {
  set.seed(44)
  tree <- ape::rtree(8)
  d <- data.frame(x = c(NA, 10, 11, 12, -3, -4, -5, -6), row.names = tree$tip.label)
  none <- quiet11(d, tree)
  for (v in list(rep(1, 8), rep("dry", 8), factor(rep("dry", 8)), rep(TRUE, 8))) {
    r <- quiet11(d, tree, covariates = data.frame(c = v))
    expect_equal(r$completed, none$completed)
    expect_equal(r$prediction$se, none$prediction$se)
  }
  expect_warning(pd <- preprocess_traits(d, tree, covariates = data.frame(c = 1, z = 1:8)), "Not used")
  expect_identical(colnames(pd$covariates), "z")
})

test_that("tables in a column and levels NA are named in the error", {
  set.seed(3)
  tree <- ape::rtree(24)
  d <- data.frame(x = sin(1:24), row.names = tree$tip.label)
  h <- addNA(factor(rep(c("a", "b", NA), 8)))
  expect_error(preprocess_traits(d, tree, covariates = data.frame(h)), "'h' in `covariates`.*level NA")
  expect_error(preprocess_traits(transform(d, h = h), tree), "'h' in `traits`.*level NA")
  m <- I(cbind(1:24, 2:25))
  expect_error(preprocess_traits(d, tree, covariates = data.frame(m = m)), "2 columns")
  d$m <- m
  expect_error(preprocess_traits(d, tree), "2 columns")
  d$m <- scale(1:24)                                     # one column is fine
  expect_no_error(preprocess_traits(d, tree))
})
