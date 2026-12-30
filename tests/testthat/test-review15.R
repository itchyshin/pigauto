# Findings of the fifteenth outside review.

on15 <- function(code) { withr::local_options(pigauto.mar_shift = TRUE); code }
quiet15 <- function(...) suppressWarnings(suppressMessages(impute(..., verbose = FALSE)))

test_that("an effect within species that explains everything works for any tree", {
  skip_on_covr()   # (minutes with the unoptimised code of a coverage run; the package checks run it)
  for (s in c(2, 3, 10, 12, 19)) {
    set.seed(s)
    tree <- ape::rtree(16); sp <- rep(tree$tip.label, each = 4); temp <- rep(c(-1, -1, 1, 1), 16)
    y <- 2 * temp; y[1:4] <- NA
    r <- on15(quiet15(data.frame(sp, y, b = rep(cos(1:16), each = 4)), tree, species_col = "sp",
                      covariates = data.frame(temp), log_transform = FALSE, seed = 1))
    expect_equal(r$completed$y[1:4], c(-2, -2, 2, 2), tolerance = 1e-3)
  }
})

test_that("rows have an SE when covariates explain all differences within species", {
  set.seed(15)
  tree <- ape::rtree(24); x <- rnorm(24); sp <- rep(tree$tip.label, each = 4)
  temp <- rep(c(-1, -1, 1, 1), 24)
  y <- 2 * temp + rep(x, each = 4); y[1:4] <- NA
  se <- function(y, temp) on15(quiet15(data.frame(sp, y), tree, species_col = "sp",
    covariates = data.frame(temp), log_transform = FALSE, seed = 1, missing_frac = 0))$prediction$se[1:4, "y"]
  expect_true(all(is.finite(se(y, temp)) & se(y, temp) > .1))
  # a trait that is constant within species: the same SE in all rows
  z <- rep(x, each = 4); z[1:4] <- NA; s <- se(z, temp)
  expect_true(all(is.finite(s) & s > .1)); expect_equal(max(s), min(s))
})

test_that("the prior centres are in the order of the traits", {
  set.seed(1)
  tree <- ape::rtree(40); L <- matrix(rnorm(120), 40, dimnames = list(tree$tip.label, c("x", "y", "z")))
  L[1, 1] <- NA
  j <- on15(quiet15(as.data.frame(L[, 3:1]), tree, log_transform = FALSE, seed = 1))$fit$baseline_full$joint_latent
  expect_identical(dimnames(j$prior$centre), dimnames(j$Sigma_phy))
})

test_that("rows of covariates follow their names, also with extra species in the tree", {
  set.seed(17)
  tree <- ape::rtree(12); sp <- rep(tree$tip.label, each = 2)
  a <- data.frame(id = sp, x = rnorm(24), row.names = paste0("row", 1:24))
  cv <- data.frame(id = sp, temp = 1:24 + 0, row.names = rownames(a))
  a <- a[-(1:2), ]; cv <- cv[-2, ]
  get <- function(cv) {
    p <- preprocess_traits(a, tree, species_col = "id", covariates = cv, log_transform = FALSE)
    o <- order(p$input_row_order); (p$covariates[o, 1] * p$cov_sds + p$cov_means)[seq_len(nrow(a))]
  }
  expect_equal(unname(get(cv)), 3:24)
  expect_equal(unname(get(cv[sample(23), ])), 3:24)
  wrong <- cv; rownames(wrong)[2:3] <- c("row3", "other")
  expect_warning(get(wrong), "without a row of the same name")
  wrong <- cv; rownames(wrong)[c(2, 4)] <- rownames(cv)[c(4, 2)]
  expect_warning(get(wrong), "belongs to")
})

test_that("pooling does not depend on units", {
  set.seed(5)
  est <- lapply(1:3, function(i) rnorm(2)); se <- lapply(1:3, function(i) runif(2, .5, 1))
  pool <- function(s) suppressWarnings(pool_mi(list(1, 2, 3), tidy_fun = function(i)
    data.frame(term = c("a", "b"), estimate = est[[i]] * s, std.error = se[[i]] * s)))
  one <- pool(1)
  for (s in c(1e-300, 1e-180, 1e170, 1e300)) {
    p <- pool(s)
    for (k in c("estimate", "std.error", "conf.low", "conf.high")) expect_equal(p[[k]] / s, one[[k]])
    for (k in c("df", "statistic", "p.value", "fmi", "riv")) expect_equal(p[[k]], one[[k]])
  }
})

test_that("a hidden value does not set the cap of its own prediction", {
  set.seed(15)
  tree <- ape::rtree(24); x <- rnorm(24); u <- c(5, seq(-1, 1, length.out = 23))
  sp <- list(val_idx = 2:5, test_idx = 1L, n = 24, p = 1L)
  for (on in c(FALSE, TRUE)) for (kind in c("continuous", "count")) {
    withr::local_options(pigauto.mar_shift = on)
    got <- vapply(c(3, 30, 300), function(h) {
      v <- c(h, exp(u[-1] + .05 * x[-1])); if (kind == "count") v <- as.integer(round(10 * v))
      d <- preprocess_traits(data.frame(v, row.names = tree$tip.label), tree, log_transform = TRUE,
                             trait_types = c(v = kind), covariates = data.frame(x, row.names = tree$tip.label))
      f <- suppressWarnings(fit_pigauto(d, tree, splits = sp, gnn = FALSE, verbose = FALSE, seed = 1))
      p <- predict(f, evaluation = TRUE, clamp_outliers = TRUE, clamp_factor = 1)$imputed$v[1]
      expect_lte(p, max(v[-(1:5)]) * (1 + 1e-9))
      p
    }, 0)
    expect_equal(got[2:3], got[c(1, 1)], tolerance = .2)
  }
})

test_that("splits with repeated or shared cells are refused", {
  tree <- ape::rtree(24)
  d <- preprocess_traits(data.frame(v = rnorm(24), row.names = tree$tip.label), tree, log_transform = FALSE)
  s <- function(v, t) list(val_idx = v, test_idx = t, n = 24, p = 1L)
  fit <- function(s) suppressWarnings(fit_pigauto(d, tree, splits = s, gnn = FALSE, verbose = FALSE, seed = 1))
  expect_error(fit(s(1:6, 5:10)), "share 2 cell")
  expect_error(fit(s(c(1:6, 6L), 7:10)), "more than once")
  f <- fit(s(1:6, 7:10))
  expect_error(evaluate(f, splits = s(1:6, c(7L, 7L, 8L))), "more than once")
  p <- predict(f, evaluation = TRUE)
  expect_error(evaluate_imputation(p, f$X_scaled, s(1:6, c(7L, 7L))), "more than once")
  expect_error(evaluate_imputation(p, f$X_scaled, s(1:6, 7:10), pred_se = p$se * 1.001), "in the units")
})

test_that("interval plots show every supplied value", {
  set.seed(17)
  tree <- ape::rtree(12)
  d <- data.frame(x = c(NA, 2:12) * 1, y = sin(1:12), row.names = tree$tip.label)
  z <- quiet15(d, tree, seed = 4)
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  truth <- d; truth$x[1] <- 100
  plot(z$prediction, type = "intervals", data = truth, trait = "x")
  top <- graphics::par("usr")[4]
  expect_gt(if (graphics::par("ylog")) 10^top else top, 100)
  p <- z$prediction; p$conformal_upper[2, "x"] <- Inf
  expect_no_error(plot(p, type = "intervals", trait = "x"))
})

test_that("numbers stored as a factor are plotted as numbers", {
  expect_equal(.plot_numbers(factor(c(10, 20))), c(10, 20))
  expect_error(.plot_numbers(c("10", "many")), "not a number")
  skip_if_not_installed("ggplot2")
  p <- list(imputed = data.frame(x = c(10, 20), row.names = c("A", "B")), se = cbind(x = c(1, 1)))
  expect_warning(plot_uncertainty(p, data.frame(x = c(10, 20), row.names = 11:12), "x"), "are numbers and no species")
  expect_no_warning(plot_uncertainty(p, data.frame(x = c(10, 20)), "x"))
})
