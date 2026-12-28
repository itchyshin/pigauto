# Findings of the twentieth outside review.

quiet20 <- function(...) suppressWarnings(suppressMessages(impute(..., verbose = FALSE)))
set.seed(42); tree20 <- ape::rtree(24); s20 <- tree20$tip.label

test_that("truth in another species order is refused", {
  set.seed(1); d <- data.frame(y = rnorm(24), row.names = s20); d$y[2] <- NA
  t2 <- tree20; t2$tip.label[1:2] <- rev(s20[1:2])
  t2$edge[, 2] <- c(2L, 1L, 3:max(tree20$edge))[t2$edge[, 2]]
  a <- preprocess_traits(d, tree20, log_transform = FALSE); b <- preprocess_traits(d, t2, log_transform = FALSE)
  fit <- suppressWarnings(fit_pigauto(a, tree20, splits = list(test_idx = c(1L, 3L), val_idx = 4:6), seed = 3, verbose = FALSE))
  expect_error(evaluate(fit, data = b), "does not match")
  expect_equal(evaluate(fit, data = a), evaluate(fit))
})

test_that("any latent column stands for the whole trait when scoring", {
  d <- preprocess_traits(data.frame(a = factor(rep(letters[1:3], 8)), row.names = s20), tree20)
  idx <- function(i) as.integer(outer(i, c(0, 24, 48), "+"))
  fit <- suppressWarnings(fit_pigauto(d, tree20, splits = list(test_idx = idx(1:3), val_idx = idx(4:6)), seed = 1, verbose = FALSE))
  for (i in list(idx(1:3), c(1L, 26L, 51L), 25:27)) {
    sp <- list(test_idx = i, val_idx = idx(4:6))
    e <- suppressWarnings(evaluate(fit, splits = sp))
    expect_true(all(e$n_test[e$metric == "accuracy"] == 3))
    m <- suppressWarnings(evaluate_imputation(predict(fit, evaluation = TRUE), d$X_scaled, sp, trait_map = d$trait_map))
    expect_equal(m$n[m$split == "test"], 3L)
  }
})

test_that("a covariate that says nothing new changes no SE", {
  withr::local_options(pigauto.mar_shift = TRUE)
  set.seed(42); a <- factor(rep(1:3, 8)); y <- rnorm(24) + 2 * (a == 2); y[a == 1] <- NA
  d <- data.frame(y, row.names = s20)
  se <- vapply(list(data.frame(a), data.frame(a, c = factor(a == 1)), data.frame(c = factor(a == 1), a),
                    data.frame(a, c = as.numeric(a == 1))), function(cv) {
    rownames(cv) <- s20
    quiet20(d, tree20, covariates = cv, log_transform = FALSE, seed = 1)$prediction$se[1, 1]
  }, 1)
  expect_equal(se, rep(se[1], 4), tolerance = 1e-4)
})

test_that("the fit with values set aside does not cost the table its SE intervals", {
  withr::local_options(pigauto.row_model = "means")   # (the model for species means, still the way out)
  withr::local_options(pigauto.mar_shift = TRUE)
  set.seed(42); d <- data.frame(sp = rep(s20, each = 2), a = rnorm(48)); d$a[seq(26, 48, 2)] <- NA
  w <- testthat::capture_warnings(r <- impute(d, tree20, species_col = "sp", interval_method = "se", seed = 1, verbose = FALSE))
  expect_false(any(grepl("1.96 SE for a", w)))
  expect_identical(unname(r$prediction$interval_method["a"]), "se")
  expect_false(anyNA(r$prediction$interval_lower[, "a"]))
  # A fit saved before both rules were recorded keeps its interval and its warning.
  old <- r$fit; old$interval_requested <- NULL
  w <- testthat::capture_warnings(p <- predict(old))
  expect_equal(sum(grepl("1.96 SE for a: .*Conformal intervals instead: a", w)), 1L)
  expect_identical(unname(p$interval_method["a"]), "conformal")
  # few values set aside
  set.seed(42); d <- data.frame(sp = rep(s20, each = 2), a = rnorm(48), b = rnorm(48)); d$a[seq(22, 48, 2)] <- NA
  w <- testthat::capture_warnings(r <- impute(d, tree20, species_col = "sp", interval_method = "se", missing_frac = .05,
                                              seed = 1, verbose = FALSE))
  expect_false(anyNA(r$prediction$interval_method))
})

test_that("covariates lose no difference in silence", {
  d <- data.frame(x = 1:24 + 0, row.names = s20)
  prep <- function(w) preprocess_traits(d, tree20, covariates = data.frame(w, row.names = s20))
  expect_warning(prep(c(1:23, 1e20)), "24 different values of covariate 'w' are only 2")
  expect_warning(prep(1e15 + rep(c(0, .375), 12)), "no more than the rounding")
  expect_warning(prep(rep(3, 24)), "every row has the same value")
  expect_no_warning(prep(sin(1:24)))
})

test_that("the unit of an unscaled trait does not switch the joint baseline off", {
  d <- function(u) data.frame(x = c(NA, 2:24) * u, y = cos(1:24) + 1:24, row.names = s20)
  r <- lapply(c(1, 1e9), function(u) {
    p <- preprocess_traits(d(u), tree20, scale = FALSE, log_transform = FALSE)
    v <- predict(suppressWarnings(fit_pigauto(p, tree20, verbose = FALSE, seed = 42)))
    c(v$imputed[1, 1], v$se[1, 1]) / u
  })
  expect_equal(r[[2]], r[[1]], tolerance = 0.02)
})
