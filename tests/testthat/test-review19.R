# Findings of the nineteenth outside review.

quiet19 <- function(...) suppressWarnings(suppressMessages(impute(..., verbose = FALSE)))

test_that("coverage does not depend on the unit of an unscaled trait", {
  set.seed(19)
  tree <- ape::rtree(24); x <- rnorm(24); x[c(2, 6)] <- NA
  s <- list(test_idx = 7:12, val_idx = 3:5, n = 24, p = 1L)
  for (on in c(FALSE, TRUE)) {
    withr::local_options(pigauto.mar_shift = on)
    got <- lapply(c(1, 2^-53), function(u) {
      d <- preprocess_traits(data.frame(z = x * u, row.names = tree$tip.label), tree, scale = FALSE, log_transform = FALSE)
      f <- suppressWarnings(fit_pigauto(d, tree, splits = s, seed = 13, verbose = FALSE))
      e <- evaluate(f); cv <- suppressWarnings(cross_validate(d, tree, k = 3, seeds = 17, verbose = FALSE))
      list(e$value[e$metric == "conformal_coverage_95"], cv$conformal_coverage$coverage)
    })
    expect_equal(got[[2]], got[[1]])
    expect_lt(min(got[[1]][[1]]), 1)
  }
  # ties, also where the bound is small next to the width
  p <- 1.3; t <- .1; q <- abs(t - p)
  expect_true(.inside(t, p - q, p + q, even = TRUE))
  expect_false(.inside(0, 1, 2e9))
})

test_that("a class that was never seen has no tree signal", {
  withr::local_options(pigauto.mar_shift = TRUE)
  set.seed(19)
  tree <- ape::rtree(24)
  g <- factor(rep(c("x", "y", NA), 8), levels = c("x", "y", "z"))
  l <- quiet19(data.frame(g, row.names = tree$tip.label), tree, seed = 13)$fit$baseline_full$lambda_per_trait
  expect_identical(is.na(unname(l)), c(FALSE, TRUE, TRUE))   # (y, the last class of the steps, has no column of its own)
})

test_that("different values that are one value to the model are reported", {
  set.seed(9)
  tree <- ape::rtree(12); i <- c(NA, 2:12)
  prep <- function(x, type) preprocess_traits(data.frame(x, row.names = tree$tip.label), tree, trait_types = c(x = type))
  expect_warning(prep(1e-6 * i, "proportion"), "11 different measured values of 'x' .to 14 digits. are only 1")
  expect_warning(prep(1e15 + rep(0:1, 6) + 0 * i, "count"), "only 1 to the model")
  expect_warning(prep(c(NA, rep(0, 9), 1, 1e20), "continuous"), "3 different measured values of 'x' are only 2")
  expect_no_warning(prep(c(NA, .1 + .2, .3, 1:9 / 7), "continuous"))
  expect_no_warning(prep(i / 20, "proportion")); expect_no_warning(prep(i, "count"))
  p <- suppressMessages(prep(1e16 + 2 * rep(0:1, 6) + 0 * i, "continuous"))
  expect_equal(length(unique(stats::na.omit(p$X_scaled[, 1]))), 2L)
})
