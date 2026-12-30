test_that("wrong settings and trees are named in the message, without a warning about another model", {
  tree <- ape::rtree(12); d <- data.frame(a = exp(stats::rnorm(12)), b = stats::rnorm(12), row.names = tree$tip.label)
  for (bad in list(NA, NULL, c(TRUE, FALSE), "a")) {
    expect_error(preprocess_traits(d, tree, log_transform = bad), "'log_transform' must be TRUE or FALSE", fixed = TRUE)
    expect_error(impute(d, tree, log_transform = bad, verbose = FALSE), "'log_transform' must be TRUE or FALSE", fixed = TRUE)
  }
  other <- tree; other$tip.label[1:3] <- c("x1", "x2", "x3")
  expect_no_warning(expect_error(fit_baseline(preprocess_traits(d, tree), other), "not in `tree`"))
  d$o <- factor(rep(c("low", "high"), 6), ordered = TRUE)
  skip_if_not_installed("phylolm")
  expect_error(trait_signal(d["o"], tree), "ordered = FALSE", fixed = TRUE)
})

test_that("make_missing_splits() names a wrong fraction or driver column", {
  X <- matrix(stats::rnorm(60), 20, dimnames = list(NULL, c("a", "b", "c")))
  for (bad in list(NA, c(0.2, 0.3), 0, "a")) {
    expect_error(make_missing_splits(X, missing_frac = bad), "'missing_frac' must be", fixed = TRUE)
    expect_error(make_missing_splits(X, val_frac = bad), "'val_frac' must be", fixed = TRUE)
  }
  split <- function(col) make_missing_splits(X, seed = 1, mechanism = "MAR_trait", mechanism_args = list(driver_col = col))
  for (bad in list(0, 9, 1:2, "z", "2", NA)) expect_error(split(bad), "'driver_col' must be", fixed = TRUE)
  expect_identical(split("b")$val_idx, split(2)$val_idx)
})
