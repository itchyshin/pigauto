## multi_impute(draws_method = "auto"): explicit method selection.
# Historical test setup checked the
# posterior route's contract, otherwise an informative error.

da_tree_df <- function(n = 30L, factor_col = FALSE) {
  set.seed(31L)
  tree <- ape::rtree(n)
  df <- data.frame(mass = ape::rTraitCont(tree) + 10,
                   wing = ape::rTraitCont(tree) + 10,
                   row.names = tree$tip.label)
  if (factor_col) {
    df$diet <- factor(sample(c("a", "b"), n, replace = TRUE))
  }
  df$mass[c(2, 5, 9)] <- NA
  df$wing[c(4, 7)] <- NA
  list(tree = tree, df = df)
}

test_that("draws_method defaults to \"auto\"", {
  expect_identical(eval(formals(multi_impute)$draws_method)[1], "auto")
})

test_that("auto requires a method for either continuous or mixed traits", {
  for (mixed in c(FALSE, TRUE)) {
    x <- da_tree_df(factor_col = mixed)
    expect_error(multi_impute(x$df, x$tree, draws_method = "auto"),
                 "Choose draws_method explicitly")
  }
})

test_that("explicit posterior on continuous data gives poolable draws", {
  skip_on_cran()
  x <- da_tree_df()
  ctl <- list(n_chains = 2L, burnin = 60L, n_iter = 120L, keep_draws = 40L,
              auto_extend = FALSE)
  mi <- suppressWarnings(suppressMessages(
    multi_impute(x$df, x$tree, m = 3L, draws_method = "posterior", posterior_control = ctl, seed = 1,
                 verbose = FALSE)))
  expect_identical(mi$draws_method, "posterior")
  expect_s3_class(mi, "pigauto_posterior_mi")
  fits <- with_imputations(mi, function(d) stats::lm(mass ~ wing, data = d))
  pooled <- pool_mi(fits)
  expect_true(all(is.finite(pooled$estimate)))
})

test_that("mixed-type diagnostics require explicit selection and remain non-poolable", {
  x <- da_tree_df(factor_col = TRUE)
  expect_error(multi_impute(x$df, x$tree, m = 2L, verbose = FALSE),
               "Choose draws_method explicitly")
  mi <- suppressWarnings(multi_impute(
    x$df, x$tree, m = 2L, draws_method = "conformal", gnn = FALSE,
    verbose = FALSE, seed = 1))
  expect_identical(mi$draws_method, "conformal")
  expect_error(with_imputations(mi, function(d) stats::lm(mass ~ wing, data = d)),
               "diagnostic")
})
