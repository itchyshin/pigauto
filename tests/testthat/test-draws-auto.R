# multi_impute(draws_method = "auto"): posterior when the data fit the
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

test_that("auto resolves to posterior for continuous-only, one-row-per-species data", {
  withr::local_options(pigauto.joint_model = "shared")   # about the older model
  x <- da_tree_df()
  expect_message(
    out <- pigauto:::.mi_resolve_draws_auto(
      x$df, x$tree, species_col = NULL, trait_types = NULL,
      multi_proportion_groups = NULL, log_transform = TRUE,
      covariates = NULL, verbose = TRUE),
    "input conditions for \"posterior\" draws.*does not establish downstream inferential validity")
  expect_identical(out, "posterior")
  expect_silent(pigauto:::.mi_resolve_draws_auto(
    x$df, x$tree, species_col = NULL, trait_types = NULL,
    multi_proportion_groups = NULL, log_transform = TRUE,
    covariates = NULL, verbose = FALSE))
})

test_that("auto refuses unsupported inputs rather than substituting diagnostics", {
  x <- da_tree_df(factor_col = TRUE)
  auto <- function(df = x$df, species_col = NULL, covariates = NULL,
                   groups = NULL) {
    pigauto:::.mi_resolve_draws_auto(
      df, x$tree, species_col = species_col, trait_types = NULL,
      multi_proportion_groups = groups, log_transform = TRUE,
      covariates = covariates, verbose = FALSE)
  }
  expect_error(auto(), "not continuous.*No diagnostic fallback")
  # covariates do not open the way for a class: the model for rows takes measurements only
  expect_error(auto(covariates = data.frame(t = seq_len(30))), "not continuous.*No diagnostic fallback")
  expect_identical(auto(x$df[c("mass", "wing")], covariates = data.frame(t = seq_len(30))), "rows")
  expect_error(auto(species_col = "species"), "species_col")
  expect_error(auto(groups = list(g = c("mass", "wing"))), "multi_proportion_groups")
})

test_that("default multi_impute() on continuous data gives poolable posterior draws", {
  skip_on_cran()
  x <- da_tree_df()
  ctl <- list(n_chains = 2L, burnin = 60L, n_iter = 120L, keep_draws = 40L,
              auto_extend = FALSE)
  mi <- suppressWarnings(suppressMessages(
    multi_impute(x$df, x$tree, m = 3L, posterior_control = ctl, seed = 1,
                 verbose = FALSE)))
  expect_identical(mi$draws_method, "posterior")
  expect_s3_class(mi, "pigauto_posterior_mi")
  # (this short chain has not converged, so with_imputations() warns)
  fits <- suppressWarnings(with_imputations(mi, function(d) stats::lm(mass ~ wing, data = d)))
  pooled <- pool_mi(fits)
  expect_true(all(is.finite(pooled$estimate)))
})

test_that("mixed-type diagnostics require explicit selection and remain non-poolable", {
  x <- da_tree_df(factor_col = TRUE)
  expect_error(multi_impute(x$df, x$tree, m = 2L, verbose = FALSE),
               "No diagnostic fallback")
  mi <- suppressWarnings(multi_impute(
    x$df, x$tree, m = 2L, draws_method = "conformal", gnn = FALSE,
    verbose = FALSE, seed = 1))
  expect_identical(mi$draws_method, "conformal")
  expect_error(with_imputations(mi, function(d) stats::lm(mass ~ wing, data = d)),
               "diagnostic")
})
