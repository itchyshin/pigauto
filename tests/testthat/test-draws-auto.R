# multi_impute(draws_method = "auto"): draws from the joint model for every
# trait type, otherwise an informative error.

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

test_that("auto resolves to the joint model for one row per species", {
  withr::local_options(pigauto.joint_model = "shared")   # about the older model
  x <- da_tree_df()
  expect_message(
    out <- pigauto:::.mi_resolve_draws_auto(
      x$df, x$tree, species_col = NULL, trait_types = NULL,
      multi_proportion_groups = NULL, log_transform = TRUE,
      covariates = NULL, verbose = TRUE),
    "joint model that impute\\(\\) uses.*does not show that your pooled regression is valid.*\"posterior\"")
  expect_identical(out, "joint")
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
  expect_identical(auto(), "joint")
  # covariates do not open the way for a class: the model for rows takes measurements only
  expect_error(auto(covariates = data.frame(t = seq_len(30))), "continuous, counts, proportions or compositions \\(diet: binary\\).*No diagnostic fallback")
  expect_identical(auto(x$df[c("mass", "wing")], covariates = data.frame(t = seq_len(30))), "rows")
  expect_error(auto(species_col = "species"), "species_col")
  # a composition goes into the joint model (test-composition-joint.R)
  share <- cbind(x$df["mass"], a = stats::plogis(x$df$wing - 10))
  share$b <- 1 - share$a
  expect_identical(auto(share, groups = list(g = c("a", "b"))), "joint")
})

test_that("the default draws come from the joint model and never start the Markov chain", {
  skip_on_cran()
  x <- da_tree_df()
  local_mocked_bindings(.multi_impute_posterior = function(...) stop("the Markov chain ran"))
  x$df$eggs <- as.integer(round(exp(x$df$wing - 9))); x$df$eggs[c(1, 9)] <- NA
  x$df$share <- stats::plogis(x$df$wing - 10); x$df$share[c(6, 7)] <- NA
  run <- function(d = x$df) multi_impute(d, x$tree, m = 3L, seed = 1, verbose = FALSE,
                                         trait_types = c(eggs = "count", share = "proportion")[intersect(names(d), c("eggs", "share"))])
  mi <- suppressMessages(run())
  expect_identical(mi$draws_method, "joint")
  expect_s3_class(mi, "pigauto_posterior_mi")
  expect_identical(suppressMessages(run())$datasets, mi$datasets)
  pooled <- pool_mi(suppressWarnings(with_imputations(mi, function(d) stats::lm(mass ~ wing + eggs, data = d))))
  expect_true(all(is.finite(pooled$estimate)))
  # A table that the joint model does not cover stops; the chain is only named.
  few <- x$df["mass"]; few$two <- NA_real_; few$two[1:2] <- c(1, 2)
  expect_error(run(few), "'two' \\(fewer than 3 measured values\\).*draws_method = \"posterior\"")
})

test_that("mixed-type diagnostics require explicit selection and remain non-poolable", {
  x <- da_tree_df(factor_col = TRUE)
  mi <- suppressWarnings(multi_impute(
    x$df, x$tree, m = 2L, draws_method = "conformal", gnn = FALSE,
    verbose = FALSE, seed = 1))
  expect_identical(mi$draws_method, "conformal")
  expect_error(with_imputations(mi, function(d) stats::lm(mass ~ wing, data = d)),
               "diagnostic")
})

test_that("a column of species names is refused by name, not used as a trait", {
  set.seed(2); tree <- ape::rcoal(12)
  d <- data.frame(name = paste("Genus", letters[1:12]), mass = c(NA, rnorm(11)), row.names = tree$tip.label)
  for (m in c("auto", "joint")) {
    expect_error(multi_impute(d, tree, m = 2L, draws_method = m, verbose = FALSE), "`name`.*column of names")
  }
  d$name <- rep(c("a", "b", "c"), 4)             # classes that repeat are a trait
  expect_s3_class(multi_impute(d, tree, m = 2L, verbose = FALSE, seed = 1L), "pigauto_mi")
})
