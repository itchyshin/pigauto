## multi_impute(draws_method = "auto"): scoped Classic REML profile.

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

test_that("auto requires explicit methods outside the profile design", {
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


test_that("eligible auto calls use 200 Classic profile draws, never MCMC", {
  set.seed(430L)
  tree <- ape::rtree(40)
  traits <- data.frame(y = exp(rnorm(40)), x = exp(rnorm(40)),
                       row.names = rev(tree$tip.label))
  held <- c(6, 2, 12, 4, 20, 19, 39, 40)
  traits$y[held] <- NA_real_
  before <- .Random.seed
  automatic <- multi_impute(traits, tree, log_transform = FALSE,
                            seed = 11L, verbose = FALSE)
  explicit <- multi_impute(traits, tree, engine = "classic",
                           draws_method = "reml_profile", log_transform = FALSE,
                           m = 200L, seed = 11L, verbose = FALSE)
  fit <- impute(traits, tree, engine = "classic", draws_method = "fit_once",
                log_transform = FALSE, verbose = FALSE)
  reused <- multi_impute(fit = unserialize(serialize(fit, NULL)),
                          draws_method = "auto", seed = 11L, verbose = FALSE)
  expect_identical(.Random.seed, before)
  for (result in list(automatic, reused)) {
    expect_identical(result$engine, "classic")
    expect_identical(result$requested_draws_method, "auto")
    expect_identical(result$draws_method, "reml_profile")
    expect_identical(result$m, 200L)
    expect_null(result$posterior)
    expect_equal(result$datasets, explicit$datasets, tolerance = 1e-12)
    expect_error(with_imputations(result, identity), "prediction only")
  }
  observed <- rownames(traits)[-held]
  for (dataset in automatic$datasets[1:2]) {
    expect_identical(dataset[observed, "y"], traits[observed, "y"])
    expect_true(all(is.finite(dataset[rownames(traits)[held], "y"])))
  }
})

test_that("auto rejects inputs outside the validated missingness and API scope", {
  x <- da_tree_df()
  x$df$wing[is.na(x$df$wing)] <- 10
  fit <- function(traits = x$df, ...) {
    multi_impute(traits, x$tree, log_transform = FALSE, verbose = FALSE, ...)
  }
  expect_error(multi_impute(x$df, x$tree), "log_transform = FALSE", fixed = TRUE)
  expect_error(fit(m = 199L), "at least 200")
  expect_error(fit(m = 200.5), "integer m")
  expect_error(fit(engine = "sparse_joint"), "Sparse Joint requires an explicit")
  expect_error(fit(x$df[-1, ]), "every tip")
  expect_error(fit(targets = rownames(x$df)[1:4]), "every tip")
  expect_error(fit(posterior_control = list(n_iter = 100L)), "extra fitting controls")
  expect_error(fit(gnn = TRUE), "does not accept GNN")
  binary <- x$df
  binary$wing <- binary$wing > median(binary$wing)
  expect_error(fit(binary), "two continuous traits")
  heavy <- x$df
  heavy$mass[1:12] <- NA_real_
  expect_error(fit(heavy), "at most 30%")
})
