test_that("Sparse Joint analytic points and explicit posterior draws keep target identities", {
  testthat::local_mocked_bindings(
    .impute_sparse_joint = function(...) "analytic",
    .sparse_mi = function(traits, tree, trait_types, log_transform, m, seed,
                          posterior_control, verbose, method, targets, ...) {
      list(method = method, targets = targets)
    },
    .package = "pigauto"
  )
  ids <- c("tip2", "tip1")
  expect_identical(
    impute(data.frame(), NULL, engine = "sparse_joint", targets = ids),
    "analytic"
  )
  set.seed(804)
  before <- .Random.seed
  expect_identical(
    multi_impute(data.frame(), list(), engine = "sparse_joint", targets = ids,
                 draws_method = "posterior"),
    list(method = "posterior", targets = ids)
  )
  expect_identical(.Random.seed, before)
})

test_that("Classic posterior draws require explicit selection", {
  testthat::local_mocked_bindings(
    .multi_impute_posterior = function(...) "posterior",
    .package = "pigauto"
  )
  set.seed(805)
  tree <- ape::rtree(30)
  x <- data.frame(size = rnorm(30), row.names = tree$tip.label)
  x$size[1:5] <- NA_real_
  expect_identical(multi_impute(x, tree, draws_method = "posterior", verbose = FALSE), "posterior")
  x$state <- factor(rep(c("a", "b"), 15))
  expect_error(multi_impute(x, tree, verbose = FALSE),
               "Choose draws_method explicitly")
})

test_that("Classic default produces a point fit and preserves measured values", {
  set.seed(806)
  tree <- ape::rtree(40)
  x <- data.frame(size = rnorm(40), row.names = tree$tip.label)
  x$size[1:4] <- NA_real_
  before <- .Random.seed
  expect_warning(
    fit <- impute(x, tree, log_transform = FALSE, seed = 22L, verbose = FALSE),
    "Small validation set"
  )
  expect_s3_class(fit, "pigauto_result")
  expect_identical(rownames(fit$completed), rownames(x))
  expect_identical(fit$completed$size[5:40], x$size[5:40])
  expect_true(all(is.finite(fit$completed$size[1:4])))
  expect_identical(.Random.seed, before)
})

test_that("shared point fits identify requested and resolved draw methods", {
  set.seed(806)
  tree <- ape::rtree(40)
  x <- data.frame(y = rnorm(40), x = rnorm(40), row.names = tree$tip.label)
  x$y[1:4] <- NA_real_
  for (requested in c("auto", "fit_once")) {
    fit <- impute(x, tree, engine = "sparse_joint", log_transform = FALSE,
                  draws_method = requested, verbose = FALSE)
    expect_identical(fit$requested_draws_method, requested)
    expect_identical(fit$draws_method, "fit_once")
  }
})
