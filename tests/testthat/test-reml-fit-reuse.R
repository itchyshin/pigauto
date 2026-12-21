test_that("serialized REML fits yield joint draws without refitting the base model", {
  set.seed(145)
  tree <- ape::rtree(55)
  x <- data.frame(y = rnorm(55), x = rnorm(55), row.names = tree$tip.label)
  x$y[1:6] <- NA_real_
  for (engine in c("classic", "sparse_joint")) {
    fit <- suppressWarnings(impute(x, tree, engine = engine, draws_method = "fit_once",
                                   log_transform = FALSE))
    fresh <- multi_impute(x, tree, engine = engine, draws_method = "fit_once",
                          m = 6, seed = 7L, log_transform = FALSE)
    testthat::with_mocked_bindings({
      reused <- multi_impute(fit = unserialize(serialize(fit, NULL)),
                             draws_method = "fit_once", m = 6, seed = 7L)
      expect_equal(reused$datasets, fresh$datasets, tolerance = 1e-12)
      expect_identical(reused$datasets[[1]]$y[-(1:6)], x$y[-(1:6)])
      expect_error(with_imputations(reused, identity), "prediction|diagnostic")
    }, .tree_reml = function(...) stop("unexpected sparse refit"),
    .profile_dense_mode = function(...) stop("unexpected dense refit"), .package = "pigauto")
    if (engine == "sparse_joint") {
      expect_error(multi_impute(fit = fit), "Choose draws_method explicitly")
    }
    expect_error(multi_impute(x, tree, fit = fit, draws_method = "fit_once"), "only")
    expect_error(multi_impute(fit = fit, draws_method = "posterior"), "stored REML fit")
  }
})

test_that("unsupported auto inputs explain how to select a method explicitly", {
  x <- data.frame(y = NA_real_)
  for (engine in c("classic", "sparse_joint")) {
    expect_error(multi_impute(x, list(), engine = engine), "Choose draws_method explicitly")
    expect_error(multi_impute(x, list(), engine = engine, draws_method = "auto"),
                 "Choose draws_method explicitly")
  }
})

test_that("Sparse Joint reuse retains the original scale, factors and target order", {
  set.seed(146)
  tree <- ape::rtree(55)
  x <- data.frame(size = exp(rnorm(55)), state = factor(rep(c("a", "b"), length.out = 55)),
                  row.names = tree$tip.label)
  x$size[1:6] <- NA_real_
  x$state[4:8] <- NA
  ids <- rownames(x)[c(12, 5, 1, 8)]
  fit <- suppressWarnings(impute(x, tree, engine = "sparse_joint", targets = ids))
  reused <- multi_impute(fit = fit, draws_method = "fit_once", m = 6L, seed = 51L)
  for (d in reused$datasets) {
    expect_identical(rownames(d), ids)
    expect_identical(d$size[1], x$size[12])
    expect_identical(levels(d$state), levels(x$state))
    expect_true(all(is.finite(d$size) & d$size > 0))
    expect_false(anyNA(d$state))
  }
})
