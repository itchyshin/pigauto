message("Loaded Pigauto ", getNamespaceVersion("pigauto"), " from ",
        getNamespaceInfo(asNamespace("pigauto"), "path"))

test_that("Sparse Joint refresh can be enabled for continuous and binary traits", {
  set.seed(369)
  tree <- ape::rtree(50)
  traits <- data.frame(x = rnorm(50), state = rep(c(FALSE, TRUE), 25),
                       row.names = tree$tip.label)
  traits$x[seq_len(20L)] <- NA_real_
  control <- list(n_iter = 60L, burnin = 20L, refresh_every = 3L)
  expect_error(pigauto::multi_impute(traits, tree, engine = "sparse_joint",
    posterior_control = control), "Choose draws_method explicitly")
  fit <- suppressWarnings(pigauto::multi_impute(traits, tree, m = 4L, log_transform = FALSE,
    engine = "sparse_joint", draws_method = "posterior", posterior_control = control, seed = 794L))
  expect_equal(fit$posterior$control$refresh_every, 3L)
  for (completed in fit$datasets) {
    expect_true(all(is.finite(completed$x)))
    expect_identical(completed$x[-seq_len(20L)], traits$x[-seq_len(20L)])
    expect_identical(completed$state, traits$state)
  }
  expect_error(pigauto::multi_impute(traits[2:1], tree, m = 4L, engine = "sparse_joint", draws_method = "posterior",
                            posterior_control = control), "ordered continuous, binary")
  expect_error(pigauto::multi_impute(traits, tree, m = 4L, engine = "sparse_joint", draws_method = "posterior",
    posterior_control = list(refresh_every = -1L)), "nonnegative integer")
  control$covariance <- "separate"
  expect_error(pigauto::multi_impute(traits, tree, m = 4L, engine = "sparse_joint", draws_method = "posterior",
    posterior_control = control), "shared covariance")
})
