# The joint model without the network reads no table of all pairs of species.
test_that("impute() without the network builds no graph and gives the same fills", {
  set.seed(1)
  tree <- ape::rcoal(40)
  z <- MASS::mvrnorm(1, rep(0, 40), ape::vcv(tree, corr = TRUE))
  d <- data.frame(a = z + rnorm(40, sd = 0.3), b = 0.7 * z + rnorm(40, sd = 0.5),
                  g = z > 0, row.names = tree$tip.label)
  d$a[1:8] <- NA; d$g[6:12] <- NA
  called <- 0L
  real <- build_phylo_graph
  testthat::local_mocked_bindings(build_phylo_graph = function(...) { called <<- called + 1L; real(...) })
  res <- suppressMessages(suppressWarnings(impute(d, tree, seed = 1, verbose = FALSE)))
  expect_identical(called, 0L)
  expect_null(res$fit$graph)
  expect_false(anyNA(res$completed))
  # A graph that is handed over changes nothing.
  pd <- preprocess_traits(d, tree)
  sp <- make_missing_splits(pd$X_scaled, seed = 1, trait_map = pd$trait_map)
  one <- suppressMessages(suppressWarnings(fit_pigauto(pd, tree, splits = sp, gnn = FALSE, seed = 1, verbose = FALSE)))
  two <- suppressMessages(suppressWarnings(fit_pigauto(pd, tree, splits = sp, gnn = FALSE, seed = 1, verbose = FALSE,
                                                       graph = real(tree))))
  expect_equal(predict(one)$imputed, predict(two)$imputed)
  expect_null(two$graph)
  # Nor does the older model.
  suppressMessages(suppressWarnings(impute(d, tree, seed = 1, verbose = FALSE, lambda_mode = "fixed_1")))
  expect_identical(called, 0L)
  expect_error(suppressMessages(impute(d, tree, k_eigen = 100L, verbose = FALSE)), "too large")
})
