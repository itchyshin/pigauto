test_that("Classic skips neural inputs and preserves full-graph predictions and MI", {
  set.seed(721)
  tree <- ape::rtree(85)
  x <- data.frame(y = rnorm(85), z = rnorm(85), state = factor(rep(0:1, length.out = 85)),
                  row.names = tree$tip.label)
  x$y[1:18] <- NA
  x$state[10:28] <- NA
  run <- function() {
    res <- impute(x, tree, log_transform = FALSE, seed = 19L, verbose = FALSE)
    mi <- multi_impute(x, tree, m = 3L, draws_method = "conformal", log_transform = FALSE, seed = 19L, verbose = FALSE)
    list(completed = res$completed, prediction = res$prediction,
         gates = res$fit$r_cal_bm, config = res$fit$model_config,
         scores = res$fit$conformal_scores, draws = mi$datasets)
  }
  lean <- suppressWarnings(run())
  testthat::local_mocked_bindings(
    .fit_phylo_graph = function(tree, k_eigen, gnn) build_phylo_graph(tree, k_eigen),
    .package = "pigauto")
  full <- suppressWarnings(run())
  expect_identical(lean, full)
})

test_that("baseline-only graph avoids spectral work and retains the shared inputs", {
  set.seed(722)
  tree <- ape::rtree(50)
  full <- build_phylo_graph(tree)
  expect_identical(.fit_phylo_graph(tree, "auto", TRUE), full)
  testthat::local_mocked_bindings(
    spectral_features_from_D = function(...) stop("unexpected eigensolve"),
    adj_symnorm_from_D = function(...) stop("unexpected adjacency"),
    .package = "pigauto")
  graph <- .fit_phylo_graph(tree, "auto", FALSE)
  expect_identical(graph$D, full$D)
  expect_identical(graph$R_phy, full$R_phy)
  expect_identical(graph$k_eigen, ncol(full$coords))
  expect_null(graph$coords)
  expect_null(graph$adj)
  expect_null(graph$D_sq)
  expect_error(.fit_phylo_graph(tree, 50L, FALSE), "too large")
})

test_that("Classic cross-validation gives the same scores without graph features", {
  set.seed(901)
  tree <- ape::rtree(90)
  data <- preprocess_traits(data.frame(x = rnorm(90), row.names = tree$tip.label), tree)
  run <- function() cross_validate(data, tree, k = 3L, seeds = 20L, verbose = FALSE)
  lean <- run()
  testthat::local_mocked_bindings(
    .fit_phylo_graph = function(tree, k_eigen, gnn) build_phylo_graph(tree, k_eigen),
    .package = "pigauto")
  full <- run()
  expect_identical(lean, full)
})
