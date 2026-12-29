test_that("Tree-sensitivity draw counts must be scalar whole numbers", {
  set.seed(19)
  tree <- ape::rtree(20)
  traits <- data.frame(size = rnorm(20), row.names = tree$tip.label)
  traits$size[1:3] <- NA_real_
  trees <- list(tree, tree)
  for (bad in list(1.9, "1", TRUE, c(1, 2), NA_real_, Inf, 0)) {
    expect_error(multi_impute_trees(traits, trees, m_per_tree = bad,
                                    verbose = FALSE, draws_method = "mc_dropout"), "positive integer")
  }
})
