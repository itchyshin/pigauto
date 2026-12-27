test_that("steps that need all pairs of species stop before they take the memory; the default needs none", {
  withr::local_options(pigauto.max_all_pairs = 50L)
  set.seed(1)
  tree <- ape::rcoal(60); tree$tip.label <- paste0("s", 1:60)
  d <- data.frame(a = rnorm(60), b = rnorm(60), row.names = tree$tip.label)
  d$a[1:10] <- NA; d$b[8:20] <- NA
  fill <- suppressMessages(suppressWarnings(impute(d, tree, verbose = FALSE)))
  expect_false(anyNA(fill$completed))
  mi <- suppressMessages(suppressWarnings(multi_impute(d, tree, m = 2L, verbose = FALSE)))
  expect_length(mi$datasets, 2L)
  expect_error(build_phylo_graph(tree), "all pairs of 60 species")
  expect_error(suppressMessages(suppressWarnings(
    impute(d, tree, trait_model = "older", verbose = FALSE))), "all pairs of 60 species")
})
