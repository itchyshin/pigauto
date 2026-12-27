# Corrections made when the fixes of older problems were joined.

test_that("a pooled table with only some columns can be printed when fmi is high", {
  p <- structure(data.frame(term = "x", estimate = 1, std.error = 1, df = 5, statistic = 1,
                            p.value = 0.3, conf.low = -1, conf.high = 3, fmi = 0.9, riv = 2),
                 class = c("pigauto_pooled", "data.frame"), m = 5L)
  expect_output(print(p), "Consider M >= 90")
  expect_output(print(p[, c("term", "fmi")]), "Consider M >= 90")
})

test_that("a NEXUS file without a tree says so", {
  f <- withr::local_tempfile(lines = "#NEXUS", fileext = ".nex")
  expect_error(suppressWarnings(read_tree(f)), "no tree found in the file")
})

test_that("impute() refuses clamp_outliers other than TRUE or FALSE", {
  set.seed(1)
  tree <- ape::rcoal(20)
  d <- data.frame(y = c(NA, stats::rnorm(19)), row.names = tree$tip.label)
  expect_error(impute(d, tree, clamp_outliers = 1, verbose = FALSE), "clamp_outliers")
})

test_that("the signal of a class trait does not depend on the order of its levels", {
  skip_if_not_installed("phytools")
  set.seed(2)
  tree <- ape::rcoal(60)
  k <- cut(ape::rTraitCont(tree), 3, labels = c("a", "b", "c"))
  lam <- function(lev) unname(compute_phylo_signal_per_trait(preprocess_traits(
    data.frame(k = factor(k, lev), row.names = tree$tip.label), tree), tree))
  expect_equal(lam(c("a", "b", "c")), lam(c("c", "a", "b")), tolerance = 1e-6)
})

test_that("conformal draws stop for a count with too few measured values", {
  set.seed(3)
  tree <- ape::rcoal(60)
  d <- data.frame(x = stats::rnorm(60), n = NA_integer_, row.names = tree$tip.label)
  d$n[c(3, 40)] <- c(2L, 7L)
  expect_error(suppressMessages(suppressWarnings(
    multi_impute(d, tree, m = 2L, draws_method = "conformal", seed = 1, verbose = FALSE))),
    "conformal score")
})
