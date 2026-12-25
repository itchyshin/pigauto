# A zero-inflated count is filled with 0 where zero is the more likely outcome.
# P(non-zero) times the size of the count rounded to 1 or more in clades where
# every measured count was zero, once the other counts were large.

zero_clade_data <- function(size, n = 120L) {
  set.seed(11)
  tree <- ape::rcoal(n)
  clade <- stats::cutree(stats::as.hclust(tree), 2)
  zero <- clade == which.min(table(clade))
  d <- data.frame(count = ifelse(zero, 0L, stats::rpois(n, size) + 1L),
                  row.names = tree$tip.label)
  hidden <- c(sample(which(zero), 5), sample(which(!zero), 8))
  d$count[hidden] <- NA
  list(d = d, tree = tree, zero = hidden[1:5], other = hidden[6:13])
}

test_that("a clade of zeros is filled with zeros whatever the size of the counts", {
  for (size in c(10, 40, 100, 1000)) {
    z <- zero_clade_data(size)
    r <- impute(z$d, z$tree, trait_types = c(count = "zi_count"),
                gnn = FALSE, seed = 1L, verbose = FALSE)
    expect_identical(r$completed$count[z$zero], rep(0L, 5))
    expect_true(all(r$completed$count[z$other] > size / 2))
  }
})

test_that("the expected count keeps the part that the filled zero drops", {
  z <- zero_clade_data(1000)
  p <- impute(z$d, z$tree, trait_types = c(count = "zi_count"),
              gnn = FALSE, seed = 1L, verbose = FALSE)$prediction
  expect_true(all(p$expected_counts$count[z$zero] > 0.5))
  expect_identical(names(p$expected_counts$count), rownames(z$d))
  expect_null(p$expected_counts$other)
})

test_that("the zero rule uses the averaged probability of several draws", {
  z <- zero_clade_data(1000)
  r <- impute(z$d, z$tree, trait_types = c(count = "zi_count"), gnn = FALSE,
              n_imputations = 5L, seed = 1L, verbose = FALSE)
  p <- r$prediction
  expect_true(all(p$imputed$count[p$probabilities$count < 0.5] == 0L))
  expect_true(all(p$imputed$count[p$probabilities$count >= 0.5] > 0L))
  expect_identical(r$completed$count[z$zero], rep(0L, 5))
  for (one in p$imputed_datasets) {
    expect_identical(one$count[z$zero], rep(0L, 5))
  }
})
