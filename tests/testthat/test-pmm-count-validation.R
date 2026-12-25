test_that("PMM donor counts must be scalar whole numbers in predict()", {
  set.seed(41L)
  tree <- ape::rtree(24L)
  x <- data.frame(y = exp(rnorm(24L)), row.names = tree$tip.label)
  x$y[1:4] <- NA_real_
  fit <- suppressWarnings(impute(x, tree, gnn = FALSE, seed = 3L,
                                  verbose = FALSE))$fit
  for (bad in list(1.9, "2", TRUE, c(1, 2), NA_real_, Inf, 0L)) {
    expect_error(predict(fit, match_observed = "pmm", pmm_K = bad),
                 "pmm_K.*positive integer")
  }
  expect_identical(
    predict(fit, match_observed = "pmm", pmm_K = 1)$imputed,
    predict(fit, match_observed = "pmm", pmm_K = 1L)$imputed
  )
})
