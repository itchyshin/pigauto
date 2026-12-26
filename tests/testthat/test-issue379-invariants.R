# Issue 379: three deliberate faults went unnoticed by the tests. These checks
# rebuild the numbers from their definition. The third fault (ordinal
# cut-points) is covered in test-issue379-ordinal.R.

invariant_fit <- function() {
  set.seed(3791)
  n <- 80
  tree <- ape::rcoal(n)
  tree$tip.label <- paste0("s", seq_len(n))
  z <- as.numeric(ape::rTraitCont(tree, sigma = 1))
  z <- (z - mean(z)) / stats::sd(z)
  d <- data.frame(x = z + stats::rnorm(n, sd = 0.3),
                  counts = ifelse(z + stats::rnorm(n) > 0,
                                  stats::rpois(n, exp(1.5 + 0.4 * z)) + 1L, 0L),
                  row.names = tree$tip.label)
  d$x[1:12] <- NA
  d$counts[9:24] <- NA
  suppressWarnings(suppressMessages(
    impute(d, tree, trait_types = c(counts = "zi_count"), log_transform = FALSE,
           gnn = FALSE, seed = 1L, verbose = FALSE, interval_method = "conformal")))
}

test_that("a conformal interval reaches one stored score to each side", {
  r <- invariant_fit()
  tm <- r$fit$trait_map$x
  p <- r$prediction
  half <- unname(r$fit$conformal_scores["x"]) * tm$sd
  rows <- paste0("s", 1:12)
  expect_gt(half, 0)
  expect_equal(unname(p$conformal_upper[rows, "x"] - p$imputed[rows, "x"]),
               rep(half, 12), tolerance = 1e-5)
  expect_equal(unname(p$imputed[rows, "x"] - p$conformal_lower[rows, "x"]),
               rep(half, 12), tolerance = 1e-5)
})

test_that("a zero-inflated fill is 0, or the non-zero probability times the size", {
  r <- invariant_fit()
  tm <- r$fit$trait_map$counts
  p <- r$prediction
  rows <- paste0("s", 9:24)
  prob <- unname(p$probabilities$counts[rows])
  size <- expm1(p$imputed_latent[rows, tm$latent_cols[2L]] * tm$sd + tm$mean)
  expect_true(any(prob < 0.5) && any(prob >= 0.5 & prob < 0.9))
  expect_equal(unname(p$expected_counts$counts[rows]), unname(prob * size))
  expect_equal(unname(p$imputed[rows, "counts"]),
               unname(ifelse(prob < 0.5, 0, round(prob * size))))
  # the check only means something if leaving the probability out matters
  expect_true(any(round(prob * size) != round(size)))
})

test_that("the conformal score is the 95% rank of the held-out errors", {
  set.seed(3792)
  errors <- stats::rnorm(60)
  tm <- list(list(name = "x", type = "continuous", latent_cols = 1L))
  one <- matrix(1, 60, 1)
  score <- compute_conformal_scores(
    trait_map = tm, calibrated_gates = c(x = 0), mu_cal = 0 * one,
    delta_cal = 0 * one, X_truth_r = matrix(errors, ncol = 1L),
    val_mask_mat = one == 1, method = "split")
  # at least ceiling(0.95 * 61) = 58 of the 60 errors lie within the score
  expect_gte(sum(abs(errors) <= score + 1e-12), 58)
  expect_lte(unname(score), sort(abs(errors))[59])
})
