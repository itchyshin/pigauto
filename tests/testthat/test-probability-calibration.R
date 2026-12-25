# Opt-in recalibration of binary and categorical probabilities.

pc_data <- function(seed, K = 2L, n = 150L) {
  set.seed(seed)
  tree <- ape::rcoal(n, tip.label = paste0("s", seq_len(n)))
  grp <- stats::cutree(stats::as.hclust(tree), k = K)[tree$tip.label]
  df <- data.frame(
    y = factor(letters[grp]),
    x = drop(crossprod(chol(stats::cov2cor(ape::vcv(tree))), stats::rnorm(n))),
    row.names = tree$tip.label)
  miss <- sample(n, 30L)
  truth <- as.character(df$y[miss])
  df$y[miss] <- NA
  list(tree = tree, df = df, miss = tree$tip.label[miss], truth = truth)
}

pc_fit <- function(d, ...) {
  suppressMessages(suppressWarnings(
    impute(d$df, d$tree, gnn = FALSE, seed = 1L, verbose = FALSE, ...)))
}

pc_prob <- function(res, d) {
  p <- res$prediction$probabilities$y
  ids <- match(d$miss, rownames(res$prediction$imputed))
  if (is.matrix(p)) p[ids, , drop = FALSE] else p[ids]
}

test_that("recalibration is off unless asked for", {
  d <- pc_data(1)
  off <- pc_fit(d)
  expect_null(off$fit$probability_calibration)
  expect_identical(pc_prob(pc_fit(d, calibrate_probabilities = FALSE), d),
                   pc_prob(off, d))
})

test_that("binary probabilities leave the cap without changing classes", {
  withr::local_options(pigauto.joint_model = "shared")   # about the older model
  # The slope matters where the earlier decoding rule applies.
  withr::local_options(pigauto.binary_decode = "probit")
  d <- pc_data(1)
  off <- pc_fit(d)
  on <- pc_fit(d, calibrate_probabilities = TRUE)
  p_off <- pc_prob(off, d)
  p_on <- pc_prob(on, d)
  expect_lt(max(p_off), 0.85)
  expect_gt(max(p_on), 0.9)
  expect_lte(max(p_on), 0.99)
  expect_gte(min(p_on), 0.01)
  expect_identical(p_on >= 0.5, p_off >= 0.5)
  expect_identical(on$completed, off$completed)
  y <- as.integer(d$truth == "b")
  expect_lt(mean((p_on - y)^2), mean((p_off - y)^2))
  expect_gt(on$fit$probability_calibration$y, 1)
})

test_that("categorical probabilities are sharpened and still sum to one", {
  withr::local_options(pigauto.joint_model = "shared")   # about the older model
  # The slope matters where the earlier decoding rule applies.
  withr::local_options(pigauto.binary_decode = "probit")
  d <- pc_data(2, K = 5L)
  off <- pc_fit(d)
  on <- pc_fit(d, calibrate_probabilities = TRUE)
  p_off <- pc_prob(off, d)
  p_on <- pc_prob(on, d)
  expect_lt(max(p_off), 0.55)
  expect_gt(max(p_on), 0.7)
  expect_equal(unname(rowSums(p_on)), rep(1, 30L), tolerance = 1e-8)
  expect_identical(max.col(p_on, ties.method = "first"),
                   max.col(p_off, ties.method = "first"))
})

test_that("few validation cells leave a trait unchanged", {
  slope <- .pigauto_fit_slope(matrix(c(0.2, 0.8, 0.8, 0.2), 2), c(2L, 1L))
  expect_identical(slope, 1)
  latent <- matrix(c(-8, 8), ncol = 1L)
  trait_map <- list(y = list(name = "y", type = "binary", latent_cols = 1L))
  expect_identical(.pigauto_scale_latent(latent, trait_map, slopes = list(y = slope)),
                   latent)
})

test_that("a table without discrete traits is unaffected", {
  d <- pc_data(1)
  d$df$y <- stats::rnorm(150)
  d$df[d$miss, "y"] <- NA
  res <- pc_fit(d, calibrate_probabilities = TRUE)
  expect_length(res$fit$probability_calibration, 0L)
})

# Diagnostic only: conformal draws are not valid for downstream inference
# (they are the only draw method that accepts discrete traits). This checks
# that draws follow the recalibrated probabilities, not that they can be pooled.
test_that("multi_impute conformal draws (diagnostic only) follow recalibrated probabilities", {
  withr::local_options(pigauto.joint_model = "shared")   # about the older model
  # The slope matters where the earlier decoding rule applies.
  withr::local_options(pigauto.binary_decode = "probit")
  d <- pc_data(1, K = 5L)
  draw_acc <- function(cal) {
    mi <- suppressMessages(suppressWarnings(multi_impute(
      d$df, d$tree, m = 10L, gnn = FALSE, seed = 1L, verbose = FALSE,
      draws_method = "conformal", calibrate_probabilities = cal)))
    ids <- match(d$miss, rownames(mi$datasets[[1]]))
    kept <- vapply(mi$datasets, function(x)
      identical(as.character(x$y[-ids]), as.character(d$df$y[-ids])),
      logical(1))
    expect_true(all(kept))
    mean(vapply(mi$datasets, function(x) mean(as.character(x$y[ids]) == d$truth),
                numeric(1)))
  }
  expect_gt(draw_acc(TRUE), draw_acc(FALSE) + 0.2)
})

test_that("rescaling can change a class after pooling stochastic probabilities", {
  ids <- c("s1", "s2")
  trait_map <- list(y = list(name = "y", type = "binary", latent_cols = 1L,
                             levels = c("no", "yes")))
  latent <- lapply(c(0.60, 0.60, 0.15), function(probability) {
    matrix(rep(qlogis(probability), 2L), ncol = 1L, dimnames = list(ids, "y"))
  })
  calibrated <- lapply(latent, .pigauto_scale_latent, trait_map = trait_map,
                       slopes = list(y = 10))
  before <- lapply(latent, decode_from_latent, trait_map = trait_map,
                   species_names = ids)
  after <- lapply(calibrated, decode_from_latent, trait_map = trait_map,
                  species_names = ids)

  expect_identical(lapply(before, function(draw) draw$imputed$y),
                   lapply(after, function(draw) draw$imputed$y))
  expect_identical(as.character(pool_imputations(before, latent, trait_map)$imputed$y),
                   rep("no", 2L))
  expect_identical(as.character(pool_imputations(after, calibrated, trait_map)$imputed$y),
                   rep("yes", 2L))
})
