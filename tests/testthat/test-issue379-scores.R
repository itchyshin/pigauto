# Issue 379: held-out scores must not use training cells, cell-mode
# cross-validation needs training data, and interval coverage must count
# only usable intervals.

quiet_fit <- function(pd, tree, splits) {
  suppressWarnings(suppressMessages(
    fit_pigauto(pd, tree, splits = splits, gnn = FALSE, verbose = FALSE,
                seed = 1L)
  ))
}

mixed_fixture <- function() {
  set.seed(379)
  tree <- ape::rcoal(40)
  parts <- matrix(stats::runif(120), 40, 3)
  parts <- parts / rowSums(parts)
  d <- data.frame(
    x = as.numeric(ape::rTraitCont(tree)),
    z = factor(sample(rep(c("a", "b", "c"), length.out = 40))),
    p1 = parts[, 1], p2 = parts[, 2], p3 = parts[, 3],
    row.names = tree$tip.label
  )
  d$x[1:4] <- NA
  pd <- preprocess_traits(d, tree, log_transform = FALSE,
                          multi_proportion_groups = list(
                            comp = c("p1", "p2", "p3")))
  splits <- make_missing_splits(pd$X_scaled, seed = 1, trait_map = pd$trait_map)
  list(tree = tree, pd = pd, splits = splits, fit = quiet_fit(pd, tree, splits))
}

# First observed cell of a latent column that was used for training
training_cell <- function(fit, col) {
  n <- nrow(fit$X_scaled)
  idx <- which(!is.na(fit$X_scaled[, col])) + (col - 1L) * n
  setdiff(idx, c(fit$splits$val_idx, fit$splits$test_idx))[1L]
}

test_that("evaluate() refuses test cells that were used for training", {
  f <- mixed_fixture()
  map <- f$fit$trait_map
  expect_s3_class(evaluate(f$fit), "data.frame")
  expect_s3_class(evaluate(f$fit, splits = f$splits), "data.frame")

  for (tm in map) {
    bad <- f$splits
    bad$test_idx <- c(bad$test_idx, training_cell(f$fit, tm$latent_cols[1L]))
    expect_error(evaluate(f$fit, splits = bad), "used to train",
                 info = tm$name)
    expect_error(evaluate(f$fit, data = f$pd, splits = bad), "used to train",
                 info = tm$name)
  }

  new_split <- make_missing_splits(f$pd$X_scaled, missing_frac = 0.3, seed = 99,
                                   trait_map = f$pd$trait_map)
  expect_error(evaluate(f$fit, splits = new_split), "used to train")
})

test_that("evaluate() still accepts subsets of the held-out cells", {
  f <- mixed_fixture()
  subset_split <- f$splits
  subset_split$test_idx <- f$splits$test_idx[seq(1L, length(f$splits$test_idx), 2L)]
  expect_s3_class(evaluate(f$fit, splits = subset_split), "data.frame")

  # Validation cells were held out from training, as the help requires
  val_split <- f$splits
  val_split$test_idx <- f$splits$val_idx
  expect_s3_class(evaluate(f$fit, splits = val_split), "data.frame")
})

test_that("evaluate() checks training cells with repeated species rows", {
  set.seed(380)
  tree <- ape::rcoal(20)
  d <- data.frame(species = rep(tree$tip.label, each = 3),
                  x = rep(as.numeric(ape::rTraitCont(tree)), each = 3) +
                    stats::rnorm(60, sd = 0.2))
  pd <- preprocess_traits(d, tree, species_col = "species",
                          log_transform = FALSE)
  splits <- make_missing_splits(pd$X_scaled, seed = 1, trait_map = pd$trait_map)
  fit <- quiet_fit(pd, tree, splits)
  expect_s3_class(evaluate(fit), "data.frame")

  bad <- splits
  bad$test_idx <- c(bad$test_idx, training_cell(fit, 1L))
  expect_error(evaluate(fit, splits = bad), "used to train")
})

test_that("evaluate() on a fit without splits scores only cells it never saw", {
  set.seed(381)
  tree <- ape::rcoal(30)
  full <- data.frame(x = as.numeric(ape::rTraitCont(tree)),
                     row.names = tree$tip.label)
  d <- full
  d$x[1:6] <- NA
  pd <- preprocess_traits(d, tree, log_transform = FALSE)
  fit <- quiet_fit(pd, tree, NULL)
  expect_error(evaluate(fit, splits = list(test_idx = 7:12)), "used to train")

  # Truth supplied later for cells that were missing at fitting
  truth <- pd
  truth$X_scaled[1:6, 1L] <- (full$x[1:6] - pd$trait_map[[1L]]$mean) /
    pd$trait_map[[1L]]$sd
  scores <- evaluate(fit, data = truth, splits = list(test_idx = 1:6))
  expect_equal(unique(scores$n_test), 6L)
})

test_that("cross_validate() needs at least three folds", {
  set.seed(382)
  tree <- ape::rcoal(20)
  d <- data.frame(x = as.numeric(ape::rTraitCont(tree)),
                  row.names = tree$tip.label)
  pd <- preprocess_traits(d, tree, log_transform = FALSE)
  for (mode in c("cell", "species", "clade")) {
    expect_error(cross_validate(pd, tree, k = 2L, holdout = mode, gnn = FALSE,
                                seeds = 1L, verbose = FALSE),
                 "k >= 3", info = mode)
  }
  cv <- suppressWarnings(cross_validate(pd, tree, k = 3L, gnn = FALSE,
                                        seeds = 1L, verbose = FALSE))
  expect_s3_class(cv, "pigauto_cv")
})

test_that("fold coverage is not lost to rounding of integer truth", {
  class <- c(0, 1, 2, 2, 1, 0, 0, 1, 2, 1)
  count <- c(0, 1, 5, 9, 3, 0, 2, 7, 4, 6)
  scaled <- function(v, m, s) (v - m) / s
  lc <- log1p(count)
  map <- list(
    list(name = "o", type = "ordinal", latent_cols = 1L,
         mean = mean(class), sd = stats::sd(class)),
    list(name = "n", type = "count", latent_cols = 2L,
         mean = mean(lc), sd = stats::sd(lc))
  )
  x <- cbind(o = scaled(class, mean(class), stats::sd(class)),
             n = scaled(lc, mean(lc), stats::sd(lc)))
  # Every value sits exactly on its bounds
  bounds <- cbind(o = class, n = count)
  out <- pigauto:::compute_conformal_coverage_fold(
    list(conformal_lower = bounds, conformal_upper = bounds),
    x, seq_along(x), map, 1L, 1L)
  expect_equal(out$coverage, c(1, 1))
})

test_that("fold coverage counts only cells with usable intervals", {
  map <- list(list(name = "a", type = "continuous", latent_cols = 1L,
                   mean = 0, sd = 1))
  x <- matrix(c(1, 1, 1, 1, 1, 1), dimnames = list(NULL, "a"))
  bounds <- function(v) matrix(v, dimnames = list(NULL, "a"))
  pred <- list(conformal_lower = bounds(c(0, 2, NA, 0, -Inf, 3)),
               conformal_upper = bounds(c(2, 3, 2, NA, Inf, 0)))
  out <- pigauto:::compute_conformal_coverage_fold(pred, x, 1:6, map, 1L, 1L)
  expect_equal(out$n, 2L)
  expect_equal(out$coverage, 0.5)

  # No usable interval: nothing to report for the trait
  expect_null(pigauto:::compute_conformal_coverage_fold(pred, x, 3:6, map,
                                                        1L, 1L))
})

test_that("evaluate() refuses a class whose other columns were used for training", {
  f <- mixed_fixture()
  z <- f$pd$trait_map$z$latent_cols
  n <- nrow(f$pd$X_scaled)
  # hold out only the first column of the class in some rows
  part <- list(val_idx = f$splits$val_idx,
               test_idx = which(!is.na(f$pd$X_scaled[, z[1L]]))[1:8] + (z[1L] - 1L) * n)
  part$val_idx <- setdiff(part$val_idx, part$test_idx)
  expect_error(quiet_fit(f$pd, f$tree, part), "only some of the")
  # a fit stored by an older version can still hold such a split
  fit <- f$fit
  fit$splits <- part
  expect_error(evaluate(fit), "used to train")
})

test_that("evaluate() explains why an older fit cannot score other cells", {
  f <- mixed_fixture()
  old <- f$fit
  cell <- training_cell(old, 1L)
  old$X_scaled <- NULL
  expect_s3_class(evaluate(old, data = f$pd), "data.frame")
  expect_error(evaluate(old, data = f$pd, splits = list(test_idx = cell)),
               "older version")
})

test_that("interval coverage keeps counts recorded with decimals", {
  tm <- list(name = "n", type = "count", latent_cols = 1L, mean = 0, sd = 1)
  truth <- c(2.4, 3)
  X <- matrix(log1p(truth), ncol = 1L)
  bounds <- function(v) matrix(v, ncol = 1L, dimnames = list(NULL, "n"))
  pred <- list(conformal_lower = bounds(c(2.3, 3)),
               conformal_upper = bounds(c(2.5, 5)))
  out <- compute_conformal_coverage_fold(pred, X, 1:2, list(tm), 1L, 1L)
  expect_equal(out$coverage, 1)
  expect_equal(out$n, 2L)
})
