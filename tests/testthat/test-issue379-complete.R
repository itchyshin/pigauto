# Issue 379, second round: shares of repeated rows (point 3) and the choice
# between the exact and the per-column method (point 5).

test_that("species shares follow how alike rows of one species are", {
  sp <- rep(1:40, each = 4)
  # Rows of a species always agree: one row is nearly enough.
  same <- rep(rep(0:1, times = c(30, 10)), each = 4)
  y <- c(same, 1); s <- c(sp, 41L)
  p <- .pigauto_species_share(y, s, 41L)
  expect_gt(p[41], 0.9)
  expect_lt(max(p[1:30]), 0.05)
  # Rows of a species are unrelated: one row says little.
  set.seed(1)
  mixed <- stats::rbinom(160, 1, 0.25)
  p <- .pigauto_species_share(c(mixed, 1), s, 41L)
  expect_lt(p[41], 0.5)
  expect_gt(p[41], mean(mixed))
})

test_that("species shares handle missing species, one class and swapped classes", {
  expect_identical(.pigauto_species_share(c(NA, 1, 0), c(1L, 2L, 2L), 3L)[c(1, 3)],
                   c(NA_real_, NA_real_))
  expect_equal(.pigauto_species_share(c(0, 0, NA), c(1L, 2L, 3L), 3L), c(0, 0, NA))
  set.seed(2)
  y <- stats::rbinom(60, 1, 0.3)
  s <- sample(1:20, 60, TRUE)
  expect_equal(.pigauto_species_share(1 - y, s, 20L),
               1 - .pigauto_species_share(y, s, 20L))
})

i379_rows <- function(within, seed = 11) {
  set.seed(seed)
  tree <- ape::rcoal(80)
  b <- drop(crossprod(chol(stats::cov2cor(ape::vcv(tree))), stats::rnorm(80)))
  i <- rep(1:80, sample(1:5, 80, TRUE))
  l <- (b[i] + within * stats::rnorm(length(i))) / sqrt(1 + within^2)
  y <- as.integer(l > stats::qnorm(0.8))
  hidden <- sample(length(i), round(0.3 * length(i)))
  d <- data.frame(species = tree$tip.label[i], y = factor(y, 0:1),
                  x = b[i] + stats::rnorm(length(i)))
  d$y[hidden] <- NA
  p <- function() {
    r <- suppressWarnings(suppressMessages(impute(
      d, tree, species_col = "species", gnn = FALSE, seed = 1L, verbose = FALSE)))
    out <- numeric(nrow(d))
    out[r$data$input_row_order] <- r$prediction$probabilities$y
    out[hidden]
  }
  list(p = p, y = y[hidden])
}

test_that("repeated rows: probabilities are free of the old limits and not too sure", {
  steady <- i379_rows(within = 0)
  p <- steady$p()
  expect_lt(min(p), 0.1)
  expect_gt(max(p), 0.9)
  noisy <- i379_rows(within = 3)
  q <- noisy$p()
  expect_lt(max(q), 0.9)
  expect_lt(abs(mean(q) - mean(noisy$y)), 0.1)
  withr::local_options(pigauto.repeat_share = "majority")
  old <- steady$p()
  expect_gt(mean((old - steady$y)^2), mean((p - steady$y)^2))
  expect_gt(min(old), 0.18)
})

test_that("the per-column method needs a clear win over the exact method", {
  n <- 40L
  X <- matrix(0, n, 1, dimnames = list(paste0("s", 1:n), "y"))
  data <- list(X_scaled = X, trait_map = list(y = list(
    name = "y", type = "continuous", latent_cols = 1L)))
  splits <- list(val_idx = 1:20)
  route <- function(err_exact, err_pc) {
    fit <- function(e) list(mu = matrix(c(e, rep(0, n - 20)), n, 1),
                            predict_method_by_trait = c(y = "exact"))
    unname(.pigauto_choose_predict_route(data, splits, fit(err_exact), fit(err_pc)))
  }
  set.seed(3)
  a <- stats::rnorm(20)
  barely <- a; barely[1] <- 0.9 * a[1]
  expect_identical(route(a, barely), "exact")
  expect_identical(route(a, 0.3 * a), "per_column")
  expect_identical(route(0.3 * a, a), "exact")
  withr::local_options(pigauto.route_margin_se = 0)
  expect_identical(route(a, barely), "per_column")
})
