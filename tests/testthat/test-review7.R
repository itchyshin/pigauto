# Faults found by the seventh outside review.

rev7 <- function(n = 12L, seed = 42) { set.seed(seed); ape::rtree(n) }
joint7 <- function(on, env = parent.frame()) withr::local_options(pigauto.mar_shift = on, .local_envir = env)
quiet7 <- function(x) suppressMessages(suppressWarnings(x))
fill7 <- function(d, tr, ...) quiet7(impute(d, tr, verbose = FALSE, seed = 7, log_transform = FALSE,
                                            missing_frac = 0, gnn = FALSE, ...))

test_that("a trait without training values is not scored anywhere", {
  tr <- rev7(24)
  d <- data.frame(x = c(1, 3, 2, rep(NA_real_, 21)), y = rnorm(24), row.names = tr$tip.label)
  pd <- quiet7(preprocess_traits(d, tr, log_transform = FALSE))
  for (on in c(FALSE, TRUE)) {
    joint7(on)
    f <- quiet7(fit_pigauto(pd, tr, splits = list(val_idx = 1L, test_idx = c(2L, 3L, 25L), n = 24L, p = 2L),
                            gnn = FALSE, verbose = FALSE, seed = 1))
    for (cell in 2:3) {
      expect_warning(e <- evaluate(f, splits = list(test_idx = cell, val_idx = integer())), "Not scored.*x")
      expect_identical(nrow(e), 0L)
      expect_named(e, c("method", "trait", "type", "metric", "value", "n_test"))
    }
    g <- quiet7(fit_pigauto(pd, tr, splits = list(val_idx = 1:2, test_idx = 3L, n = 24L, p = 2L),
                            gnn = FALSE, verbose = FALSE, seed = 1))
    expect_true(is.na(g$test_rmse)); expect_true(is.na(g$val_rmse))
    expect_true(is.na(g$conformal_scores[["x"]]))
    expect_warning(r <- evaluate_imputation(predict(g, evaluation = TRUE), pd$X_scaled, g$splits), "Not scored.*x")
    expect_false("x" %in% r$trait)
  }
})

test_that("the size of a count in a row with other traits is that of all of them given a gate above 0", {
  joint7(TRUE)
  set.seed(1); n <- 24; tr <- ape::rtree(n); sp <- rep(1:n, each = 4)
  u <- rep(seq(-2, 2, length.out = n), each = 4); x <- u + rnorm(4 * n)
  for (fixed in c(FALSE, TRUE)) {
    gate <- if (fixed) u else u + rnorm(4 * n)
    z <- as.integer(ifelse(gate > 0, round(exp(3 + .7 * x)), 0))
    z[seq(1, 4 * n, 4)] <- NA
    pd <- quiet7(preprocess_traits(data.frame(s = tr$tip.label[sp], x = x, z = z), tr, species_col = "s",
                                   trait_types = c(z = "zi_count"), log_transform = FALSE))
    lat <- quiet7(.fit_baseline_latent(pd, tr)); f <- lat$fit
    g <- match("binary", lat$kind); K <- length(lat$kind)
    sz <- match(pd$trait_map$z$latent_cols[2L], lat$latent_cols); ox <- match(pd$trait_map$x$latent_cols, lat$latent_cols)
    V <- quiet7(.latent_row_messages(cbind(pd$X_scaled[, "x"], pd$X_scaled[, pd$trait_map$z$latent_cols[2L]]),
                                     pd$obs_to_species, n, lat$within[c(ox, sz)]))
    skip_if(is.null(V))
    b <- V$W[2, 1] / V$W[1, 1]
    i <- which(is.na(pd$X_scaled[, pd$trait_map$z$latent_cols[1L]])); k <- pd$obs_to_species[i]
    got <- lat$mu[cbind(k, pd$trait_map$z$latent_cols[2L])] + lat$row_shift[i, pd$trait_map$z$latent_cols[2L]]
    plain <- f$mu[k, sz] + b * (pd$X_scaled[i, "x"] - f$mu[k, ox])
    at <- which.max(abs(got - plain))
    if (fixed) {
      expect_equal(lat$within[g], 0)
      expect_equal(unname(got), unname(plain), tolerance = 1e-3)
    } else {
      # random numbers for one gap: size, gate and x of its species, then the row
      q <- c(sz, g, ox); C <- matrix(f$species_cov[k[at], ], K)[q, q]
      set.seed(2); R <- matrix(rnorm(9e5), ncol = 3) %*% chol(C + diag(1e-10, 3))
      R <- sweep(R, 2, f$mu[k[at], q], `+`)
      keep <- R[, 2] + rnorm(nrow(R), sd = sqrt(lat$within[g])) > 0
      T <- R[keep, 1] + b * (pd$X_scaled[i[at], "x"] - R[keep, 3])
      expect_gt(abs(got[at] - plain[at]), 0.01)
      expect_equal(unname(got[at]), mean(T), tolerance = 0.01)
    }
  }
})

test_that("a count that is likely present is at least 1, also in every draw", {
  tr <- rev7(); s <- tr$tip.label
  for (on in c(FALSE, TRUE)) {
    joint7(on)
    a <- data.frame(z = c(0, 2^(10:1) - 1, NA), row.names = s)
    r <- fill7(a, tr, trait_types = c(z = "zi_count"), covariates = data.frame(day = c(1:11, 15), row.names = s))
    expect_gt(r$prediction$probabilities$z[12], 0.5)
    expect_gte(r$completed$z[12], 1)
    expect_gte(r$prediction$expected_counts$z[12], r$prediction$probabilities$z[12])
    d <- data.frame(z = c(0, 1000, rep(1, 9), NA), row.names = s); tt <- c(z = "zi_count")
    p <- fill7(d, tr, trait_types = tt)$prediction$probabilities$z[12]
    m <- quiet7(multi_impute(d, tr, m = 12, draws_method = "conformal", trait_types = tt, missing_frac = 0,
                             log_transform = FALSE, verbose = FALSE, seed = 7, gnn = FALSE))
    gate <- vapply(1:12, function(i) { set.seed(7 + i); rbinom(1, 1, p) }, 0L)
    expect_identical(vapply(m$datasets, function(q) as.integer(q$z[12] > 0), 0L), gate)
  }
})

test_that("values far from zero can vary", {
  tr <- rev7(); s <- tr$tip.label
  d <- data.frame(x = c(1:11, NA) * 1, y = sin(1:12), row.names = s)
  for (on in c(FALSE, TRUE)) {
    joint7(on)
    far <- fill7(transform(d, x = x + 1e14), tr); near <- fill7(d, tr)
    expect_null(far$prediction$se_note)
    expect_equal(far$prediction$se[12, 1], near$prediction$se[12, 1], tolerance = 0.05)
    w <- lapply(c(0, 1e15), function(k) fill7(d["x"], tr, covariates = data.frame(day = 1:12 + k, row.names = s))$completed$x[12])
    expect_equal(w[[1]], w[[2]], tolerance = 0.05)
  }
  expect_true(.is_flat(rep(log(0.1), 9))); expect_true(.is_flat(c(0.3, 0.1 + 0.2)))
})

test_that("the plot of a count without conformal limits shows the spread of its size", {
  tr <- rev7(); d <- data.frame(z = c(0, 1000, rep(1, 9), NA), row.names = tr$tip.label)
  p <- fill7(d, tr, trait_types = c(z = "zi_count"), interval_method = "conformal")$prediction
  expect_null(p$conformal_lower)
  u <- plot_uncertainty(p, trait_name = "z")$data; tm <- p$trait_map$z
  # (one gap; a measured value has no interval)
  u <- u[!is.na(u$lower), ]; expect_equal(nrow(u), 1L); gap <- which(p$imputed_mask[, "z"])
  expect_true(all(u$lower >= 1)); expect_true(all(u$lower <= u$pred & u$pred <= u$upper))
  hi <- expm1((p$imputed_latent[gap, tm$latent_cols[2]] + 1.96 * p$se_latent[gap, tm$latent_cols[2]]) * tm$sd + tm$mean)
  expect_equal(max(u$upper), max(hi), tolerance = 1e-8)
})

test_that("a tie does not give the average weight through rounding", {
  for (n in 15:30) {
    mu <- c(qlogis(.125), rep(0, n - 1)); truth <- c(1, rep(0:1, length.out = n - 1))
    w <- average_weight("binary", c(1, 0), function(w) (plogis(w[1] * mu) - truth)^2)
    expect_identical(w, 0)
  }
})

test_that("negative standard errors are refused", {
  z <- matrix(c(1, 2), 2)
  expect_error(evaluate_imputation(z, z, list(test_idx = 1:2), pred_se = matrix(-1, 2)), "negative")
})

test_that("column types of completed tables are as the help says", {
  tr <- rev7()
  d <- data.frame(x = c(1:11, NA), n = c(NA, 1:11), o = factor(rep(c("a", "b", "c"), 4)), row.names = tr$tip.label)
  r <- fill7(d, tr, trait_types = c(x = "continuous", o = "ordinal"),
             ordinal_levels = list(o = c("a", "b", "c")))$completed
  expect_type(r$x, "double"); expect_type(r$n, "integer"); expect_s3_class(r$o, "ordered")
})
