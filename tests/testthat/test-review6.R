# Faults found by the sixth outside review.

rev6 <- function(n = 12L, seed = 31) { set.seed(seed); ape::rtree(n, tip.label = sprintf("s%02d", seq_len(n))) }
joint6 <- function(on, env = parent.frame()) withr::local_options(pigauto.mar_shift = on, .local_envir = env)
quiet6 <- function(x) suppressMessages(suppressWarnings(x))

test_that("a trait without training values is not scored", {
  tr <- rev6(24, 4)
  for (on in c(FALSE, TRUE)) {
    joint6(on)
    d <- data.frame(a = rnorm(24), b = c(5, rep(NA_real_, 23)), row.names = tr$tip.label)
    pd <- preprocess_traits(d, tr, log_transform = FALSE)
    w <- testthat::capture_warnings(cv <- cross_validate(pd, tr, k = 3, seeds = 3, verbose = FALSE, gnn = FALSE))
    expect_true(any(grepl("Not scored.*: b", w)))
    expect_false("b" %in% cv$results$trait)
    expect_true("a" %in% cv$results$trait)
    s <- list(val_idx = 1:4, test_idx = c(5:8, 25L), n = 24L, p = 2L)
    f <- quiet6(fit_pigauto(pd, tr, splits = s, verbose = FALSE, seed = 3, gnn = FALSE))
    e <- quiet6(evaluate(f))
    expect_false("b" %in% e$trait)
  }
})

test_that("one measured value: the draws repeat the fill, in every unit", {
  tr <- rev6()
  for (on in c(FALSE, TRUE)) for (k in c(1, 100)) {
    joint6(on)
    d <- data.frame(x = c(NA, 3 * k, rep(NA, 10)), y = c(4, NA, 6:15), row.names = tr$tip.label)
    a <- quiet6(impute(d, tr, n_imputations = 4, seed = 42, log_transform = FALSE, verbose = FALSE, gnn = FALSE))
    expect_true(is.na(a$prediction$se[1, 1]))
    expect_equal(vapply(a$prediction$imputed_datasets, function(l) l$x[1], 0) / k, rep(3, 4), tolerance = 1e-6)
  }
})

test_that("a gap in a row is filled as the full model of all rows says", {
  joint6(TRUE)
  set.seed(25); n <- 23
  tr <- ape::rtree(n); sp <- rep(1:n, each = 3); e <- rnorm(3 * n)
  d <- data.frame(s = tr$tip.label[sp], a = sin(sp) + e, b = cos(sp) + e + 0.25 * rnorm(3 * n),
                  c = cos(sp) + rnorm(3 * n))
  d$a[sp > 13] <- NA; d$b[sp < 11] <- NA; d$a[31] <- d$c[31] <- NA
  pd <- quiet6(preprocess_traits(d, tr, species_col = "s", log_transform = FALSE))
  v <- pd$X_scaled; sp <- pd$obs_to_species
  r <- lapply(1:3, function(j) .latent_rows(v[, j], sp, n))
  rows <- .latent_row_messages(v, sp, n, vapply(r, `[[`, 0, "within"), vapply(r, `[[`, 0, "df"))
  expect_true(all(is.finite(rows$df[upper.tri(rows$df)])))
  lat <- quiet6(.fit_baseline_latent(pd, tr)); M <- lat$fit
  i <- which(is.na(v[, 1]) & is.na(v[, 3])); k <- sp[i]
  # the covariance of all 69 x 3 cells, and the conditional mean from it
  A <- model.matrix(~ factor(sp) - 1)
  G <- M$Sigma_phy %x% cov2cor(ape::vcv(tr)) + M$Sigma_res %x% diag(n)
  S <- (diag(3) %x% A) %*% G %*% t(diag(3) %x% A) + rows$W %x% diag(length(sp))
  X <- diag(3) %x% matrix(1, length(sp)); o <- which(!is.na(v)); U <- X[o, ]
  Q <- solve(S[o, o]); beta <- solve(crossprod(U, Q %*% U), crossprod(U, Q %*% v[o]))
  p <- drop(X[i, ] %*% beta + S[i, o] %*% Q %*% (v[o] - U %*% beta))
  expect_equal(unname(M$mu[k, 1] + lat$row_shift[i, 1]), p, tolerance = 1e-4)
})

test_that("traits without any link in the rows have no correlation there", {
  set.seed(1); sp <- rep(1:30, each = 4)
  V <- matrix(rnorm(120 * 4), 120); V[, 2] <- V[, 1] + V[, 2] / 3; V[, 4] <- V[, 3] + V[, 4] / 3
  V[sp <= 15, 3:4] <- NA; V[sp > 15, 1:2] <- NA
  r <- .latent_row_messages(V, sp, 30L, rep(1, 4), NULL)
  expect_true(all(r$W[1:2, 3:4] == 0)); expect_true(all(is.infinite(r$df[1:2, 3:4])))
  expect_gt(r$W[1, 2], 0.5); expect_gt(r$W[3, 4], 0.5)
  # a chain: 1-2 and 2-3 share rows, 1-3 do not
  U <- V[, 1:3]; U[] <- rnorm(360); U[sp <= 12, 3] <- NA; U[sp > 18, 1] <- NA; U[sp > 12 & sp <= 18, 2] <- NA
  U[sp > 12 & sp <= 18, 1] <- NA
  expect_equal(.latent_row_messages(U, sp, 30L, rep(1, 3), NULL)$df[1, 3], 36)
})

test_that("the size of a zero-inflated count is that of a count above zero", {
  joint6(TRUE)
  set.seed(42); n <- 30; tr <- ape::rtree(n)
  d <- data.frame(y = c(NA_integer_, rep(c(0L, 2L, 7L, 0L, 9L), length.out = n - 1)), row.names = tr$tip.label)
  u <- quiet6(impute(d, tr, trait_types = c(y = "zi_count"), missing_frac = 0, verbose = FALSE, gnn = FALSE))
  lat <- quiet6(.fit_baseline_latent(u$data, tr)); f <- lat$fit; en <- f$engine
  # the covariance of gate and size of the gap, from the full matrix
  S <- f$Sigma_phy %x% cov2cor(ape::vcv(tr)) + f$Sigma_res %x% diag(n)
  U <- diag(2) %x% matrix(1, n); o <- which(!is.na(en$Y[order(en$ord), ])); h <- c(1, n + 1)
  nz <- sweep(en$noise[order(en$ord), ], 2, en$scale^2, `*`)[o]
  W <- solve(S[o, o] + diag(nz)); Q <- solve(crossprod(U[o, ], W %*% U[o, ]))
  D <- U[h, ] - S[h, o] %*% W %*% U[o, ]
  V <- S[h, h] - S[h, o] %*% W %*% S[o, h] + D %*% Q %*% t(D)
  g <- f$mu[1, 1] / sqrt(f$var[1, 1])
  shift <- V[1, 2] / sqrt(f$var[1, 1]) * dnorm(g) / pnorm(g)
  expect_gt(abs(shift), 1e-3)
  expect_equal(unname(lat$mu[1, 2] - f$mu[1, 2]), shift, tolerance = 1e-3)
  # against random numbers: mean and SD of the size where the gate is above 0
  set.seed(1); z <- matrix(rnorm(4e5), ncol = 2) %*% chol(matrix(c(1, .8, .8, 1), 2))
  a <- -0.7; keep <- z[, 1] + a > 0; m <- dnorm(a) / pnorm(a)
  expect_equal(mean(z[keep, 2]), .8 * m, tolerance = 0.01)
  expect_equal(var(z[keep, 2]), 1 - .64 * m * (m + a), tolerance = 0.01)
})

test_that("a constant covariate changes nothing", {
  joint6(TRUE); tr <- rev6()
  d <- data.frame(x = c(NA, 2:12) * 1, row.names = tr$tip.label)
  one <- function(cv) { a <- quiet6(impute(d, tr, covariates = cv, log_transform = FALSE, seed = 42, verbose = FALSE, gnn = FALSE))
    c(a$completed$x[1], a$prediction$se[1, 1]) }
  ref <- one(data.frame(t = 1:12, row.names = tr$tip.label))
  expect_equal(one(data.frame(t = 1:12, constant = 1, row.names = tr$tip.label)), ref)
  expect_equal(one(data.frame(a0 = 3, b0 = 5, t = 1:12, row.names = tr$tip.label)), ref)
})

test_that("chains that take turns between a narrow and a wide spread are worth fewer draws", {
  set.seed(23)
  X <- replicate(4, matrix(rnorm(120) * rep(c(.05, 2), each = 30, times = 2), ncol = 1), simplify = FALSE)
  expect_lt(.chain_agreement(X)$ess, 60)
  expect_false(.chains_ok(.chain_agreement(X), 60))
})

test_that("scores hold for values of any size", {
  p <- matrix(c(-1e308, 0, 0, 0), 4, dimnames = list(letters[1:4], "x")); s <- list(test_idx = 1:4, val_idx = integer())
  expect_equal(evaluate_imputation(p, -p, s)$rmse, 1e308)
  expect_equal(unname(.pigauto_split_rmse(p, -p, list(), 1:4)), 1e308)
  expect_equal(mae_vec(c(1e308, 0), c(-1e308, 0)), 1e308)
  for (k in c(1, 1e-180, 1e180, 1e-300, 1e300)) {
    z <- matrix(k * (1:4), 4, 1)
    expect_equal(evaluate_imputation(z, z, s)$pearson_r, 1)
  }
})

test_that("tables with partly the same names are refused, unrelated names are not", {
  p <- matrix(0, 3, 1, dimnames = list(c("a", "b", "c"), "x")); s <- list(test_idx = 1:3, val_idx = integer())
  se <- p; se[] <- c(.1, 2, .1); rownames(se) <- c("b", "a", "d")
  expect_error(evaluate_imputation(p, p + c(1, 0, 0), s, pred_se = se), "other rows")
  tw <- p; rownames(tw) <- c("a", "b", "d")
  expect_error(evaluate_imputation(p, tw, s), "other rows")
  rownames(tw) <- 1:3
  expect_equal(evaluate_imputation(p, tw, s)$rmse, 0)
})

test_that("units do not matter for diagnostic draws of small values", {
  tr <- rev6()
  for (on in c(FALSE, TRUE)) {
    joint6(on)
    x <- lapply(c(1, 1e-30), function(k) {
      d <- data.frame(x = k * c(NA, 2:12), row.names = tr$tip.label)
      m <- quiet6(multi_impute(d, tr, m = 3, draws_method = "conformal", log_transform = TRUE, seed = 42,
                               verbose = FALSE, gnn = FALSE))
      vapply(m$datasets, function(a) a$x[1] / k, 0)
    })
    expect_equal(x[[1]], x[[2]], tolerance = 1e-6)
  }
})

test_that("a trait in small units without scaling keeps its SE", {
  tr <- rev6()
  for (on in c(FALSE, TRUE)) {
    joint6(on)
    a <- predict(quiet6(fit_pigauto(preprocess_traits(data.frame(x = c(NA, 2:12) * 1e-12, row.names = tr$tip.label), tr,
                                                      log_transform = FALSE, scale = FALSE),
                                    tr, gnn = FALSE, seed = 42, verbose = FALSE)))
    expect_true(is.finite(a$se[1, 1])); expect_null(a$se_note)
  }
})

test_that("a constant trait does not stop the draws of a composition", {
  tr <- rev6(); x <- c(NA, 2:12)
  d <- data.frame(x = c(NA, rep(3, 11)), p = x / 14, q = 1 - x / 14, row.names = tr$tip.label)
  for (on in c(FALSE, TRUE)) {
    joint6(on)
    m <- quiet6(multi_impute(d, tr, m = 2, seed = 42, draws_method = "conformal", verbose = FALSE, gnn = FALSE,
                             multi_proportion_groups = list(diet = c("p", "q"))))
    expect_equal(m$datasets[[1]]$p[1] + m$datasets[[1]]$q[1], 1)
    expect_equal(m$datasets[[1]]$x[1], 3)
  }
})
