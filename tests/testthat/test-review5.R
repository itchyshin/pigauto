# Faults found by the fifth outside review.

rev5 <- function(n = 24L) {
  set.seed(42)
  tr <- ape::rtree(n)
  list(tree = tr, d = data.frame(x = c(seq_len(n - 1), NA) * 1, y = c(NA, n:2) * 1,
                                 row.names = tr$tip.label))
}
fill5 <- function(d, tree, on, ...) {
  withr::local_options(pigauto.mar_shift = on, .local_envir = parent.frame())
  suppressMessages(suppressWarnings(impute(d, tree, seed = 2, verbose = FALSE, gnn = FALSE, ...)))
}

test_that("a trait without spread has no SE and no SE interval, however it is asked", {
  o <- rev5()
  kinds <- list(x = 7, count = 7L, ord = ordered("b", levels = c("a", "b", "c")))
  for (on in c(FALSE, TRUE)) for (v in kinds) {
    d <- o$d; d$x <- rep(v, 24); d$x[24] <- NA
    r <- fill5(d, o$tree, on, interval_method = "se")
    expect_true(is.na(r$prediction$se[24, "x"]))
    expect_match(r$prediction$se_note, "No SE for x")
    p <- predict(r$fit, return_se = FALSE)
    if (is.numeric(v) && is.double(v)) {
      expect_true(all(is.na(c(p$conformal_lower[24, "x"], p$conformal_upper[24, "x"]))))
    }
    expect_equal(unname(r$prediction$se[1, "x"]), 0)
  }
})

test_that("held-out values do not make the spread of the others known", {
  o <- rev5()
  for (last in c(10, 11)) {
    d <- o$d; d$x <- c(rep(10, 23), last)
    pd <- preprocess_traits(d, o$tree, log_transform = FALSE)
    s <- list(val_idx = 1:3, test_idx = 24L, n = 24L, p = 2L)
    f <- suppressWarnings(fit_pigauto(pd, o$tree, s, gnn = FALSE, verbose = FALSE, seed = 1))
    p <- predict(f, .mask_observed_idx = c(s$val_idx, s$test_idx))
    expect_true(is.na(p$se[24, "x"]))
  }
})

test_that("rows whose traits are exactly unrelated within species get an SE", {
  o <- rev5()
  u <- data.frame(sp = rep(o$tree$tip.label, each = 4),
                  a = rep(rep(c(-2, 2), 12), each = 4) + c(-1, -1, 1, 1),
                  b = rep(rep(c(-2, 2), each = 12), each = 4) + c(-1, 1, -1, 1))
  u$a[1:4] <- NA
  r <- fill5(u, o$tree, TRUE, species_col = "sp", log_transform = FALSE)
  expect_true(all(is.finite(r$prediction$se[1:4, "a"])))
  expect_true(all(r$prediction$se[1:4, "a"] > 0))
})

test_that("the expected curvature has the covariance of the model", {
  # a star: six species, two traits, errors that go together; exact value by hand
  en <- function(rho, seeds = 1L) {
    n <- 200L; k <- 2L
    Y <- matrix(0.1, n, k); S <- diag(sqrt(0.05), k); E <- diag(0.05, k)
    nf <- matrix(rep(c(1, rho, rho, 1), each = n), n)
    D <- matrix(0, 6, 1); D[4, 1] <- D[6, 1] <- 1       # both residual variances
    tree_reml2_info_cpp(Y, S, E, matrix(1, n, k), nf, matrix(1, n, 1), rep(n + 1L, n), seq_len(n),
                        rep(1, n), rep(1, n), D, FALSE, TRUE)$H[1, 1]
  }
  exact <- function(rho) 199 / 2 * (1 / (1.1 - rho)^2 + 1 / (1.1 + rho)^2)
  expect_equal(en(0.9), exact(0.9), tolerance = 0.25)
  expect_equal(en(0), exact(0), tolerance = 0.25)
})

test_that("chains with the same centre and another spread do not agree", {
  set.seed(1)
  l <- lapply(c(.1, .1, 2, 2), function(s) matrix(sample(rep(c(-1, 1), 30)) * s))
  expect_false(.chains_ok(.chain_agreement(l), 20))
})

test_that("very large and very small numbers keep their size", {
  o <- rev5()
  for (on in c(FALSE, TRUE)) {
    d <- o$d; d$x <- c(rep(c(0, 1, 2), 8)[-24] * 1e160, NA)
    p <- fill5(d, o$tree, on, trait_types = c(x = "zi_count"))$prediction
    expect_true(is.finite(p$se[24, "x"]) && p$se[24, "x"] > 1e155)
  }
  expect_equal(rmse_vec(rep(0, 3), rep(1e200, 3)), 1e200)
  expect_equal(rmse_vec(rep(0, 3), rep(1e-200, 3)), 1e-200)
  expect_equal(rmse_vec(c(1, 2, NA), c(1, 4, 1)), sqrt(2))
  expect_true(is.nan(rmse_vec(NA_real_, 1)))
  expect_equal(.hypot(c(3, 0, NA), c(4, 0, 1)), c(5, 0, NA))
  v <- rep(c(-2000000000L, 2000000000L), 12)
  cv <- preprocess_traits(o$d, o$tree, covariates = data.frame(e = v, row.names = o$tree$tip.label))
  expect_equal(range(cv$covariates), c(-1, 1) * sqrt(23 / 24), tolerance = 1e-6)
})

test_that("SEs in another order than the predictions are refused without names in truth", {
  p <- matrix(0, 3, 1, dimnames = list(letters[1:3], "x")); truth <- unname(p) + c(1, 0, 0)
  s <- list(test_idx = 1:3, val_idx = integer())
  u <- p; rownames(u) <- rev(rownames(p)); u[] <- c(.01, .01, 10)
  expect_error(evaluate_imputation(p, truth, s, pred_se = u), "another order")
  expect_equal(evaluate_imputation(p, truth, s, pred_se = u[3:1, , drop = FALSE])$coverage_95, 1)
})

test_that("F1 is zero for a class that is never right", {
  a <- confusion_matrix(c("A", "B", "B"), c("B", "A", "A"))$per_class
  expect_equal(a$f1, c(0, 0))
  b <- confusion_matrix(c("A", "A", "B"), c("A", "B", "B"))$per_class
  expect_equal(b$f1, c(2 / 3, 2 / 3))
})

test_that("a zero-inflated count is plotted with the value its interval is about", {
  o <- rev5(); d <- o$d
  d$x <- c(rep(c(0, 0, 100, 101, 102), length.out = 23), NA)
  r <- fill5(d, o$tree, FALSE, missing_frac = 0.5, trait_types = c(x = "zi_count"))
  q <- plot_uncertainty(r$prediction, truth = d, trait_name = "x")
  expect_match(q$labels$title, "if not zero")
  ok <- is.finite(q$data$lower)
  expect_true(all(q$data$lower[ok] <= q$data$pred[ok] & q$data$pred[ok] <= q$data$upper[ok]))
})

test_that("few validation cells: class traits are not said to have conformal scores", {
  o <- rev5()
  d <- data.frame(b = factor(rep(letters[1:2], 12)), row.names = o$tree$tip.label); d$b[24] <- NA
  w <- testthat::capture_warnings(impute(d, o$tree, seed = 2, missing_frac = 0.4, gnn = FALSE, verbose = FALSE))
  expect_false(any(grepl("onformal", w)))
})

test_that("prediction draws of a trait without spread repeat the fill", {
  o <- rev5(); d <- o$d; d$x <- c(rep(7, 23), NA)
  for (on in c(FALSE, TRUE)) {
    r <- fill5(d, o$tree, on, n_imputations = 3L)
    x <- vapply(r$prediction$imputed_datasets, function(z) z$x[24], 0)
    expect_equal(x, rep(7, 3))
    expect_true(is.na(r$prediction$se[24, "x"]))
  }
})
