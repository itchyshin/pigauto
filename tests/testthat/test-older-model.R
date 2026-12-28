# The older model (trait_model = "older") and what it reports.

om_tree <- function(n, seed) {
  set.seed(seed)
  tree <- ape::rcoal(n)
  tree$tip.label <- paste0("s", seq_len(n))
  tree
}

om_data <- function(seed, n = 120, noise = 0) {
  tree <- om_tree(n, seed)
  L <- t(chol(stats::cov2cor(ape::vcv(tree))))
  z1 <- drop(L %*% stats::rnorm(n))
  z2 <- 0.7 * z1 + 0.7 * drop(L %*% stats::rnorm(n)) + noise * stats::rnorm(n)
  o <- cut(z2, stats::quantile(z2, 0:5 / 5), include.lowest = TRUE, labels = letters[1:5],
           ordered_result = TRUE)
  d <- data.frame(x = z1, o = o, b = factor(ifelse(z2 > 0, "y", "n")), row.names = tree$tip.label)
  hid <- sample(n, n * 0.3)
  truth <- as.integer(o)[hid]
  d$o[hid] <- NA; d$b[hid] <- NA
  list(tree = tree, d = d, hid = hid, truth = truth, pd = preprocess_traits(d, tree))
}

om_classes <- function(fit, s) {
  tm <- s$pd$trait_map[[2]]
  round(fit$mu[s$hid, tm$latent_cols] * tm$sd + tm$mean) + 1
}

om_fit <- function(s, ...) {
  suppressMessages(fit_baseline(s$pd, s$tree, trait_model = "older", ...))
}

test_that("more refinement passes do not push ordered classes to the ends", {
  for (seed in c(3, 11)) {
    s <- om_data(seed)
    one <- om_fit(s, predict_method = "exact")
    many <- om_fit(s, predict_method = "exact", em_iterations = 20L)
    expect_equal(many$mu, one$mu, tolerance = 1e-6)
    v <- fit_joint_threshold_baseline_em(s$pd, s$tree, NULL, em_iterations = 20L)
    v <- diag(v$phylopars_fit$pars$phylocov)
    expect_true(all(v > 1e-3 & v < 1e3))
  }
})

test_that("em_offdiag = TRUE stays near the first pass and does not fail", {
  for (seed in c(3, 11, 29)) {
    s <- om_data(seed)
    one <- om_fit(s, predict_method = "exact")
    many <- expect_no_warning(
      om_fit(s, predict_method = "exact", em_iterations = 20L, em_offdiag = TRUE))
    expect_true(all(is.finite(many$mu)))
    miss <- function(f) mean(abs(om_classes(f, s) - s$truth))
    expect_lt(miss(many), miss(one) + 0.25)
  }
})

test_that("a singular covariance in em_offdiag keeps the last good pass", {
  s <- om_data(3)
  first <- fit_joint_threshold_baseline_em(s$pd, s$tree, NULL, em_iterations = 1L)
  local_mocked_bindings(build_conditional_prior = function(...) solve(matrix(0, 2, 2)))
  expect_warning(
    out <- fit_joint_threshold_baseline_em(s$pd, s$tree, NULL, em_iterations = 5L, em_offdiag = TRUE),
    "stopped after pass 1")
  expect_equal(out$mu_liab, first$mu_liab)
})

test_that("lambda_fixed refuses unknown names", {
  s <- om_data(5)
  expect_error(om_fit(s, lambda_fixed = c(X = 0.1)), "match no latent column: 'X'")
})

test_that("lambda_fixed for one trait leaves the lambda of the classes estimated", {
  s <- om_data(5, noise = 1)
  for (pm in c("per_column", "exact")) {
    free <- om_fit(s, predict_method = pm)$lambda_per_trait
    part <- om_fit(s, predict_method = pm, lambda_fixed = c(x = 0.9))$lambda_per_trait
    expect_equal(part[["x"]], 0.9)
    expect_lt(part[["o"]], 0.999)
    expect_lt(part[["b"]], 0.999)
    if (pm == "per_column") expect_equal(part[c("o", "b")], free[c("o", "b")], ignore_attr = TRUE,
                                         tolerance = 1e-4)
    held <- om_fit(s, predict_method = pm, lambda_fixed = c(x = 0.9), discrete_lambda = "fixed_1")
    expect_equal(unname(held$lambda_per_trait[c("o", "b")]), c(1, 1))
  }
})

test_that("an ordered trait filled by the per-column method reports lambda 1", {
  found <- 0L
  for (seed in 1:8) {
    s <- om_data(seed, noise = 1)
    sp <- make_missing_splits(s$pd$X_scaled, trait_map = s$pd$trait_map, seed = seed)
    f <- om_fit(s, splits = sp, predict_method = "per_column")
    if (f$path[["o"]] != "per_column_bm") next
    found <- found + 1L
    expect_identical(f$lambda_per_trait[["o"]], 1)
    again <- om_fit(s, splits = sp, predict_method = "per_column", lambda_fixed = f$lambda_per_trait)
    expect_equal(again$mu, f$mu, tolerance = 1e-8)
  }
  expect_gt(found, 0L)
})

test_that("a failed one-vs-rest fit is reported", {
  n <- 80
  tree <- om_tree(n, 4)
  d <- data.frame(x = stats::rnorm(n), k = factor(sample(c("p", "q", "r"), n, TRUE)),
                  row.names = tree$tip.label)
  d$k[1:20] <- NA
  s <- list(pd = preprocess_traits(d, tree), tree = tree)
  expect_no_warning(om_fit(s, predict_method = "exact"))
  real <- fit_joint_threshold_baseline
  local({
    local_mocked_bindings(fit_ovr_categorical_fits = function(...) stop("boom"))
    expect_warning(f <- om_fit(s, predict_method = "exact"), "'k'.*every class \\(boom\\)")
    expect_identical(f$path[["k"]], "label_propagation")
  })
  calls <- 0L
  local_mocked_bindings(fit_joint_threshold_baseline = function(...) {
    calls <<- calls + 1L
    if (calls == 2L) stop("boom")
    real(...)
  })
  expect_warning(p <- fit_ovr_categorical_fits(s$pd, tree, "k"), "class 'q' \\(boom\\)")
  expect_true(all(is.na(p[, 2])))
})

test_that("an unknown pigauto.joint_model is reported wherever it is read", {
  s <- om_data(5)
  withr::local_options(pigauto.joint_model = "old")
  expect_warning(make_missing_splits(s$pd$X_scaled, trait_map = s$pd$trait_map, seed = 1),
                 "must be \"two_part\"")
  w <- capture_warnings(suppressMessages(fit_baseline(s$pd, s$tree)))
  expect_length(grep("pigauto.joint_model", w), 1L)
})

test_that("a zero-inflated count without zeros is reported as partly in the joint model", {
  n <- 80
  tree <- om_tree(n, 6)
  x <- drop(t(chol(stats::cov2cor(ape::vcv(tree)))) %*% stats::rnorm(n))
  d <- data.frame(x = x, z = as.integer(1 + stats::rpois(n, exp(1 + x))), row.names = tree$tip.label)
  d$z[1:15] <- NA
  notes <- capture_messages(
    r <- suppressWarnings(   # (few check cells)
      impute(d, tree, trait_types = c(z = "zi_count"), gnn = FALSE, verbose = FALSE, seed = 1)))
  expect_length(r$fit$baseline_full$joint_latent$traits_not_in_model, 0L)
  expect_identical(r$fit$baseline_full$joint_latent$zi_part, c(z = "the size"))
  expect_match(paste(notes, collapse = ""), "'z' (in the joint model: the size)", fixed = TRUE)
  expect_match(paste(capture.output(print(r)), collapse = " "), "for z: joint model only for the size, older model for the other part")
})

test_that("many prediction draws on a large table give no false note on time", {
  n <- 5000
  d <- data.frame(species = rep(paste0("s", 1:50), each = 100), a = stats::rnorm(n))
  d$a[1:5] <- NA
  tree <- om_tree(50, 7)
  notes <- capture_messages(impute(d, tree, species_col = "species", n_imputations = 10L,
                                   gnn = FALSE, verbose = FALSE, seed = 1))
  expect_false(any(grepl("longer than a default run", notes)))
})
