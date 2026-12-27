# Regression for #315: species-summary uncertainty is not record uncertainty.
mo_uncertainty_fixture <- function() {
  set.seed(315)
  tree <- ape::rtree(24)
  sp <- rep(tree$tip.label, each = 3)
  x <- rep(stats::rnorm(24), each = 3) + stats::rnorm(72, sd = 0.4)
  y <- 0.6 * x + stats::rnorm(72, sd = 0.5)
  x[c(2, 8, 13, 70:72)] <- NA_real_
  list(tree = tree, data = data.frame(species = sp, x = x, y = y))
}

test_that("multi-obs predictions do not report species SE as record SE", {
  withr::local_options(pigauto.joint_model = "shared")   # about the older model
  fx <- mo_uncertainty_fixture()
  for (method in c("per_column", "exact")) {
    r <- suppressWarnings(impute(
      fx$data, fx$tree, species_col = "species", log_transform = FALSE,
      gnn = FALSE, predict_method = method, verbose = FALSE, seed = 315
    ))
    # Exercise both species with other observations and a wholly missing species.
    expect_true(any(r$baseline$se == 0))
    expect_true(all(is.na(r$prediction$se)))
    expect_true(all(is.na(r$prediction$se_latent)))
    expect_true(all(is.na(r$evaluation$coverage_95)))
    expect_true(all(is.finite(r$evaluation$rmse)))
    expect_true(any(is.finite(r$prediction$conformal_lower)))
    expect_match(r$prediction$se_note, "Observation-level SEs are unavailable")
    expect_match(paste(capture.output(print(r)), collapse = " "),
                 "baseline coverage_95 are NA")
    plain <- predict(r$fit, return_se = FALSE)
    expect_equal(r$prediction$imputed, plain$imputed)
    expect_null(plain$se)
    ev <- predict(r$fit, evaluation = TRUE)
    expect_true(all(is.na(ev$se_latent)))
    for (m in c(1L, 3L)) {
      p <- suppressWarnings(predict(r$fit, n_imputations = m))
      expect_true(all(is.na(p$se)))
      expect_true(all(is.na(p$se_latent)))
    }
  }
})

test_that("single-observation baseline uncertainty is retained", {
  fx <- mo_uncertainty_fixture()
  d <- fx$data[seq(1, 72, by = 3), c("x", "y")]
  rownames(d) <- fx$tree$tip.label
  r <- suppressWarnings(impute(d, fx$tree, log_transform = FALSE, gnn = FALSE,
              verbose = FALSE, seed = 315))
  expect_true(any(is.finite(r$prediction$se_latent)))
  expect_true(any(r$prediction$se_latent > 0, na.rm = TRUE))
  expect_true(any(is.finite(r$evaluation$coverage_95)))
  expect_null(r$prediction$se_note)
})

test_that("multi-obs diagnostics cannot replace unavailable draw scales with zero", {
  withr::local_options(pigauto.joint_model = "shared")   # about the older model
  fx <- mo_uncertainty_fixture()
  # (the default makes tables from the joint model for rows; see test-row-table.R)
  expect_error(multi_impute(
    fx$data, fx$tree, species_col = "species", m = 2,
    draws_method = "conformal", missing_frac = 0,
    log_transform = FALSE, gnn = FALSE, verbose = FALSE, seed = 315
  ), "No finite conformal score.*SE is unavailable")
  mi <- suppressWarnings(multi_impute(
    fx$data, fx$tree, species_col = "species", m = 2,
    draws_method = "conformal", log_transform = FALSE,
    gnn = FALSE, verbose = FALSE, seed = 315))
  expect_true(all(vapply(mi$datasets, function(d) all(is.finite(d$x)), logical(1))))
  expect_error(with_imputations(mi, identity), "diagnostic")
})

test_that("probability-based scores survive multi-obs numeric SE suppression", {
  withr::local_options(pigauto.joint_model = "shared")   # about the older model
  fx <- mo_uncertainty_fixture()
  fx$data$binary <- factor(rep(c("yes", "no"), 36))
  fx$data$category <- factor(rep(c("a", "b", "c"), 24))
  fx$data$count <- as.integer(rep(1:6, 12))
  fx$data$proportion <- rep(c(0.1, 0.3, 0.8), 24)
  fx$data$ordinal <- ordered(rep(c("low", "mid", "high"), 24),
                             levels = c("low", "mid", "high"))
  fx$data$zi <- as.integer(rep(c(0, 0, 1, 3, 7, 0), 12))
  fx$data[2, c("binary", "category", "count", "proportion", "ordinal", "zi")] <- NA
  r <- suppressWarnings(impute(
    fx$data, fx$tree, species_col = "species", log_transform = FALSE,
    trait_types = c(count = "count", proportion = "proportion", zi = "zi_count"),
    gnn = FALSE, verbose = FALSE, seed = 315))
  expect_true(all(is.na(r$prediction$se[, c("x", "y", "count", "proportion", "ordinal", "zi")])))
  expect_true(all(is.finite(r$prediction$se[, c("binary", "category")])))
  expect_true(all(is.na(r$prediction$se_latent)))
  expect_equal(unname(r$prediction$se[, "binary"]),
               unname(pmin(r$prediction$probabilities$binary,
                           1 - r$prediction$probabilities$binary)))
})

test_that("with a network that has weight, record SEs are unavailable", {
  skip_if_no_libtorch()
  fx <- mo_uncertainty_fixture()
  r <- suppressWarnings(impute(
    fx$data, fx$tree, species_col = "species", log_transform = FALSE,
    gnn = TRUE, epochs = 2L, eval_every = 1L, hidden_dim = 8L,
    k_eigen = 3L, refine_steps = 1L, verbose = FALSE, seed = 315))
  expect_true(all(is.finite(r$prediction$imputed$x)))
  # (without weight the prediction is that of the joint model, with its SEs)
  r$fit$calibrated_gates[] <- r$fit$r_cal_gnn[] <- 0.5
  r$fit$r_cal_bm[] <- 0.5
  r$fit$r_cal_mean[] <- 0
  expect_true(all(is.na(suppressWarnings(evaluate(r$fit))$coverage_95)))
  p <- predict(r$fit)
  expect_true(all(is.na(p$se)))
  expect_true(all(is.na(p$se_latent)))
  p <- predict(r$fit, n_imputations = 3L)
  expect_true(all(is.na(p$se)))
  expect_true(all(is.na(p$se_latent)))
})

test_that("a species column with unique species retains baseline uncertainty", {
  fx <- mo_uncertainty_fixture()
  d <- fx$data[seq(1, 72, by = 3), ]
  d$x[2] <- NA_real_
  r <- suppressWarnings(impute(
    d, fx$tree, species_col = "species", log_transform = FALSE,
    gnn = FALSE, verbose = FALSE, seed = 315
  ))
  expect_null(r$prediction$se_note)
  expect_true(all(is.finite(r$prediction$se)))
  expect_true(any(r$prediction$se_latent > 0, na.rm = TRUE))
  expect_true(any(is.finite(r$evaluation$coverage_95)))
  expect_true(all(is.finite(r$completed$x)))
})
