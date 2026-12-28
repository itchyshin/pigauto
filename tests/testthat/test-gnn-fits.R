# `gnn_fits`: average of several networks (issue 260).
gnn_fits_data <- function() withr::with_seed(260, {
  tree <- ape::rcoal(40)
  x <- stats::rnorm(40)
  d <- data.frame(a = x^2 + stats::rnorm(40, sd = 0.2), b = sin(2 * x) + stats::rnorm(40, sd = 0.2),
                  f = factor(ifelse(x + stats::rnorm(40, sd = 0.3) > 0, "yes", "no")),
                  row.names = tree$tip.label)
  for (j in 1:3) d[sample(40, 8), j] <- NA
  list(d = d, tree = tree, x = data.frame(x = x, row.names = tree$tip.label))
})
gnn_fits_fill <- function(g, ...) suppressMessages(suppressWarnings(impute(
  g$d, g$tree, covariates = g$x, log_transform = FALSE, epochs = 60L, eval_every = 20L,
  warmup_epochs = 10L, hidden_dim = 8L, k_eigen = 3L, refine_steps = 1L, seed = 1L,
  verbose = FALSE, ...)))

test_that("invalid gnn_fits stop, and it does nothing without the network", {
  g <- gnn_fits_data()
  for (bad in list(0, 1.5, NA, "2", c(1, 2))) {
    expect_error(gnn_fits_fill(g, gnn_fits = bad), "'gnn_fits' must be a positive integer")
  }
  expect_error(gnn_fits_fill(g, gnn = TRUE, gnn_fits = 2L, conformal_split_val = TRUE),
               "cannot be combined")
  expect_message(r <- suppressWarnings(impute(g$d, g$tree, seed = 1L, gnn_fits = 3L, verbose = FALSE)),
                 "no effect with gnn = FALSE")
  plain <- suppressMessages(suppressWarnings(impute(g$d, g$tree, seed = 1L, verbose = FALSE)))
  expect_identical(r$completed, plain$completed)
  expect_identical(r$prediction$se, plain$prediction$se)
})

test_that("the prediction is the mean of the networks, with its own scores and SEs", {
  skip_if_no_libtorch()
  skip_on_cran()
  # On the CPU: this compares separate fits exactly, and the graphics processor of some
  # Macs (seen on a virtual one) rounds a little differently from run to run.
  withr::local_options(pigauto.device = "cpu")
  g <- gnn_fits_data()
  one <- gnn_fits_fill(g, gnn = TRUE, network = "legacy")
  r <- gnn_fits_fill(g, gnn = TRUE, gnn_fits = 3L, network = "legacy")
  fit <- r$fit
  expect_length(fit$networks, 3L)
  expect_identical(r$splits, one$splits)
  expect_identical(r$baseline$mu, one$baseline$mu)
  single <- lapply(fit$networks, function(nw) {
    f <- fit; f$networks <- NULL; f[names(nw)] <- nw; f
  })
  lat <- lapply(single, function(f) predict(f)$imputed_latent)
  expect_equal(lat[[1L]], one$prediction$imputed_latent)       # the first is the single fit
  expect_false(isTRUE(all.equal(lat[[1L]], lat[[2L]])))
  avg <- Reduce(`+`, lat) / 3
  expect_equal(r$prediction$imputed_latent, avg, tolerance = 1e-6)
  between <- Reduce(`+`, lapply(lat, function(x) (x - avg)^2)) / 2
  expect_equal(unname(r$prediction$se_latent[, 1L]^2),
               unname(fit$baseline$se[, 1L]^2 + between[, 1L] / 3), tolerance = 1e-5)
  # conformal score: errors of the averaged prediction on the validation cells
  held <- predict(fit, evaluation = TRUE)$imputed_latent
  val <- .pigauto_calibration_val_idx(fit$splits, fit$baseline, "auto")
  val <- val[(val - 1L) %/% nrow(held) == 0L]
  expect_true(any(abs(abs(held - fit$X_scaled)[val] - fit$conformal_scores[["a"]]) < 1e-6))
  # scoring a single network with the same code gives the score of the single fit
  args <- list(data = one$data, tree = one$tree, splits = one$splits, baseline = one$baseline,
               gnn = TRUE, epochs = 60L, eval_every = 20L, warmup_epochs = 10L, hidden_dim = 8L,
               k_eigen = 3L, refine_steps = 1L, seed = 1L, verbose = FALSE,
               predict_method = "auto", conformal_bootstrap_B = 500L,
               calibrate_probabilities = FALSE, network = "legacy", trait_model = "older")
  again <- suppressMessages(suppressWarnings(.fit_gnn_average(args, 1L)))
  expect_equal(again$conformal_scores, one$fit$conformal_scores, tolerance = 1e-5)
})

test_that("averages of the column networks: predictions, intervals and draws", {
  skip_if_no_libtorch()
  skip_on_cran()
  withr::local_options(pigauto.device = "cpu")
  g <- gnn_fits_data()
  r <- gnn_fits_fill(g, gnn = TRUE, gnn_fits = 2L)
  fit <- r$fit
  # Open gates, so that the networks count.
  open <- function(f, w) {
    f$r_cal_gnn[1L] <- f$r_cal[1L] <- f$calibrated_gates[1L] <- w
    f$r_cal_bm[1L] <- 1 - w
    f$model_config$network_error <- replace(rep(NA_real_, 3L), 1L, if (w > 0) 0.5 else NA)
    f
  }
  fit$networks <- lapply(fit$networks, open, w = 0.8)
  lat <- lapply(fit$networks, function(nw) {
    f <- fit; f$networks <- NULL; f[names(nw)] <- nw
    predict(f)$imputed_latent
  })
  expect_false(isTRUE(all.equal(lat[[1L]], lat[[2L]])))
  p <- predict(fit)
  expect_equal(p$imputed_latent, (lat[[1L]] + lat[[2L]]) / 2, tolerance = 1e-6)
  between <- (lat[[1L]][, 1L] - lat[[2L]][, 1L])^2 / 2
  expect_equal(unname(p$se_latent[, 1L]^2), unname(fit$baseline_full$se[, 1L]^2 + between / 2),
               tolerance = 1e-5)
  # One network open and one closed: the SE of the draws is their own spread.
  fit$networks[[2L]] <- open(fit$networks[[2L]], 0)
  draws <- predict(fit, n_imputations = 200L)
  gap <- is.na(fit$X_scaled[, 1L])
  y <- vapply(draws$imputed_datasets, function(d) d$a, numeric(40))
  expect_equal(unname(draws$se[gap, "a"]), apply(y[gap, ], 1L, stats::sd), tolerance = 1e-4)
  # With one network, the score of the average is that of the single fit.
  one <- gnn_fits_fill(g, gnn = TRUE)
  args <- list(data = one$data, tree = one$tree, splits = one$splits, baseline = one$baseline,
               gnn = TRUE, epochs = 60L, eval_every = 20L, warmup_epochs = 10L, hidden_dim = 8L,
               k_eigen = 3L, refine_steps = 1L, seed = 1L, verbose = FALSE,
               predict_method = "auto", conformal_bootstrap_B = 500L,
               calibrate_probabilities = FALSE)
  again <- suppressMessages(suppressWarnings(.fit_gnn_average(args, 1L)))
  expect_equal(again$conformal_scores, one$fit$conformal_scores, tolerance = 1e-5)
})

test_that("draws use every network, and the fit can be saved", {
  skip_if_no_libtorch()
  skip_on_cran()
  g <- gnn_fits_data()
  fit <- gnn_fits_fill(g, gnn = TRUE, gnn_fits = 2L)$fit
  p <- predict(fit, n_imputations = 5L)
  expect_length(p$imputed_datasets, 5L)
  expect_equal(p$imputed, predict(fit, n_imputations = 5L)$imputed)
  fit3 <- fit; fit3$networks <- fit$networks[c(1, 2, 1)]
  expect_warning(predict(fit3, n_imputations = 2L), "Only 2 of the 3 networks")
  path <- withr::local_tempfile()
  suppressMessages(save_pigauto(fit, path))
  expect_equal(predict(load_pigauto(path))$imputed_latent, predict(fit)$imputed_latent)
})

test_that("each tree of a shared fit has random numbers of its own", {
  skip_if_no_libtorch()
  skip_on_cran()
  g <- gnn_fits_data()
  d <- g$d
  r <- suppressMessages(suppressWarnings(multi_impute_trees(d, list(g$tree, g$tree), m_per_tree = 2L,
    share_gnn = TRUE, gnn = TRUE, gnn_fits = 2L, draws_method = "mc_dropout",
    epochs = 20L, eval_every = 10L, seed = 3L, verbose = FALSE)))
  gaps <- is.na(d$a); expect_true(any(gaps))
  a <- vapply(r$datasets, function(x) x$a[gaps][1], 0)
  expect_length(unique(a), 4L)
})
