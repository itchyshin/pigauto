# Scores, intervals, plots and reports on small tables whose right answer is known.

rs_tree <- function(n = 30L, seed = 17) withr::with_seed(seed, ape::rtree(n))
rs_quiet <- function(expr) suppressMessages(suppressWarnings(expr))
rs_metric <- function(e, metric, method = "pigauto") {
  e$value[e$metric == metric & e$method == method]
}
rs_two <- function() {
  tr <- rs_tree()
  x <- withr::with_seed(18, data.frame(a = rnorm(30), b = rnorm(30),
                                       row.names = tr$tip.label))
  list(tree = tr, x = x, p = preprocess_traits(x, tr))
}

test_that("cross-validation refuses a baseline that has seen every value", {
  d <- rs_two()
  b <- rs_quiet(fit_baseline(d$p, d$tree))
  for (arg in c("baseline", "baseline_full")) {
    expect_error(do.call(cross_validate, c(list(d$p, d$tree, k = 3, verbose = FALSE),
                                           stats::setNames(list(b), arg))), arg)
  }
})

test_that("a supplied baseline fitted to the hidden values gives a warning", {
  d <- rs_two()
  s <- list(val_idx = 1:5, test_idx = 6:10)
  expect_warning(suppressMessages(
    fit_pigauto(d$p, d$tree, s, baseline = fit_baseline(d$p, d$tree), verbose = FALSE)),
    "values that 'splits' hides")
  w <- capture_warnings(suppressMessages(fit_pigauto(
    d$p, d$tree, s, baseline = fit_baseline(d$p, d$tree, splits = s), verbose = FALSE)))
  expect_false(any(grepl("hides", w)))
})

test_that("arguments that count something must be whole numbers", {
  d <- rs_two()
  cv <- function(...) cross_validate(d$p, d$tree, verbose = FALSE, ...)
  expect_error(cv(k = 3.9), "'k' must be a whole number, not 3.9", fixed = TRUE)
  expect_error(cv(k = "three"), "k >= 3")
  expect_error(cv(k = 3, seeds = c(1.2, 1.7)), "'seeds' must be a whole number")
  expect_error(fit_pigauto(d$p, d$tree, conformal_bootstrap_B = 0.5),
               "'conformal_bootstrap_B' must be a whole number")
  expect_error(simulate_benchmark(n_reps = 1.5), "'n_reps' must be a whole number")
  expect_error(compare_methods(d$p, d$tree, epochs = 2.5),
               "'epochs' must be a whole number")
})

test_that("errors of a zero-inflated count compare it with the filled count", {
  tm <- list(list(name = "z", type = "zi_count", latent_cols = 1:2, mean = 0, sd = 1))
  truth <- cbind(c(0, 1, 1), c(NA, log1p(8), log1p(5)))
  # Fills: 0 (zero is more likely), 0 (likewise), 6 = round(0.6 * 10).
  pred <- cbind(qlogis(c(0.3, 0.4, 0.6)), log1p(10))
  rmse <- sqrt(mean((c(0, 8, 5) - c(0, 0, 6))^2))
  s <- list(val_idx = integer(), test_idx = c(1:3, 4:6))
  a <- evaluate_imputation(pred, truth, s, trait_map = tm)
  expect_equal(a$rmse, rmse)
  expect_equal(a$mae, 3)
  b <- eval_test_cells(pred, NULL, truth, 1:3, rep(1, 3), tm, 3L, "baseline")
  expect_equal(rs_metric(b, "rmse", "baseline"), rmse)
  # A prediction object is scored on the fill it returned.
  obj <- structure(list(trait_map = tm, imputed_latent = pred,
                        imputed = data.frame(z = c(0L, 8L, 5L)),
                        probabilities = list(z = plogis(pred[, 1]))),
                   class = "pigauto_pred")
  expect_identical(evaluate_imputation(obj, truth, s)$rmse, 0)
  expect_identical(rs_metric(eval_test_cells(pred, obj, truth, 1:3, rep(1, 3), tm, 3L,
                                             "pigauto"), "rmse"), 0)
})

test_that("a fit's zero-inflated count errors match its returned fills", {
  tr <- rs_tree()
  d <- data.frame(z = rep(c(0L, 0L, 20L), 10), row.names = tr$tip.label)
  p <- preprocess_traits(d, tr, trait_types = c(z = "zi_count"))
  s <- list(val_idx = c(4:6, 34:36), test_idx = c(1:3, 31:33))
  f <- rs_quiet(fit_pigauto(p, tr, s, verbose = FALSE, seed = 1))
  fill <- predict(f, evaluation = TRUE)$imputed$z[1:3]
  rmse <- sqrt(mean((d[p$species_names[1:3], "z"] - fill)^2))
  expect_equal(rs_metric(evaluate(f), "rmse"), rmse)
  e <- evaluate_imputation(predict(f, evaluation = TRUE), p$X_scaled, s)
  expect_equal(e$rmse[e$split == "test"], rmse)
})

test_that("identical compositions are at Aitchison distance zero", {
  tm <- list(list(name = "g", type = "multi_proportion", latent_cols = 1:3,
                  n_latent = 3L, levels = c("a", "b", "c"), mean = rep(0, 3), sd = rep(1, 3)))
  x <- rbind(c(.1, .3, .6), c(.2, .2, .6))
  truth <- log(x) - rowMeans(log(x))
  s <- list(val_idx = integer(), test_idx = 1:6)
  expect_equal(evaluate_imputation(truth + 1, truth, s, trait_map = tm)$aitchison, 0)
  e <- eval_test_cells(truth + 1, NULL, truth, rep(1:2, 3), rep(1:3, each = 2), tm, 2L, "pigauto")
  expect_equal(rs_metric(e, "aitchison"), 0)
  # Several draws: the distance is that of the returned composition.
  y <- x[2:1, ]
  obj <- structure(list(trait_map = tm, imputed_latent = truth, probabilities = list(g = y)),
                   class = "pigauto_pred")
  expect_equal(evaluate_imputation(obj, truth, s)$aitchison,
               sqrt(sum((truth[1, ] - truth[2, ])^2)))
})

test_that("an empty split gives a table with all columns and no rows", {
  x <- matrix(1:2 * 1.0, 2)
  none <- list(val_idx = integer(), test_idx = integer())
  tm <- list(list(name = "x", type = "continuous", latent_cols = 1L))
  full <- names(evaluate_imputation(x, x, list(val_idx = 1L, test_idx = 2L)))
  for (map in list(NULL, tm)) {
    e <- evaluate_imputation(x, x, none, trait_map = map)
    expect_identical(dim(e), c(0L, length(full)))
    expect_identical(names(e), full)
  }
})

test_that("the conformal score is the error of rank ceiling(0.95 (n + 1))", {
  tm <- list(list(name = "a", type = "continuous", latent_cols = 1L))
  score <- function(err, ...) {
    z <- matrix(0, length(err), 1)
    compute_conformal_scores(tm, 0, z, z, matrix(err), z == 0, ...)
  }
  expect_equal(score(c(rep(0, 37), 39, 40))[["a"]], 39)
  expect_equal(score(1:99)[["a"]], 95)
  expect_equal(score(1:25)[["a"]], 25)
  # Resampling one repeated value cannot give anything between two errors.
  boot <- withr::with_seed(1, score(c(rep(0, 37), 39, 40), method = "bootstrap", bootstrap_B = 1L))
  expect_true(boot[["a"]] %in% c(0, 39, 40))
  n <- 80L
  D <- as.matrix(dist(seq_len(n)^2))^2
  m <- score(seq_len(n), method = "mondrian", D_sq = D, obs_mask_mat = matrix(TRUE, n, 1))
  near <- attr(m, "mondrian")$a
  expect_false(near$fallback)
  expect_true(all(c(near$near_score, near$far_score) == round(c(near$near_score, near$far_score))))
})

test_that("equal class probabilities leave the slope at 1", {
  expect_identical(.pigauto_fit_slope(matrix(.5, 10, 2), rep(1:2, 5)), 1)
  expect_identical(.pigauto_fit_slope(matrix(1 / 3, 12, 3), rep(1:3, 4)), 1)
  p <- cbind(rep(c(.6, .4), 10), rep(c(.4, .6), 10))
  expect_gt(.pigauto_fit_slope(p, rep(1:2, 10)), 1.5)
})

test_that("stored errors describe the rescaled predictions", {
  d <- rs_two()
  d$x$a <- factor(rep(c("x", "y"), 15))
  p <- preprocess_traits(d$x, d$tree)
  s <- list(val_idx = 1:14, test_idx = 15:19)
  f <- rs_quiet(fit_pigauto(p, d$tree, s, calibrate_probabilities = TRUE,
                            predict_method = "per_column", seed = 1, verbose = FALSE))
  expect_false(isTRUE(all.equal(f$probability_calibration$a, 1)))
  prob <- predict(f, evaluation = TRUE)$probabilities$a
  err <- prob - f$X_scaled[, "a"]
  expect_equal(f$test_rmse, sqrt(mean(err[s$test_idx]^2)))
  expect_equal(f$val_rmse, sqrt(mean(err[s$val_idx]^2)))
})

test_that("the test loss of a network fit is that of its returned predictions", {
  skip_if_not_installed("torch")
  skip_if_not(torch::torch_is_installed())
  withr::local_options(pigauto.device = "cpu")
  d <- rs_two()
  s <- list(val_idx = c(1:6, 31:36), test_idx = c(7:11, 37:41))
  f <- rs_quiet(fit_pigauto(d$p, d$tree, s, gnn = TRUE, epochs = 2L, eval_every = 1L,
                            hidden_dim = 8L, seed = 4, verbose = FALSE))
  err <- predict(f, evaluation = TRUE)$imputed_latent - f$X_scaled
  expect_equal(f$test_rmse, mean(c(mean(err[7:11]^2), mean(err[37:41]^2))),
               tolerance = 1e-5)
  # Rescaled probabilities enter the loss too.
  d$x$a <- factor(rep(c("x", "y"), 15))
  p <- preprocess_traits(d$x, d$tree)
  s <- list(val_idx = c(1:12, 31:36), test_idx = c(13:19, 37:41))
  f <- rs_quiet(fit_pigauto(p, d$tree, s, gnn = TRUE, epochs = 2L, eval_every = 1L,
                            hidden_dim = 8L, seed = 4, verbose = FALSE,
                            calibrate_probabilities = TRUE))
  expect_false(isTRUE(all.equal(f$probability_calibration$a, 1)))
  lat <- predict(f, evaluation = TRUE)$imputed_latent
  z <- lat[13:19, 1]; y <- f$X_scaled[13:19, 1]
  expect_equal(f$test_rmse, mean(c(mean(log1p(exp(z)) - y * z),
                                   mean((lat[7:11, 2] - f$X_scaled[7:11, 2])^2))),
               tolerance = 1e-5)
})

test_that("a fit without validation cells does not claim calibrated gates", {
  d <- rs_two()
  f <- rs_quiet(fit_pigauto(d$p, d$tree, splits = NULL, verbose = FALSE))
  expect_output(summary(f), "Gate Calibration: none", fixed = TRUE)
  out <- withr::local_tempfile(fileext = ".html")
  rs_quiet(pigauto_report(f, output_path = out, open = FALSE))
  expect_false(any(grepl("Validation-calibrated gates", readLines(out))))
  g <- rs_quiet(fit_pigauto(d$p, d$tree, list(val_idx = 1:5, test_idx = 6:8), verbose = FALSE))
  expect_output(summary(g), "Gate Calibration:\n", fixed = TRUE)
})

test_that("the report scores the baseline of each record as evaluate() does", {
  tr <- rs_tree(16L)
  a <- data.frame(id = rep(tr$tip.label, each = 2),
                  x = rep(1:16, each = 2) + rep(c(0, 7), 16))
  p <- preprocess_traits(a, tr, species_col = "id", log_transform = FALSE)
  s <- list(val_idx = 5:8, test_idx = 1:4)
  f <- rs_quiet(fit_pigauto(p, tr, s, verbose = FALSE, seed = 1))
  f$baseline$row_shift <- matrix(rep(c(-0.5, 0.5), 16), 32, 1)
  m <- collect_report_metrics(f, predict(f, evaluation = TRUE), p, s)
  expect_equal(m$x$rmse_bm, rs_metric(evaluate(f), "rmse", "baseline"))
})

test_that("the report keeps the decimals of a count when it checks coverage", {
  tm <- list(list(name = "x", type = "count", latent_cols = 1L, sd = 1, mean = 0))
  cover <- function(z, lo) {
    collect_report_metrics(
      list(trait_map = tm), list(conformal_lower = cbind(x = lo), conformal_upper = cbind(x = lo)),
      list(X_scaled = log1p(matrix(z))), list(test_idx = seq_along(z)))$x$conformal_coverage
  }
  expect_equal(cover(c(1.4, 2.4), c(1, 2)), 0)
  expect_equal(cover(c(1, 7), c(1, 7)), 1)
})

rs_ordinal <- function() {
  lev <- c("low", "mid", "high")
  structure(list(
    imputed = data.frame(x = ordered(c("high", "low", "mid"), lev), row.names = c("a", "b", "c")),
    trait_map = list(list(name = "x", type = "ordinal", levels = lev)),
    conformal_lower = cbind(x = c(1, 0, 0)), conformal_upper = cbind(x = c(2, 1, 2))),
    class = "pigauto_pred")
}

test_that("an ordinal plot puts classes, bounds and truth on one labelled scale", {
  skip_if_not_installed("ggplot2")
  # The truth has the same labels in another level order.
  truth <- data.frame(x = factor(c("mid", "low", "high")), row.names = c("a", "b", "c"))
  p <- plot_uncertainty(rs_ordinal(), truth, "x")
  expect_equal(p$data$pred, 1:3)
  expect_equal(p$data$lower, c(1, 1, 2))
  expect_equal(p$data$upper, c(2, 3, 3))
  expect_equal(p$layers[[3]]$data$truth, c(1, 3, 2))
  expect_identical(p$scales$get_scales("y")$labels, c("low", "mid", "high"))
})

test_that("the base R interval plot does the same", {
  seen <- list()
  local_mocked_bindings(
    segments = function(x0, y0, x1, y1, ...) seen$band <<- c(y0, y1),
    points = function(x, y, ...) seen$truth <<- y,
    axis = function(side, at, labels, ...) seen$labels <<- labels)
  withr::local_pdf(NULL)
  truth <- data.frame(x = factor(c("mid", "low", "high")), row.names = c("a", "b", "c"))
  plot(rs_ordinal(), data = truth, type = "intervals")
  expect_equal(seen$band, c(1, 1, 2, 2, 3, 3))
  expect_equal(seen$truth, c(1, 3, 2))
  expect_identical(seen$labels, c("low", "mid", "high"))
})

test_that("plot_uncertainty() does not pair truth with other species", {
  skip_if_not_installed("ggplot2")
  pr <- list(imputed = data.frame(x = 1:2, row.names = c("a", "b")), se = cbind(x = 1:2))
  truth <- data.frame(x = 9:10, row.names = c("c", "d"))
  expect_error(plot_uncertainty(pr, truth, "x"), "No row name of 'truth'")
  expect_error(plot_uncertainty(pr, as.matrix(truth), "x"), "No row name of 'truth'")
  # Row numbers left by a subset are not names.
  rows <- data.frame(x = 7:10)[3:4, , drop = FALSE]
  expect_equal(plot_uncertainty(pr, rows, "x")$layers[[3]]$data$truth, 9:10)
})

test_that("a benchmark summary shows the SD of the replicate averages", {
  r <- expand.grid(trait = c("t1", "t2"), rep = 1:2, method = "pigauto", scenario = "BM",
                   metric = "rmse", type = "continuous", stringsAsFactors = FALSE)
  r$value <- c(1, 3, 3, 1)       # traits swap places: both replicates average 2
  s <- data.frame(scenario = "BM", method = "pigauto", trait = c("t1", "t2"),
                  type = "continuous", metric = "rmse", mean = 2, sd = sqrt(2))
  b <- structure(list(results = r, summary = s, scenarios = "BM"), class = "pigauto_benchmark")
  expect_output(summary(b), "RMSE: 2.0000 (+/- 0.0000)", fixed = TRUE)
})
