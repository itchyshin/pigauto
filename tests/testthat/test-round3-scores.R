# Scores that must not depend on the fold, the split, the level order or the seed.

r3_quiet <- function(expr) suppressMessages(suppressWarnings(expr))
r3_one <- function() {
  withr::with_seed(42, {
    tree <- ape::rtree(48)
    list(tree = tree, data = preprocess_traits(
      data.frame(y = rnorm(48), row.names = tree$tip.label), tree, log_transform = FALSE))
  })
}

test_that("cross-validation runs when folds use different interval methods", {
  # with the first rule of the safety floor three of these folds use the average
  withr::local_options(pigauto.safety_floor_rule = "old")
  d <- r3_one()
  cv <- function(...) r3_quiet(cross_validate(d$data, d$tree, k = 4, seeds = 1,
                                              safety_floor = TRUE, verbose = FALSE, ...))
  a <- cv(interval_method = "se")
  b <- cv(interval_method = "conformal")
  expect_setequal(a$conformal_coverage$interval_method, c("se", "conformal"))
  expect_identical(names(a$conformal_coverage), names(b$conformal_coverage))
  # The summary keeps the two methods apart and names them.
  expect_setequal(a$coverage_summary$interval_method, c("se", "conformal"))
  expect_equal(sum(a$coverage_summary$n_folds), 4L)
  expect_output(print(a), "y \\[se\\].*n=1;")
  expect_output(print(a), "y \\[conformal\\].*n=3;")
  expect_identical(b$coverage_summary$interval_method, "conformal")
})

test_that("a split must hold out all columns of a zero-inflated count", {
  tree <- r3_one()$tree
  z <- data.frame(z = rep(c(0L, 1:7), 6), row.names = tree$tip.label)
  d <- preprocess_traits(z, tree, trait_types = c(z = "zi_count"))
  fit <- function(test, val = c(9:16, 57:64)) {
    r3_quiet(fit_pigauto(d, tree, list(test_idx = test, val_idx = val, n = 48L, p = 2L),
                         seed = 1, verbose = FALSE))
  }
  expect_error(fit(2:8), "'splits$test_idx' holds out only some", fixed = TRUE)
  expect_error(fit(50:56), "trait 'z' in 7 row(s), the first being row 2", fixed = TRUE)
  expect_error(fit(c(2:8, 50:56), 10:16), "splits$val_idx", fixed = TRUE)
  # Parts in different sets are not held out together.
  expect_error(fit(c(2:8, 50:56, 10L), c(11:16, 58:64)), "splits$val_idx", fixed = TRUE)
  # A measured zero has no size (row 1), so its size need not be listed.
  f <- fit(c(1:8, 50:56))
  whole <- evaluate(f)
  expect_identical(whole$n_test[whole$metric == "rmse"][1], 8L)

  # A fit that was trained on the sizes cannot be scored on the counts.
  f$splits$test_idx <- 1:8
  expect_error(evaluate(f), "used to train")
  p <- predict(f, evaluation = TRUE)
  p$evaluation_safe_idx <- setdiff(p$evaluation_safe_idx, 50:56)
  expect_error(evaluate_imputation(p, d$X_scaled, f$splits), "not held out")
  p$evaluation_safe_idx <- NULL
  expect_error(evaluate_imputation(p, d$X_scaled, f$splits), "only some of the")
  expect_error(evaluate_imputation(p$imputed_latent, d$X_scaled, f$splits,
                                   trait_map = d$trait_map), "only some of the")
})

test_that("a split must hold out all columns of a class and of a composition", {
  X <- cbind(c(1, 0, NA), c(0, 1, NA), c(.1, .2, .3), c(-.1, -.2, -.3))
  map <- list(list(name = "k", type = "categorical", latent_cols = 1:2),
              list(name = "g", type = "multi_proportion", latent_cols = 3:4))
  expect_error(.check_whole_traits(1L, X, map, "s"), "trait 'k'")
  expect_error(.check_whole_traits(7L, X, map, "s"), "trait 'g'")
  expect_no_error(.check_whole_traits(c(1L, 4L, 3L, 7L, 10L), X, map, "s"))
  expect_no_error(.check_whole_traits(NULL, X, map, "s"))
})

test_that("stored errors of a binary trait do not depend on the level order", {
  tree <- withr::with_seed(42, ape::rtree(12))
  run <- function(levels, calibrate) {
    b <- factor(rep(c("a", "b", "a"), 4), levels = levels)
    b[12] <- NA
    r3_quiet(impute(data.frame(b, row.names = tree$tip.label), tree, missing_frac = .5,
                    seed = 1, verbose = FALSE, calibrate_probabilities = calibrate))$fit
  }
  for (calibrate in c(FALSE, TRUE)) {
    f <- run(c("a", "b"), calibrate)
    g <- run(c("b", "a"), calibrate)
    expect_equal(f$test_rmse, g$test_rmse, tolerance = 1e-6)
    expect_equal(f$val_rmse, g$val_rmse, tolerance = 1e-6)
    e <- evaluate(f)
    expect_equal(f$test_rmse^2, e$value[e$metric == "brier" & e$method == "pigauto"])
  }
})

test_that("stored errors use probabilities for classes and latent values for numbers", {
  map <- list(list(type = "categorical", latent_cols = 1:3),
              list(type = "zi_count", latent_cols = 4:5),
              list(type = "continuous", latent_cols = 6L))
  p <- rbind(c(.7, .2, .1), c(.3, .3, .4))
  y <- rbind(c(1, 0, 0), c(0, 1, 0))
  latent <- cbind(log(p) + 3, qlogis(c(.2, .9)), c(1, 2), c(5, 7))
  truth <- cbind(y, c(0, 1), c(NA, 2.5), c(5, 4))
  score <- function(cols) .pigauto_split_rmse(latent, truth, map, which(col(truth) %in% cols))
  expect_equal(score(1:3), sqrt(mean((p - y)^2)))
  expect_equal(score(4:5), sqrt(mean(c(.2^2, .1^2, .5^2))))
  expect_equal(score(6), sqrt(4.5))
  shuffled <- c(3L, 1L, 2L, 4:6)
  expect_equal(.pigauto_split_rmse(latent[, shuffled], truth[, shuffled], map, 1:12), score(1:6))
  expect_identical(.pigauto_split_rmse(latent, truth, map, NULL), NA_real_)
})

test_that("the largest and smallest seeds work wherever an offset is added", {
  d <- r3_one()
  s <- list(test_idx = 1:5, val_idx = 6:48, n = 48L, p = 1L)
  for (seed in c(1, -1) * .Machine$integer.max) {
    for (gm in c("cv_folds", "median_splits", "single_split")) {
      expect_no_error(r3_quiet(fit_pigauto(
        d$data, d$tree, s, seed = seed, conformal_split_val = TRUE, safety_floor = TRUE,
        gate_method = gm, verbose = FALSE)))
    }
    map <- list(list(name = "y", latent_cols = 1L))
    expect_no_error(.pigauto_split_route_score(1:40, 48L, map, seed))
    expect_no_error(r3_quiet(simulate_benchmark(
      n_species = 20L, n_traits = 2L, scenarios = "BM", n_reps = 1L, gnn = FALSE,
      seed = seed, verbose = FALSE)))
    draw <- list(list(imputed = data.frame(y = c(1, 2, 3))))
    expect_no_error(apply_pmm_to_decoded(
      draw, list(list(name = "y", type = "proportion")), data.frame(y = c(1, NA, 3)),
      K = 2L, base_seed = as.integer(seed)))
  }
})

test_that("only rounding error is taken off counts", {
  back <- function(x) {
    z <- log1p(x)
    tm <- list(mean = mean(z), sd = stats::sd(z))
    count_from_latent((z - tm$mean) / tm$sd, tm)
  }
  x <- c(0, 1, 7, 40, 1e3, 12345, 1e6 + 0:20, 1e9 + 0:5)
  expect_identical(back(x), x)
  y <- c(3.0000005, 1e6 + c(.25, .5, .75), 1e8 + .25, 2, 5)
  expect_equal(back(y) - floor(y), y - floor(y), tolerance = 1e-5)
})
