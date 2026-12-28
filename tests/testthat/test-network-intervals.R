# Intervals with the column network on the joint model.

network_table <- function(n = 120L, seed = 41L, curve = 1) withr::with_seed(seed, {
  tree <- ape::rphylo(n, 1, 0)
  L <- t(chol(ape::vcv(tree, corr = TRUE)))
  x <- drop(L %*% stats::rnorm(n))
  y <- curve * (x^2 - 1) + 0.4 * drop(L %*% stats::rnorm(n))
  d <- data.frame(x = x, y = y, count = stats::rpois(n, exp(1 + 0.4 * x)), row.names = tree$tip.label)
  d$y[sample(n, n / 4)] <- NA
  d$count[sample(n, n / 4)] <- NA
  d$x[sample(n, n / 10)] <- NA
  list(d = d, tree = tree)
})
network_fill <- function(s, ...) suppressWarnings(suppressMessages(impute(
  s$d, s$tree, log_transform = FALSE, seed = 1L, verbose = FALSE, ...)))
set_weight <- function(fit, w) {
  p <- ncol(fit$X_scaled)
  fit$calibrated_gates[] <- fit$r_cal_gnn[] <- w
  fit$r_cal_bm[] <- 1 - w
  fit$r_cal_mean[] <- 0
  fit
}

test_that("without network weight a trait has exactly the fills and intervals of gnn = FALSE", {
  skip_if_no_libtorch()
  withr::local_options(pigauto.device = "cpu")
  s <- network_table(80L)
  off <- network_fill(s)$prediction
  r <- network_fill(s, gnn = TRUE, epochs = 2L)
  same <- predict(set_weight(r$fit, 0))
  for (slot in c("imputed", "se", "interval_lower", "interval_upper", "interval_method", "se_note")) {
    expect_identical(same[[slot]], off[[slot]], label = slot)
  }
  expect_identical(unname(same$interval_method), rep("se", 3L))
  # One width for each trait remains on request.
  one <- network_fill(s, gnn = TRUE, epochs = 2L, interval_method = "conformal")$prediction
  expect_identical(unname(one$interval_method), rep("conformal", 3L))
})

test_that("few measured values give no interval, as with gnn = FALSE", {
  skip_if_no_libtorch()
  withr::local_options(pigauto.device = "cpu")
  s <- network_table(60L)
  s$d$rare <- NA_real_
  s$d$rare[1:4] <- c(1, 3, 2, 5)
  off <- network_fill(s)$prediction
  on <- network_fill(s, gnn = TRUE, epochs = 2L)$prediction
  expect_true(all(is.na(off$interval_lower[, "rare"]) == is.na(on$interval_lower[, "rare"])))
  expect_match(on$se_note, "fewer than 5 values")
})

test_that("with several rows per species a trait without weight has the row SE", {
  skip_if_no_libtorch()
  withr::local_options(pigauto.device = "cpu")
  s <- network_table(50L)
  d <- s$d[rep(1:50, each = 3), 1:2]
  d$species <- rep(rownames(s$d), each = 3)
  withr::with_seed(1, d[1:2] <- lapply(d[1:2], function(v) v + stats::rnorm(150, sd = 0.3)))
  rownames(d) <- NULL
  s$d <- d
  off <- network_fill(s, species_col = "species")$prediction
  on <- predict(set_weight(network_fill(s, species_col = "species", gnn = TRUE, epochs = 2L)$fit, 0))
  expect_identical(on$interval_method, off$interval_method)
  expect_equal(on$interval_lower, off$interval_lower)
})

test_that("with network weight the width follows the SE of the gap", {
  skip_if_no_libtorch()
  withr::local_options(pigauto.device = "cpu")
  s <- network_table(200L)
  # A whole group without y: its gaps are far from any measured relative.
  parts <- ape::prop.part(s$tree)
  group <- s$tree$tip.label[parts[[which(lengths(parts) >= 15 & lengths(parts) <= 60)[1L]]]]
  s$d[group, "y"] <- NA
  fit <- set_weight(network_fill(s, gnn = TRUE, epochs = 20L)$fit, 0.5)
  k <- fit$conformal_per_se[, "y"]
  expect_true(all(is.finite(k)))
  p <- predict(fit)
  expect_identical(p$interval_method[["y"]], "conformal_se")
  expect_output(print(p), "Conformal 95% intervals")
  expect_no_match(.model_lines(list(fit = fit, prediction = p)), "one width")
  gap <- rownames(s$d)[is.na(s$d$y)]
  half <- ((p$interval_upper - p$interval_lower) / 2)[gap, "y"] /
    .widen_beyond(p$beyond_range[gap, "y"])
  sd_y <- fit$trait_map[[which(names(s$d) == "y")]]$sd
  se <- fit$baseline_full$se[gap, "y"]
  expect_equal(half, k[["q"]] * pmax(se, k[["least"]]) * sd_y, ignore_attr = TRUE)
  expect_gt(mean(half[gap %in% group]), mean(half[!gap %in% group]))
  # evaluate() scores the limits of predict() at the test cells.
  scored <- predict(fit, evaluation = TRUE)
  test <- fit$splits$test_idx
  row <- (test - 1L) %% 200L + 1L
  j <- match("y", colnames(fit$X_scaled))
  row <- row[(test - 1L) %/% 200L + 1L == j]
  truth <- fit$X_scaled[row, "y"] * sd_y + fit$trait_map[[j]]$mean
  inside <- mean(truth >= scored$interval_lower[row, "y"] & truth <= scored$interval_upper[row, "y"])
  e <- suppressWarnings(evaluate(fit))
  expect_equal(e$value[e$method == "pigauto" & e$trait == "y" & e$metric == "interval_coverage_95"], inside)
})

test_that("the factor per SE has guards", {
  tm <- list(list(name = "a", type = "continuous", latent_cols = 1L))
  path <- c(a = "two_part")
  r <- matrix(1:40 / 10)
  se <- matrix(2, 40, 1)
  all_in <- matrix(TRUE, 40, 1)
  k <- .conformal_per_se(tm, r, se, all_in, path)
  expect_equal(k["q", "a"], conformal_rank_score(r[, 1] / 2, 0.95))
  se[36:40] <- 1e-9
  expect_equal(.conformal_per_se(tm, r, se, all_in, path)["q", "a"], 3.9 / 0.2)
  few <- matrix(1:40 <= 19)
  expect_true(all(is.na(.conformal_per_se(tm, r, se, few, path))))
  expect_true(all(is.na(.conformal_per_se(tm, r, se, all_in, c(a = "older")))))
})

test_that("a table with one trait keeps an interval for each gap", {
  skip_if_no_libtorch()
  withr::local_options(pigauto.device = "cpu")
  s <- network_table()
  x <- data.frame(x = ifelse(is.na(s$d$x), 0, s$d$x), row.names = rownames(s$d))
  s$d <- s$d["y"]
  fit <- network_fill(s, covariates = x, gnn = TRUE, epochs = 2L)$fit
  p <- predict(set_weight(fit, 0.5))
  expect_identical(unname(p$interval_method), "conformal_se")
  gap <- is.na(s$d$y)
  expect_gt(diff(range((p$interval_upper - p$interval_lower)[gap, 1L])), 1e-6)
})

test_that("limits of counts are whole numbers with network weight too", {
  skip_if_no_libtorch()
  withr::local_options(pigauto.device = "cpu")
  s <- network_table()
  p <- predict(set_weight(network_fill(s, gnn = TRUE, epochs = 2L)$fit, 0.5))
  gap <- is.na(s$d$count)
  expect_identical(p$interval_method[["count"]], "conformal_se")
  low <- p$interval_lower[gap, "count"]; high <- p$interval_upper[gap, "count"]
  expect_equal(low, round(low)); expect_equal(high, round(high))
  expect_true(all(p$imputed$count[gap] >= low & p$imputed$count[gap] <= high))
})

test_that("several networks can be averaged without held-out cells", {
  skip_if_no_libtorch()
  withr::local_options(pigauto.device = "cpu")
  s <- network_table(80L)
  r <- network_fill(s, gnn = TRUE, gnn_fits = 2L, missing_frac = 0, epochs = 2L)
  expect_length(r$fit$networks, 2L)
  expect_false(anyNA(r$completed$data$y))
})

test_that("with several rows per species, a species without a measured row gets at least the width of the joint model", {
  skip_on_cran(); skip_if_not_installed("torch"); skip_if_not(torch::torch_is_installed())
  set.seed(5)
  n <- 60L; tree <- ape::rphylo(n, 1, 0)
  u <- drop(t(chol(stats::cov2cor(ape::vcv(tree)))) %*% rnorm(n))
  sp <- rep(seq_len(n), each = 4L); x <- rnorm(4L * n)
  d <- data.frame(species = tree$tip.label[sp], x = x, y = 0.8 * (x^2 - 1) + 2 * u[sp] + 0.3 * rnorm(4L * n))
  bare <- sp %in% 1:12; d$y[bare] <- NA; d$y[sample(which(!bare), 15L)] <- NA
  run <- function(gnn) suppressMessages(suppressWarnings(impute(
    d, tree, species_col = "species", gnn = gnn, seed = 1L, log_transform = FALSE, verbose = FALSE)))
  net <- run(TRUE); plain <- run(FALSE)
  skip_if_not(net$fit$calibrated_gates[["y"]] > 0)
  half <- function(r) (r$prediction$interval_upper[, "y"] - r$prediction$interval_lower[, "y"]) / 2
  expect_true(all(half(net)[bare] >= half(plain)[bare] * 0.999))
  other <- is.na(d$y) & !bare
  expect_lt(mean(half(net)[other]), mean(half(net)[bare]))
})

test_that("missing_frac = 0 also gives intervals to a trait that the network helps to fill", {
  skip_on_cran(); skip_if_not_installed("torch"); skip_if_not(torch::torch_is_installed())
  set.seed(11)
  n <- 120L; tree <- ape::rphylo(n, 1, 0); x <- rnorm(n)
  d <- data.frame(x = x, y = x^2 + 0.3 * rnorm(n), row.names = tree$tip.label)
  d$y[sample(n, 30L)] <- NA
  r <- suppressMessages(suppressWarnings(impute(d, tree, gnn = TRUE, missing_frac = 0, log_transform = FALSE, seed = 1L, verbose = FALSE)))
  skip_if_not(r$fit$calibrated_gates[["y"]] > 0)
  expect_false(anyNA(r$prediction$interval_lower[is.na(d$y), "y"]))
})

test_that("a composition also needs a gain of more than one standard error", {
  set.seed(2); n <- 60L
  Y <- matrix(rnorm(n * 3L), n); mu <- Y + matrix(rnorm(n * 3L), n); delta <- Y + 0.75 * (mu - Y)
  tm <- list(list(name = "comp", type = "multi_proportion", latent_cols = 1:3, levels = c("a", "b", "c")))
  weight <- function(b) suppressWarnings(calibrate_gates(
    trait_map = tm, mu_cal = mu, delta_cal = delta, X_truth_r = Y, val_mask_mat = matrix(TRUE, n, 3L),
    gate_grid = seq(0, 0.8, 0.1), gate_cap = 0.8, seed = 1L, safety_floor = FALSE, bound_se = b))$r_cal_gnn[[1L]]
  expect_gt(weight(1), 0)
  expect_identical(weight(1e6), 0)
})
