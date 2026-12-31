# The network must learn a curve between measured columns, whether the
# predictor is entered as a trait or as a covariate, without reading the cell
# it predicts.

curve_data <- function(n = 200L, seed = 970900L) {
  withr::local_seed(seed)
  tree <- ape::rphylo(n, 1, 0)
  x <- stats::rnorm(n)
  y <- 0.8 * (x^2 - 1) / sqrt(2) + 0.6 * stats::rnorm(n)
  gap <- stats::runif(n) < 0.3
  df <- data.frame(x = x, y = ifelse(gap, NA, y), row.names = tree$tip.label)
  list(df = df, tree = tree, gap = gap, y = y)
}
curve_fit <- function(d, as_covariate = FALSE, epochs = 500L, ...) {
  traits <- if (as_covariate) d$df["y"] else d$df
  covariates <- if (as_covariate) d$df["x"] else NULL
  suppressWarnings(suppressMessages(impute(
    traits, d$tree, covariates = covariates, log_transform = FALSE, gnn = TRUE,
    epochs = epochs, seed = 1L, verbose = FALSE, ...)))$fit
}
only_network <- function(fit, trait = "y", ...) {
  j <- match(trait, colnames(fit$X_scaled))
  fit$calibrated_gates[j] <- 1
  fit$r_cal_bm[j] <- 0
  fit$r_cal_gnn[j] <- 1
  predict(fit, ...)$imputed[[trait]]
}
rmse_gaps <- function(fill, d, fit) {
  fill <- fill[match(rownames(d$df), fit$species_names)]
  sqrt(mean((fill[d$gap] - d$y[d$gap])^2))
}

test_that("the order of the traits and covariates does not matter", {
  skip_if_no_libtorch()
  withr::local_options(pigauto.device = "cpu")
  d <- curve_data(60L)
  set.seed(5)
  d$df$k <- factor(sample(c("a", "b", "c"), 60L, TRUE))
  cov <- data.frame(v = rnorm(60), a = rnorm(60), row.names = rownames(d$df))
  fill <- function(df, cov) {
    suppressWarnings(suppressMessages(impute(
      df, d$tree, covariates = cov, gnn = TRUE, epochs = 60L, warmup_epochs = 5L,
      log_transform = FALSE, seed = 3, verbose = FALSE)))
  }
  one <- fill(d$df, cov)
  two <- fill(d$df[rev(names(d$df))], cov[c("a", "v")])
  # The networks alone: a closed gate would hide a difference. Rounding in the
  # baseline leaves about 0.0003.
  expect_equal(only_network(two$fit), only_network(one$fit), tolerance = 0.01)
  expect_equal(two$completed$k, one$completed$k)
})

test_that("the network learns a curve from a trait or from a covariate", {
  skip_if_no_libtorch()
  withr::local_options(pigauto.device = "cpu")
  d <- curve_data()
  line  <- stats::lm(y ~ x, d$df)
  curve <- stats::lm(y ~ x + I(x^2), d$df)
  e <- function(m) sqrt(mean((stats::predict(m, d$df)[d$gap] - d$y[d$gap])^2))
  halfway <- (e(line) + e(curve)) / 2
  trait <- curve_fit(d)
  covariate <- curve_fit(d, as_covariate = TRUE)
  expect_lt(rmse_gaps(only_network(trait), d, trait), halfway)
  expect_lt(rmse_gaps(only_network(covariate), d, covariate), halfway)
})

test_that("training baselines are out of fold", {
  d <- curve_data(60L)
  pd <- preprocess_traits(d$df, d$tree, log_transform = FALSE)
  spl <- make_missing_splits(pd$X_scaled, seed = 1, trait_map = pd$trait_map)
  base <- fit_baseline(pd, d$tree, splits = spl)
  held <- c(spl$val_idx, spl$test_idx)
  train <- setdiff(which(!is.na(pd$X_scaled)), held)
  expect_equal(base$mu[train], pd$X_scaled[train], ignore_attr = TRUE)
  mu <- .crossfit_baseline_mu(pd, d$tree, base, spl, seed = 1L)
  expect_gt(min(abs(mu[train] - pd$X_scaled[train])), 0)
  # Validation and test cells too.
  expect_gt(min(abs(mu[held] - pd$X_scaled[held])), 0)
  expect_false(anyNA(attr(mu, "fold")[c(train, spl$val_idx)]))
  # Test cells take part in impute() only.
  expect_true(all(is.na(attr(mu, "fold")[spl$test_idx])))
  used <- .crossfit_baseline_mu(pd, d$tree, base, spl, seed = 1L, train_on_test = TRUE)
  expect_false(anyNA(attr(used, "fold")[c(train, held)]))
  expect_gt(min(abs(used[held] - pd$X_scaled[held])), 0)
  # A cell's own value never reaches its own out-of-fold mean.
  one <- train[1L]
  pd2 <- pd
  pd2$X_scaled[one] <- pd2$X_scaled[one] + 5
  route <- base
  mu2 <- .crossfit_baseline_mu(pd2, d$tree, route, spl, seed = 1L)
  expect_equal(mu2[one], mu[one])
})

test_that("no choice inside an out-of-fold baseline reads the hidden value", {
  # An ordered trait has two methods, and the fit chose one by the error on the
  # cells it was given as validation cells.
  withr::local_seed(2)
  n <- 60L
  tree <- ape::rphylo(n, 1, 0)
  z <- t(chol(ape::vcv(tree, corr = TRUE))) %*% matrix(stats::rnorm(2 * n), n)
  y <- cut(0.7 * z[, 1] + 0.7 * z[, 2], c(-Inf, -0.5, 0.5, Inf), labels = 1:3,
           ordered_result = TRUE)
  pd <- preprocess_traits(data.frame(x = z[, 1], y = y, row.names = tree$tip.label),
                          tree, log_transform = FALSE)
  spl <- make_missing_splits(pd$X_scaled, seed = 2, trait_map = pd$trait_map)
  base <- fit_baseline(pd, tree, splits = spl, seed = 2)
  mean_of <- function(pd) .crossfit_baseline_mu(pd, tree, base, spl, seed = 2)
  before <- mean_of(pd)
  ends <- range(pd$X_scaled[, "y"], na.rm = TRUE)
  train <- setdiff(seq_len(n), c(spl$val_idx, spl$test_idx) - n)
  moved <- vapply(train[1:20], function(i) {
    other <- pd
    other$X_scaled[i, "y"] <- ends[1L + (pd$X_scaled[i, "y"] <= 0)]
    abs(mean_of(other)[i, "y"] - before[i, "y"])
  }, 0)
  expect_lt(max(moved), 1e-8)
})

test_that("fold fits of the joint model keep the covariances with threshold traits only", {
  withr::local_options(pigauto.joint_model = "two_part")
  d <- curve_data(60L)
  d$df$g <- factor(ifelse(d$df[[1]] > 0, "a", "b"))
  used <- integer(0)
  real <- .joint_pmm_tree
  local_mocked_bindings(.joint_pmm_tree = function(..., iter_max = 500L) {
    used <<- c(used, iter_max)
    real(..., iter_max = iter_max)
  })
  searches <- function(df) {
    pd <- suppressMessages(preprocess_traits(df, d$tree, log_transform = FALSE))
    spl <- make_missing_splits(pd$X_scaled, seed = 1, trait_map = pd$trait_map)
    base <- fit_baseline(pd, d$tree, splits = spl)
    used <<- integer(0)
    mu <- .crossfit_baseline_mu(pd, d$tree, base, spl, seed = 1)
    expect_true(all(is.finite(mu)))
    used
  }
  expect_equal(searches(d$df), rep(0L, 5))
  expect_equal(searches(d$df[1:2]), rep(500L, 5))
})

test_that("the network stands on the joint model unless asked otherwise", {
  skip_if_no_libtorch()
  withr::local_options(pigauto.device = "cpu", pigauto.joint_model = NULL, pigauto.mar_shift = NULL)
  d <- curve_data(60L)
  seen <- list()
  real <- .fit_baseline_dispatch
  local_mocked_bindings(.fit_baseline_dispatch = function(...) {
    out <- real(...)
    seen[[length(seen) + 1L]] <<- out$joint_model %||% "older"
    out
  })
  models <- function(...) {
    seen <<- list()
    fit <- curve_fit(d, epochs = 2L, ...)
    rule <<- fit$interval_method
    unlist(seen)
  }
  rule <- NULL
  # held out, refitted to all values, and one per fold
  expect_identical(models(), rep("two_part", 7L))
  expect_identical(rule, "se")
  expect_identical(models(trait_model = "older"), rep("older", 7L))
  expect_identical(rule, "conformal")
  expect_identical(models(network = "legacy", warmup_epochs = 1L), "older")
  expect_identical(rule, "conformal")
})

test_that("the cell being predicted is hidden and a closed gate gives the baseline", {
  skip_if_no_libtorch()
  withr::local_options(pigauto.device = "cpu")
  d <- curve_data(60L)
  fit <- suppressWarnings(curve_fit(d, epochs = 20L, n_gnn_layers = 1L))
  held <- c(fit$splits$val_idx, fit$splits$test_idx)
  other <- fit
  other$X_scaled[held] <- other$X_scaled[held] + 100
  expect_equal(only_network(fit, evaluation = TRUE),
               only_network(other, evaluation = TRUE))
  p <- ncol(fit$X_scaled)
  fit$calibrated_gates <- fit$r_cal_gnn <- rep(0, p)
  fit$r_cal_bm <- rep(1, p)
  expect_equal(predict(fit)$imputed_latent, fit$baseline_full$mu,
               tolerance = 1e-6, ignore_attr = TRUE)
  expect_equal(predict(fit, evaluation = TRUE)$imputed_latent, fit$baseline$mu,
               tolerance = 1e-6, ignore_attr = TRUE)
})

test_that("out-of-fold network predictions never see the cell they predict", {
  skip_if_no_libtorch()
  withr::local_options(pigauto.device = "cpu")
  set.seed(5)
  X <- matrix(rnorm(80), 40, 2)
  # Different folds within a row, so each cell can inform the other.
  fold <- cbind(rep_len(1:5, 40), rep_len(c(2:5, 1L), 40))
  fold[c(3, 50)] <- NA # two cells that are not training cells
  trait_map <- lapply(1:2, function(j) {
    list(name = letters[j], type = "continuous", latent_cols = j)
  })
  val <- matrix(FALSE, 40, 2)
  val[c(10, 55)] <- TRUE
  # (these columns are noise, so that by itself no network would read anything)
  local_mocked_bindings(.useful_columns = function(Y, X, seen, of, skip, ...) seq_len(max(of)) != skip)
  oof <- function(X, target = X) {
    set.seed(1)
    torch::torch_manual_seed(1)
    tt <- function(x) torch::torch_tensor(x, dtype = torch::torch_float())
    .fit_column_nets(
      function() ColumnGraphNet(input_dim = 2L, hidden_dim = 8L,
                                n_user_cov = 0L, n_gnn_layers = 0L,
                                n_heads = 1L, ffn_mult = 1L, dropout = 0),
      t_X = tt(X), t_loss = tt(target),
      t_mu = tt(matrix(0, 40, 2)), fold = fold, val = val,
      measured = !is.na(X), trait_map = trait_map,
      t_coords = NULL, t_adj = NULL, t_obs_to_sp = NULL, t_D_sq = NULL,
      t_covariates = NULL, epochs = 15L, lr = 0.01, weight_decay = 0,
      warmup_epochs = 0L, corruption_rate = 0.5, lambda_shrink = 0,
      clip_norm = 1, eval_every = 100L, device = torch::torch_device("cpu"))$delta
  }
  before <- oof(X)
  expect_identical(is.na(before), is.na(fold))
  X[7, 2] <- X[7, 2] + 5
  after <- oof(X)
  expect_equal(after[7, 2], before[7, 2], tolerance = 1e-6)
  expect_gt(abs(after[7, 1] - before[7, 1]), 1e-4)
  # Validation cells are hidden when predicted and never a training target.
  X[10, 1] <- X[10, 1] + 5
  expect_equal(oof(X)[10, 1], after[10, 1], tolerance = 1e-1)
  target <- X
  target[val] <- 99
  expect_equal(oof(X, target), oof(X))
})

test_that("in impute() test cells train the networks but not their own score", {
  skip_if_no_libtorch()
  withr::local_options(pigauto.device = "cpu")
  d <- curve_data(60L)
  pd <- preprocess_traits(d$df, d$tree, log_transform = FALSE)
  spl <- make_missing_splits(pd$X_scaled, seed = 1, trait_map = pd$trait_map)
  attr(spl, "train_on_test") <- TRUE   # (as impute() does)
  graph <- build_phylo_graph(d$tree)
  base <- fit_baseline(pd, d$tree, splits = spl)
  fit <- suppressWarnings(suppressMessages(fit_pigauto(
    pd, d$tree, splits = spl, graph = graph, baseline = base, gnn = TRUE,
    epochs = 60L, warmup_epochs = 5L, seed = 1, verbose = FALSE)))
  adjust <- fit$model_config$test_adjust
  expect_length(adjust, length(spl$test_idx))
  # The score uses the network that never saw the cell, not the mean of five.
  j <- 2L # y
  fit$r_cal_bm[j] <- 0
  fit$r_cal_gnn[j] <- fit$calibrated_gates[j] <- 1
  in_y <- spl$test_idx > 60L
  test <- spl$test_idx[in_y]
  scored <- predict(fit, evaluation = TRUE)$imputed_latent[test]
  expect_equal(scored, unname(base$mu[test] + adjust[in_y]), tolerance = 1e-5)
  fit$model_config$test_adjust <- NULL
  mean_of_five <- predict(fit, evaluation = TRUE)$imputed_latent[test]
  expect_gt(max(abs(mean_of_five - scored)), 0.01)
})

test_that("in impute() a held-out trait of a row does not help to score another", {
  skip_if_no_libtorch()
  withr::local_options(pigauto.device = "cpu")
  d <- curve_data(100L)
  pd <- preprocess_traits(d$df, d$tree, log_transform = FALSE)
  n <- nrow(pd$X_scaled)
  both <- 1:25                          # x and y of these rows are test cells
  held <- function(rows) { i <- c(rows, rows + n); i[!is.na(pd$X_scaled[i])] }
  spl <- list(val_idx = held(26:45), test_idx = held(both))
  attr(spl, "train_on_test") <- TRUE
  fit <- suppressWarnings(suppressMessages(fit_pigauto(
    pd, d$tree, splits = spl, gnn = TRUE, epochs = 200L, seed = 1, verbose = FALSE)))
  expect_gt(fit$r_cal_gnn[2L], 0)       # (the network has learned the curve)
  rmse <- function(z) sqrt(mean((z - pd$X_scaled)[both, 2L]^2, na.rm = TRUE))
  expect_gt(rmse(suppressMessages(predict(fit, evaluation = TRUE))$imputed_latent), 0.85 * rmse(fit$baseline$mu))
})

test_that("a low gate_cap gives no warning with the default network", {
  skip_if_no_libtorch()
  withr::local_options(pigauto.device = "cpu")
  d <- curve_data(60L)
  pd <- preprocess_traits(d$df, d$tree, log_transform = FALSE)
  said <- character()
  fit <- withCallingHandlers(
    fit_pigauto(pd, d$tree, gnn = TRUE, gate_cap = 0.05, epochs = 2L, seed = 1, verbose = FALSE),
    warning = function(w) { said <<- c(said, conditionMessage(w)); invokeRestart("muffleWarning") })
  expect_false(any(grepl("NaN", said)))
  expect_true(all(fit$r_cal_gnn <= 0.05))
})

test_that("without impute() no hidden test value reaches a prediction, a weight or an interval", {
  skip_if_no_libtorch()
  withr::local_options(pigauto.device = "cpu")
  d <- curve_data(60L)
  pd <- preprocess_traits(d$df, d$tree, log_transform = FALSE)
  hidden <- 1:12                       # whole species, all traits
  test <- as.integer(outer(hidden, (seq_len(ncol(pd$X_scaled)) - 1L) * 60L, `+`))
  spl <- list(val_idx = 13:20 + 60L, test_idx = test)
  run <- function(pd) {
    fit <- suppressWarnings(suppressMessages(fit_pigauto(
      pd, d$tree, splits = spl, gnn = TRUE, epochs = 20L, warmup_epochs = 2L, seed = 1, verbose = FALSE)))
    list(latent = suppressMessages(predict(fit, evaluation = TRUE))$imputed_latent,
         weight = fit$r_cal_gnn, width = fit$conformal_per_se, scores = fit$conformal_scores)
  }
  other <- pd
  other$X_scaled[test] <- -3 * pd$X_scaled[test] + 1
  expect_equal(run(other), run(pd), tolerance = 1e-5)
})

test_that("random draws carry the error of the network", {
  skip_if_no_libtorch()
  withr::local_options(pigauto.device = "cpu")
  d <- curve_data(200L)
  mi <- suppressWarnings(suppressMessages(multi_impute(
    d$df, d$tree, m = 40L, draws_method = "mc_dropout", log_transform = FALSE,
    gnn = TRUE, epochs = 300L, seed = 1, verbose = FALSE)))
  y <- vapply(mi$datasets, function(x) x[rownames(d$df), "y"], numeric(200))
  s <- mi$data$trait_map[[2L]]$sd
  err <- mi$fit$model_config$network_error
  expect_gt(mi$fit$r_cal_gnn[2L], 0)
  expect_equal(apply(y[!d$gap, ], 1, stats::sd), rep(0, sum(!d$gap)))
  spread <- mean(apply(y[d$gap, ], 1, stats::sd))
  expect_gt(spread, 0.95 * err[2L] * s)
  expect_lt(spread, 1.3 * err[2L] * s)
  e <- abs(rowMeans(y) - d$y)[d$gap]
  expect_gt(mean(e < 1.96 * apply(y[d$gap, ], 1, stats::sd)), 0.88)
})

test_that("the cells of a row get different folds and half of the rows hide one trait", {
  trait_map <- lapply(1:3, function(j) list(latent_cols = j))
  measured <- matrix(TRUE, 200, 3)
  measured[1:20, 2] <- FALSE
  withr::local_seed(1)
  fold <- .column_folds(measured, trait_map, 5L)
  expect_identical(!is.na(fold), measured)
  expect_true(all(apply(fold, 1, function(x) !anyDuplicated(stats::na.omit(x)))))
  expect_true(all(table(fold) > 60))
  hidden <- rowSums(.column_hide(20000L, 3L, trait_map, 0.55))
  expect_equal(mean(hidden == 1), 0.5 + 0.5 * stats::dbinom(1, 3, 0.55),
               tolerance = 0.03)
  # One trait: the corruption rate alone decides.
  expect_equal(mean(.column_hide(20000L, 1L, trait_map[1], 0.55)), 0.55,
               tolerance = 0.03)
})

test_that("gaps are filled by the mean of the fold networks", {
  skip_if_no_libtorch()
  withr::local_options(pigauto.device = "cpu")
  fit <- suppressWarnings(curve_fit(curve_data(60L), epochs = 20L))
  expect_equal(fit$model_config$n_nets, 5L)
  # Without the bound, which applies to the mean and not to each network.
  for (b in c("adjust_low", "adjust_high")) {
    fit$model_state[[b]] <- fit$model_state[[b]] * Inf
  }
  one <- function(k) {
    f <- fit
    for (i in 1:5) {
      own <- grep(sprintf("^nets\\.%d\\.", i - 1L), names(f$model_state), value = TRUE)
      from <- sub("^nets\\.\\d+", sprintf("nets.%d", k - 1L), own)
      f$model_state[own] <- fit$model_state[from]
    }
    only_network(f)
  }
  each <- vapply(1:5, one, numeric(60))
  expect_gt(min(apply(each, 1, stats::sd)), 0)
  expect_equal(unname(only_network(fit)), unname(rowMeans(each)), tolerance = 1e-5)
})

test_that("the networks cannot move a gap much further than any measured cell", {
  mu <- matrix(0, 4, 3)
  delta <- cbind(c(-1, 2, NA, 0.5), c(1, 2, 3, 4), NA_real_)
  expect_equal(.adjust_limits(delta, mu), cbind(c(-1.5, 3), c(0, 6), c(0, 0)))

  skip_if_no_libtorch()
  withr::local_options(pigauto.device = "cpu")
  # y is measured only where x is below 0; the gaps go far beyond.
  withr::local_seed(1)
  tree <- ape::rphylo(80L, 1, 0)
  x <- c(stats::runif(60, -2, 0), seq(1, 30, length.out = 20))
  y <- 2 * x + stats::rnorm(80, sd = 0.1)
  y[61:80] <- NA
  d <- data.frame(x = x, y = y, row.names = tree$tip.label)
  fit <- suppressWarnings(impute(d, tree, log_transform = FALSE, epochs = 60L,
                                 verbose = FALSE, seed = 1, gnn = TRUE)$fit)
  j <- match("y", colnames(fit$X_scaled))
  high <- as.numeric(fit$model_state$adjust_high)[j]
  expect_gt(high, 0)
  fit$r_cal_bm[j] <- 0
  fit$r_cal_gnn[j] <- fit$calibrated_gates[j] <- 1
  move <- predict(fit)$imputed_latent[, j] - fit$baseline_full$mu[, j]
  expect_lte(max(move), high + 1e-5)
})

test_that("the gate opens only for a gain above its standard error", {
  gate <- function(gain, bound_se, cluster = NULL) {
    set.seed(1)
    n <- 60L
    truth <- matrix(stats::rnorm(n), n, 1)
    mu <- truth + 1
    delta <- truth + 1 - gain
    calibrate_gates(
      trait_map = list(list(name = "y", type = "continuous", latent_cols = 1L)),
      mu_cal = mu, delta_cal = delta, X_truth_r = truth,
      val_mask_mat = matrix(TRUE, n, 1), gate_grid = seq(0, 0.8, 0.1),
      gate_cap = 0.8, gate_method = "cv_folds", seed = 1L,
      bound_se = bound_se, cluster = cluster)$r_cal_gnn
  }
  steady <- rep(0.3, 60)
  # All of the gain comes from one species.
  lucky <- rep(0, 60)
  lucky[1:12] <- 1
  species <- c(rep(1L, 12), 2:49)
  expect_gt(gate(steady, 1), 0)
  expect_gt(gate(lucky, 1), 0)
  expect_gt(gate(lucky, 0, species), 0)
  expect_equal(gate(lucky, 1.5, species), 0)
  expect_gt(gate(lucky, 1.5), 0)
})

test_that("traits with few validation cells also use training cells for intervals", {
  skip_if_no_libtorch()
  withr::local_options(pigauto.device = "cpu")
  used <- list()
  real <- compute_conformal_scores
  local_mocked_bindings(compute_conformal_scores = function(..., val_mask_mat) {
    used[[length(used) + 1L]] <<- colSums(val_mask_mat)
    real(..., val_mask_mat = val_mask_mat)
  })
  d <- curve_data(60L)
  fit <- curve_fit(d, epochs = 2L)
  measured <- !is.na(fit$X_scaled)
  measured[fit$splits$test_idx] <- FALSE
  expect_equal(used[[1L]], colSums(measured), ignore_attr = TRUE)
  suppressWarnings(curve_fit(d, epochs = 2L, conformal_split_val = TRUE))
  expect_lt(max(used[[2L]]), 20)
})

test_that("repeated rows get a graph layer, single rows do not", {
  skip_if_no_libtorch()
  withr::local_options(pigauto.device = "cpu")
  withr::local_seed(3)
  tree <- ape::rphylo(20L, 1, 0)
  one <- data.frame(y = rnorm(20), row.names = tree$tip.label)
  many <- data.frame(species = rep(tree$tip.label, each = 3), y = rnorm(60))
  layers <- function(pd) {
    fit <- fit_pigauto(pd, tree, gnn = TRUE, epochs = 2L, verbose = FALSE,
                       predict_method = "per_column", seed = 1)
    fit$model_config$n_gnn_layers
  }
  expect_equal(layers(preprocess_traits(one, tree)), 0L)
  expect_equal(layers(preprocess_traits(many, tree, species_col = "species")), 1L)
})

test_that("every baseline of a fit gets the caller's baseline settings", {
  skip_if_no_libtorch()
  withr::local_options(pigauto.device = "cpu")
  withr::local_seed(3L)
  tree <- ape::rphylo(30L, 1, 0)
  df <- data.frame(species = rep(tree$tip.label, each = 2L),
                   x = stats::rnorm(60L),
                   b = factor(sample(c("no", "yes"), 60L, TRUE)))
  df$x[1:6] <- NA
  seen <- list()
  real <- .fit_baseline_dispatch
  local_mocked_bindings(.fit_baseline_dispatch = function(...) {
    a <- list(...)
    seen[[length(seen) + 1L]] <<- a[c("multi_obs_aggregation", "em_iterations",
                                      "em_tol", "em_offdiag")]
    real(...)
  })
  suppressWarnings(suppressMessages(impute(
    df, tree, species_col = "species", gnn = TRUE, epochs = 2L, seed = 1L,
    multi_obs_aggregation = "soft", em_iterations = 1L, em_tol = 0.01,
    verbose = FALSE)))
  # held out, refitted to all values, and one per fold
  expect_length(seen, 7L)
  for (a in seen) {
    expect_identical(a$multi_obs_aggregation[1L], "soft")
    expect_identical(as.integer(a$em_iterations), 1L)
    expect_identical(a$em_tol, 0.01)
    expect_false(a$em_offdiag)
  }
})

test_that("epochs default to 500 and an explicit value is kept", {
  expect_identical(.default_epochs(NULL, legacy = 2000L), 500L)
  expect_identical(.default_epochs("columns", legacy = 2000L), 500L)
  expect_identical(.default_epochs("legacy", legacy = 2000L), 2000L)
  skip_if_no_libtorch()
  withr::local_options(pigauto.device = "cpu")
  used <- integer()
  real <- fit_pigauto
  local_mocked_bindings(fit_pigauto = function(..., epochs) {
    used <<- c(used, epochs)
    real(..., epochs = 2L)
  })
  d <- curve_data(40L)
  run <- function(...) suppressWarnings(suppressMessages(
    impute(d$df, d$tree, gnn = TRUE, seed = 1L, verbose = FALSE, ...)))
  run()
  run(epochs = 7L)
  expect_identical(used, c(500L, 7L))
})

test_that("the shared network fills each tree from a baseline of all values", {
  skip_if_no_libtorch()
  withr::local_options(pigauto.device = "cpu")
  d <- curve_data(40L)
  trees <- structure(list(d$tree, d$tree), class = "multiPhylo")
  held <- list()
  real <- .fit_baseline_dispatch
  local_mocked_bindings(.fit_baseline_dispatch = function(..., splits) {
    held[[length(held) + 1L]] <<- is.null(splits)
    real(..., splits = splits)
  })
  suppressWarnings(suppressMessages(multi_impute_trees(
    d$df, trees, m_per_tree = 2L, gnn = TRUE, epochs = 2L, seed = 1L,
    verbose = FALSE, draws_method = "mc_dropout")))
  # the last two: one for each tree
  expect_identical(utils::tail(held, 2L), list(TRUE, TRUE))
  expect_length(held, 9L)
})

test_that("with repeated rows the out-of-fold baseline holds the covariate effect of the row", {
  withr::local_options(pigauto.joint_model = "two_part")
  set.seed(4)
  tree <- ape::rphylo(60L, 1, 0)
  species <- rep(tree$tip.label, each = 4L)
  u <- stats::setNames(rnorm(60), tree$tip.label)
  cov <- data.frame(species = species, z = rnorm(240))
  d <- data.frame(species = species, y = u[species] + cov$z + rnorm(240, sd = 0.3))
  d$y[sample(240L, 60L)] <- NA
  data <- suppressMessages(preprocess_traits(d, tree, species_col = "species",
                                             covariates = cov["z"], log_transform = FALSE))
  base <- suppressMessages(fit_baseline(data, tree))
  mu <- .crossfit_baseline_mu(data, tree, base, list(), seed = 1)
  ok <- !is.na(data$X_scaled[, 1L])
  rest <- data$X_scaled[ok, 1L] - mu[ok, 1L]
  expect_lt(abs(stats::cor(rest, data$covariates[ok, 1L])), 0.3)
  # As in the fills: the species value plus the part of the row.
  at_fill <- (base$mu[data$obs_to_species, 1L] + base$row_shift[, 1L])[ok]
  expect_gt(stats::cor(mu[ok, 1L], at_fill), 0.95)
})

test_that("the empty size of a zero count is never read as a measured value", {
  skip_if_no_libtorch()
  withr::local_options(pigauto.device = "cpu")
  d <- curve_data(60L)
  withr::with_seed(3, d$df$cnt <- ifelse(stats::runif(60) < 0.4, 0L, stats::rpois(60, 5) + 1L))
  real <- .fit_column_nets
  delta <- list()
  local_mocked_bindings(.fit_column_nets = function(..., t_X, trait_map) {
    run <- function(x) withr::with_seed(1, {
      torch::torch_manual_seed(1)
      real(..., t_X = x, trait_map = trait_map)
    })
    size <- trait_map[[match("cnt", vapply(trait_map, `[[`, "", "name"))]]$latent_cols[2L]
    zero <- which(d$df[d$tree$tip.label, "cnt"] == 0)
    moved <- t_X$clone()
    moved[zero, size] <- 50
    out <- run(t_X)
    delta <<- list(out$delta, run(moved)$delta)
    out
  })
  suppressWarnings(suppressMessages(impute(
    d$df, d$tree, trait_types = c(cnt = "zi_count"), log_transform = FALSE, gnn = TRUE,
    epochs = 10L, seed = 1L, verbose = FALSE)))
  expect_equal(delta[[1L]], delta[[2L]])
})

test_that("a curved relation is reported only where the network has no weight", {
  d <- curve_data(200L)
  pd <- preprocess_traits(d$df, d$tree, log_transform = FALSE)
  lambda <- c(x = 0, y = 0)
  told <- function(...) testthat::capture_warnings(.warn_curved(pd, d$tree, lambda, ...))
  expect_match(told(), "Curved relation between traits: 'y'.*gnn = TRUE")
  expect_match(told(c(0, 0)), "Curved relation between traits: 'y'.*did not improve")
  expect_no_match(told(c(0, 0)), "gnn = TRUE", fixed = TRUE)
  expect_length(told(c(0, 0.5)), 0L)
  skip_if_no_libtorch()
  withr::local_options(pigauto.device = "cpu")
  notes <- function(epochs) {
    w <- testthat::capture_warnings(r <- suppressMessages(impute(
      d$df, d$tree, log_transform = FALSE, gnn = TRUE, epochs = epochs, seed = 1L, verbose = FALSE)))
    list(said = any(grepl("Curved relation", w)), weight = r$fit$r_cal_gnn[[2L]])
  }
  learned <- notes(500L)
  expect_gt(learned$weight, 0)
  expect_false(learned$said)
  untrained <- notes(1L)
  expect_equal(untrained$weight, 0)
  expect_true(untrained$said)
})
