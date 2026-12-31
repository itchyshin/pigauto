# Which columns each network reads (R/network_inputs.R).

test_that("a column that explains the misses through a curve is found, and unrelated ones are mostly left out", {
  set.seed(1); n <- 250L; X <- matrix(stats::rnorm(n * 10L), n); seen <- matrix(stats::runif(n * 10L) < .8, n)
  curves <- list(function(x) x^2, function(x) tanh(3 * x) - x, exp, function(x) exp(-(x - .5)^2))
  for (f in curves) {
    y <- as.numeric(scale(f(X[, 2]))) + stats::rnorm(n, sd = .7); y[1:60] <- NA
    use <- .useful_columns(cbind(y), X, seen, 1:10, skip = 1L)
    expect_true(use[2]); expect_false(use[1])
  }
  wrong <- replicate(60, sum(.useful_columns(cbind(stats::rnorm(n)), X, seen, 1:10, skip = 1L)))
  # (any column by itself in about 10% of the tables, any pair in about 5%)
  expect_lt(mean(wrong), .6)
})

test_that("two columns that matter only together are found", {
  set.seed(2); n <- 250L; X <- matrix(stats::rnorm(n * 6L), n); y <- X[, 3] * X[, 5] + stats::rnorm(n, sd = .7)
  use <- .useful_columns(cbind(y), X, X < Inf, 1:6, skip = 1L)
  expect_true(all(use[c(3, 5)]))
  expect_false(all(.useful_columns(cbind(y), X, X < Inf, 1:6, skip = 1L, level_pairs = 0, level_steps = 0)[c(3, 5)]))
})

test_that("columns with few values, products with a class, zero-heavy counts and missingness itself are found", {
  set.seed(6); n <- 300L; noise <- matrix(stats::rnorm(n * 3L), n); all_seen <- function(X) X < Inf
  few <- sample(5L, n, TRUE); y <- as.numeric(scale((few - 3)^2)) + stats::rnorm(n, sd = .4)
  expect_true(.useful_columns(cbind(y), cbind(few, noise), all_seen(cbind(few, noise)), 1:4, skip = integer())[1])
  g <- sample(3L, n, TRUE); x <- stats::rnorm(n); y <- x * c(0, 1, -1)[g] + stats::rnorm(n, sd = .5)
  X <- cbind(diag(3)[g, ], x, noise)
  expect_true(all(.useful_columns(cbind(y), X, all_seen(X), c(1L, 1L, 1L, 2:5), skip = integer())[1:2]))
  zero <- stats::runif(n) < .4; X <- cbind(!zero, ifelse(zero, 0, stats::rnorm(n)), noise); seen <- all_seen(X); seen[zero, 2] <- FALSE
  of <- c(1L, 1L, 2:4)
  expect_true(.useful_columns(cbind(2 * zero + stats::rnorm(n)), X, seen, of, skip = integer())[1])
  expect_true(.useful_columns(cbind(X[, 2]^2 + stats::rnorm(n, sd = .5)), X, seen, of, skip = integer())[1])
  gone <- stats::runif(n) < .4; kept <- !gone & stats::runif(n) < .3; y <- cbind(gone + stats::rnorm(n, sd = .5)); empty <- cbind(gone, matrix(FALSE, n, 3L))
  X <- cbind(stats::rnorm(n), noise); seen <- cbind(!gone & !kept, matrix(TRUE, n, 3L))
  expect_true(.useful_columns(y, X, seen, 1:4, skip = integer(), empty = empty)[1])
  # hidden from this network only: that is not used as if the value were missing
  expect_false(.useful_columns(cbind(kept + stats::rnorm(n, sd = .1)), X, seen, 1:4, skip = integer(), level = .001, empty = empty)[1])
})

test_that("with many columns the products are tried for the most promising ones, and quickly", {
  set.seed(7); n <- 400L; X <- matrix(stats::rnorm(n * 120L), n); y <- X[, 70] * X[, 110] + stats::rnorm(n, sd = .5)
  took <- system.time(use <- .useful_columns(cbind(y), X, X < Inf, 1:120, skip = 1L))[["elapsed"]]
  expect_true(all(use[c(70, 110)])); expect_lt(sum(use), 10); expect_lt(took, 10)
})

test_that("whether a hidden count is zero does not change what a fold knows", {
  map <- list(list(type = "zi_count", latent_cols = 1:2), list(type = "continuous", latent_cols = 3L))
  seen <- cbind(c(TRUE, TRUE, FALSE, FALSE, FALSE), c(TRUE, FALSE, FALSE, FALSE, FALSE), TRUE)
  # rows: a count that may be read, a zero that may be read, a hidden count, a hidden zero, a real gap
  empty <- cbind(c(FALSE, FALSE, FALSE, FALSE, TRUE), c(FALSE, TRUE, FALSE, TRUE, TRUE), FALSE)
  known <- .empty_for(empty, seen, map)
  expect_identical(known[, 2L], c(FALSE, TRUE, FALSE, FALSE, TRUE))
  flipped <- empty; flipped[3:4, 2L] <- c(TRUE, FALSE)
  expect_identical(.empty_for(flipped, seen, map), known)
  expect_identical(known[, c(1L, 3L)], empty[, c(1L, 3L)])
})

test_that("a single other column is always read, unless there are too few rows", {
  set.seed(8); X <- matrix(stats::rnorm(200), 100); y <- cbind(stats::rnorm(100))
  expect_identical(.useful_columns(y, X, X < Inf, 1:2, skip = 1L), c(FALSE, TRUE))
  expect_false(any(.useful_columns(y[1:15, , drop = FALSE], X[1:15, ], X[1:15, ] < Inf, 1:2, skip = 1L)))
})

test_that("classes, several latent columns, constant columns and few rows are handled", {
  set.seed(3); n <- 200L; g <- sample(3L, n, TRUE); X <- cbind(diag(3)[g, ], stats::rbinom(n, 1, .5), 7, stats::rnorm(n)); of <- c(1L, 1L, 1L, 2L, 3L, 4L)
  Y <- cbind(g == 2, g == 3) + matrix(stats::rnorm(2 * n), n)
  expect_identical(.useful_columns(Y, X, X < Inf, of, skip = 4L, level = 1e-4, level_pairs = 1e-4), c(TRUE, FALSE, FALSE, FALSE))
  Y[-(1:15), ] <- NA
  expect_false(any(.useful_columns(Y, X, X < Inf, of, skip = 4L)))
  expect_false(any(.useful_columns(Y * NA, X, X < Inf, of, skip = 4L)))
})

test_that("the misses are on the scale of the loss", {
  mu <- matrix(c(-1, 0, 2, 1, 1, 0), 2L)
  p <- exp(mu) / rowSums(exp(mu)); Y <- diag(3)[1:2, ]
  expect_equal(.baseline_misses(Y, mu, list(type = "categorical")), Y - p)
  expect_equal(.baseline_misses(Y[, 1, drop = FALSE], mu[, 1, drop = FALSE], list(type = "binary")), Y[, 1, drop = FALSE] - plogis(mu[, 1, drop = FALSE]))
  expect_equal(.baseline_misses(Y, mu, list(type = "continuous")), Y - mu)
  z <- .baseline_misses(cbind(c(1, 0), c(.4, NA)), mu[, 1:2], list(type = "zi_count"))
  expect_equal(z, cbind(c(1, 0) - plogis(mu[, 1]), c(.4, NA) - mu[, 2]))
})

# A fit's worth of small networks: 120 rows, 5 traits of several types, 2 covariates.
own_case <- function() {
  set.seed(4); torch::torch_manual_seed(4); n <- 120L; p <- 7L
  map <- list(list(name = "a", type = "continuous", latent_cols = 1L), list(name = "b", type = "binary", latent_cols = 2L),
              list(name = "c", type = "categorical", latent_cols = 3:5), list(name = "d", type = "continuous", latent_cols = 6L),
              list(name = "e", type = "continuous", latent_cols = 7L))
  Y <- matrix(stats::rnorm(n * p), n); Y[, 2] <- stats::rbinom(n, 1, .5); Y[, 3:5] <- diag(3)[sample(3L, n, TRUE), ]; Y[, 7] <- Y[, 6]^2 + stats::rnorm(n, sd = .1)
  number <- function(x) torch::torch_tensor(x, dtype = torch::torch_float())
  fold <- .column_folds(matrix(TRUE, n, p), map, 3L); C <- matrix(stats::rnorm(2 * n), n)
  Y[, 1] <- Y[, 1] * .2 + C[, 2]^2
  outside <- lapply(1:3, function(k) fold != k)
  list(new = function() ColumnGraphNet(input_dim = p, hidden_dim = 8L, n_user_cov = 2L, dropout = 0), X = number(Y), mu = number(Y * 0), C = number(C),
       seen = outside, map = map, fold = fold, Y = Y, n = n, p = p)
}

test_that("the joined network answers as the small ones, and reads only what they read", {
  skip_on_cran()
  skip_if_no_libtorch()
  s <- own_case(); own <- .own_networks(s$new, s$X, s$X, s$mu, s$seen, s$seen, s$map, s$C)
  expect_true(all(own$table[, "e", "d"])); expect_true(all(own$table[, "a", 7]))
  expect_false(any(vapply(1:5, function(j) own$table[, j, j], logical(3))))
  torch::with_no_grad(for (net in own$nets) { net$column_out$weight$copy_(torch::torch_randn_like(net$column_out$weight)); net$column_out$bias$add_(.3) })
  joined <- own$join(s$p, torch::torch_device("cpu")); jobs <- which(apply(own$table, 1:2, any), arr.ind = TRUE)
  ask <- function(net, C, seen, X = s$X) { net$eval()
    torch::with_no_grad(as.matrix(net(X, NULL, make_covs_tensor(s$mu, torch::torch_zeros(c(s$n, 1L)), C), NULL, visible = torch::torch_tensor(seen)))) }
  for (k in 1:3) {
    big <- ask(joined[[k]], s$C, s$seen[[k]])
    for (j in 1:5) {
      lc <- s$map[[j]]$latent_cols; m <- which(jobs[, 1] == k & jobs[, 2] == j)
      if (!length(m)) { expect_equal(big[, lc], matrix(0, s$n, s$p)[, lc]); next }
      alone <- ask(own$nets[[m]], s$C * torch::torch_tensor(own$reads_cov[[m]] + 0)$unsqueeze(1L), own$seen[[m]])
      expect_equal(big[, lc], alone[, lc], tolerance = 1e-5)
    }
  }
})

test_that("the columns for a fold are chosen without the cells of that fold", {
  skip_on_cran()
  skip_if_no_libtorch()
  s <- own_case(); first <- .own_networks(s$new, s$X, s$X, s$mu, s$seen, s$seen, s$map, s$C)$table
  Y <- s$Y; Y[s$fold == 1L] <- 99; other <- torch::torch_tensor(Y, dtype = torch::torch_float())
  expect_identical(.own_networks(s$new, other, other, s$mu, s$seen, s$seen, s$map, s$C)$table[1, , ], first[1, , ])
})

test_that("the compiled loop and the loop in R train the small networks alike", {
  skip_on_cran()
  skip_if_no_libtorch()
  s <- own_case()
  code <- sub("< 0.5, one, hide)", "< -1.0, one, hide)", .fast_network_code, fixed = TRUE); unit <- torch::jit_compile(code)
  local_mocked_bindings(.fast_network = function() unit, .column_hide = function(n, p, ...) matrix(FALSE, n, p))
  own <- .own_networks(s$new, s$X, s$X, s$mu, s$seen, s$seen, s$map, s$C)
  slow <- lapply(own$nets, function(net) net$clone(deep = TRUE))
  args <- list(t_X = s$X, t_loss = s$X, t_mu = s$mu, t_covariates = s$C, can_hide = own$can_hide, seen = own$seen, reads_cov = own$reads_cov,
               trait_map = s$map, t_obs_to_sp = NULL, t_D_sq = NULL, rates = rep(.003, 20L), weight_decay = 1e-2, corruption_rate = 0,
               lambda_shrink = .03, clip_norm = 1, eval_every = 10L, device = torch::torch_device("cpu"))
  do.call(.train_in_parts, c(list(own$nets, together = 2L), args))
  do.call(.train_column_nets_r, c(list(slow), args, list(t_coords = NULL, t_adj = NULL)))
  for (i in seq_along(slow)) expect_equal(as.array(own$nets[[i]]$column_out$weight), as.array(slow[[i]]$column_out$weight), tolerance = 1e-3)
  expect_gt(max(abs(as.array(slow[[1]]$column_out$weight))), 1e-3)
})

test_that("unrelated traits do not hide a curve, a saved fit predicts the same, and with nothing to find the default is kept", {
  skip_on_cran()
  skip_if_no_libtorch()
  withr::local_options(pigauto.device = "cpu")
  set.seed(5); n <- 150L; tree <- ape::rcoal(n); d <- as.data.frame(matrix(stats::rnorm(n * 6L), n)); rownames(d) <- tree$tip.label
  d$V2 <- as.numeric(scale(d$V1^2)) + stats::rnorm(n, sd = .4); full <- d
  for (v in names(d)) d[[v]][sample.int(n, 30L)] <- NA
  fill <- function(...) suppressWarnings(suppressMessages(impute(d, tree, log_transform = FALSE, seed = 1, verbose = FALSE, ...)))
  r <- fill(gnn = TRUE); base <- fill(); gap <- is.na(d$V2)
  err <- function(x) sqrt(mean((completed_data(x)$V2 - full$V2)[gap]^2))
  expect_lt(err(r), .9 * err(base))
  expect_true(all(r$fit$model_config$net_reads[, "V2", "V1"]))
  expect_gt(r$fit$r_cal_gnn[["V2"]], 0)
  file <- withr::local_tempfile(fileext = ".rds"); save_pigauto(r$fit, file)
  expect_equal(predict(load_pigauto(file))$imputed, predict(r$fit)$imputed, tolerance = 1e-6)
  local_mocked_bindings(.useful_columns = function(Y, X, seen, of, ...) logical(max(of)))
  none <- fill(gnn = TRUE)
  expect_equal(completed_data(none), completed_data(base), tolerance = 1e-6)
  expect_true(all(none$fit$r_cal_gnn == 0))
})

test_that("a column that only matters where another one has a certain value is found, after the strong one", {
  set.seed(3); n <- 250; X <- cbind(stats::runif(n, -2, 2), stats::runif(n, -2, 2), stats::rnorm(n), stats::rnorm(n))
  y <- cbind(2 * exp(-X[, 1L]^2) * stats::plogis(3 * X[, 2L]) + stats::rnorm(n, 0, 0.3)); y <- cbind(stats::resid(stats::lm(y ~ X)))
  X <- cbind(0, X); seen <- X < Inf
  one_step <- .useful_columns(y, X, seen, 1:5, skip = 1L, level_pairs = 0, level_steps = 0)
  steps <- .useful_columns(y, X, seen, 1:5, skip = 1L, level_pairs = 0)
  expect_true(one_step[2L]); expect_false(one_step[3L]); expect_identical(steps, c(FALSE, TRUE, TRUE, FALSE, FALSE))
  # with gaps in the column found first, and with a class as the second column
  gaps <- seen; gaps[1:50, 2L] <- FALSE; Z <- X; Z[1:50, 2L] <- 99
  expect_true(all(.useful_columns(y, Z, gaps, 1:5, skip = 1L, level_pairs = 0)[2:3]))
  X[, 3L] <- as.numeric(X[, 3L] > 0); expect_true(all(.useful_columns(y, X, seen, 1:5, skip = 1L, level_pairs = 0)[2:3]))
})

test_that("the later steps rarely add columns that say nothing, and never use what a fold may not read", {
  set.seed(4); n <- 150; extra <- vapply(1:60, function(i) {
    X <- matrix(stats::rnorm(n * 8L), n); y <- cbind(X[, 2L]^2 + stats::rnorm(n))
    sum(.useful_columns(y, X, X < Inf, 1:8, skip = 1L)) - sum(.useful_columns(y, X, X < Inf, 1:8, skip = 1L, level_steps = 0)) }, 0)
  expect_lt(mean(extra), 0.2)
  X <- matrix(stats::rnorm(n * 5L), n); y <- cbind(X[, 2L]^2 + stats::rnorm(n)); seen <- X < Inf; seen[1:40, 3:4] <- FALSE
  Z <- X; Z[1:40, 3:4] <- 50; expect_identical(.useful_columns(y, X, seen, 1:5, skip = 1L), .useful_columns(y, Z, seen, 1:5, skip = 1L))
})

test_that("columns that matter only together are found: a curve that differs between classes, a scaled effect, three at once", {
  set.seed(6); n <- 240; g <- rep(1:2, n / 2); X <- cbind(0, stats::rnorm(n), g == 1, g == 2, matrix(stats::rnorm(n * 3L), n)); of <- c(1L, 2L, 3L, 3L, 4:6)
  pick <- function(y, X, of, ...) .useful_columns(cbind(y + stats::rnorm(n, 0, 0.3)), X, X < Inf, of, skip = 1L, ...)
  bump <- exp(-X[, 2]^2) - mean(exp(-X[, 2]^2))
  expect_identical(pick(ifelse(g == 1, 1, -1) * bump * 2, X, of), c(FALSE, TRUE, TRUE, FALSE, FALSE, FALSE))
  expect_true(all(pick(2 * X[, 5] * bump, X, of)[c(2, 4)]))
  y <- X[, 5] * X[, 6] * X[, 7]
  expect_true(all(pick(y, X, of)[4:6])); expect_false(all(pick(y, X, of, level_triples = 0, level_pairs = 0)[4:6]))
})

test_that("a cause that shows a little in many columns is found", {
  set.seed(8); n <- 300; h <- stats::rnorm(n); X <- cbind(0, 0.5 * h + matrix(0.87 * stats::rnorm(n * 12L), n), stats::rnorm(n))
  found <- function(...) sum(.useful_columns(cbind(exp(-h^2) * 2 + stats::rnorm(n, 0, 0.5)), X, X < Inf, 1:14, skip = 1L, ...)[2:13])
  expect_gt(found(), 9)
})

test_that("columns are not found useful because the spread of the misses depends on another one", {
  set.seed(9); n <- 600; wrong <- vapply(1:15, function(i) {
    X <- matrix(stats::rnorm(n * 12L), n); y <- cbind(X[, 2L] + stats::rnorm(n) * exp(0.8 * X[, 2L])); sum(.useful_columns(y, X, X < Inf, 1:12, skip = 1L)[-(1:2)]) }, 0)
  expect_lt(mean(wrong), 1.8)
})

test_that("a zero-heavy count hidden behind a strong column is found by its size", {
  set.seed(10); n <- 300; size <- stats::rnorm(n); zero <- stats::runif(n) < 0.4; X <- cbind(0, stats::rnorm(n), !zero, size, stats::rnorm(n))
  seen <- X < Inf; seen[zero, 4L] <- FALSE; X[zero, 4L] <- 99
  y <- cbind(3 * X[, 2L] + ifelse(zero, 0, 0.7 * size) + stats::rnorm(n))
  expect_identical(.useful_columns(y, X, seen, c(1L, 2L, 3L, 3L, 4L), skip = 1L), c(FALSE, TRUE, TRUE, FALSE))
})

test_that("with a factor among the covariates all its classes are read or none", {
  skip_if_not_installed("torch"); skip_if_not(torch::torch_is_installed())
  set.seed(11); n <- 150; tree <- ape::rcoal(n); g <- sample(letters[1:4], n, TRUE); z <- stats::rnorm(n)
  y <- c(a = 2, b = -2, c = 0.5, d = 0)[g] * exp(-z^2) + stats::rnorm(n, 0, 0.3); d <- data.frame(y = y, row.names = tree$tip.label); d$y[1:30] <- NA
  r <- suppressWarnings(impute(d, tree, covariates = data.frame(group = factor(g), z = z), gnn = TRUE, epochs = 20L, seed = 1, verbose = FALSE))
  reads <- r$fit$model_config$net_reads[, "y", ]; group <- reads[, grepl("^group", colnames(reads)), drop = FALSE]
  expect_equal(ncol(group), 4L); expect_true(all(rowSums(group) %in% c(0, 4))); expect_true(all(reads[, "z"]))
})

test_that("when no column stands out, few columns are all read and many are not", {
  set.seed(12); n <- 60; X <- cbind(0, matrix(stats::rnorm(n * 20L), n)); y <- cbind(stats::rnorm(n)); strict <- function(k, few) {
    .useful_columns(y, X[, 1:k], X[, 1:k] < Inf, 1:k, skip = 1L, level = 1e-9, level_pairs = 1e-9, level_steps = 1e-9, level_shared = 1e-9, level_triples = 1e-9, few = few) }
  expect_identical(strict(5L, 0L), logical(5)); expect_identical(strict(5L, 8L), c(FALSE, rep(TRUE, 4))); expect_identical(strict(21L, 8L), logical(21))
})

test_that("constant columns and factors with very many classes are left out, fast and without an error", {
  set.seed(13); y <- cbind(stats::rnorm(60)); y[1L] <- 9
  expect_identical(.explains(y, cbind(rep(0.5, 60))), 1); expect_identical(.explains(y, cbind(rep(0.1, 60)), stats::rnorm(60)), 1)
  X <- cbind(0, matrix(0, 60, 4)); expect_identical(.useful_columns(y, X, X < Inf, 1:5, skip = 1L), logical(5))
  n <- 1000; g <- replicate(3, stats::model.matrix(~ 0 + factor(sample(60, n, TRUE))), simplify = FALSE); X <- cbind(0, do.call(cbind, g)); y <- cbind(stats::rnorm(n))
  took <- system.time(.useful_columns(y, X, X < Inf, c(1L, rep(2:4, vapply(g, ncol, 1L))), skip = 1L))[["elapsed"]]
  expect_lt(took, 20)
})

test_that("covariates that never change where the trait is measured do not stop impute()", {
  skip_if_not_installed("torch"); skip_if_not(torch::torch_is_installed())
  set.seed(14); tree <- ape::rcoal(100); x <- replicate(3, c(rep(0, 60), stats::rbinom(40, 1, 0.5)))
  d <- data.frame(y = c(stats::rnorm(60), rep(NA, 40)), row.names = tree$tip.label)
  r <- suppressWarnings(impute(d, tree, covariates = data.frame(y = x[, 1], b = x[, 2], c = x[, 3]), gnn = TRUE, epochs = 10L, seed = 1, verbose = FALSE))
  expect_false(anyNA(completed_data(r)$y)); expect_identical(anyDuplicated(dimnames(r$fit$model_config$net_reads)[[3]]), 0L)
})

test_that("a trait with gaps is found when it only matters by where it is missing", {
  # The baseline used t2 where it was measured, so there it missed less of the curve in x.
  set.seed(15); n <- 600; found <- vapply(1:10, function(i) {
    x <- stats::rnorm(n); there <- stats::runif(n) < 0.7; X <- cbind(0, ifelse(there, stats::rnorm(n), 0), x, stats::rnorm(n))
    y <- cbind(sin(2 * x) * ifelse(there, 0.6, 1.4) + stats::rnorm(n, 0, 0.7)); seen <- X < Inf; seen[, 2L] <- there
    .useful_columns(y, X, seen, 1:4, skip = 1L, empty = !seen) }, logical(4))
  expect_gte(sum(found[2L, ]), 9); expect_true(all(found[3L, ])); expect_lte(sum(found[4L, ]), 3)
})
