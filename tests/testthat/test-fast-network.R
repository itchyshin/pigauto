# The compiled training loop of the network against the loop in R (R/fast_network.R).

# A small table with every type of trait. `layers` graph layers; `rows`: three rows for each of 20 species.
training_case <- function(layers = 0L, rows = FALSE) {
  set.seed(1); torch::torch_manual_seed(1); n <- 60L; species <- if (rows) 20L else n; p <- 11L
  map <- list(list(type = "continuous", latent_cols = 1L), list(type = "binary", latent_cols = 2L),
              list(type = "categorical", latent_cols = 3:5, n_latent = 3L), list(type = "zi_count", latent_cols = 6:7),
              list(type = "multi_proportion", latent_cols = 8:10), list(type = "ordinal", latent_cols = 11L))
  Y <- matrix(stats::rnorm(n * p), n)
  Y[, 2] <- stats::rbinom(n, 1, .5); Y[, 3:5] <- diag(3)[sample(3L, n, TRUE), ]; Y[, 6] <- stats::rbinom(n, 1, .6); Y[Y[, 6] == 0, 7] <- NA
  X <- Y; X[is.na(X)] <- 0; number <- function(x) torch::torch_tensor(x, dtype = torch::torch_float())
  nets <- lapply(1:3, function(i) ColumnGraphNet(input_dim = p, hidden_dim = 16L, n_user_cov = 2L, n_gnn_layers = layers, n_heads = 4L,
                                                 ffn_mult = 2L, dropout = 0))
  # (the output layers start at zero, which would hide mistakes in the first steps)
  start <- function(w) w$copy_(torch::torch_randn_like(w) * .1)
  torch::with_no_grad(for (net in nets) { start(net$column_out$weight); if (layers) start(net$graph_out$weight) })
  hide <- lapply(1:3, function(i) matrix(stats::runif(n * 6L) < .5, n)[, c(1, 2, 3, 3, 3, 4, 4, 5, 5, 5, 6)])
  list(nets = nets, args = list(t_X = number(X), t_loss = number(Y), t_mu = number(matrix(stats::rnorm(n * p) / 3, n)),
    t_covariates = number(matrix(stats::rnorm(2 * n), n)), can_hide = hide, seen = lapply(1:3, function(i) matrix(stats::runif(n * p) < .9, n)),
    trait_map = map, t_obs_to_sp = if (rows) torch::torch_tensor(rep(1:20, 3L), dtype = torch::torch_long()),
    t_D_sq = if (layers) number(as.matrix(stats::dist(matrix(stats::rnorm(species * 3L), species)))^2), rates = rep(.003, 20L),
    weight_decay = 1e-2, corruption_rate = 1, lambda_shrink = .3, clip_norm = .5, eval_every = 10L, device = torch::torch_device("cpu")))
}

test_that("the compiled loop trains the same networks as the loop in R, for every trait type", {
  skip_on_cran()
  skip_if_no_libtorch()
  withr::local_options(pigauto.device = "cpu")
  # Both loops pick the hidden cells at random. Here every cell that can be hidden is hidden, in both.
  code <- sub("< 0.5, one, hide)", "< -1.0, one, hide)", .fast_network_code, fixed = TRUE); expect_false(identical(code, .fast_network_code))
  unit <- torch::jit_compile(code)
  local_mocked_bindings(.fast_network = function() unit, .column_hide = function(n, p, ...) matrix(TRUE, n, p))
  for (case in list(list(0L, FALSE), list(1L, TRUE), list(2L, FALSE), list(0L, FALSE, 0), list(0L, FALSE, NaN))) {
    s <- training_case(case[[1]], case[[2]])
    if (length(case) == 3L && is.nan(case[[3]])) { s$args$t_mu[5, 1] <- NaN; for (i in 1:3) s$args$can_hide[[i]][5, 1] <- FALSE }
    if (length(case) == 3L && !is.nan(case[[3]])) s$args$t_mu <- torch::torch_zeros_like(s$args$t_mu)
    if (length(case) == 3L) torch::with_no_grad(for (net in s$nets) { net$column_out$weight$zero_(); net$column_out$bias$zero_() })
    start <- s$nets; slow <- lapply(start, function(net) net$clone(deep = TRUE)); fast <- start
    before <- as.array(start[[1]]$enc1$weight)
    # (one table has a baseline of exactly 0, one a baseline that is missing in a cell that is never hidden)
    h1 <- do.call(.train_in_parts, c(list(fast, together = 2L), s$args)); h1 <- stats::aggregate(h1[-1L], h1["epoch"], mean)
    h2 <- do.call(.train_column_nets_r, c(list(slow), s$args, list(t_coords = NULL, t_adj = NULL)))
    h2 <- stats::aggregate(h2[-1L], h2["epoch"], mean)
    expect_equal(h1, h2, tolerance = 1e-4, info = paste(case))
    predict <- function(net) { net$eval(); a <- s$args
      as.array(torch::with_no_grad(net(a$t_X, NULL, make_covs_tensor(a$t_mu, torch::torch_zeros(c(60L, 1L)), a$t_covariates), NULL, a$t_obs_to_sp,
                                       D_sq = a$t_D_sq, visible = torch::torch_tensor(a$seen[[1]])))) }
    if (length(case) == 2L) for (i in 1:3) expect_equal(predict(fast[[i]]), predict(slow[[i]]), tolerance = 1e-3)
    expect_equal(as.array(fast[[2]]$enc1$weight), as.array(slow[[2]]$enc1$weight), tolerance = 1e-3)
    expect_gt(max(abs(as.array(fast[[1]]$enc1$weight) - before)), .01)
    expect_gt(max(abs(as.array(fast[[1]]$enc1$weight) - as.array(fast[[2]]$enc1$weight))), .01)
  }
})

test_that("the compiled loop hides cells as the loop in R does", {
  skip_on_cran()
  skip_if_no_libtorch()
  # Half of the rows hide one trait, the others each trait with the given probability.
  set.seed(2); torch::torch_manual_seed(2); n <- 4000L; k <- 4L
  r <- .column_hide(n, k, lapply(seq_len(k), function(j) list(latent_cols = j)), .55)
  a <- regexpr("    hide = chance(", .fast_network_code, fixed = TRUE); b <- regexpr("    hide = hide.index_select", .fast_network_code, fixed = TRUE)
  chance <- regmatches(.fast_network_code, regexpr("(?s)def chance.*?(?=\ndef dropout)", .fast_network_code, perl = TRUE))
  f <- torch::jit_compile(paste0(chance, "\ndef f(x: Tensor, M: int, n: int, T: int, hide_share: float):\n", gsub("(^|\n)    ", "\\1  ", substr(.fast_network_code, a, b - 1L)), "  return hide\n"))
  h <- as.array(f$f(torch::torch_zeros(1L), torch::jit_scalar(1L), torch::jit_scalar(n), torch::jit_scalar(k), torch::jit_scalar(.55)))[1, , ]
  share <- function(x) tabulate(rowSums(x) + 1L, k + 1L) / n
  expect_equal(share(h), share(r), tolerance = .1); expect_equal(colMeans(h), colMeans(r), tolerance = .1)
})

test_that("the loss plan covers every latent column once, in any order of traits", {
  map <- list(list(type = "categorical", latent_cols = 5:7), list(type = "zi_count", latent_cols = 1:2), list(type = "categorical", latent_cols = 3:4),
              list(type = "multi_proportion", latent_cols = 8:11), list(type = "binary", latent_cols = 12L))
  plan <- .column_loss_plan(map)
  expect_identical(plan$trait_of, c(2L, 2L, 3L, 3L, 1L, 1L, 1L, 4L, 4L, 4L, 4L, 5L)); expect_identical(plan$first, c(5L, 1L, 3L, 8L, 12L))
  expect_identical(plan$binary, seq_len(12L) %in% c(1L, 12L)); expect_identical(plan$cat_start, c(2L, 4L)); expect_identical(plan$cat_len, c(2L, 3L))
  expect_identical(plan$weight, c(.5, .5, rep(1, 5), rep(.25, 4), 1))
})

test_that("a computer on which the compiled loop fails still trains the network", {
  skip_on_cran()
  skip_if_no_libtorch()
  withr::local_options(pigauto.device = "cpu")
  s <- training_case(); local_mocked_bindings(.fast_network = function() stop("no compiler"))
  run <- function(verbose) do.call(.train_column_nets, c(list(s$nets), s$args, list(t_coords = NULL, t_adj = NULL, verbose = verbose)))
  before <- as.array(s$nets[[1]]$enc1$weight)
  expect_message(h <- run(TRUE), "no compiler"); expect_identical(h$epoch, c(10L, 20L))
  expect_gt(max(abs(as.array(s$nets[[1]]$enc1$weight) - before)), .001)
})

test_that("when a later part fails, the loop in R starts from networks that are not trained yet", {
  skip_on_cran()
  skip_if_no_libtorch()
  withr::local_options(pigauto.device = "cpu")
  s <- training_case(1L); real <- .train_column_nets_fast; calls <- 0L; before <- lapply(s$nets, function(net) as.array(net$enc1$weight)); at_start <- NULL
  parts <- .train_in_parts
  local_mocked_bindings(.train_in_parts = function(nets, together, ...) parts(nets, 2L, ...),
    .train_column_nets_fast = function(...) { calls <<- calls + 1L; if (calls == 2L) stop("out of memory"); real(...) },
    .train_column_nets_r = function(nets, ...) { at_start <<- lapply(nets, function(net) as.array(net$enc1$weight)); .no_losses() })
  do.call(.train_column_nets, c(list(s$nets), s$args, list(t_coords = NULL, t_adj = NULL, verbose = FALSE)))
  expect_identical(calls, 2L); expect_identical(at_start, before)
})

test_that("dropout of 1 trains the output's constant, as in R, and the progress is told", {
  skip_on_cran()
  skip_if_no_libtorch()
  withr::local_options(pigauto.device = "cpu")
  s <- training_case(); for (net in s$nets) net$drop$p <- 1
  before <- as.array(s$nets[[1]]$column_out$bias)
  expect_message(do.call(.train_column_nets, c(list(s$nets), s$args, list(t_coords = NULL, t_adj = NULL, verbose = TRUE))), "3 networks | epoch   10", fixed = TRUE)
  after <- as.array(s$nets[[1]]$column_out$bias); expect_true(all(is.finite(after))); expect_gt(max(abs(after - before)), .001)
})

test_that("impute() uses the compiled loop, repeats with a seed, and finds a curve", {
  skip_on_cran()
  skip_if_no_libtorch()
  withr::local_options(pigauto.device = "cpu")
  local_mocked_bindings(.train_column_nets_r = function(...) stop("the loop in R was used"))
  set.seed(4); n <- 150L; tree <- ape::rcoal(n); x <- stats::rnorm(n); y <- x^2 + stats::rnorm(n, 0, .3); hidden <- 1:40
  d <- data.frame(y = replace(y, hidden, NA), row.names = tree$tip.label)
  fill <- function(...) suppressWarnings(suppressMessages(impute(d, tree, covariates = data.frame(x), log_transform = FALSE, seed = 1, verbose = FALSE, ...)))
  on <- fill(gnn = TRUE); again <- fill(gnn = TRUE)
  expect_equal(completed_data(on), completed_data(again), tolerance = 1e-6)
  error <- function(r) sqrt(mean((completed_data(r)$y[hidden] - y[hidden])^2))
  expect_lt(error(on), .6 * error(fill()))
})
