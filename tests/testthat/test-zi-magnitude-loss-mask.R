# zi_count fixes (audit 2026-12-21: C6, M3-1, M3-2).
#
# zi_count has two latent columns: a 0/1 gate and a log1p-z magnitude. The
# magnitude is NA exactly where the observed count is zero.
#
#  C6   the GNN magnitude loss must not score observed zeros (their magnitude
#       was filled with the baseline value before training).
#  M3-1 calibrate_gates() must keep observed-zero validation rows, so the
#       zero branch of the expected-value loss can be reached.
#  M3-2 with conformal_split_val = TRUE, the calibration half and the
#       conformal half must be disjoint for zi_count (gate and magnitude
#       columns share one split).

make_zi_fixture <- function(n = 40L, seed = 11L) {
  set.seed(seed)
  tr <- ape::rtree(n)
  sp <- tr$tip.label
  cnt <- ifelse(stats::runif(n) < 0.5, 0L, stats::rpois(n, 5) + 1L)
  df <- data.frame(row.names = sp, z = as.integer(cnt),
                   x = as.numeric(ape::rTraitCont(tr, model = "BM")))
  list(tree = tr, df = df)
}

test_that("[C6] zi_count magnitude loss excludes observed-zero cells", {
  skip_if_no_libtorch()
  # CPU keeps the tiny fits deterministic (MPS index backward is flaky).
  # (the loop in R, whose loss can be watched; test-fast-network.R compares the compiled one with it)
  withr::local_options(pigauto.device = "cpu", pigauto.fast_network = FALSE)
  fx <- make_zi_fixture()
  d <- preprocess_traits(fx$df, fx$tree, trait_types = c(z = "zi_count"))
  tm <- Filter(function(t) identical(t$type, "zi_count"), d$trait_map)[[1]]
  gate_lc <- tm$latent_cols[1L]
  mag_lc  <- tm$latent_cols[2L]
  zero_rows <- which(d$X_scaled[, gate_lc] == 0)
  expect_gt(length(zero_rows), 0L)

  graph <- build_phylo_graph(fx$tree, k_eigen = 4L)
  bl <- fit_baseline(d, fx$tree, graph = graph)

  seen <- new.env()
  seen$truth <- list()
  seen$mask <- list()
  real_loss <- compute_mixed_loss
  testthat::local_mocked_bindings(
    compute_mixed_loss = function(pred, truth, corrupt_mask, trait_map) {
      seen$truth[[length(seen$truth) + 1L]] <- as.matrix(truth$cpu())
      seen$mask[[length(seen$mask) + 1L]] <- as.matrix(corrupt_mask$cpu())
      real_loss(pred, truth, corrupt_mask, trait_map)
    }
  )
  fit_pigauto(d, fx$tree, graph = graph, baseline = bl, gnn = TRUE,
              epochs = 6L, hidden_dim = 8L, n_gnn_layers = 1L,
              eval_every = 2L, patience = 100L,
              verbose = FALSE, seed = 5L)

  expect_gt(length(seen$truth), 0L)
  # The networks see the traits in the order of their names: x, then z.
  mag_net <- 3L
  zero_gate <- vapply(seen$truth, function(tr) all(tr[zero_rows, mag_net - 1L] == 0),
                      logical(1))
  expect_true(all(zero_gate))
  scored_zero_magnitudes <- 0L
  for (k in seq_along(seen$truth)) {
    scored <- seen$mask[[k]][zero_rows, mag_net]
    # Corrupted zero rows are in play, so the check is not vacuous.
    scored_zero_magnitudes <- scored_zero_magnitudes +
      sum(scored & is.finite(seen$truth[[k]][zero_rows, mag_net]))
  }
  expect_identical(scored_zero_magnitudes, 0L)
})

test_that("[M3-1] calibrate_gates() keeps observed-zero validation rows", {
  set.seed(8675)
  n <- 90L
  tr <- ape::rtree(n)
  tr$tip.label <- paste0("z", seq_len(n))
  lat <- ape::rTraitCont(tr, "BM")[tr$tip.label]
  cnt <- as.integer(ifelse(lat > stats::quantile(lat, 0.4),
                           stats::rpois(n, 9) + 1L, 0L))
  pd <- preprocess_traits(data.frame(k = cnt, row.names = tr$tip.label), tr,
                          trait_types = c(k = "zi_count"))
  tm <- pd$trait_map[[1]]
  lc <- tm$latent_cols
  X <- pd$X_scaled
  val <- matrix(FALSE, n, 2L)
  vrows <- sample(n, 40L)
  val[vrows, ] <- TRUE
  expect_gt(sum(X[vrows, lc[1]] == 0), 5L)
  # Baseline: right gate, magnitude off by 0.6 SD. Stand-in GNN: gate always
  # non-zero, magnitude exact. The stand-in loses badly once zeros are scored.
  mu <- X
  mu[, lc[1]] <- ifelse(X[, lc[1]] == 1, 4, -4)
  mu[is.na(mu)] <- 0
  mu[, lc[2]] <- mu[, lc[2]] + 0.6
  dl <- mu
  dl[, lc[1]] <- 4
  dl[, lc[2]] <- ifelse(is.na(X[, lc[2]]), 0, X[, lc[2]])
  w <- suppressWarnings(
    calibrate_gates(pd$trait_map, mu, dl, X, val,
                    gate_grid = seq(0, 1, by = 0.125), gate_cap = 1, seed = 3L)
  )
  # With zeros scored, a heavy GNN weight is clearly harmful (loss 45.9 vs
  # 1.7 for pure baseline); a small weight can still help the non-zero rows.
  # Before the fix the weight was 0.88 because zeros were dropped.
  expect_true(all(w$r_cal_gnn[lc] < 0.5))
})

test_that("[M3-2] conformal_split_val keeps zi_count cal and conf rows disjoint", {
  n <- 220L
  vrows <- sample.int(n, 55L)
  mask <- matrix(FALSE, n, 2L)
  mask[vrows, ] <- TRUE
  tm <- list(list(name = "k", type = "zi_count", latent_cols = 1:2))
  s <- split_val_cal_conf(mask, TRUE, min_val_cells = 10L, seed = 4L,
                          trait_map = tm)
  expect_identical(s$val_mask_cal[, 1], s$val_mask_cal[, 2])
  expect_identical(s$val_mask_conf[, 1], s$val_mask_conf[, 2])
  overlap <- intersect(which(s$val_mask_cal[, 1]), which(s$val_mask_conf[, 2]))
  expect_length(overlap, 0L)
  expect_identical(s$val_mask_cal[, 1] | s$val_mask_conf[, 1], mask[, 1])
})

test_that("[C6] validation and test loss truth keeps zi_count zero magnitudes non-finite", {
  skip_if_no_libtorch()
  # CPU keeps the tiny fits deterministic (MPS index backward is flaky).
  withr::local_options(pigauto.device = "cpu")
  fx <- make_zi_fixture()
  d <- preprocess_traits(fx$df, fx$tree, trait_types = c(z = "zi_count"))
  tm <- Filter(function(t) identical(t$type, "zi_count"), d$trait_map)[[1]]
  gate_lc <- tm$latent_cols[1L]
  mag_lc  <- tm$latent_cols[2L]
  zero_rows <- which(d$X_scaled[, gate_lc] == 0)
  expect_gt(length(zero_rows), 0L)

  graph <- build_phylo_graph(fx$tree, k_eigen = 4L)
  sp <- make_missing_splits(d$X_scaled, missing_frac = 0.5, val_frac = 0.5,
                            seed = 2L, trait_map = d$trait_map)
  bl <- fit_baseline(d, fx$tree, splits = sp, graph = graph)

  seen <- new.env()
  seen$finite_zero_mag <- integer(0)
  seen$mask_zero_mag <- integer(0)
  real_cvl <- composite_val_loss
  testthat::local_mocked_bindings(
    composite_val_loss = function(pred, truth, val_mask, trait_map) {
      tr <- as.matrix(truth$cpu())
      vm <- as.matrix(val_mask$cpu())
      seen$finite_zero_mag <- c(seen$finite_zero_mag,
                                sum(vm[zero_rows, mag_lc] &
                                      is.finite(tr[zero_rows, mag_lc])))
      seen$mask_zero_mag <- c(seen$mask_zero_mag,
                              sum(vm[zero_rows, mag_lc]))
      real_cvl(pred, truth, val_mask, trait_map)
    }
  )
  suppressWarnings(
    fit_pigauto(d, fx$tree, graph = graph, baseline = bl, splits = sp,
                gnn = TRUE, epochs = 6L, hidden_dim = 8L, n_gnn_layers = 1L,
                eval_every = 2L, patience = 100L,
                verbose = FALSE, seed = 5L)
  )

  expect_gt(length(seen$finite_zero_mag), 0L)
  # The check is not vacuous: observed-zero rows are in the evaluated mask.
  expect_gt(sum(seen$mask_zero_mag), 0L)
  expect_identical(sum(seen$finite_zero_mag), 0L)
})
