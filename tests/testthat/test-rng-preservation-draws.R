# Caller RNG-state contracts for the draw and baseline helpers.
# An explicit seed gives reproducible output without moving the caller's
# stream. seed = NULL uses (and advances) the caller's stream.

rng_small_data <- function() {
  set.seed(104)
  tree <- ape::rtree(8)
  d <- data.frame(x = c(1, 2, 4, 3, 7, 5, 8, 6),
                  y = c(2, 5, 3, 6, 4, 8, 7, 9),
                  row.names = tree$tip.label)
  d$x[c(2, 5)] <- NA_real_
  list(tree = tree, data = d)
}

test_that("multi_impute_trees(conformal, seed) leaves the caller's RNG alone", {
  skip_on_cran()
  f <- rng_small_data()
  run <- function(caller_seed) {
    set.seed(caller_seed)
    before <- .Random.seed
    mi <- suppressWarnings(suppressMessages(multi_impute_trees(
      f$data, list(f$tree, f$tree), m_per_tree = 2L,
      draws_method = "conformal", share_gnn = FALSE, gnn = FALSE,
      log_transform = FALSE, seed = 7, verbose = FALSE)))
    list(mi = mi, same = identical(.Random.seed, before))
  }
  a <- run(1)
  b <- run(2)
  expect_true(a$same)
  expect_true(b$same)
  # Results for a given seed do not depend on the caller's stream.
  expect_identical(a$mi$datasets, b$mi$datasets)
})

test_that("unseeded predict() on a gnn = FALSE fit draws fresh values", {
  skip_on_cran()
  set.seed(11)
  tree <- ape::rtree(30)
  df <- data.frame(a = ape::rTraitCont(tree), b = ape::rTraitCont(tree),
                   row.names = tree$tip.label)
  df$a[c(3, 9, 14)] <- NA
  res <- suppressWarnings(suppressMessages(
    impute(df, tree, gnn = FALSE, verbose = FALSE)))
  expect_null(res$fit$model_config$seed)

  p1 <- predict(res$fit, n_imputations = 3L)
  p2 <- predict(res$fit, n_imputations = 3L)
  expect_false(identical(p1$imputed_datasets, p2$imputed_datasets))

  # An unseeded call uses the caller's stream, so a seeded caller can
  # reproduce it.
  set.seed(5); q1 <- predict(res$fit, n_imputations = 3L)
  set.seed(5); q2 <- predict(res$fit, n_imputations = 3L)
  expect_identical(q1$imputed_datasets, q2$imputed_datasets)
})

test_that("posterior route with posterior_control$seed leaves the caller's RNG alone", {
  skip_on_cran()
  f <- rng_small_data()
  ctl <- list(n_chains = 1L, burnin = 2L, n_iter = 8L, thin = 1L,
              keep_draws = 8L, auto_extend = FALSE, seed = 7L)
  run <- function(caller_seed) {
    set.seed(caller_seed)
    before <- .Random.seed
    mi <- suppressWarnings(suppressMessages(multi_impute(
      f$data, f$tree, m = 2L, draws_method = "posterior",
      log_transform = FALSE, posterior_control = ctl, verbose = FALSE)))
    list(mi = mi, same = identical(.Random.seed, before))
  }
  a <- run(1)
  b <- run(2)
  expect_true(a$same)
  expect_true(b$same)
  expect_identical(a$mi$datasets, b$mi$datasets)
})

test_that("fit_baseline(seed) leaves the caller's RNG alone", {
  withr::local_options(pigauto.joint_model = "shared")   # about the older model
  skip_on_cran()
  set.seed(3141)
  n <- 200
  tr <- ape::rcoal(n)
  tr$tip.label <- paste0("r", seq_len(n))
  z <- ape::rTraitCont(tr, "BM")
  df <- data.frame(p = z + stats::rnorm(n, 0, 0.3),
                   q = 0.7 * z + ape::rTraitCont(tr, "BM"),
                   row.names = tr$tip.label)
  pd <- preprocess_traits(df, tr)
  sp <- make_missing_splits(pd$X_scaled, missing_frac = 0.5, val_frac = 0.5,
                            seed = 8, trait_map = pd$trait_map)
  run <- function(caller_seed, seed) {
    set.seed(caller_seed)
    before <- .Random.seed
    b <- suppressWarnings(suppressMessages(
      fit_baseline(pd, tr, splits = sp, seed = seed)))
    list(b = b, same = identical(.Random.seed, before))
  }
  a <- run(100, 1L)
  b <- run(200, 1L)
  expect_true(a$same)
  expect_true(b$same)
  expect_equal(a$b$mu, b$b$mu)
  expect_identical(a$b$predict_method_by_trait, b$b$predict_method_by_trait)

  # seed = NULL still uses the caller's stream.
  set.seed(100); before <- .Random.seed
  invisible(suppressWarnings(suppressMessages(
    fit_baseline(pd, tr, splits = sp, seed = NULL))))
  expect_false(identical(.Random.seed, before))
})
