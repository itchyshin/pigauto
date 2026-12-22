# Regression tests for small defects in helper and surface code.

# ---- M4-1: an empty holdout must give an empty test_idx, not NA ------------

test_that("make_missing_splits() without trait_map returns empty indices for a zero holdout", {
  X <- matrix(c(1, 2, 3, NA), 2)
  s <- make_missing_splits(X, seed = 1)
  expect_identical(s$val_idx, integer(0))
  expect_identical(s$test_idx, integer(0))
  expect_true(all(s$mask))
})

test_that("make_missing_splits() with trait_map returns empty trait indices for a zero holdout", {
  tree <- ape::rtree(8)
  df <- data.frame(a = c(1, 2, 3, rep(NA, 5)), row.names = tree$tip.label)
  pd <- preprocess_traits(df, tree)
  s <- make_missing_splits(pd$X_scaled, trait_map = pd$trait_map, seed = 1)
  expect_identical(s$test_idx, integer(0))
  expect_identical(s$test_idx_trait, integer(0))
  expect_identical(s$val_idx_trait, integer(0))
})

test_that("make_missing_splits() still keeps the single held-out cell as test", {
  X <- matrix(c(1, 2, 3, 4), 2)
  s <- make_missing_splits(X, missing_frac = 0.25, seed = 1)
  expect_length(s$val_idx, 0L)
  expect_length(s$test_idx, 1L)
  expect_false(anyNA(s$test_idx))
})

# ---- M6-3: plot_uncertainty() pairs truth with predictions by species ------

test_that("plot_uncertainty() matches a row-named truth to predictions by name", {
  pred <- list(
    imputed = data.frame(mass = c(10, 12, 15), row.names = c("a", "b", "c")),
    se = matrix(c(1, 1, 1), ncol = 1,
                dimnames = list(c("a", "b", "c"), "mass"))
  )
  truth <- data.frame(mass = c(10, 12, 15), row.names = c("a", "b", "c"))
  ordered <- plot_uncertainty(pred, truth = truth, trait_name = "mass")
  flipped <- plot_uncertainty(pred, truth = truth[c("c", "b", "a"), , drop = FALSE],
                              trait_name = "mass")
  expect_equal(flipped$layers[[3]]$data$truth, ordered$layers[[3]]$data$truth)
  expect_equal(flipped$layers[[3]]$data$pred, flipped$layers[[3]]$data$truth)
  m <- plot_uncertainty(pred, truth = as.matrix(truth)[c("c", "b", "a"), , drop = FALSE],
                        trait_name = "mass")
  expect_equal(m$layers[[3]]$data$truth, ordered$layers[[3]]$data$truth)
})

test_that("plot_uncertainty() leaves species missing from truth unplotted", {
  pred <- list(
    imputed = data.frame(mass = c(10, 12, 15), row.names = c("a", "b", "c")),
    se = matrix(c(1, 1, 1), ncol = 1,
                dimnames = list(c("a", "b", "c"), "mass"))
  )
  truth <- data.frame(mass = c(15, 10), row.names = c("c", "a"))
  p <- plot_uncertainty(pred, truth = truth, trait_name = "mass")
  expect_equal(p$layers[[3]]$data$truth, c(10, 15))
})

# ---- M6-4: a higher-rank GBIF match is not a species match -----------------

test_that("pull_gbif_centroids() treats a HIGHERRANK backbone match as unmatched", {
  skip_if_not_installed("rgbif")
  tmp <- tempfile("gbif_higher_"); dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  testthat::local_mocked_bindings(
    name_backbone = function(name, ...)
      list(usageKey = 2877951L, matchType = "HIGHERRANK", rank = "GENUS"),
    occ_search = function(...) list(data = data.frame(
      decimalLatitude = c(40, 41, 42), decimalLongitude = c(10, 11, 12),
      hasGeospatialIssues = FALSE, basisOfRecord = "HUMAN_OBSERVATION")),
    .package = "rgbif")
  out <- pigauto::pull_gbif_centroids("Quercus fictitiaxyz", cache_dir = tmp,
    occurrence_limit = 3L, sleep_ms = 0L, verbose = FALSE)
  expect_true(is.na(out$centroid_lat))
  expect_true(is.na(out$centroid_lon))
  expect_equal(out$n_occurrences, 0L)
})

# ---- M6-2: a missing GBIF cache is not cached as a permanent negative ------

test_that(".wc_extract_one() does not cache a result for a missing GBIF cache", {
  g <- tempfile("gbif_"); w <- tempfile("wc_")
  dir.create(g); dir.create(w)
  on.exit(unlink(c(g, w), recursive = TRUE), add = TRUE)
  r1 <- pigauto:::.wc_extract_one("Quercus alba", g, w, rast_stack = NULL)
  expect_identical(r1$n_extracted, 0L)
  expect_length(list.files(w), 0L)
  # The GBIF cache appears later; the next call must read it, not a stale NA.
  saveRDS(list(species = "Quercus alba", centroid_lat = 40, centroid_lon = -80,
               n_occurrences = 3L,
               points = data.frame(lat = c(40, 41, 39), lon = c(-80, -81, -79))),
          file.path(g, paste0(pigauto:::.gbif_cache_key("Quercus alba"), ".rds")))
  expect_error(
    pigauto:::.wc_extract_one("Quercus alba", g, w, rast_stack = NULL),
    "rast_stack is NULL")
})

# ---- M3-3: fit_baseline(model = ) documentation, message, validation --------

test_that("fit_baseline() rejects an unknown model string", {
  tree <- ape::rtree(10)
  df <- data.frame(x = c(as.numeric(1:9), NA), row.names = tree$tip.label)
  pd <- preprocess_traits(df, tree)
  expect_error(fit_baseline(pd, tree, model = "nonsense",
                            predict_method = "per_column"), "model")
})

test_that("the OU fallback message does not promise OU support from Rphylopars", {
  tree <- ape::rtree(10)
  df <- data.frame(x = c(as.numeric(1:9), NA), row.names = tree$tip.label)
  pd <- preprocess_traits(df, tree)
  msg <- character()
  withCallingHandlers(
    fit_baseline(pd, tree, model = "OU", predict_method = "per_column"),
    message = function(m) {
      msg <<- c(msg, conditionMessage(m))
      invokeRestart("muffleMessage")
    })
  expect_true(any(grepl("using BM", msg)))
  expect_false(any(grepl("Rphylopars", msg)))
})
