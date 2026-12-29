# Faults found by an outside review in the multiple-imputation and climate
# code: one small table with a known answer for each.

rv_tree <- function() { set.seed(10); ape::rtree(16) }
rv_tab <- function(tr) data.frame(x = c(NA, 1:15) * 1.0, row.names = tr$tip.label)
rv_ctl <- list(n_chains = 2L, n_iter = 12L, thin = 1L, burnin = 2L,
               keep_draws = 24L, auto_extend = FALSE)
rv_post <- function(d, tr, ctl = rv_ctl, ...) {
  suppressWarnings(multi_impute(d, tr, m = 2L, draws_method = "posterior", seed = 4L,
                                posterior_control = ctl, verbose = FALSE, ...))
}
rv_joint <- function(d, tr) {
  suppressWarnings(multi_impute(d, tr, m = 3L, seed = 4L, verbose = FALSE, draws_method = "joint",
                                log_transform = FALSE))
}

test_that("a trait with one value is named in an error and does not freeze the chain", {
  tr <- rv_tree(); d <- rv_tab(tr)
  # log(0.1) repeated: its computed variance need not be exactly zero.
  for (value in c(1, 0.1)) {
    flat <- transform(d, x = ifelse(is.na(x), NA, value), y = 1:16 + 0.1)
    expect_error(rv_post(flat, tr), "every measured value is the same in: x")
  }
  q <- rv_post(transform(d, y = 1:16 + 0.1), tr)
  S <- q$posterior$params$Sigma_E
  expect_gt(length(unique(S[2, 2, 1:12])), 1L)
  expect_true(is.finite(.mip_log_prior_E(S[, , 1], q$posterior$hyper)))
})

test_that("a covariance matrix without names follows the coefficients of its own fit", {
  co <- list(c(a = 1, b = 2), c(b = 2, a = 1))
  unnamed <- function(x) diag(unname(x)^2)
  named <- function(x) { V <- unnamed(x); dimnames(V) <- list(names(x), names(x)); V }
  pool <- function(v) as.data.frame(suppressWarnings(
    pool_mi(co, coef_fun = identity, vcov_fun = v)))
  expect_equal(pool(unnamed)$std.error, c(1, 2))
  expect_equal(pool(unnamed), pool(named), ignore_attr = TRUE)
})

test_that("bad branch lengths stop the posterior, joint and many-tree routes", {
  tr <- rv_tree(); d <- rv_tab(tr)
  bad <- list(negative = replace(tr$edge.length, 1, -1),
              negative = replace(tr$edge.length, 1, NA), zero = tr$edge.length * 0)
  for (i in seq_along(bad)) {
    t2 <- tr; t2$edge.length <- bad[[i]]
    expect_error(rv_post(d, t2), names(bad)[i])
    expect_error(rv_joint(d, t2), names(bad)[i])
    expect_error(multi_impute_trees(d, list(tr, t2), verbose = FALSE, draws_method = "mc_dropout"), "trees\\[\\[2\\]\\]")
  }
  t2 <- tr; t2$edge.length <- NULL
  expect_error(rv_post(d, t2), "one branch length")
  # Some branches of length zero are allowed, as in impute().
  t2 <- tr; t2$edge.length[which(tr$edge[, 2] == 3)] <- 0
  expect_true(is.finite(rv_post(d, t2)$datasets[[1]]$x[1]))
})

test_that("a gap without draws has no standard error", {
  tr <- rv_tree()
  d <- rbind(transform(rv_tab(tr), y = c(2, 1, 4:17)),
             data.frame(x = c(NA, 5), y = c(3, NA), row.names = c("absent", "absent2")))
  for (q in list(rv_post(d, tr), rv_joint(d, tr))) {
    expect_true(is.na(q$datasets[[1]]$x[17]))
    expect_identical(is.na(q$se), is.na(as.matrix(q$datasets[[1]])))
    expect_gt(q$se[1, "x"], 0)
    expect_identical(unname(q$se[2:16, "x"]), rep(0, 15))
    expect_identical(unname(q$se[17, "y"]), 0)
  }
  expect_identical(rv_joint(d, tr)$draws_method, "joint")
})

test_that("both routes return how many species have each pair of traits", {
  tr <- rv_tree()
  u <- data.frame(x = c(1:8 * 1.0, rep(NA, 8)), y = c(rep(NA, 8), c(1, 4, 3, 2, 7, 5, 6, 9)),
                  z = c(NA, NA, 14:1 + 0.5), row.names = tr$tip.label)
  want <- matrix(c(8, 0, 6, 0, 8, 8, 6, 8, 14), 3, dimnames = list(names(u), names(u)))
  expect_equal(rv_post(u, tr)$posterior$pair_counts, want)
  q <- rv_joint(u, tr)
  expect_identical(q$draws_method, "joint")
  expect_equal(q$posterior$pair_counts, want)
})

test_that("arguments that count something must be whole numbers", {
  tr <- rv_tree(); d <- rv_tab(tr)
  bad <- list(burnin = -0.5, n_chains = 2.9, thin = 1.2, keep_draws = 24.7,
              n_iter = 12.9, seed = 1.5)
  for (nm in names(bad)) {
    ctl <- rv_ctl; ctl[[nm]] <- bad[[nm]]
    expect_error(rv_post(d, tr, ctl), paste0("posterior_control\\$", nm, "` must be a whole"))
  }
  one <- .mip_resolve_control(list(n_chains = 2, n_iter = 100, keep_draws = 10, seed = -3), 2L)
  expect_identical(one[c("n_chains", "n_iter", "thin", "seed")],
                   list(n_chains = 2L, n_iter = 100L, thin = 20L, seed = -3L))
  expect_error(multi_impute_trees(d, list(tr, tr), epochs = 2.5, draws_method = "mc_dropout"), "epochs")
  expect_error(multi_impute_trees(d, list(tr, tr), seed = 1.5, draws_method = "mc_dropout"), "`seed` must be a whole")
  expect_error(draw_conditional_bm(list(data = preprocess_traits(d, tr), tree = tr), m = 2.9),
               "'m' must be a positive integer")
  expect_error(pull_gbif_centroids("A b", occurrence_limit = 2.5), "occurrence_limit")
  expect_error(pull_gbif_centroids("A b", sleep_ms = -1), "sleep_ms")
})

test_that("analysis-aware imputation refuses repeated or empty column names", {
  a <- data.frame(y = 1:8, x = c(NA, 4, 3, 6, 2, 4, 5, 9), x = c(3, NA, 1:6),
                  check.names = FALSE)
  expect_error(multi_impute_analysis(a, y ~ x, "x", m = 2, seed = 1), "repeated: x")
  names(a)[3] <- ""
  expect_error(multi_impute_analysis(a, y ~ x, "x", m = 2, seed = 1), "needs a name")
})

test_that("analysis-aware imputation takes column names that need quotes", {
  set.seed(3)
  plain <- data.frame(y = rnorm(60), x = rnorm(60), z = rnorm(60), a = rnorm(60),
                      g = rep(1:12, 5))
  plain$y <- plain$y + plain$x; plain$x[1:9] <- NA
  odd <- stats::setNames(plain, c("body mass", "wing (mm)", "if", "2nd", "my site"))
  same <- function(p, o) {
    expect_identical(names(o$datasets[[1]]), names(odd))
    expect_identical(lapply(o$datasets, unname), lapply(p$datasets, unname))
    expect_identical(o$missing, "wing (mm)")
    expect_identical(names(o$data_original), names(odd))
  }
  same(multi_impute_analysis(plain, y ~ x + z, "x", m = 2, auxiliary = "a", seed = 1),
       multi_impute_analysis(odd, `body mass` ~ `wing (mm)` + `if`, "wing (mm)", m = 2,
                             auxiliary = "2nd", seed = 1))
  if (requireNamespace("smcfcs", quietly = TRUE)) {
    b <- plain; b$y <- as.integer(b$y > 0); o <- stats::setNames(b, names(odd))
    same(multi_impute_analysis(b, y ~ x + z, "x", "glm", m = 2, seed = 1,
                               control = list(numit = 3)),
         multi_impute_analysis(o, `body mass` ~ `wing (mm)` + `if`, "wing (mm)", "glm",
                               m = 2, seed = 1, control = list(numit = 3)))
  }
  skip_if_not_installed("jomo"); skip_if_not_installed("lme4")
  ctl <- list(nburn = 20, nbetween = 5)
  same(multi_impute_analysis(plain, y ~ x + z + (1 | g), "x", "lmer", m = 2, seed = 1, control = ctl),
       multi_impute_analysis(odd, `body mass` ~ `wing (mm)` + `if` + (1 | `my site`),
                             "wing (mm)", "lmer", m = 2, seed = 1, control = ctl))
})

test_that("climate values come from the right resolution and the right species", {
  skip_if_not_installed("terra")
  root <- withr::local_tempdir()
  for (res in c("10m", "5m")) {
    folder <- file.path(root, paste0("wc2.1_", res)); dir.create(folder)
    r <- terra::rast(nrows = 2, ncols = 2, vals = if (res == "10m") 10 else 5)
    for (i in 1:19) terra::writeRaster(r, file.path(folder, sprintf("wc2.1_%s_bio_%d.tif", res, i)))
    file.create(file.path(folder, ".wc_complete"))
  }
  gbif <- file.path(root, "gbif"); dir.create(gbif)
  saveRDS(list(species = "A b", centroid_lat = 20, centroid_lon = 30, n_occurrences = 1L),
          file.path(gbif, "A_b.rds"))
  pull <- function(sp, res) {
    pull_worldclim_per_species(sp, gbif, root, res, verbose = FALSE)$bio1_median
  }
  expect_equal(pull("A b", "10m"), 10)
  expect_equal(pull("A b", "5m"), 5)
  expect_equal(pull("A b", "10m"), 10)
  expect_true(is.na(pull("A.b", "5m")))          # no records of its own
  # Once it has records, both species keep theirs.
  saveRDS(list(species = "A.b", centroid_lat = -20, centroid_lon = 30, n_occurrences = 1L),
          .species_cache_path(gbif, "A.b"))
  expect_identical(readRDS(.species_cache_path(gbif, "A b"))$species, "A b")
  expect_identical(readRDS(.species_cache_path(gbif, "A.b"))$species, "A.b")
  expect_equal(pull(c("A b", "A.b"), "5m"), c(5, 5))
})

test_that("repeated or missing species names stop before any request", {
  for (sp in list(c("A b", "A b"), c("A b", NA), "", character())) {
    expect_error(pull_gbif_centroids(sp), "unique species names")
  }
  skip_if_not_installed("terra")
  expect_error(pull_worldclim_per_species(c("A b", "A b"), tempdir(), tempdir()),
               "unique species names")
})

test_that("suggest_next_observation() refuses an unknown trait type", {
  tr <- rv_tree()
  r <- suppressWarnings(impute(rv_tab(tr), tr, seed = 1, verbose = FALSE))
  expect_error(suggest_next_observation(r, types = "continous"), "continous")
})
