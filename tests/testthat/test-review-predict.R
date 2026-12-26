# Faults found by an outside review: storage of counts, donor matching,
# limits of intervals, and input that was silently misread.

review_tree <- function(n = 30L) {
  set.seed(17)
  ape::rtree(n)
}
review_fill <- function(...) {
  suppressMessages(suppressWarnings(impute(..., verbose = FALSE)))
}

test_that("a filled count above the integer range is a whole number, not NA", {
  tr <- review_tree()
  d <- data.frame(y = as.integer(c(2^(1:29) - 1, NA)), k = rep(1:3, 10),
                  row.names = tr$tip.label)
  r <- review_fill(d["y"], tr, covariates = data.frame(time = c(1:29, 32)), seed = 2)
  y <- r$completed$y
  expect_equal(y[30], 2^32, tolerance = 0.01)
  expect_identical(y, round(y))
  expect_identical(y[1:29], as.numeric(d$y[1:29]))
  # an ordinary count stays integer
  d$k[1] <- NA
  expect_type(review_fill(d["k"], tr, seed = 2)$completed$k, "integer")
})

test_that("counts above the integer range survive pooling, matching and draws", {
  tr <- review_tree(16L)
  d <- data.frame(x = c(NA, rep(3e9, 15)), row.names = tr$tip.label)
  for (type in c("count", "zi_count")) {
    fit <- function(...) review_fill(d, tr, trait_types = c(x = type), seed = 4, ...)
    # the fill of a zero-inflated count is multiplied by P(not zero), here 0.99
    expect_equal(fit()$completed$x[1], 3e9, tolerance = 0.02)
    expect_equal(fit(n_imputations = 3L)$completed$x[1], 3e9, tolerance = 0.02)
    expect_equal(fit(match_observed = "pmm")$completed$x[1], 3e9)
    mi <- suppressMessages(suppressWarnings(multi_impute(
      d, tr, m = 2, draws_method = "conformal", trait_types = c(x = type),
      seed = 4, verbose = FALSE)))
    expect_false(anyNA(vapply(mi$datasets, function(z) z$x[1], numeric(1))))
  }
})

test_that("a clamped count is rounded down and an infinite one is NA with a warning", {
  tm <- list(list(name = "n", type = "count", latent_cols = 1L, mean = 0, sd = 1,
                  obs_max = 3))
  one <- decode_from_latent(matrix(log1p(100)), tm, "a", TRUE, 1.5)$imputed$n
  expect_identical(one, 4L)
  expect_warning(big <- decode_from_latent(matrix(1000), tm, "a")$imputed$n, "too large")
  expect_identical(big, NA_integer_)
})

test_that("both limits of a count interval are zero or more", {
  tr <- review_tree()
  d <- data.frame(y = as.integer(c(2^(1:29) - 1, NA)), row.names = tr$tip.label)
  p <- review_fill(d, tr, covariates = data.frame(time = c(1:29, -10)), seed = 2)$prediction
  sp <- tr$tip.label[30]
  expect_identical(unname(c(p$conformal_lower[sp, "y"], p$conformal_upper[sp, "y"])), c(0, 0))
})

test_that("limits of an ordered trait stay inside its classes, in order", {
  tr <- review_tree()
  d <- data.frame(o = ordered(c(rep(c("a", "b", "c"), length.out = 29), NA)),
                  row.names = tr$tip.label)
  fit <- review_fill(d, tr, seed = 1)$fit
  j <- fit$trait_map$o$latent_cols
  for (shift in c(-50, 50)) {
    f <- fit
    f$baseline_full$mu[, j] <- shift
    f$baseline_full$class_shift <- NULL
    p <- predict(f)
    end <- if (shift < 0) 0 else 2
    expect_true(all(p$conformal_lower[, "o"] == end))
    expect_true(all(p$conformal_upper[, "o"] == end))
  }
})

test_that("donor matching works for any trait name", {
  tr <- review_tree()
  d <- data.frame(y = rep(c(1L, 3L, NA), 10), row.names = tr$tip.label)
  fill <- function(nm) {
    x <- stats::setNames(d, nm)
    review_fill(x, tr, match_observed = "pmm", seed = 3)$completed[[nm]]
  }
  expect_identical(fill("body mass"), fill("body.mass"))
  expect_true(all(fill("body mass") %in% c(1L, 3L)))
  expect_error(
    apply_pmm_to_decoded(list(list(imputed = d)),
                         list(list(name = "y", type = "count")), data.frame(z = 1:30)),
    "no measured values for trait 'y'")
})

test_that("donor matching returns measured proportions, also 0 and 1", {
  tr <- review_tree()
  d <- data.frame(m = rep(c(0, 1, NA), 10), row.names = tr$tip.label)
  for (M in c(1L, 4L)) {
    r <- review_fill(d, tr, trait_types = c(m = "proportion"),
                     match_observed = "pmm", n_imputations = M, seed = 3)
    expect_true(all(r$completed$m %in% c(0, 1)))
  }
})

test_that("a pooled matched value is one of the donors", {
  tr <- review_tree()
  d <- data.frame(y = rep(c(1L, 9L, NA), 10), row.names = tr$tip.label)
  z <- data.frame(y = rep(c(0L, 9L, NA), 10), row.names = tr$tip.label)
  x <- data.frame(y = rep(c(1.5, 9.25, NA), 10), row.names = tr$tip.label)
  for (pool in c("median", "mean", "mode")) for (M in 2:3) {
    fill <- function(d, ...) {
      review_fill(d, tr, match_observed = "pmm", n_imputations = M,
                  pool_method = pool, seed = 3, ...)$completed$y
    }
    expect_true(all(fill(d) %in% c(1, 9)))
    expect_true(all(fill(x) %in% c(1.5, 9.25)))
    expect_true(all(fill(z, trait_types = c(y = "zi_count")) %in% c(0, 9)))
  }
  # two draws, equally near to their median: the smaller one
  tm <- list(list(name = "y", type = "count"))
  draws <- lapply(c(9, 1), function(v) list(imputed = data.frame(y = v)))
  pooled <- function(...) pool_imputations(draws, list(matrix(0), matrix(0)), tm, ...)$imputed$y
  expect_identical(pooled(matched = TRUE), 1L)
  expect_identical(pooled(), 5L)
})

test_that("several draws can be pooled for a single row", {
  tm <- list(
    list(name = "x", type = "continuous", latent_cols = 1L, mean = 0, sd = 1, log_transform = FALSE),
    list(name = "n", type = "count", latent_cols = 2L, mean = 0, sd = 1),
    list(name = "o", type = "ordinal", latent_cols = 3L, mean = 1, sd = 1, levels = c("a", "b", "c")),
    list(name = "b", type = "binary", latent_cols = 4L, levels = c("u", "v")),
    list(name = "p", type = "proportion", latent_cols = 5L, mean = 0, sd = 1),
    list(name = "z", type = "zi_count", latent_cols = 6:7, mean = 0, sd = 1),
    list(name = "k", type = "categorical", latent_cols = 8:9, levels = c("r", "s")))
  # The answer for one row is the first row of the answer for two equal rows.
  runs <- function(n) lapply(c(0, 0.5, 1), function(v) matrix(v, n, 9))
  both <- lapply(1:2, function(n) {
    sp <- c("a", "b")[seq_len(n)]
    dec <- lapply(runs(n), decode_from_latent, tm, sp)
    lapply(c(median = "median", mean = "mean", mode = "mode"), function(pm) {
      pool <- pool_imputations(dec, runs(n), tm, pool_method = pm)
      list(fill = pool$imputed[1, ], p = unname(pool$probabilities$b[1]),
           e = unname(pool$expected_counts$z[1]),
           se = compute_mc_se(dec, tm, matrix(0.1, n, 9), pool$latent_mean, sp)["a", ])
    })
  })
  expect_equal(both[[1]], both[[2]])
  expect_equal(both[[1]]$mean$fill$x, 0.5)
})

test_that("a fixed lambda needs one value for each name", {
  tr <- review_tree()
  set.seed(1)
  pd <- preprocess_traits(data.frame(a = rnorm(30), row.names = tr$tip.label), tr)
  expect_error(fit_baseline(pd, tr, lambda_fixed = c(a = 0, a = 1)), "same name: a")
  expect_error(fit_baseline(pd, tr, lambda_fixed = stats::setNames(c(0, 1), c("a", NA))),
               "named numeric vector")
  route <- structure(c(a = 0), lambda_by_route = list(exact = c(a = 0, a = 1)))
  expect_error(fit_baseline(pd, tr, lambda_fixed = route, predict_method = "auto"),
               "same name: a")
  expect_equal(fit_baseline(pd, tr, lambda_fixed = c(a = 0.5, a = 0.5))$mu,
               fit_baseline(pd, tr, lambda_fixed = c(a = 0.5))$mu)
  expect_error(fit_baseline(pd, tr, predict_route = c(a = "exact", a = "per_column")),
               "each used once")
})

test_that("counts of steps and donors must be whole numbers", {
  tr <- review_tree()
  d <- data.frame(a = c(NA, 1:29) + 0.5, row.names = tr$tip.label)
  pd <- preprocess_traits(d, tr)
  for (bad in list(-0.5, 1.9, 3e9, NA, "1", c(1, 2))) {
    expect_error(fit_baseline(pd, tr, em_iterations = bad),
                 "'em_iterations' must be a non-negative integer")
  }
  expect_error(impute(d, tr, pmm_K = 1.9), "'pmm_K' must be a positive integer")
})

test_that("a repeated column name is an error, not a lost column", {
  tr <- review_tree()
  d <- data.frame(id = tr$tip.label, x = 1:30, x = 30:1, check.names = FALSE)
  expect_error(read_traits(d, "id"), "more than one column named 'x'")
  expect_error(read_traits(d[1:2], "id", trait_cols = c("x", "x")), "'x' more than once")
  y <- data.frame(y = c(NA, 1:29) + 0.5, row.names = tr$tip.label)
  cv <- stats::setNames(data.frame(1:30, 30:1, row.names = tr$tip.label), c("x", "x"))
  expect_error(preprocess_traits(y, tr, covariates = cv),
               "`covariates` has more than one column named 'x'")
  expect_error(impute(y, tr, trait_types = c(y = "continuous", y = "count")),
               "names trait 'y' more than once")
})

test_that("read_traits keeps species identifiers as they are written", {
  path <- tempfile(fileext = ".csv")
  on.exit(unlink(path))
  writeLines(c("id,x", "001,2", "002,3", "100000,4"), path)
  got <- read_traits(path, "id")
  expect_identical(rownames(got), c("001", "002", "100000"))
  expect_identical(got$x, 2:4)
  expect_identical(rownames(read_traits(data.frame(id = c(1e5, 2), x = 1:2), "id")),
                   c("100000", "2"))
})

test_that("read_traits rejects unknown names of columns to convert", {
  d <- data.frame(species = c("a", "b"), x = c("lo", "hi"))
  expect_error(read_traits(d, ordered_cols = "typo"), "'ordered_cols'.*typo")
  expect_error(read_traits(d, factor_cols = "typo"), "'factor_cols'.*typo")
  expect_s3_class(read_traits(d, ordered_cols = "x")$x, "ordered")
})

test_that("log_cols needs known traits with positive values", {
  tr <- review_tree()
  d <- data.frame(x = c(NA, 0, 1:28) * 1.0, row.names = tr$tip.label)
  expect_error(preprocess_traits(d, tr, log_cols = "x"), "Trait 'x'.*zero or negative")
  expect_error(preprocess_traits(d, tr, log_cols = "typo"), "'log_cols'.*typo")
})
