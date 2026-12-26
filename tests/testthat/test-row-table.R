# Species slopes, a group effect, and filled tables for repeated rows, from the user's side.
rows_table <- function(S = 60L, seed = 1L, slope_sd = 0.6, per = 5L) {
  set.seed(seed)
  tree <- ape::rcoal(S); sp <- rep(tree$tip.label, each = per); i <- rep(seq_len(S), each = per); n <- length(sp)
  year <- 2000 + 10 * stats::rnorm(n); w <- (year - stats::ave(year, sp)) / 10; src <- sample(letters[1:8], n, TRUE)
  b <- 0.5 + slope_sd * stats::rnorm(S); a <- stats::rnorm(S)
  y1 <- 20 + a[i] + b[i] * w + stats::rnorm(n, 0, 0.5); y2 <- 5 + a[i] + 0.8 * (y1 - 20) + stats::rnorm(n, 0, 0.5)
  full <- data.frame(species = sp, y1 = y1, y2 = y2); d <- full
  d$y1[sample(n, n / 5)] <- NA; d$y2[sample(n, n / 5)] <- NA
  o <- sample(n)
  list(d = `rownames<-`(d[o, ], NULL), full = `rownames<-`(full[o, ], NULL), b = stats::setNames(b, tree$tip.label), tree = tree,
       cov = `rownames<-`(data.frame(species = sp, year = year, src = src)[o, ], NULL))
}
fill_rows <- function(x, ...) impute(x$d, x$tree, species_col = "species", log_transform = FALSE, seed = 1, verbose = FALSE, ...)

test_that("wrong requests stop with a clear message", {
  x <- rows_table(12L); f <- function(cov = x$cov, ...) fill_rows(x, covariates = cov, ...)
  expect_error(f(species_slopes = c("year", "src")), "One covariate can have species slopes")
  expect_error(f(species_slopes = "yr"), "no column 'yr'")
  expect_error(f(species_slopes = "src"), "must be numeric")
  gap <- x$cov; gap$year[3] <- NA
  expect_error(f(gap, species_slopes = "year"), "must be complete")
  expect_error(f(species_slopes = "year", gnn = TRUE), "gnn = FALSE")
  expect_error(f(species_slopes = "year", trait_model = "older"), "need the joint model")
  two <- x$cov; two$src <- rep_len(c("a", "b"), nrow(two))
  expect_error(f(two, row_group = "src"), "fewer than 3 groups")
  expect_error(fill_rows(x, species_slopes = "year"), "needs `covariates`")
  y <- x; y$d$kind <- factor(rep_len(c("a", "b", NA), nrow(x$d)))
  expect_error(fill_rows(y, covariates = x$cov, species_slopes = "year"), "numeric traits only")
  expect_error(multi_impute(x$d, x$tree, m = 2, species_col = "species", covariates = x$cov, species_slopes = "year",
                            draws_method = "posterior"), "need the joint model")
})

test_that("requests that cannot be met are named, also in multi_impute()", {
  x <- rows_table(12L)
  expect_error(multi_impute(x$d, x$tree, m = 2, species_col = "species", covariates = x$cov, species_slopes = "year",
                            trait_model = "older"), "older")
  expect_warning(.rt_ask(NULL, "raw", NULL, x$cov, x_given = TRUE), "`slope_x` is not used")
})

test_that("a covariate with a name like the group column stays a covariate", {
  x <- rows_table(12L); cov <- cbind(x$cov, .row_group.temperature = 5 * stats::rnorm(nrow(x$cov)))
  ask <- .rt_ask(NULL, "within", "src", cov); pd <- preprocess_traits(x$d, x$tree, species_col = "species", covariates = .rt_covariates(cov, ask))
  pd <- .rt_mark(pd, ask)
  expect_identical(pd$row_spec$groups[pd$row_spec$grp], x$cov$src[pd$input_row_order])
  expect_true(".row_group.temperature" %in% colnames(pd$covariates))
})

test_that("a covariate that hardly varies within species is not reported as a within-species slope", {
  x <- rows_table(30L, per = 3L); i <- match(x$d$species, x$tree$tip.label)
  cov <- data.frame(species = x$d$species, year = i + stats::ave(i, i, FUN = seq_along) * 1e-7)
  pd <- .rt_mark(preprocess_traits(x$d, x$tree, species_col = "species", covariates = cov), .rt_ask("year", "within", NULL, cov))
  d <- .rt_data(pd, x$tree)
  expect_false(d$slopes); expect_null(d$slope_col)
})

test_that("traits measured in different rows still share the species", {
  x <- rows_table(30L, per = 2L); o <- stats::ave(seq_len(nrow(x$d)), x$d$species, FUN = seq_along)
  y <- x$full; y$y1[o == 2] <- NA; y$y2[o == 1] <- NA
  pd <- .rt_mark(preprocess_traits(y, x$tree, species_col = "species"), NULL, rows = TRUE)
  expect_false(.rt_data(pd, x$tree)$single)
})

test_that("a trait with few values does not stop the checks", {
  skip_on_cran()
  x <- rows_table(30L); x$d$y2[-(1:4)] <- NA
  r <- NULL
  for (s in 1:3) r <- suppressWarnings(suppressMessages(impute(x$d, x$tree, species_col = "species", covariates = x$cov[-3], row_group = NULL,
    species_slopes = "year", missing_frac = 0.6, log_transform = FALSE, seed = s, verbose = FALSE)))
  expect_false(anyNA(r$completed))
})

test_that("slice sampling with a long way to go keeps the distribution", {
  set.seed(1); x <- 50; v <- numeric(6000)
  for (i in seq_along(v)) { x <- .rm_slice(x, function(z) if (z > 0 && z < 100) 0 else -Inf, 1); v[i] <- x }
  expect_equal(mean(v), 50, tolerance = 0.06); expect_equal(stats::sd(v), 100 / sqrt(12), tolerance = 0.06)
})

test_that("species slopes are found, in the units of the data, and give better fills", {
  skip_on_cran()
  x <- rows_table(); r <- fill_rows(x, covariates = x$cov[-3], species_slopes = "year")
  s <- r$row_model$slopes; b <- subset(r$row_model$by_species, trait == "y1")
  expect_true(r$row_model$species_slopes)
  expect_equal(s$slope[1], mean(x$b) / 10, tolerance = 0.35)
  expect_gt(stats::cor(b$slope, x$b[b$species] / 10), 0.8)
  expect_true(s$lower[1] < 0.05 && s$upper[1] > 0.05)
  gap <- is.na(x$d$y1); rmse <- function(r) sqrt(mean((r$completed$y1 - x$full$y1)[gap]^2))
  expect_lt(rmse(r), rmse(fill_rows(x, covariates = x$cov[-3])))
  z <- abs(r$completed$y1 - x$full$y1)[gap] / r$prediction$se[gap, "y1"]
  expect_gt(mean(z < 1.96), 0.85)
  expect_identical(r$completed$y1[!gap], x$d$y1[!gap])
  expect_output(print(r), "Species slopes: variance")
})

test_that("the order of the rows and the unit of the covariate do not matter", {
  skip_on_cran()
  x <- rows_table(30L); fit <- function(cov, o = seq_len(nrow(cov))) {
    y <- x; y$d <- `rownames<-`(x$d[o, ], NULL)
    fill_rows(y, covariates = `rownames<-`(cov[o, -3], NULL), species_slopes = "year", missing_frac = 0)
  }
  a <- fit(x$cov); o <- rev(seq_len(nrow(x$cov))); b <- fit(x$cov, o)
  expect_equal(b$completed$y1, a$completed$y1[o], tolerance = 1e-5)
  tens <- x$cov; tens$year <- tens$year / 10; e <- fit(tens)
  expect_equal(e$completed$y1, a$completed$y1, tolerance = 1e-5)
  expect_equal(e$row_model$slopes$variance, 100 * a$row_model$slopes$variance, tolerance = 1e-3)
})

test_that("too little data gives one common slope and says so", {
  skip_on_cran()
  x <- rows_table(20L); x$cov$year <- ifelse(x$cov$species %in% x$tree$tip.label[1:5], x$cov$year, 2000)
  expect_message(r <- fill_rows(x, covariates = x$cov[-3], species_slopes = "year"), "fewer than 10 species")
  expect_false(r$row_model$species_slopes)
  expect_output(print(r), "left out, too little data")
  p <- rows_table(40L, per = 2L); i <- order(p$cov$species); p$cov$year[i] <- rep(c(2000, 2010), 40L)
  expect_message(fill_rows(p, covariates = p$cov[-3], species_slopes = "year"), "two rows at the same distance")
})

test_that("filled tables work for repeated rows, covariates, slopes and groups", {
  skip_on_cran()
  x <- rows_table()
  mi <- suppressMessages(multi_impute(x$d, x$tree, m = 5L, species_col = "species", covariates = x$cov, species_slopes = "year",
                                      row_group = "src", log_transform = FALSE, seed = 2))
  expect_s3_class(mi, "pigauto_posterior_mi"); expect_length(mi$datasets, 5L)
  seen <- !is.na(x$d$y1)
  for (d in mi$datasets) { expect_false(anyNA(d)); expect_identical(d$y1[seen], x$d$y1[seen]) }
  expect_gt(stats::sd(vapply(mi$datasets, function(d) d$y1[which(!seen)[1]], 0)), 0)
  w <- x$cov$year - stats::ave(x$cov$year, x$cov$species)
  p <- pool_mi(with_imputations(mi, function(d) stats::lm(y1 ~ w, data.frame(d, w = w))))
  expect_equal(p$estimate[2], mean(x$b) / 10, tolerance = 0.4)
  expect_output(print(mi), "Variance among groups")
  again <- suppressMessages(multi_impute(x$d, x$tree, m = 5L, species_col = "species", covariates = x$cov, species_slopes = "year",
                                         row_group = "src", log_transform = FALSE, seed = 2))
  expect_identical(again$datasets, mi$datasets)
  # repeated rows alone, and one row per species with a covariate
  plain <- suppressMessages(multi_impute(x$d, x$tree, m = 3L, species_col = "species", seed = 3))
  expect_false(anyNA(plain$datasets[[1]]))
  alone <- suppressMessages(multi_impute(x$d[c("species", "y1")], x$tree, m = 3L, species_col = "species", seed = 3))
  expect_false(anyNA(alone$datasets[[1]]))
  one <- !duplicated(x$d$species)
  single <- suppressMessages(multi_impute(x$d[one, ], x$tree, m = 3L, species_col = "species", covariates = x$cov[one, -3], seed = 3))
  expect_false(anyNA(single$datasets[[1]]))
})
