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

test_that("with few repeated species the part that the data cannot show is marked", {
  x <- rows_table(60L, per = 2L); o <- stats::ave(seq_len(nrow(x$d)), x$d$species, FUN = seq_along)
  data_for <- function(k) {
    keep <- o == 1 | x$d$species %in% x$tree$tip.label[seq_len(k)]
    pd <- .rt_mark(preprocess_traits(x$full[keep, ], x$tree, species_col = "species"), NULL, rows = TRUE)
    .rt_data(pd, x$tree, tell = TRUE)
  }
  expect_message(d <- data_for(1L), "Few repeated rows")
  expect_false(d$single); expect_true(all(d$few)); expect_false(any(data_for(20L)$few))
  # few species, but many rows of each: these show the scatter of rows well
  y <- rows_table(8L, per = 40L)
  pd <- .rt_mark(preprocess_traits(y$full, y$tree, species_col = "species"), NULL, rows = TRUE)
  expect_no_message(d <- .rt_data(pd, y$tree, tell = TRUE)); expect_false(d$single); expect_false(any(d$thin))
})

test_that("a trait measured once per species gets filled tables, and traits that never share a row are named", {
  skip_on_cran()
  skip_on_covr()   # (minutes with the unoptimised code of a coverage run; the package checks run it)
  x <- rows_table(150L, per = 3L); o <- stats::ave(seq_len(nrow(x$d)), x$d$species, FUN = seq_along)
  apart <- x$full[o < 3, ]; apart$y1[o[o < 3] == 2] <- NA; apart$y2[o[o < 3] == 1] <- NA
  once <- x$full; once$y1[seq(1, nrow(once), 7)] <- NA; once$y2[o > 1] <- NA
  run <- function(d) multi_impute(d, x$tree, m = 3, species_col = "species", log_transform = FALSE, seed = 1, verbose = FALSE)
  expect_message(mi <- run(once), "Few repeated rows of 'y2'")
  expect_true(mi$posterior$sampling$ok); expect_false(anyNA(mi$datasets[[1]]))
  expect_warning(mi <- suppressMessages(run(apart)), "Fewer than 10 rows have both 'y1' and 'y2'")
  expect_true(mi$posterior$sampling$ok)
})

test_that("draws that did not settle give a warning in impute()", {
  x <- rows_table(12L); real <- .rm_draws
  testthat::local_mocked_bindings(.rm_draws = function(...) utils::modifyList(real(...), list(ok = FALSE)))
  expect_warning(suppressMessages(fill_rows(x, covariates = x$cov, row_group = "src")), "did not settle")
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
  skip_on_covr()   # (minutes with the unoptimised code of a coverage run; the package checks run it)
  skip_on_cran()
  x <- rows_table(); r <- fill_rows(x, covariates = x$cov[-3], species_slopes = "year")
  s <- r$row_model$slopes; b <- subset(r$row_model$by_species, trait == "y1")
  expect_true(r$row_model$species_slopes)
  expect_equal(s$slope[1], mean(x$b) / 10, tolerance = 0.35)
  expect_gt(stats::cor(b$slope, x$b[b$species] / 10), 0.8)
  expect_true(s$lower[1] < 0.05 && s$upper[1] > 0.05)
  gap <- is.na(x$d$y1); rmse <- function(r) sqrt(mean((r$completed$y1 - x$full$y1)[gap]^2))
  expect_lt(rmse(r), rmse(fill_rows(x, covariates = x$cov[-3])))
  z <- abs(r$completed$y1 - x$full$y1)[gap] / r$prediction$se[match(seq_along(gap), r$data$input_row_order), "y1"][gap]
  expect_gt(mean(z < 1.96), 0.85)
  expect_identical(r$completed$y1[!gap], x$d$y1[!gap])
  expect_output(print(r), "Species slopes: variance")
})

test_that("the order of the rows and the unit of the covariate do not matter", {
  skip_on_cran()
  skip_on_covr()   # (minutes with the unoptimised code of a coverage run; the package checks run it)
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
  skip_on_covr()   # (minutes with the unoptimised code of a coverage run; the package checks run it)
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

test_that("every chain moves in a table with very unequal rows", {
  # With starts and steps that ignored the size of the table, one chain never moved here.
  skip_on_cran()
  skip_on_covr()   # (minutes with the unoptimised code of a coverage run; the package checks run it)
  set.seed(315); S <- 150L
  tree <- ape::rphylo(S, 1, 0); tree$tip.label <- paste0("sp", 1:S); R <- t(chol(stats::cov2cor(ape::vcv(tree)) + diag(1e-10, S)))
  sp <- rep(1:S, pmin(1 + stats::rgeom(S, 1 / 18), 200)); n <- length(sp); y0 <- stats::runif(S, 1960, 1995)
  dec <- round(pmin(y0[sp] + stats::rexp(n, 1 / 12), 2020)) / 10; sex <- sample(c("F", "M"), n, TRUE)
  lat <- stats::rnorm(S, 45, 10)[sp] + stats::rnorm(n, 0, 3)
  src <- sample(paste0("museum", 1:25), n, TRUE, prob = stats::rexp(25)); g <- stats::rnorm(25, 0, 0.02)[match(src, paste0("museum", 1:25))]
  b <- -0.010 + 0.010 * drop(R %*% stats::rnorm(S)) + 0.010 * stats::rnorm(S)
  lev <- 4.5 + 0.4 * drop(R %*% stats::rnorm(S)) + 0.1 * stats::rnorm(S); xc <- dec - mean(dec); e <- stats::rnorm(n)
  wing <- lev[sp] + b[sp] * xc + 0.02 * (sex == "M") + 0.0005 * (lat - 45) + g + 0.04 * e
  mass <- 2 + 2.6 * (lev[sp] - 4.5) + 0.5 * b[sp] * xc + 0.1 * (0.6 * e + 0.8 * stats::rnorm(n))
  d <- data.frame(species = tree$tip.label[sp], wing = exp(wing), mass = exp(mass))
  d$wing[stats::runif(n) < 0.33] <- NA; d$mass[stats::runif(n) < 0.12] <- NA
  cov <- data.frame(species = d$species, decade = dec, sex, lat, src)
  ask <- .rt_ask("decade", "raw", "src", cov, seed = 1)
  pd <- .rt_mark(preprocess_traits(d, tree, species_col = "species", covariates = .rt_covariates(cov, ask)), ask)
  rd <- .rt_data(pd, tree); f <- .rm_fit(rd)
  set.seed(4); ch <- .rm_chains(rd, f, max_rounds = 1L)
  expect_true(all(vapply(ch$par, function(p) mean(abs(diff(p[, 1L])) > 0), 0) > 0.2))
})

test_that("data that ask for species slopes are not scored with a model without them", {
  skip_on_cran()
  skip_on_covr()   # (minutes with the unoptimised code of a coverage run; the package checks run it)
  x <- rows_table(); r <- fill_rows(x, covariates = x$cov, species_slopes = "year", row_group = "src")
  expect_error(compare_methods(r$data, x$tree, verbose = FALSE), "only the joint model without the network")
  expect_error(suppressMessages(fit_baseline(r$data, x$tree, lambda_mode = "fixed_1")), "only the joint model without the network")
  n <- r$fit$baseline_full$joint_latent$pair_counts
  expect_gt(min(n), 1); expect_lte(max(n), 60)
  # few species: with values hidden, slopes can no longer be told apart
  y <- rows_table(15L); r <- suppressWarnings(fill_rows(y, covariates = y$cov[-3], species_slopes = "year"))
  sp <- as.integer(r$data$obs_to_species); hide <- which(sp <= 6L); hide <- hide[!is.na(r$data$X_scaled[hide, 1L])]
  expect_warning(.rt_data(r$data, y$tree, list(val_idx = hide, test_idx = integer(0))), "one common slope on 'year'")
})

test_that("columns that the model for rows cannot use are named", {
  x <- rows_table(); d <- x$d; d$mass <- as.numeric(factor(d$species)); d$mass[1:4] <- NA
  x$d$mass <- d$mass
  expect_error(fill_rows(x, covariates = x$cov[-3], species_slopes = "year"), "One value per species: mass"); x$d$mass <- NULL
  blank <- x$cov; blank$src[1:20] <- ""
  expect_error(fill_rows(x, covariates = blank, row_group = "src"), "gaps \\(NA or blank text\\)")
  far <- x$cov; keep <- x$tree$tip.label[1:40]; far$src <- ifelse(far$species %in% keep, "a", sample(c("b", "c"), nrow(far), TRUE))
  x$tree <- ape::keep.tip(x$tree, keep)
  expect_error(suppressWarnings(fill_rows(x, covariates = far, row_group = "src")), "fewer than 3 groups of 'src' are left")
})

test_that("the standard error of a species slope covers the truth when there are few species", {
  skip_on_cran()
  skip_on_covr()   # (minutes with the unoptimised code of a coverage run; the package checks run it)
  hit <- unlist(lapply(1:12, function(s) {
    x <- rows_table(20L, seed = s, slope_sd = 0.3); r <- suppressWarnings(fill_rows(x, covariates = x$cov[-3], species_slopes = "year"))
    b <- subset(r$row_model$by_species, trait == "y1"); abs(b$slope - x$b[b$species] / 10) < 1.96 * b$se
  }))
  expect_gt(mean(hit), 0.88)
})

test_that("many groups give a message about the time", {
  x <- rows_table(); x$cov$src <- paste0("g", rep_len(1:250, nrow(x$cov)))
  ask <- .rt_ask(NULL, "within", "src", x$cov)
  pd <- .rt_mark(preprocess_traits(x$d, x$tree, species_col = "species", covariates = .rt_covariates(x$cov, ask)), ask)
  expect_message(.rt_data(pd, x$tree, tell = TRUE), "'src' has 250 groups")
})

test_that("a table with one copied row is filled, with the copy alike", {
  x <- rows_table(); one <- x$d[!duplicated(x$d$species), ]; d <- rbind(one, one[1, ])
  r <- suppressWarnings(suppressMessages(impute(d, x$tree, species_col = "species", log_transform = FALSE, seed = 1, verbose = FALSE)))
  expect_false(anyNA(r$completed)); expect_equal(unlist(r$completed[1L, -1L]), unlist(r$completed[nrow(d), -1L]), tolerance = 1e-6)
})

test_that("tables from settled chains can be pooled when the best fit did not fully converge", {
  post <- list(converged = FALSE, sampling = list(ok = TRUE), row_model = list())
  expect_true(.joint_usable(post))
  post$sampling$ok <- FALSE; expect_false(.joint_usable(post))
  post$sampling$ok <- TRUE; post$row_model <- NULL; expect_false(.joint_usable(post))
})

test_that("a trait with one value per species is filled with one value per species, by both functions", {
  x <- rows_table(); d <- x$d; sp <- factor(d$species); u <- stats::rnorm(nlevels(sp), 5); d$mass <- u[as.integer(sp)]
  gone <- d$species %in% levels(sp)[1:8]; part <- which(!gone)[c(1, 5)]; d$mass[gone] <- NA; full <- d$mass; d$mass[part] <- NA
  same <- function(y) max(tapply(y, d$species, function(v) diff(range(v))))
  expect_message(mi <- multi_impute(d, x$tree, m = 3, species_col = "species", log_transform = FALSE, seed = 1, verbose = FALSE),
                 "One value per species: 'mass'")
  r <- suppressMessages(impute(d, x$tree, species_col = "species", log_transform = FALSE, seed = 1, verbose = FALSE))
  for (t in c(mi$datasets, list(r$completed))) {
    expect_false(anyNA(t)); expect_lt(same(t$mass), 1e-8); expect_equal(t$mass[!gone], full[!gone])
  }
  expect_gt(stats::sd(vapply(mi$datasets, function(t) t$mass[gone][1L], 0)), 0)
})

test_that("impute() and multi_impute() fill repeated rows and covariates from one model", {
  skip_on_cran()
  x <- rows_table(); v <- c("y1", "y2")
  for (cv in list(NULL, x$cov["year"])) {
    ask <- list(x$d, x$tree, species_col = "species", covariates = cv, log_transform = FALSE, seed = 1, verbose = FALSE)
    r <- suppressWarnings(suppressMessages(do.call(impute, ask)))
    mi <- suppressWarnings(suppressMessages(do.call(multi_impute, c(ask, m = 400L))))
    for (k in v) {
      M <- vapply(mi$datasets, `[[`, numeric(nrow(x$d)), k); gap <- is.na(x$d[[k]]); s <- apply(M[gap, ], 1L, stats::sd)
      expect_lt(max(abs(rowMeans(M)[gap] - r$completed[[k]][gap]) / s), 0.3)
    }
  }
})
