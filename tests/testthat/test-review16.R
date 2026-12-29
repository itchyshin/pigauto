# Findings of the last review before 0.14.0
quiet16 <- function(x) suppressWarnings(suppressMessages(x))
rows16 <- function() withr::with_seed(5, {
  S <- 40L; tr <- ape::rcoal(S); tr$tip.label <- paste0("s", 1:S)
  a <- drop(t(chol(ape::vcv(tr))) %*% rnorm(S)); names(a) <- tr$tip.label
  sp <- rep(tr$tip.label, 3); n <- length(sp)
  d <- data.frame(sp = sp, y = a[sp] + rnorm(n), mass = unname(round(exp(2 + 3 * a))[sp]), size = unname(cut(a, c(-Inf, -0.5, 0.5, Inf),
                  c("low", "mid", "high"), ordered_result = TRUE)[match(sp, names(a))]), b = factor(ifelse(a[sp] + rnorm(n) > 0, "u", "v")))
  full <- d; d$mass[c(1:10, 41:45)] <- NA; d$size[c(3:12, 50:60)] <- NA; d$y[11:20] <- NA; d$b[21:30] <- NA
  list(d = d, full = full, tree = tr)
})

test_that("with a class trait too, a gap gets the measured value of its species", {
  s <- rows16(); r <- quiet16(impute(s$d, s$tree, species_col = "sp", verbose = FALSE, seed = 1))
  gap <- is.na(s$d$mass); expect_equal(r$completed$mass[gap], s$full$mass[gap], tolerance = 1e-6)
  expect_identical(as.character(r$completed$size), as.character(s$full$size))
})

test_that("a median longitude across the date line stays near it", {
  lon <- function(x) .gbif_centroid_one(data.frame(decimalLatitude = -17, decimalLongitude = x, hasGeospatialIssues = FALSE,
                                                   basisOfRecord = "HUMAN_OBSERVATION"))$centroid_lon
  expect_equal(abs(lon(c(179.5, 179.8, -179.6, -179.9))), 180, tolerance = 0.01)
  expect_equal(lon(c(10, 20, 60)), 20); expect_equal(lon(c(-120, 100, 110)), 110)
  expect_equal(lon(c(0, 90, 180, -90)), 45)
})

test_that("input errors say what to do", {
  s <- rows16(); cov <- data.frame(sp = s$tree$tip.label, temp = seq_len(40))
  expect_error(quiet16(impute(s$d, s$tree, species_col = "sp", covariates = cov, verbose = FALSE)), "1 row for s1, but `traits` has 3")
  expect_error(quiet16(impute(s$d[0, ], s$tree, species_col = "sp", verbose = FALSE)), "no rows")
  k <- data.frame(sp = s$d$sp, y = s$d$y, k = 5); w <- quiet16(check_pigauto(k, s$tree, species_col = "sp"))$messages
  expect_false(any(grepl("cannot draw it", unlist(w)))); expect_true(any(grepl("measured values are the same", unlist(w))))
})

test_that("fit_baseline() checks its tree and its traits", {
  withr::local_seed(2); tree <- ape::rcoal(40); sp <- tree$tip.label; x <- ape::rTraitCont(tree)
  d <- data.frame(a = x + rnorm(40, 0, 0.2), b = rnorm(40), row.names = sp); d$a[1:8] <- NA
  pd <- quiet16(preprocess_traits(d, tree)); bad <- tree; bad$edge.length[1L] <- -1
  expect_error(fit_baseline(pd, bad), "finite and non-negative")
  expect_error(fit_baseline(pd, ape::drop.tip(tree, sp[1:2])), "not in `tree`")
  empty <- pd; empty$X_scaled[, "a"] <- NA; expect_error(fit_baseline(empty, tree), "All values are missing in: a")
})

test_that("species names lose the spaces around them in a CSV", {
  f <- withr::local_tempfile(fileext = ".csv"); writeLines(c("species,mass", "A ,1", "B,2"), f)
  expect_identical(rownames(read_traits(f)), c("A", "B"))
})

test_that("a tree with most tips at distance zero still gives a graph", {
  a <- withr::with_seed(1, ape::rtree(20)); a$edge.length[] <- 0; a$edge.length[1:3] <- 1
  expect_true(all(is.finite(build_phylo_graph(a, k_eigen = 4L)$adj)))
})

test_that("the summary of a cross-validation shows r for counts and proportions", {
  s <- data.frame(trait = "n", type = "count", metric = c("rmse", "pearson_r"), mean = c(1, 0.29), sd = 0.1)
  out <- capture.output(summary(structure(list(k = 3L, n_reps = 1L, summary = s), class = "pigauto_cv")))
  expect_match(paste(out, collapse = " "), "0.290", fixed = TRUE)
})

tree16 <- ape::read.tree(text = "((a:1,b:1):1,((c:1,d:1):0.5,(e:1,f:1):0.5):0.5);")
sp16 <- rep(letters[1:6], each = 3)

test_that("one value per species in only two species is still copied, with a class trait in the table", {
  d <- data.frame(sp = sp16, x = c(2, 2, NA, 8, 8, NA, rep(NA_real_, 12)), b = rep(c(TRUE, FALSE), 9))
  r <- quiet16(impute(d, tree16, species_col = "sp", log_transform = FALSE, missing_frac = 0, verbose = FALSE))
  expect_equal(r$completed$x[c(3, 6)], c(2, 8), tolerance = 1e-6)
  m <- quiet16(multi_impute(d, tree16, m = 2, species_col = "sp", log_transform = FALSE, verbose = FALSE, seed = 1))
  for (z in m$datasets) expect_equal(z$x[c(3, 6)], c(2, 8), tolerance = 1e-6)
})

test_that("hidden values do not change what is predicted for them", {
  few <- function(z, class) {
    x <- rep(NA_real_, 18); x[c(1, 4, 7)] <- c(1, 3, z); d <- data.frame(sp = sp16, x); if (class) d$b <- rep(c(TRUE, FALSE), 9)
    p <- quiet16(preprocess_traits(d, tree16, species_col = "sp", log_transform = FALSE))
    b <- quiet16(fit_baseline(p, tree16, splits = list(val_idx = integer(), test_idx = 7L)))
    unname(b$mu[3, 1] * p$sds[1] + p$means[1])
  }
  expect_equal(few(5, FALSE), few(11, FALSE)); expect_equal(few(5, TRUE), few(11, TRUE))
  # a composition: its axes come from the rows that are left
  part <- function(z) {
    a <- c(.1, .2, .3, .4, .15, .2); b <- a; b[6] <- z
    p <- quiet16(preprocess_traits(data.frame(a, b, c = 1 - a - b, row.names = tree16$tip.label), tree16,
                                   multi_proportion_groups = list(diet = c("a", "b", "c"))))
    s <- list(val_idx = integer(), test_idx = c(6L, 12L, 18L)); tm <- p$trait_map[[1L]]
    f <- quiet16(fit_baseline(p, tree16, splits = s))$mu["f", tm$latent_cols]
    list(cols = ncol(.composition_in(p, s)$data$X_scaled), fill = unname(f * tm$sd + tm$mean))
  }
  one <- part(.2); two <- part(.3); expect_equal(c(one$cols, two$cols), c(1L, 1L)); expect_equal(one$fill, two$fill, tolerance = 1e-5)
})

test_that("measurement units do not turn different rows into one value per species", {
  for (u in c(1, 1e-9)) {
    p <- quiet16(preprocess_traits(data.frame(sp = sp16, x = (1:18) * u), tree16, species_col = "sp", log_transform = FALSE, scale = FALSE))
    expect_null(.rt_fixed(p$X_scaled, p))
  }
})

test_that("a star tree gives no lambda with several rows per species", {
  star <- ape::read.tree(text = "(a:1,b:1,c:1,d:1,e:1,f:1);"); d <- data.frame(sp = sp16, x = as.numeric(1:18)); d$x[3] <- NA
  expect_true(is.na(quiet16(fit_baseline(preprocess_traits(d, star, species_col = "sp", log_transform = FALSE), star))$lambda_per_trait))
})

test_that("covariates paired by position under foreign numbers give a warning, and an empty ordered trait an error", {
  d <- data.frame(sp = letters[1:6], x = c(1:5, NA_real_)); cv <- data.frame(temp = 10:15, row.names = as.character(101:106))
  expect_warning(preprocess_traits(d, tree16, species_col = "sp", covariates = cv), "no species and no row names")
  o <- data.frame(size = ordered(rep(NA_character_, 6), levels = c("small", "medium", "large")), row.names = tree16$tip.label)
  expect_error(quiet16(impute(o, tree16, verbose = FALSE)), "missing in: size")
})

tr16 <- ape::compute.brlen(ape::stree(8, type = "balanced")); tr16$tip.label <- paste0("t", 1:8)

test_that("a proportion that is always 0 is filled with 0", {
  d <- data.frame(y = c(2, 5, 1, 3, 8, 4, 6, NA), p = c(rep(0, 7), NA), row.names = tr16$tip.label)
  z <- quiet16(multi_impute(d, tr16, m = 2, trait_types = c(p = "proportion"), seed = 1, verbose = FALSE))
  expect_equal(vapply(z$datasets, function(x) x$p[8], 0), c(0, 0))
  expect_equal(quiet16(impute(d, tr16, trait_types = c(p = "proportion"), seed = 1, verbose = FALSE))$completed$p[8], 0)
})

test_that("the pooled table over trees gives a class stored as 0/1 its most frequent class", {
  t2 <- tr16; t2$tip.label[1:7] <- paste0("t", 9:15)
  d <- data.frame(y = as.numeric(1:15), b = c(rep(0, 7), NA, rep(1, 7)), row.names = paste0("t", 1:15)); d$y[8] <- NA
  z <- quiet16(multi_impute_trees(d, list(tr16, tr16, t2), m_per_tree = 1, trait_types = c(b = "binary"), seed = 1, verbose = FALSE))
  one <- vapply(z$datasets, function(x) x$b[8], 0)
  expect_equal(z$pooled_point$b[8], as.numeric(sum(one) >= 2)); expect_true(is.numeric(z$pooled_point$b))
})

test_that("gaps that only some trees can fill give a warning with the species", {
  set.seed(3); d <- data.frame(a = rnorm(8), n = rnorm(8), row.names = tr16$tip.label); d$a[1:2] <- NA
  run <- function() suppressMessages(multi_impute_trees(d, list(tr16, ape::drop.tip(tr16, "t1")), n_trees = 2, m_per_tree = 1, seed = 1, verbose = FALSE))
  said <- character(0); withCallingHandlers(run(), warning = function(w) { said <<- c(said, conditionMessage(w)); invokeRestart("muffleWarning") })
  expect_true(any(grepl("Not every tree has this species: t1", said, fixed = TRUE)))
})

test_that("classes beside a composition are counted by their steps", {
  a <- (1:16) / 20
  d <- data.frame(sp = rep(tr16$tip.label, each = 2), k = factor(rep(c("A", "A", "A", "A", "B", "B", "C", "C"), each = 2)), a = a, b = 1 - a)
  d[1, c("a", "b")] <- NA
  z <- quiet16(multi_impute(d, tr16, species_col = "sp", m = 2, multi_proportion_groups = list(g = c("a", "b")), seed = 1, verbose = FALSE))
  expect_equal(unname(diag(z$posterior$pair_counts)[1:2]), c(8, 4)); expect_equal(ncol(z$posterior$params$Sigma_phy), 3L)
})

test_that("the ranking of what to measure next holds for far relatives and for known compositions", {
  s <- matrix(exp(-50), 5, 5); diag(s) <- 0
  expect_equal(lp_entropy_reduction_binary(c(1, 1, 0, 0, NA), s), log(2), tolerance = 1e-6)
  oh <- cbind(c(1, 1, 0, 0, NA), c(0, 0, 1, 1, NA)); expect_equal(lp_entropy_reduction_categorical(oh, s), log(2), tolerance = 1e-6)
  t7 <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1,e:1,f:1,g:1):1);"); u <- c(NA, .4, (1:5) / 6)
  d <- data.frame(x = u, y = 1 - u, row.names = letters[1:7]); d$y[2] <- NA
  r <- quiet16(impute(d, t7, missing_frac = 0, multi_proportion_groups = list(g = c("x", "y")), verbose = FALSE))
  expect_equal(suggest_next_observation(r)$delta, suggest_next_observation(r, method = "one_at_a_time")$delta, tolerance = 1e-6)
})

test_that("tied class probabilities are scored as they are filled", {
  tm <- list(name = "k", type = "categorical", levels = c("b", "a", "c"), n_latent = 3L, latent_cols = 1:3)
  p <- matrix(c(1, 1, 0), 1); expect_equal(as.character(decode_from_latent(p, list(tm), "s")$imputed$k), "a")
  expect_equal(evaluate_imputation(p, matrix(c(0, 1, 0), 1), list(test_idx = 1:3, val_idx = integer()), trait_map = list(tm))$accuracy, 1)
})

test_that("read_traits() keeps all levels of a factor", {
  f <- factor(c("low", "high"), levels = c("low", "mid", "high"))
  for (how in c("ordered_cols", "factor_cols")) {
    expect_equal(levels(do.call(read_traits, c(list(data.frame(species = c("a", "b"), x = f)), stats::setNames(list("x"), how)))$x), levels(f))
  }
})

test_that("requests that cannot be met say why", {
  expect_error(make_missing_splits(cbind(c(1, NA, NA, NA), 1:4), seed = 4, mechanism = "MAR_trait"), "cannot drive the gaps")
  d <- data.frame(x = c(rep(4, 7), NA), row.names = tr16$tip.label)
  expect_error(multi_impute(d, tr16, m = 2, log_transform = FALSE, verbose = FALSE), "only one measured value")
  z <- data.frame(y = c(1, 3, 2, 5), x = 1:4); z$x2 <- z$x
  expect_error(pool_mi(list(lm(y ~ x + x2, z), lm(y ~ x + x2, z))), "no finite estimate for: x2")
})

test_that("progress is shown by steps and by a bar with the time left", {
  bar <- function(live) {
    done <- .progress_bar(4, "Trees", live = live); out <- character(0)
    withCallingHandlers(for (i in 1:4) done(i), message = function(m) { out <<- c(out, conditionMessage(m)); invokeRestart("muffleMessage") }); out
  }
  line <- bar(FALSE); expect_length(line, 4L); expect_match(line[2], "^Trees: 2 of 4, about .* left"); expect_match(line[4], "4 of 4, done in")
  # (the count goes on while the bar waits)
  k <- 0; slow <- .progress_bar(4, "Trees", wait = 0.2); slow(k <- k + 1); slow(k <- k + 1); Sys.sleep(0.3)
  expect_message(slow(k <- k + 1), "3 of 4")
  live <- bar(TRUE); expect_match(live[1], "[=====               ] 1 of 4", fixed = TRUE); expect_match(live[length(live)], "4 of 4, done in .*\n$")
  expect_equal(c(.time_text(30), .time_text(600), .time_text(7200)), c("30 s", "10 min", "2 h"))
  set.seed(3); d <- data.frame(a = rnorm(8), n = rnorm(8), row.names = tr16$tip.label); d$a[1] <- NA
  said <- function(expr) { out <- character(0); withCallingHandlers(suppressWarnings(expr), message = function(m) { out <<- c(out, conditionMessage(m)); invokeRestart("muffleMessage") }); paste(out, collapse = "") }
  one <- said(multi_impute(d, tr16, m = 2, seed = 1)); expect_match(one, "Step 1 of 3.*Step 2 of 3.*Step 3 of 3: filling 2 completed data sets")
  all <- said(multi_impute_trees(d, list(tr16, tr16), n_trees = 2, seed = 1)); expect_match(all, "2 of 2, done in"); expect_no_match(all, "epochs"); expect_no_match(all, "Step 1 of 3")
  expect_no_match(said(multi_impute_trees(d, list(tr16, tr16), n_trees = 2, seed = 1, verbose = FALSE)), "Trees|Step")
})

test_that("a search says how long it has been running, in a call that shows its steps", {
  said <- function(live, ago) {
    f <- function() { .local_steps(TRUE); .steps$from <- .steps$from - ago; .steps$last <- .steps$last - ago; .still_running(live); .still_running(live) }
    out <- character(0); withCallingHandlers(f(), message = function(m) { out <<- c(out, conditionMessage(m)); invokeRestart("muffleMessage") }); out
  }
  expect_length(said(TRUE, 2), 0L); live <- said(TRUE, 30)
  expect_length(live, 2L); expect_match(live[1], "^\r  still searching for the best fit, 3[01] s so far"); expect_equal(live[2], "\n")
  expect_length(said(FALSE, 30), 0L); expect_match(said(FALSE, 130), "3 min so far")
  expect_silent(.still_running(TRUE)); expect_false(isTRUE(.steps$on))
})

test_that("the variances and covariances of class tables vary as much as separate runs of exact steps say", {
  skip_on_cran(); skip_on_covr()   # (a minute or more)
  set.seed(4); n <- 130L; tree <- ape::rcoal(n); L <- t(chol(stats::cov2cor(ape::vcv(tree))))
  z <- sapply(1:4, function(k) 0.8 * L %*% stats::rnorm(n) + 0.6 * stats::rnorm(n)); z[, 2:4] <- z[, 2:4] + 0.7 * z[, 1]
  d <- data.frame(x = z[, 1], y = z[, 2], a = z[, 3] > 0, b = z[, 4] > 0.3, row.names = tree$tip.label)
  for (j in 1:4) d[sample(n, 50), j] <- NA
  dat <- suppressMessages(preprocess_traits(d, tree)); lat <- .fit_baseline_latent(dat, tree, for_draws = TRUE)
  spread <- function(way) {
    withr::local_options(pigauto.class_draws = way); set.seed(1)
    r <- .joint_pmm_tree_draws(lat$fit, 200L, par_draw = TRUE, sampler = "profile", each = function(q) NULL)
    p <- attr(r, "par"); list(sd = apply(p, 2L, stats::sd), from = attr(r, "sampling")$from)
  }
  chains <- spread("chains"); exact <- spread("exact"); quick <- spread("normal")
  expect_identical(chains$from, "chains"); expect_identical(quick$from, "normal")
  v <- exact$sd > 0; off <- function(r) log(r$sd / exact$sd)[v]
  expect_lt(max(abs(off(chains))), 0.6); expect_lt(abs(mean(off(chains))), 0.1)
  expect_lt(mean(off(quick)), -0.05)       # (the fast draws vary too little, as the help page says)
})

test_that("profile_precision picks the draws of the covariances", {
  skip_on_cran()
  set.seed(2); n <- 110L; tree <- ape::rcoal(n); x <- stats::rnorm(n)
  d <- data.frame(x = x, y = x + stats::rnorm(n), a = x > 0.2, row.names = tree$tip.label); for (j in 1:3) d[sample(n, 20), j] <- NA
  from <- function(...) suppressMessages(suppressWarnings(multi_impute(d, tree, m = 5L, seed = 1L, verbose = FALSE, ...)))$posterior$sampling$from
  expect_identical(from(), "chains"); expect_identical(from(profile_precision = "fast"), "normal")
  expect_error(from(profile_precision = "quick"), "should be one of")
  # (several rows per species: another model, the same names)
  r <- data.frame(species = rep(tree$tip.label[1:40], each = 2)); r$x <- stats::rnorm(80) + rep(x[1:40], each = 2); r$a <- r$x + stats::rnorm(80) > 0
  r$x[sample(80, 15)] <- NA; r$a[sample(80, 15)] <- NA
  rows <- function(...) suppressMessages(suppressWarnings(multi_impute(r, ape::keep.tip(tree, tree$tip.label[1:40]), species_col = "species", m = 5L, seed = 1L,
                                                                       verbose = FALSE, ...)))$posterior$sampling$from
  expect_identical(rows(), "chains"); expect_identical(rows(profile_precision = "fast"), "normal")
  expect_null(getOption("pigauto.class_draws"))
})

test_that("when the chains do not move, the quick draws take their place with a message, for one or several rows per species", {
  skip_on_cran(); skip_on_covr()
  real <- .fit_sampler
  local_mocked_bindings(.fit_sampler = function(...) { r <- real(...); if (!is.null(r)) r$chained <- function(...) NULL; r })
  set.seed(3); n <- 110L; tree <- ape::rcoal(n); x <- stats::rnorm(n)
  d <- data.frame(x = x, y = x + stats::rnorm(n), a = x > 0.2, row.names = tree$tip.label); for (j in 1:3) d[sample(n, 20), j] <- NA
  expect_message(m <- suppressWarnings(multi_impute(d, tree, m = 5L, seed = 1L, verbose = FALSE)), "accurate draws of the covariances could not be made")
  expect_identical(m$posterior$sampling$from, "normal")
  small <- ape::keep.tip(tree, tree$tip.label[1:40]); r <- data.frame(species = rep(small$tip.label, each = 2)); r$x <- stats::rnorm(80); r$a <- r$x + stats::rnorm(80) > 0
  r$x[sample(80, 15)] <- NA; r$a[sample(80, 15)] <- NA
  expect_message(m <- suppressWarnings(multi_impute(r, small, species_col = "species", m = 5L, seed = 1L, verbose = FALSE)), "accurate draws of the covariances could not be made")
  expect_identical(m$posterior$sampling$from, "normal")
})
