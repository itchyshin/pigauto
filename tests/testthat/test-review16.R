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
