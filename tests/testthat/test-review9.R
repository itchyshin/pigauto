# Faults found in the ninth outside review and in a search of the whole package.

small <- function(seed = 41, n = 12) {
  set.seed(seed)
  tr <- ape::rtree(n)
  x <- as.numeric(seq_len(n)); x[2] <- NA
  list(tree = tr, d = data.frame(x, y = sin(seq_len(n)), row.names = tr$tip.label))
}
go <- function(d, tree, ...) suppressWarnings(suppressMessages(impute(d, tree, gnn = FALSE, verbose = FALSE, ...)))

test_that("a covariate that varies only among unmeasured rows does not remove the effect of another", {
  withr::local_options(pigauto.mar_shift = TRUE)
  set.seed(17)
  tr <- ape::rtree(24); sp <- tr$tip.label
  d <- data.frame(sp = rep(sp, each = 2), y = stats::rnorm(48) + rep(c(-2, 2), 24))
  d$y[25:48] <- NA
  x <- data.frame(sp = d$sp, x = rep(c(-1, 1), 24))
  fit <- function(x) go(d, tr, species_col = "sp", covariates = x, seed = 1, log_transform = FALSE)
  a <- fit(x)
  for (j in 1:11) x[[paste0("z", j)]] <- as.numeric(d$sp == sp[12 + j]) * x$x
  b <- fit(x)
  expect_equal(b$completed$y[47:48], a$completed$y[47:48], tolerance = 1e-3)
  expect_gt(diff(b$completed$y[47:48]), 2)
  # a gap that needs the effect of z1, which no measured row shows, has a wider SE
  se <- function(r) r$prediction$se[rownames(r$prediction$se) == sp[13], "y"]
  expect_true(all(se(b) > se(a)))
})

test_that("rows that need an unknown effect have no variance, also when no slope can be fitted", {
  sp <- c(1, 1, 2, 2, 3, 3)
  dev <- cbind(a = c(-1, 1, 0, 0, 0, 0), b = c(0, 0, -1, 1, 0, 0), c = c(0, 0, 0, 0, -1, 1))
  r <- .latent_rows(c(1, 2, 1, 3, NA, NA), sp, 3L, dev)
  expect_null(r$slope)
  expect_equal(is.na(r$slope_var), c(FALSE, FALSE, FALSE, FALSE, TRUE, TRUE))
})

test_that("posterior draws do not depend on the unit or the unevenness of the branches", {
  Y <- matrix(c(NA, 2, -1, 0, 1), 5, dimnames = list(letters[1:5], "x"))
  check <- function(tr) {
    pr <- .mip_problem(Y, tr)
    R <- stats::cov2cor(ape::vcv(tr))
    expect_equal(as.matrix(solve(as.matrix(pr$Qc)))[1, 1], 1, tolerance = 1e-3)
    expect_equal(as.numeric(.mip_cond_mean(pr, matrix(1), matrix(0.1), mu = 0))[1],
                 R[1, 2] * 2 / 1.1, tolerance = 1e-3)
  }
  for (k in c(1, 1e-14, 1e-100, 1e100)) {
    tr <- ape::read.tree(text = "((a:1,b:1):2,c:3,d:3,e:3);")
    tr$edge.length <- tr$edge.length * k
    check(tr)
  }
  check(ape::read.tree(text = "((a:1,b:1):2,c:3,d:3,e:1e10);"))
})

test_that("coverage counts the cells that have a standard error", {
  r <- evaluate_imputation(matrix(c(1, 3, 2), 3), matrix(c(1, 2, 3), 3),
                           list(val_idx = integer(), test_idx = 1:3), matrix(c(.1, NA, .1), 3))
  expect_equal(r$coverage_95[r$split == "test"], 0.5)
  r <- evaluate_imputation(matrix(c(1, 3, 2), 3), matrix(c(1, 2, 3), 3),
                           list(val_idx = integer(), test_idx = 1:3), matrix(NA_real_, 3))
  expect_true(is.na(r$coverage_95[r$split == "test"]))
})

test_that("the report does not score a trait without training values, nor claim a network", {
  s <- small()
  s$d$x <- c(10, rep(NA_real_, 11))
  for (on in c(FALSE, TRUE)) {
    withr::local_options(pigauto.mar_shift = on)
    z <- NULL
    for (seed in 1:40) {
      z <- go(s$d, s$tree, seed = seed)
      if (1 %in% z$fit$splits$test_idx || which(!is.na(z$data$X_scaled[, "x"])) %in% z$fit$splits$test_idx) break
    }
    f <- withr::local_tempfile(fileext = ".html")
    suppressWarnings(suppressMessages(pigauto_report(z, output_path = f, open = FALSE)))
    h <- paste(readLines(f), collapse = "\n")
    expect_match(h, "not scored: fewer than two values")
    expect_no_match(h, "0.0000 (n=1)", fixed = TRUE)
    expect_no_match(h, "spectral encoding|label propagation|<div class=\"value\">ON</div>")
    expect_no_match(paste(utils::capture.output(print(z$fit)), collapse = " "), "k_eigen")
  }
})

test_that("species called 1, 2, ... with several rows can be evaluated and cross-validated", {
  s <- small()
  s$tree$tip.label <- as.character(1:12)
  x <- s$d$x
  rr <- data.frame(id = rep(12:1, 2), x = c(x, x + 1), y = sin(1:24))
  z <- go(rr, s$tree, species_col = "id", seed = 1)
  p <- suppressWarnings(predict(z$fit, evaluation = TRUE))
  X <- z$data$X_scaled
  expect_s3_class(suppressWarnings(evaluate_imputation(p, X, z$fit$splits)), "data.frame")
  expect_no_error(suppressWarnings(suppressMessages(
    cross_validate(z$data, s$tree, k = 3, seeds = 1, gnn = FALSE, verbose = FALSE))))
  # other rows are still refused
  expect_error(suppressWarnings(evaluate_imputation(p, X[24:1, ], z$fit$splits)), "another order")
})

test_that("a trait keeps its spread when its logarithms are all equal", {
  s <- small()
  s$d$x <- (1 + s$d$x * 1e-15) * 1e100
  expect_message(z <- suppressWarnings(impute(s$d, s$tree, gnn = FALSE, verbose = FALSE, seed = 3)),
                 "Not log-transformed.*x")
  expect_gt(z$prediction$se[s$tree$tip.label[2], "x"], 0)
  expect_no_match(paste(z$prediction$se_note, collapse = " "), "do not vary")
  # values that differ by rounding only here and there are logged as before
  d <- small()$d; d$x[3:4] <- c(0.3, 0.1 + 0.2)
  expect_true(preprocess_traits(d, s$tree)$trait_map[[1]]$log_transform)
})

test_that("plot_uncertainty() takes a table whose rows are named after single animals", {
  s <- small()
  sp <- s$tree$tip.label
  rr <- data.frame(id = rep(rev(sp), 2), x = c(s$d$x, s$d$x + 1), y = sin(1:24),
                   row.names = paste0("bird", 1:24))
  z <- go(rr, s$tree, species_col = "id", seed = 1)
  a <- plot_uncertainty(z, rr, "x")
  rownames(rr) <- NULL
  expect_equal(a$data, plot_uncertainty(z, rr, "x")$data)
})

test_that("a trait can be called like a class of another trait", {
  s <- small()
  s$d$x <- factor(s$d$x %% 3); s$d$y[3] <- NA
  names(s$d)[2] <- "x=1"
  pd <- suppressMessages(preprocess_traits(s$d, s$tree))
  expect_false(anyDuplicated(colnames(pd$X_scaled)) > 0)
  expect_true("x=1" %in% colnames(pd$X_scaled))
  a <- fit_baseline(pd, s$tree, predict_method = "per_column")
  b <- fit_baseline(pd, s$tree, predict_method = "per_column", lambda_fixed = a$lambda_per_trait)
  expect_equal(b$mu, a$mu, tolerance = 1e-6)
  for (on in c(FALSE, TRUE)) {
    withr::local_options(pigauto.mar_shift = on)
    e <- s$d; names(e)[2] <- "y"
    z <- go(s$d, s$tree, seed = 1)
    expect_equal(unname(as.matrix(z$prediction$imputed_latent)),
                 unname(as.matrix(go(e, s$tree, seed = 1)$prediction$imputed_latent)), tolerance = 1e-8)
  }
})

test_that("analysis-aware imputation does not depend on units", {
  d <- small()$d
  fill <- function(k, kx = 1) {
    d$y <- d$y * k; d$x <- d$x * kx
    multi_impute_analysis(d, y ~ x, "x", m = 3, seed = 1)$datasets[[1]]$x[2] / kx
  }
  for (k in c(1e200, 1e-200)) {
    expect_equal(fill(k), fill(1), tolerance = 1e-6)
    expect_equal(fill(1, k), fill(1), tolerance = 1e-6)
  }
})

test_that("the note about missing SEs does not advise a model that is already on", {
  withr::local_options(pigauto.row_model = "means")   # (the model for species means, still the way out)
  s <- small(); sp <- s$tree$tip.label
  rr <- data.frame(id = c(sp, sp[1:2]), x = c(s$d$x, 1.5, 3), y = sin(1:14))
  withr::local_options(pigauto.mar_shift = TRUE)
  n <- go(rr, s$tree, species_col = "id", seed = 1)$prediction$se_note
  expect_no_match(n, "trait_model = \"joint\"", fixed = TRUE)
  expect_match(n, "too few species have several measured rows")
  withr::local_options(pigauto.mar_shift = FALSE)
  expect_match(go(rr, s$tree, species_col = "id", seed = 1)$prediction$se_note,
               "trait_model = \"joint\"", fixed = TRUE)
})

test_that("lambda_mode = \"fixed_1\" holds numeric traits at 1 next to class traits", {
  set.seed(3)
  tr <- ape::rcoal(50); R <- stats::cov2cor(ape::vcv(tr))
  bm <- function() drop(t(chol(R + diag(1e-8, 50))) %*% stats::rnorm(50))
  x <- bm()
  d <- data.frame(x = x, y = bm(), g = factor(sample(c("a", "b"), 50, TRUE)), row.names = tr$tip.label)
  hide <- sample(50, 12); d$x[hide] <- NA
  pd <- suppressMessages(preprocess_traits(d, tr, log_transform = FALSE))
  o <- setdiff(seq_len(50), hide)
  W <- solve(R[o, o] + diag(1e-8, length(o))); one <- rep(1, length(o))
  mu <- sum(W %*% x[o]) / sum(W)
  want <- mu + drop(R[hide, o] %*% W %*% (x[o] - mu))
  for (how in list(list(predict_method = "exact"), list(predict_method = "per_column", joint_refine_iter = 2L))) {
    b <- suppressWarnings(suppressMessages(do.call(
      fit_baseline, c(list(pd, tr, lambda_mode = "fixed_1"), how))))
    expect_equal(unname(b$lambda_per_trait[c("x", "y")]), c(1, 1))
    expect_equal(b$lambda_block, 1)
    got <- b$mu[hide, "x"] * pd$trait_map[[1]]$sd + pd$trait_map[[1]]$mean
    expect_lt(sqrt(mean((got - want)^2)), 0.25 * stats::sd(x))
  }
})

test_that("a trait with a few values is not linked to the others by chance", {
  # four traits with correlation 0.7 known well, the fifth from pairs of noise that agree
  K <- 5L; up <- upper.tri(diag(K)); ij <- which(up, arr.ind = TRUE)
  few <- ij[, 2] == 5L
  z <- ifelse(few, 0.4, atanh(0.7)); v <- ifelse(few, 0.5, 1 / 57)
  p <- .z_prior_pairs(z, v, rep(TRUE, 10), K, rep(1, 10))
  expect_lt(max(abs(tanh(p$centre[few]))), 0.35)
  expect_equal(tanh(p$centre[!few]), rep(0.7, 6), tolerance = 0.03)
  # with the values of a well known trait the link stays
  z[few] <- atanh(0.7); v[few] <- 1 / 57
  p <- .z_prior_pairs(z, v, rep(TRUE, 10), K, rep(1, 10))
  expect_equal(tanh(p$centre), rep(0.7, 10), tolerance = 0.03)
  # negative links keep their sign
  z[few] <- -atanh(0.7)
  p <- .z_prior_pairs(z, v, rep(TRUE, 10), K, ifelse(few, -1, 1))
  expect_equal(tanh(p$centre[few]), rep(-0.7, 4), tolerance = 0.03)
})

test_that("separate draws of a zero-inflated count hold measured values only with \"pmm\"", {
  set.seed(12)
  tr <- ape::rcoal(45)
  zi <- ifelse(stats::runif(45) < 0.4, 0, 20 * sample(1:6, 45, TRUE)); zi[sample(45, 14)] <- NA
  d <- data.frame(zi = as.integer(zi), y = stats::rnorm(45), row.names = tr$tip.label)
  z <- suppressWarnings(suppressMessages(impute(
    d, tr, trait_types = c(zi = "zi_count"), gnn = FALSE, n_imputations = 8, match_observed = "pmm",
    verbose = FALSE, seed = 12)))
  got <- unlist(lapply(z$prediction$imputed_datasets, function(x) x$zi))
  expect_length(setdiff(got, zi), 0)
})

test_that("plots and the report say what they do not show", {
  set.seed(5)
  tr <- ape::rcoal(50)
  zi <- ifelse(stats::runif(50) < 0.4, 0, 3 * sample(1:6, 50, TRUE))
  k <- stats::runif(50)
  d <- data.frame(a = stats::rnorm(50), b = stats::rnorm(50), zi = as.integer(zi),
                  g = factor(sample(c("n", "y"), 50, TRUE)), p1 = k, p2 = 1 - k, row.names = tr$tip.label)
  d$b[-(10:13)] <- NA; d$zi[1:6] <- NA; d$g[1:6] <- NA; d$a[7:9] <- NA
  z <- go(d, tr, trait_types = c(zi = "zi_count"), multi_proportion_groups = list(cp = c("p1", "p2")),
          log_transform = FALSE, seed = 5)
  # a trait without a score: the band is the prediction and its SE
  p <- z$prediction
  skip_if_not(is.na(z$fit$conformal_scores[["b"]]))
  g <- ggplot2::ggplot_build(plot_uncertainty(p, trait_name = "b"))
  lower <- unlist(lapply(g$data, function(x) x$ymin))
  expect_true(any(is.finite(lower)))
  grDevices::pdf(NULL); withr::defer(grDevices::dev.off())
  expect_error(plot(p, type = "probabilities", trait = "zi"), "probabilit")
  expect_error(plot(p, type = "probabilities", trait = "cp"), "probabilit")
  expect_no_error(plot(p, type = "probabilities"))
  f <- withr::local_tempfile(fileext = ".html")
  suppressWarnings(suppressMessages(pigauto_report(z, output_path = f, open = FALSE)))
  h <- readLines(f)
  for (w in c("<td>zi</td>", "<td>cp</td>")) expect_match(grep(w, h, value = TRUE, fixed = TRUE)[1], "see evaluate\\(\\)")
})
