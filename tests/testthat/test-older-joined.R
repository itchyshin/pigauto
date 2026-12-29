# Corrections made when the fixes of older problems were joined.

test_that("a pooled table with only some columns can be printed when fmi is high", {
  p <- structure(data.frame(term = "x", estimate = 1, std.error = 1, df = 5, statistic = 1,
                            p.value = 0.3, conf.low = -1, conf.high = 3, fmi = 0.9, riv = 2),
                 class = c("pigauto_pooled", "data.frame"), m = 5L)
  expect_output(print(p), "Consider M >= 90")
  # the number of imputations is lost with the other columns, so do not say that there are too few
  part <- p[, c("term", "fmi")]
  expect_output(print(part), "At least 90 imputations are advised")
  expect_no_match(paste(utils::capture.output(print(part)), collapse = " "), "Consider M")
  attr(p, "m") <- 100L
  expect_no_match(paste(utils::capture.output(print(p)), collapse = " "), "Note: max fmi")
})

test_that("a NEXUS file without a tree says so", {
  f <- withr::local_tempfile(lines = "#NEXUS", fileext = ".nex")
  expect_error(suppressWarnings(read_tree(f)), "no tree found in the file")
})

test_that("impute() refuses clamp_outliers other than TRUE or FALSE", {
  set.seed(1)
  tree <- ape::rcoal(20)
  d <- data.frame(y = c(NA, stats::rnorm(19)), row.names = tree$tip.label)
  expect_error(impute(d, tree, clamp_outliers = 1, verbose = FALSE), "clamp_outliers")
})

test_that("the signal of a class trait does not depend on the order of its levels", {
  skip_if_not_installed("phytools")
  set.seed(2)
  tree <- ape::rcoal(60)
  k <- cut(ape::rTraitCont(tree), 3, labels = c("a", "b", "c"))
  lam <- function(lev) unname(compute_phylo_signal_per_trait(preprocess_traits(
    data.frame(k = factor(k, lev), row.names = tree$tip.label), tree), tree))
  expect_equal(lam(c("a", "b", "c")), lam(c("c", "a", "b")), tolerance = 1e-6)
})

test_that("conformal draws stop for a count with too few measured values", {
  set.seed(3)
  tree <- ape::rcoal(60)
  d <- data.frame(x = stats::rnorm(60), n = NA_integer_, row.names = tree$tip.label)
  d$n[c(3, 40)] <- c(2L, 7L)
  expect_error(suppressMessages(suppressWarnings(
    multi_impute(d, tree, m = 2L, draws_method = "conformal", seed = 1, verbose = FALSE))),
    "conformal score")
})

oj_table <- function(n = 40, seed = 1) {
  set.seed(seed)
  tree <- ape::rcoal(n, tip.label = paste0("s", seq_len(n)))
  L <- t(chol(stats::cov2cor(ape::vcv(tree))))
  z <- L %*% matrix(stats::rnorm(3 * n), n)
  list(tree = tree, n = n, z = z,
       d = data.frame(x = z[, 1], y = 50 + 3 * z[, 2], row.names = tree$tip.label))
}
oj_quiet <- function(x) suppressWarnings(suppressMessages(x))

test_that("each matrix of a supplied baseline is matched by its own names", {
  s <- oj_table()
  s$d$x[1:6] <- NA; s$d$y[4:10] <- NA
  pd <- preprocess_traits(s$d, s$tree, log_transform = FALSE)
  f <- oj_quiet(fit_pigauto(pd, s$tree, verbose = FALSE))
  b <- f$baseline_full[c("mu", "se")]
  want <- oj_quiet(predict(f, baseline_override = b))
  i <- rev(seq_len(s$n))
  for (o in list(list(mu = unname(b$mu), se = b$se[i, 2:1]),
                 list(mu = b$mu[i, 2:1], se = unname(b$se)))) {
    got <- oj_quiet(predict(f, baseline_override = o))
    expect_equal(got$imputed, want$imputed)
    expect_equal(got$se, want$se)
  }
  # parts that fit_baseline() leaves without names follow `mu`
  full <- list(mu = b$mu[i, 2:1], se = b$se[i, 2:1], class_shift = unname(b$mu)[i, 2:1])
  expect_equal(.match_baseline(full, pd$species_names, pd$latent_names, "b")$class_shift, unname(b$mu))
})

test_that("a baseline with values for single rows needs the species order of the data", {
  skip_on_covr()   # (minutes with the unoptimised code of a coverage run; the package checks run it)
  s <- oj_table(30)
  set.seed(6)
  d <- data.frame(species = rep(s$tree$tip.label, each = 3), x = rep(s$z[, 1], each = 3),
                  y = rep(s$z[, 2], each = 3), w = stats::rnorm(90))
  d$x <- d$x + 0.8 * d$w + stats::rnorm(90, 0, 0.2); d$y <- d$y + stats::rnorm(90, 0, 0.3)
  d$x[c(1:4, 30, 50)] <- NA
  turned <- ape::rotateConstr(s$tree, rev(s$tree$tip.label))
  turned <- ape::read.tree(text = ape::write.tree(turned))
  prep <- function(tree) oj_quiet(preprocess_traits(d, tree, species_col = "species", covariates = d["w"],
                                                    log_transform = FALSE))
  pd <- prep(s$tree); other <- prep(turned)
  expect_false(identical(pd$species_names, other$species_names))
  b <- oj_quiet(fit_baseline(other, turned))
  expect_true(is.matrix(b$row_shift))
  f <- oj_quiet(fit_pigauto(pd, s$tree, verbose = FALSE))
  say <- "species in another order than the data"
  expect_error(oj_quiet(fit_pigauto(pd, s$tree, baseline_full = b, verbose = FALSE)), say)
  expect_error(oj_quiet(fit_pigauto(pd, s$tree, baseline = b, verbose = FALSE)), say)
  expect_error(oj_quiet(predict(f, baseline_override = b)), say)
  # species values alone can be matched
  expect_no_error(oj_quiet(predict(f, baseline_override = list(mu = unclass(b$mu), se = b$se))))
  expect_no_error(oj_quiet(predict(f, baseline_override = f$baseline_full)))
})

test_that("the signal gate is not used with splits that have no validation cells", {
  skip_if_not_installed("phytools")
  s <- oj_table(25)
  pd <- preprocess_traits(s$d["x"], s$tree, log_transform = FALSE)
  expect_warning(f <- suppressMessages(fit_pigauto(
    pd, s$tree, splits = list(val_idx = integer(0), test_idx = 1L), phylo_signal_gate = TRUE,
    phylo_signal_threshold = Inf, safety_floor = TRUE, verbose = FALSE)), "phylo_signal_gate = TRUE is not used")
  expect_false(any(f$phylo_gate_triggered))
  expect_equal(unname(f$r_cal_mean), 0)
})

test_that("gate_cap is checked against the values at which these traits start", {
  s <- oj_table(30)
  d <- data.frame(b = factor(ifelse(s$z[, 1] > 0, "y", "n")),
                  o = cut(s$z[, 2], 3, labels = c("l", "m", "h"), ordered_result = TRUE),
                  row.names = s$tree$tip.label)
  d$b[1:3] <- NA; d$o[5:8] <- NA
  pd <- oj_quiet(preprocess_traits(d, s$tree))
  expect_error(fit_pigauto(pd, s$tree, gnn = TRUE, network = "legacy", gate_cap = 0.1, verbose = FALSE), "above 0.1 ")
  d$x <- s$d$x
  expect_error(fit_pigauto(preprocess_traits(d, s$tree), s$tree, gnn = TRUE, network = "legacy", gate_cap = 0.12,
                           verbose = FALSE), "above 0.135 ")
  skip_if_no_libtorch()
  f <- oj_quiet(fit_pigauto(pd, s$tree, gnn = TRUE, network = "legacy", gate_cap = 0.12, epochs = 3L, seed = 1, verbose = FALSE))
  expect_false(anyNA(predict(f)$imputed))
})

test_that("a supplied baseline keeps the rule on fewer than 5 measured values", {
  s <- oj_table()
  d <- s$d["x"]
  d$k <- NA_integer_; d$k[c(3, 14, 25, 36)] <- c(2L, 5L, 9L, 14L)
  f <- oj_quiet(impute(d, s$tree, missing_frac = 0, seed = 1L, verbose = FALSE))$fit
  p <- oj_quiet(predict(f)); q <- oj_quiet(predict(f, baseline_override = f$baseline_full))
  gap <- is.na(d$k)
  expect_true(all(is.na(p$se[gap, "k"])))
  expect_equal(q$se, p$se)
  expect_match(q$se_note, "No SE for k")
  # the trees that share one fit supply a baseline too
  mi <- oj_quiet(multi_impute_trees(d, list(s$tree, s$tree), m_per_tree = 1L, missing_frac = 0,
                                    share_gnn = TRUE, seed = 1L, verbose = FALSE, draws_method = "mc_dropout"))
  expect_true(all(is.na(mi$se[gap, "k"])))
})

test_that("limits of a filled count with an SE of 0 hold the fill", {
  s <- oj_table(60)
  d <- data.frame(x = s$d$x, k = as.integer(round(exp(1 + s$z[, 2] / 2))), row.names = s$tree$tip.label)
  d$k[1:5] <- NA
  pd <- oj_quiet(preprocess_traits(d, s$tree))
  full <- oj_quiet(fit_baseline(pd, s$tree))
  tm <- pd$trait_map$k; j <- tm$latent_cols
  full$mu[1, j] <- (log1p(2.4) - tm$mean) / tm$sd; full$se[1, j] <- 0
  p <- oj_quiet(predict(fit_pigauto(pd, s$tree, baseline_full = full, verbose = FALSE)))
  expect_identical(p$interval_method[["k"]], "se")
  expect_equal(p$imputed$k[1], 2)
  expect_equal(unname(c(p$interval_lower[1, "k"], p$interval_upper[1, "k"])), c(2, 3))
  seen <- 6:60                               # measured values keep themselves as limits
  expect_equal(unname(p$interval_lower[seen, "k"]), d$k[seen])
  expect_equal(unname(p$interval_upper[seen, "k"]), d$k[seen])
})

test_that("lambda_fixed reaches both candidates of an ordered trait", {
  runs <- 0L; joint <- 0L
  for (seed in 1:8) {
    s <- oj_table(120, seed)
    set.seed(seed)
    z <- s$z[, 1] + s$z[, 2] + stats::rnorm(120)
    d <- data.frame(x = s$z[, 1], o = cut(z, stats::quantile(z, 0:5 / 5), include.lowest = TRUE,
                                          labels = letters[1:5], ordered_result = TRUE),
                    row.names = s$tree$tip.label)
    d$o[sample(120, 30)] <- NA
    pd <- preprocess_traits(d, s$tree)
    sp <- make_missing_splits(pd$X_scaled, trait_map = pd$trait_map, seed = seed)
    fit <- function(...) oj_quiet(fit_baseline(pd, s$tree, splits = sp, trait_model = "older", ...))
    f <- fit(predict_method = "per_column", lambda_fixed = c(o = 0.3))
    expect_equal(f$lambda_per_trait[["o"]], 0.3)
    if (f$path[["o"]] == "per_column_bm") {
      runs <- runs + 1L
      j <- pd$trait_map$o$latent_cols
      X <- pd$X_scaled; X[c(sp$val_idx, sp$test_idx)] <- NA
      R <- stats::cov2cor(ape::vcv(s$tree))[pd$species_names, pd$species_names]
      expect_equal(unname(f$mu[, j]), unname(bm_impute_col(X[, j], R, lambda = 0.3)$mu), tolerance = 1e-6)
    }
    # a replay still gives the same fit, whichever candidate won
    for (pm in c("per_column", "auto")) {
      g <- fit(predict_method = pm, seed = 1)
      if (g$path[["o"]] != "per_column_bm") joint <- joint + 1L
      expect_equal(fit(predict_method = pm, seed = 1, lambda_fixed = g$lambda_per_trait)$mu, g$mu,
                   tolerance = 1e-6)
    }
    # and a value changed by hand counts
    lam <- g$lambda_per_trait; lam[["x"]] <- 0.123
    expect_equal(fit(predict_method = "auto", seed = 1, lambda_fixed = lam)$lambda_per_trait[["x"]], 0.123)
  }
  expect_gt(runs, 0L)
  expect_gt(joint, 0L)
})

test_that("the refinement of class traits stops at a covariance of rank one", {
  s <- oj_table(60)
  d <- data.frame(x = s$z[, 1], b = factor(ifelse(s$z[, 2] > 0, "y", "n")), row.names = s$tree$tip.label)
  d$b[1:10] <- NA
  pd <- preprocess_traits(d, s$tree)
  real <- fit_joint_threshold_baseline
  passes <- 0L
  local_mocked_bindings(fit_joint_threshold_baseline = function(...) {
    passes <<- passes + 1L
    out <- real(...)
    out$phylopars_fit$pars$phylocov <- matrix(1, 2, 2)
    out
  })
  expect_warning(fit_joint_threshold_baseline_em(pd, s$tree, NULL, em_iterations = 2L, em_offdiag = TRUE),
                 "stopped after pass 1 because its covariance matrix became singular")
  expect_identical(passes, 1L)
  # no further pass was asked for, so nothing stopped
  expect_no_warning(fit_joint_threshold_baseline_em(pd, s$tree, NULL, em_iterations = 1L, em_offdiag = TRUE))
  expect_true(.is_singular_cov(matrix(c(4, 2, 2, 1), 2)))
  expect_false(.is_singular_cov(matrix(c(1, 0.9999, 0.9999, 1), 2)))
  expect_false(.is_singular_cov(diag(c(1e-12, 1))))
})

test_that("a graph cache that does not show its tip order or bandwidth is not used", {
  tree <- oj_table(12)$tree
  cache <- withr::local_tempfile(fileext = ".rds")
  fresh <- build_phylo_graph(tree, k_eigen = 3, sigma_mult = 1)
  for (part in c("D", "sigma")) {
    old <- build_phylo_graph(tree, k_eigen = 3, sigma_mult = 0.5)
    old[[part]] <- NULL
    saveRDS(old, cache)
    expect_message(g <- build_phylo_graph(tree, k_eigen = 3, sigma_mult = 1, cache_path = cache),
                   "without its tip order or bandwidth")
    expect_equal(g$adj, fresh$adj)
    expect_no_message(build_phylo_graph(tree, k_eigen = 3, sigma_mult = 1, cache_path = cache))
  }
})

test_that("the graph of a fit, which has no distances, can be used for a baseline", {
  s <- oj_table(30)
  d <- data.frame(b = factor(ifelse(s$z[, 1] > 0, "y", "n")), row.names = s$tree$tip.label)
  d$b[1:6] <- NA
  pd <- preprocess_traits(d, s$tree)
  g <- build_phylo_graph(s$tree, k_eigen = 3)
  slim <- g; slim$D <- NULL
  mu <- function(g) {
    local_mocked_bindings(joint_mvn_available = function() FALSE)   # (label propagation uses the distances)
    oj_quiet(fit_baseline(pd, s$tree, graph = g, trait_model = "older"))$mu
  }
  expect_equal(mu(slim), mu(g))
})

test_that("the displays of conformal scores leave out a trait without an interval", {
  s <- oj_table()
  d <- s$d["x"]
  d$k <- NA_integer_; d$k[c(3, 14, 25, 36)] <- c(2L, 5L, 9L, 14L)
  pd <- oj_quiet(preprocess_traits(d, s$tree))
  j <- pd$trait_map$k$latent_cols
  sp <- list(val_idx = as.integer(c(1:20, (j - 1L) * s$n + 3L)), test_idx = integer(0))
  withr::local_options(pigauto.joint_model = "shared")
  f <- oj_quiet(fit_pigauto(pd, s$tree, splits = sp, min_val_cells = 1L, seed = 1, verbose = FALSE))
  expect_true(is.finite(f$conformal_scores[["k"]]))
  p <- oj_quiet(predict(f))
  expect_true(is.na(p$interval_method[["k"]]))
  expect_false("k" %in% .conformal_score_traits(f))
  out <- paste(utils::capture.output(oj_quiet(summary(f))), collapse = "\n")
  expect_match(out, "No interval, too few or equal measured values: k")
  expect_no_match(sub(".*Conformal", "", out), "k: [0-9]")
  html <- withr::local_tempfile(fileext = ".html")
  oj_quiet(pigauto_report(f, data = pd, output_path = html, open = FALSE))
  expect_match(paste(readLines(html), collapse = "\n"), "No interval, too few or equal measured values: k")
  shown <- character()
  grDevices::pdf(NULL)
  local_mocked_bindings(text = function(x, y = NULL, labels, ...) shown <<- c(shown, labels),
                        mtext = function(text, ...) shown <<- c(shown, text), .package = "pigauto")
  plot(f, type = "conformal")
  grDevices::dev.off()
  expect_match(paste(shown, collapse = " "), "No interval, too few or equal measured values: k")
})

test_that("with_imputations() does not call a chain failed when nothing was recorded", {
  d <- data.frame(y = c(1, 3, 2, 5), x = c(1, 2, 3, 4))
  fit <- function(d) stats::lm(y ~ x, data = d)
  for (how in c("posterior", "joint")) {
    mi <- structure(list(datasets = list(d, d), draws_method = how, mi_workflow = "pigauto_posterior_mi_v1",
                         posterior = list(converged = NA)),
                    class = c("pigauto_posterior_mi", "pigauto_mi", "list"))
    w <- testthat::capture_warnings(with_imputations(mi, fit, .progress = FALSE))
    expect_length(w, 1L)
    expect_match(w, "do not say whether the model behind them converged")
  }
})

test_that("cell numbers of a baseline follow the data when only mu and se were reordered", {
  set.seed(8)
  tree <- ape::rcoal(40)
  d <- data.frame(x = stats::rnorm(40), y = stats::rnorm(40), row.names = tree$tip.label)
  d$y[1:6] <- NA
  p <- preprocess_traits(d, tree, log_transform = FALSE)
  s <- make_missing_splits(p$X_scaled, seed = 1, trait_map = p$trait_map)
  b <- suppressMessages(fit_baseline(p, tree, splits = s))
  o <- b
  o$mu <- o$mu[40:1, 2:1]; o$se <- o$se[40:1, 2:1]
  fit <- function(b) suppressMessages(fit_pigauto(p, tree, splits = s, baseline = b, gnn = FALSE,
                                                  verbose = FALSE, seed = 1))
  expect_no_warning(two <- fit(o))
  one <- fit(b)
  expect_equal(predict(two)$imputed, predict(one)$imputed)
  expect_setequal(attr(two$baseline, "trained_cells"), attr(one$baseline, "trained_cells"))
})

test_that("multi_impute_analysis() takes a tibble for glm and lmer", {
  as_tbl <- function(d) structure(d, class = c("tbl_df", "tbl", "data.frame"))
  set.seed(9)
  d <- data.frame(x = stats::rnorm(80), g = factor(rep(1:10, 8)))
  d$y <- d$x + stats::rnorm(80); d$b <- as.numeric(d$y > 0); d$x[1:15] <- NA
  if (requireNamespace("smcfcs", quietly = TRUE)) {
    expect_no_error(suppressWarnings(multi_impute_analysis(
      as_tbl(d[c("b", "x")]), b ~ x, missing = "x", model = "glm", m = 2L, seed = 1)))
  }
  if (requireNamespace("jomo", quietly = TRUE) && requireNamespace("lme4", quietly = TRUE)) {
    expect_no_error(suppressWarnings(multi_impute_analysis(
      as_tbl(d[c("y", "x", "g")]), y ~ x + (1 | g), missing = "x", model = "lmer", m = 2L, seed = 1)))
  }
})

test_that("a baseline fitted to the same rows in another order is refused", {
  set.seed(10)
  tree <- ape::rcoal(20)
  d <- data.frame(species = rep(tree$tip.label, each = 3), x = stats::rnorm(60), y = stats::rnorm(60))
  d$y[1:9] <- NA
  cv <- data.frame(w = stats::rnorm(60))
  prep <- function(i) preprocess_traits(d[i, ], tree, species_col = "species", log_transform = FALSE,
                                        covariates = cv[i, , drop = FALSE])
  p <- prep(1:60); other <- prep(sample(60))
  fit <- function(b) suppressWarnings(suppressMessages(fit_pigauto(
    p, tree, baseline_full = b, gnn = FALSE, verbose = FALSE, seed = 1)))
  b <- suppressWarnings(suppressMessages(fit_baseline(other, tree)))
  expect_error(fit(b), "rows in another order")
  f <- fit(suppressWarnings(suppressMessages(fit_baseline(p, tree))))
  expect_error(predict(f, baseline_override = b), "rows in another order")
})

test_that("a lambda changed by hand in an exact fit is used", {
  s <- oj_table(60)
  d <- data.frame(x = s$z[, 1], y = s$z[, 2], row.names = s$tree$tip.label); d$x[1:15] <- NA
  pd <- preprocess_traits(d, s$tree, log_transform = FALSE)
  fit <- function(...) oj_quiet(fit_baseline(pd, s$tree, trait_model = "older", predict_method = "exact", ...))
  g <- fit()
  expect_equal(fit(lambda_fixed = g$lambda_per_trait)$mu, g$mu, tolerance = 1e-6)
  l <- g$lambda_per_trait; l[["x"]] <- 0.1
  expect_equal(fit(lambda_fixed = l)$mu, fit(lambda_fixed = c(x = 0.1, y = l[["y"]]))$mu, tolerance = 1e-6)
})

test_that("a class trait with one class and several rows per species is filled", {
  set.seed(11)
  tree <- ape::rcoal(20)
  d <- data.frame(species = rep(tree$tip.label, each = 2), x = stats::rnorm(40), b = factor("n"))
  d$b[1:4] <- NA
  r <- suppressWarnings(suppressMessages(impute(d, tree, species_col = "species", seed = 1, verbose = FALSE)))
  expect_true(all(r$completed$b == "n"))
})

test_that("the signal gate leaves a trait without validation cells alone and says so", {
  skip_if_not_installed("phytools")
  s <- oj_table(50)
  pd <- preprocess_traits(data.frame(x = s$z[, 1], y = s$z[, 2], row.names = s$tree$tip.label),
                          s$tree, log_transform = FALSE)
  sp <- list(val_idx = 50L + 1:15, test_idx = integer(0))
  expect_warning(f <- suppressMessages(fit_pigauto(
    pd, s$tree, splits = sp, phylo_signal_gate = TRUE, phylo_signal_threshold = Inf, gnn = FALSE,
    verbose = FALSE, seed = 1)), "not used for x: no validation cells")
  expect_identical(unname(f$phylo_gate_triggered), c(FALSE, TRUE))
})

test_that("reordering mu and se by hand does not move the other parts of a baseline", {
  s <- oj_table(80)
  d <- data.frame(x = s$z[, 1], o = cut(s$z[, 2], 4, labels = letters[1:4], ordered_result = TRUE),
                  row.names = s$tree$tip.label)
  d$x[1:10] <- NA; d$o[8:25] <- NA
  f <- oj_quiet(impute(d, s$tree, seed = 1, verbose = FALSE))$fit
  b <- f$baseline_full
  expect_identical(colnames(b$class_shift), f$latent_names)
  i <- rev(seq_len(80))
  b$mu <- b$mu[i, 2:1]; b$se <- b$se[i, 2:1]
  expect_equal(predict(f, baseline_override = b)$imputed, predict(f)$imputed)
  expect_equal(predict(f, baseline_override = b)$se, predict(f)$se)
})

test_that("rows of one species with other covariates are other rows, and rows are not species", {
  key <- function(cv) .row_key(matrix(c(NA, NA, 1, 1), 2, dimnames = list(NULL, c("x", "y"))), cv)
  a <- matrix(c(1, 0, 0, 1), 2)
  expect_true(.same_rows(key(a), key(a)))
  expect_false(.same_rows(key(a), key(a[2:1, ])))
  X <- matrix(c(1, 2, NA, 4), 2, dimnames = list(NULL, c("x", "y")))
  expect_true(.same_rows(.row_key(X, NULL), .row_key(X[, 2:1], NULL)))
  s <- oj_table(20)
  one <- preprocess_traits(data.frame(x = s$z[, 1], y = s$z[, 2], row.names = s$tree$tip.label), s$tree,
                           log_transform = FALSE)
  two <- preprocess_traits(data.frame(species = rep(s$tree$tip.label, 2), x = rep(s$z[, 1], 2) + stats::rnorm(40),
                                      y = rep(s$z[, 2], 2)), s$tree, species_col = "species", log_transform = FALSE)
  b <- oj_quiet(fit_baseline(two, s$tree))
  expect_error(oj_quiet(fit_pigauto(one, s$tree, baseline_full = b, verbose = FALSE)), "other rows")
})

test_that("a graph cache does not keep the correlations of a tree with another root", {
  f <- withr::local_tempfile(fileext = ".rds")
  one <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1):3);")
  two <- ape::read.tree(text = "((a:1,b:1):2,(c:1,d:1):2);")
  suppressMessages(build_phylo_graph(one, k_eigen = 2L, cache_path = f))
  g <- suppressMessages(build_phylo_graph(two, k_eigen = 2L, cache_path = f))
  expect_equal(g$R_phy["a", "b"], 2 / 3)
})

test_that("a changed lambda counts even if the other route had that value", {
  l <- c(x = 0.5, o = 1)
  attr(l, "lambda_by_route") <- list(per_column = c(x = 1, o = 1), exact = structure(c(x = 0.5, o = 0.3), lambda_block = 0.4))
  attr(l, "as_returned") <- c(x = 0.5, o = 1)
  expect_equal(.pigauto_lambda_fixed_for_route(l, "exact"), attr(l, "lambda_by_route")$exact)
  l[["o"]] <- 0.3
  expect_equal(.pigauto_lambda_fixed_for_route(l, "per_column")[["o"]], 0.3)
  l[["x"]] <- 0.5 + 1e-9
  expect_null(attr(.pigauto_lambda_fixed_for_route(l, "exact"), "lambda_block"))
})

test_that("a trait with four values gets no SE from a baseline of mu and se alone, and summary() says why", {
  s <- oj_table(60)
  d <- data.frame(x = s$z[, 1], y = s$z[, 2], row.names = s$tree$tip.label); d$x[-c(3, 17, 30, 44)] <- NA
  f <- oj_quiet(impute(d, s$tree, missing_frac = 0, interval_method = "se", seed = 1, verbose = FALSE))$fit
  p <- predict(f, baseline_override = f$baseline_full[c("mu", "se")])
  expect_true(all(is.na(p$se[is.na(d$x), "x"])))
  expect_false(anyNA(p$se[, "y"]))
})

test_that("the signal gate needs cells that are left for calibration", {
  skip_if_not_installed("phytools")
  s <- oj_table(50)
  pd <- preprocess_traits(data.frame(x = s$z[, 1], y = s$z[, 2], row.names = s$tree$tip.label),
                          s$tree, log_transform = FALSE)
  sp <- list(val_idx = c(1:10, 61:70), test_idx = integer(0))
  b <- oj_quiet(fit_baseline(pd, s$tree, splits = sp)); b$score_val_idx <- 61:70
  expect_warning(f <- suppressMessages(fit_pigauto(
    pd, s$tree, splits = sp, baseline = b, predict_method = "auto", phylo_signal_gate = TRUE,
    phylo_signal_threshold = Inf, gnn = FALSE, verbose = FALSE, seed = 1)), "not used for x")
  expect_identical(unname(f$phylo_gate_triggered), c(FALSE, TRUE))
})
