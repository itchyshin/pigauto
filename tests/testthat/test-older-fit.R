# Fixes in fit_pigauto() and predict(): traits with few values, limits of
# counts, supplied baselines, the phylogenetic-signal gate, argument checks.

of_table <- function(n = 40, seed = 1) {
  set.seed(seed)
  tree <- ape::rcoal(n, tip.label = paste0("s", seq_len(n)))
  L <- t(chol(ape::vcv(tree) / max(ape::vcv(tree))))
  z <- L %*% matrix(stats::rnorm(3 * n), n)
  list(tree = tree, z = z, n = n,
       d = data.frame(x = z[, 1] - mean(z[, 1]), y = z[, 2] - mean(z[, 2]), row.names = tree$tip.label))
}
of_quiet <- function(x) suppressWarnings(suppressMessages(x))
of_fill <- function(d, tree, ...) {
  of_quiet(impute(d, tree, seed = 1L, verbose = FALSE, log_transform = FALSE, ...))
}

test_that("2, 3 or 4 measured values: no SE, no interval and a note, for every numeric type", {
  s <- of_table()
  few <- list(
    size = list(v = c(-1.2, 0.3, 2.1, 0.9), type = "continuous"),
    number = list(v = c(2L, 9L, 5L, 14L), type = "count"),
    share = list(v = c(0.2, 0.7, 0.4, 0.9), type = "proportion"),
    class = list(v = c(1, 3, 2, 3), type = "ordinal"),
    zeros = list(v = c(3L, 8L, 5L, 12L), type = "zi_count"))
  for (nm in names(few)) for (k in 2:4) {
    v <- rep(NA_real_, s$n); v[c(3, 14, 25, 36)[seq_len(k)]] <- few[[nm]]$v[seq_len(k)]
    type <- few[[nm]]$type
    if (type == "zi_count") v[c(5, 9, 20, 30)] <- 0
    d <- s$d["x"]
    d[[nm]] <- if (type == "ordinal") factor(v, 1:3, ordered = TRUE) else
      if (type %in% c("count", "zi_count")) as.integer(v) else v
    tt <- if (type %in% c("proportion", "zi_count")) stats::setNames(type, nm)
    p <- of_fill(d, s$tree, missing_frac = 0, trait_types = tt)$prediction
    gap <- is.na(v)
    say <- paste(nm, k)
    expect_true(all(is.na(p$se[gap, nm])), info = say)
    expect_true(all(is.na(p$interval_lower[gap, nm])), info = say)
    expect_match(p$se_note, paste0("No SE for ", nm, ".*fewer than 5"), info = say)
    expect_false(anyNA(p$imputed[[nm]]), info = say)
  }
  # the older model with one width per trait predicts as it did
  p <- of_fill(d, s$tree, missing_frac = 0, trait_types = tt, trait_model = "older",
               interval_method = "conformal")$prediction
  expect_true(all(is.finite(p$se[gap, nm])))
})

test_that("limits of a count from its SE are whole numbers and hold the fill", {
  s <- of_table(80, 3)
  z <- s$z[, 3] / stats::sd(s$z[, 3])
  d <- data.frame(x = s$d$x, n = as.integer(round(exp(1 + 0.7 * z))), row.names = s$tree$tip.label)
  d$zi <- ifelse(s$d$y > stats::quantile(s$d$y, 0.3), pmax(d$n, 1L), 0L)
  hide <- seq(2, 80, 4)
  d$n[hide] <- NA; d$zi[hide + 1] <- NA
  r <- of_fill(d, s$tree, trait_types = c(zi = "zi_count"))
  p <- r$prediction
  expect_identical(unname(p$interval_method[c("n", "zi")]), c("se", "se"))
  for (nm in c("n", "zi")) {
    tm <- p$trait_map[[nm]]; j <- tm$latent_cols[length(tm$latent_cols)]
    gap <- which(is.na(r$data$X_scaled[, tm$latent_cols[1]]))
    lo <- p$interval_lower[, nm]; hi <- p$interval_upper[, nm]
    expect_equal(lo[gap], round(lo[gap])); expect_equal(hi[gap], round(hi[gap]))
    raw <- function(sgn) pmax(expm1((p$imputed_latent[gap, j] + sgn * 1.96 * p$se_latent[gap, j]) *
                                      tm$sd + tm$mean), if (nm == "zi") 1 else 0)
    expect_true(all(lo[gap] <= raw(-1) + 1e-9 & hi[gap] >= raw(1) - 1e-9))
    expect_true(all(raw(-1) - lo[gap] < 1 & hi[gap] - raw(1) < 1))
    # a measured cell keeps its value as both limits
    seen <- setdiff(which(!is.na(r$data$X_scaled[, j])), gap)
    if (nm == "n") expect_equal(unname(hi[seen] - lo[seen]), rep(0, length(seen)))
  }
  expect_true(all(p$imputed$n >= p$interval_lower[, "n"] & p$imputed$n <= p$interval_upper[, "n"]))
  # one width per trait: as before, not whole numbers
  q <- of_fill(d, s$tree, trait_types = c(zi = "zi_count"), interval_method = "conformal",
               min_val_cells = 1L)$prediction
  gap <- which(is.na(r$data$X_scaled[, 2]))
  expect_false(isTRUE(all.equal(q$interval_upper[gap, "n"], round(q$interval_upper[gap, "n"]))))
})

test_that("a supplied baseline is matched by name", {
  s <- of_table()
  d <- transform(s$d, y = 50 + 3 * y)
  d$x[1:6] <- NA; d$y[4:10] <- NA
  pd <- preprocess_traits(d, s$tree, log_transform = FALSE)
  sp <- make_missing_splits(pd$X_scaled, missing_frac = 0.25, seed = 1, trait_map = pd$trait_map)
  b <- of_quiet(fit_baseline(pd, s$tree, splits = sp))
  full <- of_quiet(fit_baseline(pd, s$tree))
  set.seed(4); i <- sample(s$n)
  turn <- function(b) {
    for (m in c("mu", "se", "se_model")) b[[m]] <- b[[m]][i, 2:1]
    b$lambda_per_trait <- b$lambda_per_trait[2:1]
    at <- function(k) {
      r <- (k - 1L) %% s$n + 1L; cl <- (k - 1L) %/% s$n + 1L
      as.integer((match(cl, 2:1) - 1L) * s$n + match(r, i))
    }
    b$score_val_idx <- at(b$score_val_idx)
    attr(b, "trained_cells") <- at(attr(b, "trained_cells"))
    attr(b, "cell_order") <- list(species = pd$species_names[i], latent = pd$latent_names[2:1])
    b
  }
  fit <- function(...) of_quiet(fit_pigauto(pd, s$tree, splits = sp, seed = 1, verbose = FALSE, ...))
  f <- fit(baseline = b, baseline_full = full)
  g <- fit(baseline = turn(b), baseline_full = turn(full))
  expect_equal(g$val_rmse, f$val_rmse)
  expect_equal(g$conformal_scores, f$conformal_scores)
  expect_equal(g$baseline[c("mu", "se", "score_val_idx")], f$baseline[c("mu", "se", "score_val_idx")])
  expect_equal(sort(attr(g$baseline, "trained_cells")), sort(attr(f$baseline, "trained_cells")))
  expect_equal(predict(g)$imputed, predict(f)$imputed)
  o <- turn(full)[c("mu", "se")]
  expect_equal(predict(f, baseline_override = o)$imputed,
               predict(f, baseline_override = full[c("mu", "se")])$imputed)
  # without names: by position
  plain <- lapply(full[c("mu", "se")], unname)
  expect_equal(predict(f, baseline_override = plain)$imputed,
               predict(f, baseline_override = full[c("mu", "se")])$imputed)
  # other names
  bad <- b; colnames(bad$mu)[2] <- "other"
  expect_error(fit(baseline = bad), "column names of `baseline\\$mu`.*Missing: y.*other")
  bad <- full[c("mu", "se")]; rownames(bad$mu)[1] <- "zz"
  expect_error(predict(f, baseline_override = bad), "species names of `baseline_override\\$mu`.*zz")
})

test_that("the columns of a supplied baseline are matched by name with several rows per species", {
  s <- of_table()
  set.seed(6)
  d <- data.frame(species = rep(s$tree$tip.label, each = 3), x = rep(s$z[, 1], each = 3), y = rep(s$z[, 2], each = 3))
  d$x <- d$x + stats::rnorm(120, 0, 0.3); d$y <- 50 + 3 * d$y + stats::rnorm(120, 0, 0.3)
  d$x[1:9] <- NA; d$y[c(20:30, 50)] <- NA
  pd <- preprocess_traits(d, s$tree, species_col = "species", log_transform = FALSE)
  sp <- make_missing_splits(pd$X_scaled, missing_frac = 0.25, seed = 1, trait_map = pd$trait_map)
  b <- of_quiet(fit_baseline(pd, s$tree, splits = sp))
  full <- of_quiet(fit_baseline(pd, s$tree))
  expect_true(is.matrix(b$row_se))
  turn <- function(b) {
    for (m in c("mu", "se", "se_model")) b[[m]] <- b[[m]][, 2:1]
    for (m in c("row_shift", "row_se", "row_se_model")) if (!is.null(b[[m]])) b[[m]] <- b[[m]][, 2:1]
    at <- function(k) as.integer((2L - (k - 1L) %/% 120L - 1L) * 120L + (k - 1L) %% 120L + 1L)
    b$score_val_idx <- at(b$score_val_idx)
    attr(b, "trained_cells") <- at(attr(b, "trained_cells"))
    attr(b, "cell_order")$latent <- pd$latent_names[2:1]
    b
  }
  fit <- function(...) of_quiet(fit_pigauto(pd, s$tree, splits = sp, seed = 1, verbose = FALSE, ...))
  f <- fit(baseline = b, baseline_full = full); g <- fit(baseline = turn(b), baseline_full = turn(full))
  expect_equal(g$val_rmse, f$val_rmse)
  expect_equal(g$conformal_scores, f$conformal_scores)
  p <- of_quiet(predict(f)); q <- of_quiet(predict(g))
  expect_equal(q[c("imputed", "se", "interval_lower")], p[c("imputed", "se", "interval_lower")])
  # Another species order is refused: a real one also has its single rows in another order.
  for (m in c("mu", "se", "se_model")) full[[m]] <- full[[m]][rev(seq_len(s$n)), ]
  expect_error(fit(baseline = b, baseline_full = full), "`baseline_full` has the species in another order")
})

test_that("the signal of a trait with several columns does not depend on their order", {
  skip_if_not_installed("phytools")
  set.seed(5)
  n <- 100
  tree <- ape::rcoal(n, tip.label = paste0("s", seq_len(n)))
  z <- ape::rTraitCont(tree)[tree$tip.label]
  cls <- ifelse(z > stats::quantile(z, 0.6), "c", sample(c("a", "b"), n, TRUE))
  hide <- sample(n, 15)
  one <- function(lev) {
    d <- data.frame(k = factor(replace(cls, hide, NA), lev), row.names = tree$tip.label)
    pd <- preprocess_traits(d, tree)
    sp <- list(val_idx = c(outer(setdiff(seq_len(n), hide)[1:20], n * (0:2), `+`)), test_idx = integer(0))
    of_quiet(fit_pigauto(pd, tree, splits = sp, phylo_signal_gate = TRUE, safety_floor = TRUE,
                         seed = 1, verbose = FALSE))
  }
  a <- one(c("a", "b", "c")); b <- one(c("c", "a", "b"))
  expect_equal(a$phylo_signal_per_trait, b$phylo_signal_per_trait)
  expect_gt(a$phylo_signal_per_trait[["k"]], 0.5)
  expect_false(a$phylo_gate_triggered[["k"]])
  expect_false(b$phylo_gate_triggered[["k"]])
  # a composition too
  w <- cbind(p = exp(stats::rnorm(n)), q = exp(stats::rnorm(n)), r = exp(6 * as.numeric(scale(z))))
  w <- as.data.frame(w / rowSums(w)); rownames(w) <- tree$tip.label
  lam <- vapply(list(c("p", "q", "r"), c("r", "q", "p")), function(v) {
    pd <- of_quiet(preprocess_traits(w, tree, multi_proportion_groups = list(mix = v)))
    of_quiet(fit_pigauto(pd, tree, phylo_signal_gate = TRUE, verbose = FALSE))$phylo_signal_per_trait[["mix"]]
  }, 0)
  expect_equal(lam[1], lam[2], tolerance = 1e-4)
})

test_that("without splits the signal gate is not recorded as used", {
  skip_if_not_installed("phytools")
  s <- of_table()
  d <- s$d; d$x[1:5] <- NA
  pd <- preprocess_traits(d, s$tree, log_transform = FALSE)
  expect_warning(f <- suppressMessages(fit_pigauto(
    pd, s$tree, phylo_signal_gate = TRUE, phylo_signal_threshold = 2, safety_floor = TRUE,
    verbose = FALSE)), "phylo_signal_gate = TRUE is not used")
  expect_false(any(f$phylo_gate_triggered))
  expect_true(all(f$r_cal_bm == 1))
  expect_output(print(f), "not used: it needs validation cells")
})

test_that("arguments that were ignored or gave NaN are checked", {
  s <- of_table()
  d <- s$d; d$x[1:5] <- NA
  pd <- preprocess_traits(d, s$tree, log_transform = FALSE)
  for (cap in list(0.1, 0.135, NaN, 1.2, "a", c(0.5, 0.6))) {
    expect_error(fit_pigauto(pd, s$tree, gnn = TRUE, network = "legacy", gate_cap = cap, verbose = FALSE),
                 "'gate_cap' must be")
  }
  for (cap in list(0, NaN, 1.2, "a", c(0.5, 0.6))) {   # (these gates start at zero)
    expect_error(fit_pigauto(pd, s$tree, gnn = TRUE, gate_cap = cap, verbose = FALSE), "one number above 0 and at most 1")
  }
  f <- of_quiet(fit_pigauto(pd, s$tree, gate_cap = 0.1, verbose = FALSE))   # (no gates to start)
  for (v in list(1, "yes", NA, NULL, c(TRUE, TRUE))) {
    expect_error(predict(f, clamp_outliers = v), "'clamp_outliers' must be TRUE or FALSE")
  }
  expect_error(fit_pigauto(pd, s$tree, safety_floor = 1, verbose = FALSE), "'safety_floor' must be")
})

test_that("val_rmse is NA when no validation loss was computed", {
  skip_if_no_libtorch()
  s <- of_table()
  d <- s$d; d$x[1:5] <- NA
  pd <- preprocess_traits(d, s$tree, log_transform = FALSE)
  sp <- make_missing_splits(pd$X_scaled, missing_frac = 0.25, seed = 1, trait_map = pd$trait_map)
  fit <- function(...) of_quiet(fit_pigauto(pd, s$tree, gnn = TRUE, network = "legacy", seed = 1,
                                                verbose = FALSE, ...))
  expect_identical(fit(epochs = 2L)$val_rmse, NA_real_)
  expect_identical(fit(splits = sp, epochs = 2L, eval_every = 5L)$val_rmse, NA_real_)
  expect_true(is.finite(fit(splits = sp, epochs = 4L, eval_every = 2L)$val_rmse))
})
