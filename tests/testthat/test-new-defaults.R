# The joint model for all traits and one interval for each gap are the defaults.

two_traits <- function(n = 80, seed = 1, curve = FALSE, clade = FALSE) {
  set.seed(seed)
  tree <- ape::rphylo(n, 1, 0)
  R <- 0.6 * stats::cov2cor(ape::vcv(tree)); diag(R) <- 1
  Y <- t(chol(R)) %*% matrix(stats::rnorm(2 * n), n) %*% chol(matrix(c(1, 0.6, 0.6, 1), 2))
  if (curve) Y[, 2] <- 0.8 * (Y[, 1]^2 - 1) + 0.4 * Y[, 2]
  d <- data.frame(a = Y[, 1], b = Y[, 2], row.names = tree$tip.label)
  gone <- seq_len(n) %in% sample(n, round(n / 4))
  if (clade) {
    parts <- ape::prop.part(tree)
    size <- lengths(parts)
    gone <- seq_len(n) %in% parts[[which(size >= n / 8 & size <= n / 3)[1]]]
  }
  list(tree = tree, truth = d$b, gone = gone, d = transform(d, b = ifelse(gone, NA, b)))
}

fill <- function(s, ...) {
  impute(s$d, s$tree, seed = 1L, verbose = FALSE, log_transform = FALSE, ...)
}

quiet <- function(x) suppressWarnings(suppressMessages(x))

notes_of <- function(expr) {
  said <- character()
  withCallingHandlers(expr, condition = function(c) {
    if (inherits(c, c("message", "warning"))) said <<- c(said, conditionMessage(c))
    if (inherits(c, "message")) invokeRestart("muffleMessage")
    if (inherits(c, "warning")) invokeRestart("muffleWarning")
  })
  said
}

test_that("a plain impute() uses the joint model and gives each gap its own interval", {
  s <- two_traits()
  r <- quiet(fill(s))
  expect_identical(unname(r$fit$baseline$path), c("two_part", "two_part"))
  expect_identical(unname(r$fit$baseline_full$path), c("two_part", "two_part"))
  expect_identical(r$prediction$interval_method, c(a = "se", b = "se"))
  width <- (r$prediction$interval_upper - r$prediction$interval_lower)[rownames(s$d)[s$gone], "b"]
  expect_gt(length(unique(round(width, 8))), sum(s$gone) / 2)
  expect_equal(unname(width), unname(2 * 1.96 * r$prediction$se[rownames(s$d)[s$gone], "b"]),
               tolerance = 1e-3)
  expect_identical(r$prediction$interval_lower, r$prediction$conformal_lower)
  expect_identical(r$prediction$interval_upper, r$prediction$conformal_upper)
  out <- utils::capture.output(print(r))
  expect_match(out, "joint model for all traits", all = FALSE)
  expect_match(out, "each gap has its own, for a, b", all = FALSE)
})

test_that("counts, proportions, ordered classes and zero-heavy counts get their own intervals", {
  s <- two_traits(120, 3)
  set.seed(2)
  s$d$n <- stats::rpois(120, exp(1 + 0.6 * s$d$a))
  s$d$p <- stats::plogis(s$truth)
  s$d$o <- ordered(cut(s$d$a, c(-Inf, -0.5, 0.5, Inf), labels = c("l", "m", "h")))
  s$d$z <- ifelse(s$truth > 0, 1L + stats::rpois(120, exp(1 + 0.4 * s$truth)), 0L)
  for (k in c("n", "p", "o", "z")) s$d[sample(120, 25), k] <- NA
  r <- quiet(fill(s, trait_types = c(p = "proportion", z = "zi_count", n = "count")))
  expect_true(all(r$prediction$interval_method[c("n", "p", "o", "z")] == "se"))
  expect_true(all(r$prediction$interval_lower <= r$prediction$interval_upper, na.rm = TRUE))
  expect_false(anyNA(r$prediction$interval_lower[, c("a", "b", "n", "p", "o", "z")]))
})

test_that("the older model and the older intervals can be asked for, and say what they are", {
  s <- two_traits()
  env <- getFromNamespace(".said", "pigauto")
  rm(list = ls(env), envir = env)
  said <- notes_of(r <- fill(s, trait_model = "older", interval_method = "conformal"))
  expect_match(said, "older", all = FALSE)
  expect_match(said, "deprecated", all = FALSE)
  expect_match(said, "same width", all = FALSE)
  expect_false(any(r$fit$baseline$path == "two_part"))
  expect_identical(r$prediction$interval_method, c(a = "conformal", b = "conformal"))
  width <- (r$prediction$interval_upper - r$prediction$interval_lower)[, "b"]
  expect_equal(max(width), min(width))
  # Said once in a session.
  expect_false(any(grepl("trait_model", notes_of(fill(s, trait_model = "older")))))
  # The same as with the option that did this before.
  o <- withr::with_options(list(pigauto.joint_model = "shared"),
                           quiet(fill(s, interval_method = "conformal")))
  expect_identical(o$completed, r$completed)
  expect_error(fill(s, trait_model = "sparse"), "should be one of")
})

test_that("asking for a conformal setting selects the conformal intervals", {
  s <- two_traits()
  r <- quiet(fill(s, conformal_method = "bootstrap"))
  expect_identical(unname(r$prediction$interval_method), c("conformal", "conformal"))
  expect_identical(unname(r$fit$baseline$path), c("two_part", "two_part"))
})

test_that("fits saved before this version predict with the rule that they had", {
  s <- two_traits()
  old <- quiet(fill(s, trait_model = "older", interval_method = "conformal"))$fit
  want <- predict(old)
  old$interval_method <- NULL
  old$interval_requested <- NULL
  got <- predict(old)
  expect_identical(got$conformal_lower, want$conformal_lower)
  expect_identical(unname(got$interval_method), c("conformal", "conformal"))
})

test_that("a supplied baseline decides which model the fit follows", {
  s <- two_traits()
  pd <- preprocess_traits(s$d, s$tree, log_transform = FALSE)
  sp <- make_missing_splits(pd$X_scaled, seed = 1, trait_map = pd$trait_map)
  b <- quiet(fit_baseline(pd, s$tree, splits = sp, trait_model = "older"))
  f <- quiet(fit_pigauto(pd, s$tree, splits = sp, baseline = b, gnn = FALSE, seed = 1, verbose = FALSE))
  expect_false(any(f$baseline_full$path == "two_part"))
})

test_that("a curved relation is reported, a straight one is not", {
  curved <- notes_of(fill(two_traits(200, 5, curve = TRUE)))
  expect_match(curved, "Curved relation between traits: 'b'", all = FALSE)
  straight <- notes_of(fill(two_traits(200, 6)))
  expect_false(any(grepl("Curved relation|Whole groups", straight)))
})

test_that("a curve is not reported for fills that it cannot change, but always for a regression", {
  s <- two_traits(200, 5, curve = TRUE)
  s$d$a[s$gone] <- NA
  curve <- function(x) any(grepl("Curved relation", x))
  expect_false(curve(notes_of(fill(s))))
  draw <- function(s) notes_of(multi_impute(s$d, s$tree, m = 2L, seed = 1L, log_transform = FALSE, verbose = FALSE))
  expect_match(draw(s), "Curved relation between traits: .*can come out too straight", all = FALSE)
  expect_false(curve(draw(two_traits(200, 6))))
  x <- two_traits(200, 5, curve = TRUE)
  x$d <- data.frame(a = ifelse(x$gone, NA, x$d$a), b = x$truth, row.names = rownames(x$d))
  expect_match(draw(x), "Curved relation between traits: 'b'", all = FALSE)     # gaps in the predictor only
  s$d$a[which(s$gone)[1]] <- 0.5       # one species with a gap in b now has a measured
  expect_true(curve(notes_of(fill(s))))
})

test_that("a whole group without measured values is reported", {
  s <- two_traits(200, 7, clade = TRUE)
  expect_match(notes_of(fill(s)), "Whole groups of related species have no measured value: 'b'",
               all = FALSE)
})

test_that("the warning about few check cells is for conformal intervals only", {
  s <- two_traits(60, 8)
  expect_false(any(grepl("Small validation set", notes_of(fill(s)))))
  expect_match(notes_of(fill(s, interval_method = "conformal")), "Small validation set", all = FALSE)
})

test_that("evaluate() gives the coverage of the returned intervals", {
  s <- two_traits(200, 9)
  r <- quiet(fill(s))
  e <- evaluate(r$fit, r$data)
  row <- e[e$metric == "interval_coverage_95" & e$trait == "a", ]
  test <- r$fit$splits$test_idx
  test <- test[test <= nrow(r$data$X_scaled)]
  # The limits must come from the fit that did not see the test cells.
  p <- predict(r$fit, .mask_observed_idx = c(r$fit$splits$val_idx, r$fit$splits$test_idx))
  expect_true(all(p$interval_upper[test, "a"] - p$interval_lower[test, "a"] > 0.1))
  truth <- s$d[r$data$species_names, "a"]
  held <- quiet(cross_validate(r$data, s$tree, k = 3, seeds = 1, verbose = FALSE))$coverage_summary
  expect_identical(row$n_test, length(test))
  expect_equal(row$value, mean(truth[test] >= p$interval_lower[test, "a"] - 1e-9 &
                                 truth[test] <= p$interval_upper[test, "a"] + 1e-9))
  expect_true(all(held$interval_method == "se"))
})

test_that("multi_impute() draws from the joint model by default", {
  s <- two_traits(40)
  run <- function(...) quiet(multi_impute(s$d, s$tree, m = 2L, seed = 1L, verbose = FALSE, log_transform = FALSE, ...))
  m <- run()
  expect_identical(m$draws_method, "joint")
  expect_identical(run(draws_method = "joint")$datasets, m$datasets)
})

repeated_rows <- function(n = 40, seed = 11) {
  s <- two_traits(n, seed)
  set.seed(seed)
  sp <- s$tree$tip.label[c(seq_len(n), rep(seq_len(n), length.out = n))]
  d <- data.frame(species = sp, a = s$d[sp, "a"] + stats::rnorm(2 * n, 0, 0.5),
                  b = s$truth[match(sp, s$tree$tip.label)] + stats::rnorm(2 * n, 0, 0.5))
  d$b[sample(2 * n, n %/% 2)] <- NA
  list(tree = s$tree, d = d)
}

test_that("a repeated row never gets the interval of the species mean", {
  s <- repeated_rows()
  r <- quiet(impute(s$d, s$tree, species_col = "species", seed = 1, verbose = FALSE,
                    log_transform = FALSE))
  p <- predict(r$fit, return_se = TRUE)
  expect_true(all(p$interval_method == "se"))
  # Take the row SEs away from some gaps, then from all of them.
  f <- r$fit
  gap <- which(is.na(f$X_scaled[, "b"]))
  score <- f$conformal_scores[["b"]]
  expect_true(is.finite(score))
  f$baseline_full$row_se[gap[1:3], 2] <- NA
  p <- predict(f, return_se = TRUE)
  half <- (p$interval_upper[, "b"] - p$interval_lower[, "b"]) / 2 / r$data$trait_map[["b"]]$sd
  expect_identical(p$interval_method[["b"]], "mixed")
  expect_equal(unname(half[gap[1:3]]), rep(score, 3), tolerance = 1e-8)
  r$prediction <- p
  expect_match(utils::capture.output(print(r)), "some gaps have their own", all = FALSE)
  f$conformal_scores[["b"]] <- NA
  p <- predict(f, return_se = TRUE)
  expect_true(all(is.na(p$interval_lower[gap[1:3], "b"])))
})

test_that("coverage is not given for values that the baseline saw", {
  s <- two_traits(80, 12)
  pd <- preprocess_traits(s$d, s$tree, log_transform = FALSE)
  sp <- make_missing_splits(pd$X_scaled, seed = 1, trait_map = pd$trait_map)
  b <- quiet(fit_baseline(pd, s$tree))
  f <- quiet(fit_pigauto(pd, s$tree, splits = sp, baseline = b, gnn = FALSE, seed = 1, verbose = FALSE))
  expect_warning(e <- evaluate(f, pd), "was fitted to values that are scored here")
  expect_false(any(c("interval_coverage_95", "conformal_coverage_95") %in% e$metric))
  # A baseline from a table in which the scored value was measured.
  cell <- sp$test_idx[1]
  gone <- pd; gone$X_scaled[cell] <- NA
  sp2 <- list(val_idx = sp$val_idx, test_idx = sp$test_idx[-1])
  b2 <- quiet(fit_baseline(pd, s$tree, splits = sp2))
  f2 <- quiet(fit_pigauto(gone, s$tree, splits = sp2, baseline = b2, gnn = FALSE, seed = 1, verbose = FALSE))
  expect_warning(evaluate(f2, pd, splits = list(test_idx = cell)), "was fitted to values that are scored here")
  # The same with several rows per species.
  s <- repeated_rows()
  pd <- preprocess_traits(s$d, s$tree, species_col = "species", log_transform = FALSE)
  sp <- make_missing_splits(pd$X_scaled, seed = 1, trait_map = pd$trait_map)
  b <- quiet(fit_baseline(pd, s$tree))
  expect_match(notes_of(fit_pigauto(pd, s$tree, splits = sp, baseline = b, gnn = FALSE, seed = 1,
                                    verbose = FALSE)), "fitted to the values that 'splits' hides", all = FALSE)
})

test_that("values that set the interval width do not count as test coverage", {
  s <- two_traits(80, 13)
  r <- quiet(fill(s, interval_method = "conformal"))
  e <- evaluate(r$fit, r$data, splits = list(val_idx = integer(), test_idx = r$fit$splits$val_idx))
  expect_false(any(c("interval_coverage_95", "conformal_coverage_95") %in% e$metric))
})

test_that("a setting of the older model selects it before cells are held out", {
  s <- two_traits(60, 14)
  a <- quiet(fill(s, predict_method = "per_column"))
  b <- quiet(fill(s, predict_method = "per_column", trait_model = "older"))
  expect_identical(a$fit$splits, b$fit$splits)
  expect_identical(a$prediction$imputed, b$prediction$imputed)
  expect_length(grep("setting of the older model", notes_of(fill(s, predict_method = "per_column"))), 1L)
})

test_that("compare_methods() gives its settings to both fits", {
  s <- two_traits(60, 15)
  pd <- preprocess_traits(s$d, s$tree, log_transform = FALSE)
  run <- function(...) quiet(compare_methods(pd, s$tree, seeds = 1, gnn = FALSE, verbose = FALSE, ...))
  expect_equal(run(predict_method = "per_column"),
               run(predict_method = "per_column", trait_model = "older"))
  expect_equal(run(lambda_mode = "est"), run())
  # One simulated table with classes does not change the model of the next.
  sim <- function(scen) quiet(simulate_benchmark(40L, 2L, scen, n_reps = 1L, seed = 1L, gnn = FALSE,
                                                 verbose = FALSE, discrete_lambda = "fixed_1"))$results
  both <- sim(c("mixed", "BM")); bm <- sim("BM")
  expect_equal(both$value[both$scenario == "BM"], bm$value)
})

test_that("a supplied baseline decides the model, with a warning on a conflict", {
  s <- two_traits(60, 16)
  pd <- preprocess_traits(s$d, s$tree, log_transform = FALSE)
  sp <- make_missing_splits(pd$X_scaled, seed = 1, trait_map = pd$trait_map)
  b <- quiet(fit_baseline(pd, s$tree, splits = sp, trait_model = "older"))
  fit <- function() fit_pigauto(pd, s$tree, splits = sp, baseline = b, gnn = FALSE, seed = 1,
                                verbose = FALSE, trait_model = "joint")
  expect_match(notes_of(fit()), "comes from the older model", all = FALSE)
  expect_null(quiet(fit())$baseline_full$joint_model)
  b <- quiet(fit_baseline(pd, s$tree, splits = sp))
  expect_error(quiet(fit_pigauto(pd, s$tree, splits = sp, baseline = b, gnn = FALSE, seed = 1,
                                 verbose = FALSE, predict_method = "per_column")),
               "belongs to the older model")
})

test_that("a trait outside the joint model does not hide a curved relation", {
  s <- two_traits(200, 5, curve = TRUE)
  s$d$flat <- 1; s$d$flat[1:5] <- NA
  expect_match(notes_of(fill(s)), "Curved relation between traits: 'b'", all = FALSE)
})

test_that("the warning about few check cells stays for a count in the older model", {
  s <- two_traits(60, 8)
  set.seed(1); s$d$n <- stats::rpois(60, 5); s$d$n[1:8] <- NA
  expect_match(notes_of(fill(s, trait_model = "older", trait_types = c(n = "count"))),
               "Small validation set", all = FALSE)
})

test_that("evaluate() scores the size of a zero-heavy count", {
  s <- two_traits(200, 17)
  set.seed(1)
  s$d$z <- ifelse(s$truth > -0.3, 1L + stats::rpois(200, exp(1 + 0.4 * s$truth)), 0L)
  s$d$z[1:20] <- NA
  r <- quiet(fill(s, trait_types = c(z = "zi_count")))
  e <- evaluate(r$fit, r$data)
  row <- e[e$metric == "interval_coverage_95" & e$trait == "z", ]
  expect_identical(nrow(row), 1L)
  expect_gt(row$value, 0.7)
})

test_that("a trait gets its interval from the fit that fills it, not from the check fit", {
  s <- two_traits(60, 5)
  z <- as.integer(round(exp(1 + s$d$a)))
  z[setdiff(seq_along(z), c(3, 11, 18, 25, 40, 58))] <- NA
  z[c(3, 18, 25)] <- c(0L, 2L, 7L)
  s$d$z <- z
  r <- quiet(fill(s, trait_types = c(z = "zi_count")))
  skip_if_not(identical(unname(r$fit$baseline_full$path["z"]), "two_part"))
  expect_false(anyNA(r$prediction$interval_lower[is.na(z), "z"]))
  expect_identical(unname(r$prediction$interval_method["z"]), "se")
})

test_that("equal measured values give no interval, for each numeric type", {
  s <- two_traits(60, 2)
  gone <- is.na(s$d$b)
  s$d$same <- ifelse(gone, NA, 3)
  s$d$count <- ifelse(gone, NA_integer_, 4L)
  s$d$share <- ifelse(gone, NA, 0.4)
  r <- quiet(fill(s, trait_types = c(share = "proportion")))
  for (nm in c("same", "count", "share")) {
    expect_true(all(is.na(r$prediction$interval_lower[gone, nm])), info = nm)
    expect_true(is.na(r$prediction$interval_method[nm]), info = nm)
  }
})

test_that("few check cells are reported only for traits that use a conformal width", {
  s <- two_traits(60, 1)
  said <- notes_of(r <- fill(s, safety_floor = TRUE))
  used <- names(which(r$prediction$interval_method == "conformal"))
  warned <- grep("Small validation set", said, value = TRUE)
  expect_identical(length(warned) > 0, length(used) > 0)
  # Several rows for each species: every gap has its own interval.
  d <- s$d[rep(seq_len(60), each = 3), ]; d$sp <- rep(rownames(s$d), each = 3)
  set.seed(1); d$a <- s$d$a[rep(1:60, each = 3)] + rnorm(180, 0, 0.3)
  d$b <- s$truth[rep(1:60, each = 3)] + rnorm(180, 0, 0.3); d$b[sample(180, 40)] <- NA
  said <- notes_of(r <- impute(d, s$tree, species_col = "sp", seed = 1L, verbose = FALSE, log_transform = FALSE))
  expect_identical(unname(r$prediction$interval_method["b"]), "se")
  expect_false(any(grepl("Small validation set", said)))
})

test_that("a clade that is only in the tree is not reported as an empty group", {
  s <- two_traits(100, 11, clade = TRUE)
  expect_true(any(grepl("Whole groups", notes_of(fill(s)))))
  s$d <- s$d[!s$gone, ]; s$d$b[3] <- NA
  expect_false(any(grepl("Whole groups", notes_of(fill(s)))))
})

test_that("covariates that do not vary give one warning, and an abbreviated model is understood", {
  s <- two_traits()
  said <- notes_of(fill(s, covariates = data.frame(x = rep(1, 80), row.names = rownames(s$d))))
  expect_true(any(grepl("every row has the same value", said)))
  expect_false(any(grepl("were not used to predict", said)))
  expect_identical(pigauto:::.pick_model("old"), "shared")
})

test_that("draws from the joint model do not call trait_model = 'joint' unused", {
  s <- two_traits(40)
  draw <- function(model) notes_of(multi_impute(s$d, s$tree, m = 2, draws_method = "joint", seed = 1,
                                                trait_model = model, log_transform = FALSE, verbose = FALSE))
  expect_false(any(grepl("trait_model", draw("joint"))))
  expect_true(any(grepl("trait_model = \"older\" is not used", draw("older"), fixed = TRUE)))
})

test_that("one value that set the width does not remove the coverage of the others", {
  s <- two_traits()
  r <- quiet(fill(s))
  sp <- r$fit$splits
  one <- quiet(evaluate(r$fit, r$data, splits = list(test_idx = c(sp$val_idx[1], sp$test_idx))))
  all <- quiet(evaluate(r$fit, r$data))
  get <- function(e) e[e$metric == "conformal_coverage_95", c("trait", "value", "n_test")]
  expect_gt(nrow(get(all)), 0)
  expect_equal(get(one), get(all), ignore_attr = TRUE)
})

test_that("repeated rows: saved baselines are recognised, and the filling fit decides the interval", {
  set.seed(3)
  tree <- ape::rphylo(30, 1, 0)
  d <- data.frame(sp = rep(tree$tip.label[1:10], each = 2), y = stats::rnorm(20))
  d <- rbind(d, data.frame(sp = tree$tip.label[11:30], y = c(stats::rnorm(12), rep(NA, 8))))
  pd <- quiet(preprocess_traits(d, tree, species_col = "sp", log_transform = FALSE))
  pair <- which(pd$obs_species == tree$tip.label[1])[1]
  sp <- list(val_idx = integer(), test_idx = pair)
  f <- quiet(fit_pigauto(pd, tree, splits = sp, gnn = FALSE, seed = 1, verbose = FALSE, interval_method = "se"))
  p <- quiet(predict(f))
  skip_if(all(is.na(f$baseline_full$row_se)))
  gap <- is.na(pd$X_scaled[, 1]) & !is.na(f$baseline_full$row_se[, 1])
  expect_true(all(is.finite(p$interval_lower[gap, "y"])))
  # A baseline without splits, saved with the older record.
  b <- quiet(fit_baseline(pd, tree))
  attr(b, "trained_cells") <- NULL; attr(b, "hidden_cells") <- integer()
  expect_warning(suppressMessages(fit_pigauto(pd, tree, splits = sp, baseline = b, gnn = FALSE, seed = 1, verbose = FALSE)),
                 "was fitted to the values that 'splits' hides")
})

test_that("repeated rows: the filling fit gives intervals where the check fit fails", {
  set.seed(8)
  tree <- ape::rphylo(30, 1, 0)
  d <- data.frame(sp = rep(tree$tip.label, each = 2), y = stats::rnorm(60) + rep(stats::rnorm(30), each = 2))
  d$y[7] <- NA
  pd <- quiet(preprocess_traits(d, tree, species_col = "sp", log_transform = FALSE))
  held <- setdiff(which(!is.na(pd$X_scaled[, 1])), which(pd$obs_species %in% tree$tip.label[1:2]))
  f <- quiet(fit_pigauto(pd, tree, splits = list(val_idx = integer(), test_idx = held), gnn = FALSE,
                         seed = 1, verbose = FALSE))
  p <- quiet(predict(f))
  gap <- which(is.na(pd$X_scaled[, 1]))
  expect_false(is.null(f$baseline_full$row_se))
  expect_true(all(is.finite(p$interval_lower[gap, "y"])))
  # The fit that fills the table has seen every measured value.
  again <- function() fit_pigauto(pd, tree, splits = list(val_idx = integer(), test_idx = held[1]),
                                  baseline = f$baseline_full, gnn = FALSE, seed = 1, verbose = FALSE)
  expect_warning(suppressMessages(again()), "was fitted to the values that 'splits' hides")
})

test_that("SE intervals follow the model that was fitted, whichever baseline has it", {
  set.seed(4)
  tree <- ape::rphylo(30, 1, 0)
  d <- data.frame(sp = rep(tree$tip.label, each = 2), y = stats::rnorm(60) + rep(stats::rnorm(30), each = 2))
  d$y[7] <- NA
  pd <- quiet(preprocess_traits(d, tree, species_col = "sp", log_transform = FALSE))
  gap <- which(is.na(pd$X_scaled[, 1]))
  # an older check fit beside a joint fit that fills the table
  f <- quiet(fit_pigauto(pd, tree, splits = NULL, gnn = FALSE, seed = 1, verbose = FALSE,
                         baseline = fit_baseline(pd, tree, trait_model = "older"),
                         baseline_full = fit_baseline(pd, tree)))
  expect_true(all(is.finite(quiet(predict(f))$interval_lower[gap, "y"])))
  # a setting of the older model: no SE for a row, and a warning says so
  expect_warning(suppressMessages(f <- fit_pigauto(pd, tree, lambda_mode = "fixed_1", interval_method = "se",
                                                   gnn = FALSE, seed = 1, verbose = FALSE)), "The conformal intervals are used")
  expect_identical(f$interval_method, "conformal")
})

test_that("a fit saved before this version predicts a trait with equal measured values", {
  s <- two_traits()
  s$d$k <- ifelse(seq_len(nrow(s$d)) %% 8 == 0, NA, 7)
  old <- quiet(fill(s, trait_model = "older", interval_method = "conformal"))$fit
  old$interval_method <- NULL
  old$interval_requested <- NULL
  p <- quiet(predict(old))
  expect_equal(p$imputed$k, rep(7, nrow(s$d)))
})

test_that("the old network starts from the older model, and says so when the baseline is a joint one", {
  joint <- list(joint_model = "two_part")
  withr::local_options(pigauto.joint_model = NULL, pigauto.mar_shift = NULL)
  expect_message(m <- .pick_model("auto", TRUE, joint, "legacy"), "trained on top of")
  expect_identical(m, "two_part")
  expect_identical(.pick_model("auto", TRUE), "two_part")
  expect_identical(.pick_model("auto", TRUE, network = "legacy"), "shared")
  expect_silent(.pick_model("auto", TRUE, joint))
  expect_silent(.pick_model("auto", FALSE, joint))
  expect_silent(.pick_model("joint", TRUE, joint, "legacy"))
  expect_silent(.pick_model("auto", TRUE, list(), "legacy"))
  withr::local_options(pigauto.joint_model = "two_part")   # (impute() has chosen already)
  expect_silent(.pick_model("auto", TRUE, joint, "legacy"))
})

test_that("an unknown value of options(pigauto.joint_model) is reported", {
  withr::local_options(pigauto.joint_model = "older")
  expect_warning(m <- .pick_model("auto"), "must be")
  expect_identical(m, "two_part")
  expect_silent(m <- .pick_model("older"))
  expect_identical(m, "shared")
})

test_that("the size of a zero-inflated count never gets an interval without bound", {
  skip_on_covr()   # (minutes with the unoptimised code of a coverage run; the package checks run it)
  # The curvature at fixed sites was negative in this table, and the upper
  # limits went up to 1e29.
  n <- 150
  set.seed(3)
  tree <- ape::rcoal(n)
  tree$tip.label <- paste0("Sp_", seq_len(n))
  set.seed(103)
  x <- as.numeric(ape::rTraitCont(tree, "BM", sigma = 1))
  z <- ifelse(stats::plogis(x * 1.5) > stats::runif(n), stats::rpois(n, exp(1 + 0.5 * x)) + 1, 0)
  d <- data.frame(row.names = tree$tip.label, z = as.integer(z), m = x + stats::rnorm(n, 0, 0.3))
  d$z[sample(n, n / 5)] <- NA
  d$m[sample(n, n / 6)] <- NA
  p <- quiet(impute(d, tree, trait_types = c(z = "zi_count"), seed = 1, verbose = FALSE))$prediction
  gap <- is.na(d$z)
  expect_true(all(is.finite(p$interval_upper[gap, "z"])))
  expect_lt(max(p$interval_upper[gap, "z"]), 20 * max(d$z, na.rm = TRUE))
})

test_that("fewer than five measured values give fills without an SE or interval", {
  s <- two_traits()
  s$d$few <- NA_real_
  fit_few <- function(k) {
    s$d$few[seq_len(k) * 3] <- c(1.2, 3.4, 2.2, 5.1, 4.3)[seq_len(k)]
    r <- quiet(fill(s))
    list(gap = is.na(s$d$few), p = r$prediction, fill = r$completed$few)
  }
  a <- fit_few(4L)
  b <- fit_few(5L)
  expect_false(anyNA(a$fill))
  expect_true(all(is.na(a$p$se[a$gap, "few"])))
  expect_true(all(is.na(a$p$interval_lower[a$gap, "few"])))
  expect_match(a$p$se_note, "No SE for few: fewer than 5 values")
  # zeros do not count for the size of a zero-heavy count
  s$d$few <- NULL
  s$d$z <- NA_integer_
  s$d$z[1:24] <- c(rep(0L, 20), 2L, 5L, 3L, 9L)
  z <- quiet(fill(s, trait_types = c(z = "zi_count")))$prediction
  expect_true(all(is.na(z$interval_upper[is.na(s$d$z), "z"])))
  expect_match(z$se_note, "z (counts above 0): fewer than 5", fixed = TRUE)
  expect_true(all(is.finite(b$p$interval_lower[b$gap, "few"])))
})
