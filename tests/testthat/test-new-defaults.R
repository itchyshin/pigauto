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

test_that("multi_impute() keeps the Markov chain as its default", {
  s <- two_traits(40)
  m <- quiet(multi_impute(s$d, s$tree, m = 2L, seed = 1L, verbose = FALSE, log_transform = FALSE))
  expect_identical(m$draws_method, "posterior")
  j <- quiet(multi_impute(s$d, s$tree, m = 2L, seed = 1L, verbose = FALSE, log_transform = FALSE,
                          draws_method = "joint"))
  expect_identical(j$draws_method, "joint")
})
