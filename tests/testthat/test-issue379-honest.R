# Issue 379, version B (the joint model for all traits): what it does
# with settings of the older model, what it says, and what it does not depend on.

version_b <- function(.env = parent.frame()) {
  withr::local_options(pigauto.joint_model = "two_part", .local_envir = .env)
}
said <- function(expr) {
  m <- w <- character(0)
  value <- withCallingHandlers(expr,
    message = function(e) { m <<- c(m, conditionMessage(e)); invokeRestart("muffleMessage") },
    warning = function(e) { w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning") })
  list(value = value, m = m, w = w)
}
quiet <- function(expr) suppressWarnings(suppressMessages(expr))

honest_data <- function(seed = 11, n = 60, rows = 1L) {
  set.seed(seed)
  tree <- ape::rcoal(n)
  ch <- t(chol(stats::cov2cor(ape::vcv(tree)) + diag(1e-8, n)))
  S <- matrix(0.5, 5, 5); diag(S) <- 1
  z <- (sqrt(0.7) * ch %*% matrix(rnorm(5 * n), n) +
          sqrt(0.3) * matrix(rnorm(5 * n), n)) %*% chol(S)
  sp <- rep(seq_len(n), each = rows); N <- length(sp)
  z <- z[sp, ] + (rows > 1L) * 0.5 * matrix(rnorm(5 * N), N)
  d <- data.frame(species = tree$tip.label[sp], a = z[, 1], b = z[, 2],
                  f = factor(ifelse(z[, 3] > 0, "yes", "no")),
                  o = factor(c("lo", "mid", "hi")[cut(z[, 4], c(-Inf, -0.6, 0.5, Inf), labels = FALSE)],
                             levels = c("lo", "mid", "hi"), ordered = TRUE),
                  k = factor(c("u", "v", "w")[cut(z[, 5], c(-Inf, -0.4, 0.5, Inf), labels = FALSE)]))
  for (j in 2:6) d[[j]][sample(N, round(0.2 * N))] <- NA
  list(d = d, tree = tree)
}
fill <- function(g, traits = names(g$d)[-1], ...) {
  impute(g$d[, c("species", traits)], g$tree, species_col = "species",
         log_transform = FALSE, seed = 1, verbose = FALSE, gnn = FALSE, ...)
}

# ---- 1. no setting is ignored without a word -------------------------------

test_that("a setting of the older model selects that model and says so once", {
  skip_on_cran()
  version_b()
  g <- honest_data()
  settings <- list(joint_refine_iter = 5L, discrete_lambda = "fixed_1",
                   predict_method = "per_column", lambda_mode = "fixed_1",
                   em_iterations = 2L)
  if (requireNamespace("Rphylopars", quietly = TRUE)) settings$joint_solver <- "rphylopars"
  for (nm in names(settings)) {
    r <- said(do.call(fill, c(list(g, c("a", "b", "f")), settings[nm])))
    note <- grep("joint model for all traits", r$m, value = TRUE)
    expect_length(note, 1L)
    expect_match(note, paste0("`", nm, " = "), fixed = TRUE)
    expect_null(r$value$fit$baseline_full$joint_model)
    expect_false(any(grepl("two_part", r$value$fit$baseline_full$path)))
    # the setting is followed: this is the older model with that setting
    pd <- r$value$data
    direct <- function() quiet(do.call(fit_baseline, c(list(pd, g$tree), settings[nm])))
    on <- direct()
    withr::with_options(list(pigauto.joint_model = "shared"), off <- direct())
    expect_equal(on$mu, off$mu)
  }
})

test_that("default values, spelled out or not, give the joint model without a note", {
  skip_on_cran()
  version_b()
  g <- honest_data()
  r <- said(fill(g, c("a", "b", "f"), joint_solver = "inhouse", joint_refine_iter = 0L,
                 discrete_lambda = "estimate", multi_obs_aggregation = "hard",
                 predict_method = "exact", lambda_mode = "estimate", em_iterations = 0L))
  expect_identical(r$value$fit$baseline_full$joint_model, "two_part")
  expect_length(grep("older model", c(r$m, r$w)), 0L)
  # no effect on this table in any model, so the joint model stays
  r <- said(fill(g, c("a", "b"), discrete_lambda = "fixed_1", multi_obs_aggregation = "soft"))
  expect_identical(r$value$fit$baseline_full$joint_model, "two_part")
})

test_that("fit_baseline() under version B follows or rejects its own settings", {
  version_b()
  g <- honest_data(n = 40)
  pd <- quiet(preprocess_traits(g$d[1:4], g$tree, species_col = "species", log_transform = FALSE))
  for (bad in list(list(joint_refine_iter = -1L), list(joint_refine_iter = "x"),
                   list(predict_route = c(a = "bogus")), list(predict_route = "exact"),
                   list(discrete_lambda = "nonsense"), list(multi_obs_aggregation = "none"))) {
    r <- tryCatch(said(do.call(fit_baseline, c(list(pd, g$tree), bad))), error = function(e) e)
    expect_s3_class(r, "error")
  }
  expect_error(fit_baseline(list(), g$tree), "pigauto_data")
  r <- said(fit_baseline(pd, g$tree, predict_route = c(a = "per_column")))
  expect_match(r$m, "`predict_route`", fixed = TRUE, all = FALSE)
  expect_identical(r$value$predict_method_by_trait[["a"]], "per_column")
  expect_warning(quietly <- suppressMessages(
    fit_baseline(pd, g$tree, predict_route = c(zzz = "exact"))), "zzz")
  r <- said(fit_baseline(pd, g$tree, lambda_fixed = c(a = 0.5, b = 0.5)))
  expect_match(r$m, "`lambda_fixed`", fixed = TRUE, all = FALSE)
  expect_equal(r$value$lambda_per_trait[["a"]], 0.5)
  expect_message(fit_baseline(pd, g$tree, model = "OU"), "OU is not yet supported")
})

test_that("multi_obs_aggregation = 'soft' is followed with repeated rows", {
  skip_on_cran()
  version_b()
  g <- honest_data(rows = 3L)
  r <- said(fill(g, c("a", "f"), multi_obs_aggregation = "soft"))
  expect_length(grep('multi_obs_aggregation = "soft"', r$m, fixed = TRUE), 1L)
  expect_null(r$value$fit$baseline_full$joint_model)
})

test_that("multi_impute() follows posterior_control and names what the joint draws do not use", {
  skip_on_cran()
  version_b()
  g <- honest_data()
  d <- g$d[1:3]
  mi <- function(..., draws_method = "joint") {
    multi_impute(d, g$tree, m = 3L, species_col = "species", seed = 1L, log_transform = FALSE,
                 verbose = FALSE, draws_method = draws_method, ...)
  }
  plain <- said(mi())
  expect_identical(plain$value$draws_method, "joint")
  expect_length(c(plain$m, plain$w), 0L)
  r <- said(mi(lambda_mode = "fixed_1", joint_refine_iter = 3L, gnn = FALSE))
  expect_length(r$m, 1L)
  expect_match(r$m, "does not use: lambda_mode, joint_refine_iter.", fixed = TRUE)
  expect_identical(r$value$datasets, plain$value$datasets)
  # posterior_control belongs to the chain: the default says that it is not used, and the chain gets it on request
  r <- said(mi(posterior_control = list(n_iter = 999L), draws_method = "auto"))
  expect_match(r$m, "posterior_control", all = FALSE)
  expect_identical(r$value$datasets, plain$value$datasets)
  got <- NULL
  local_mocked_bindings(.multi_impute_posterior = function(..., control) {
    got <<- control; "the chain ran"
  })
  r <- said(mi(posterior_control = list(n_iter = 999L), draws_method = "posterior"))
  expect_identical(r$value, "the chain ran")
  expect_identical(got, list(n_iter = 999L))
  expect_match(said(mi(posterior_control = list(n_iter = 999L)))$m, "posterior_control", all = FALSE)
})

test_that("options(pigauto.joint_model = 'shared') wins over pigauto.mar_shift", {
  g <- honest_data()
  withr::with_options(list(pigauto.mar_shift = NULL, pigauto.joint_model = NULL),
                      off <- quiet(fill(g, trait_model = "older")))
  withr::local_options(pigauto.mar_shift = TRUE, pigauto.joint_model = "shared")
  expect_identical(.pigauto_shift_opt("margin"), 0)
  expect_identical(quiet(fill(g))$completed, off$completed)
})

# ---- 2. messages are true ---------------------------------------------------

test_that("a trait is called left out only when the fit that fills the table leaves it out", {
  skip_on_cran()
  version_b()
  g <- honest_data()
  real <- .fit_baseline_latent
  # without the check cells trait "a" is lost; with all cells it is in
  drop_a <- function(data, tree, splits = NULL, ...) {
    f <- real(data, tree, splits, ...)
    if (!is.null(splits)) f$cols <- setdiff(f$cols, 1L)
    f
  }
  local_mocked_bindings(.fit_baseline_latent = drop_a)
  r <- said(fill(g, c("a", "b", "f")))
  expect_identical(r$value$fit$baseline$joint_latent$traits_not_in_model, "a")
  expect_length(r$value$fit$baseline_full$joint_latent$traits_not_in_model, 0L)
  expect_length(grep("Not in the joint model", r$w), 0L)
})

test_that("a table with only a composition is not called a failed fit", {
  skip_on_cran()
  set.seed(5)
  n <- 50
  tree <- ape::rcoal(n)
  p <- matrix(stats::rexp(3 * n), n); p <- p / rowSums(p)
  d <- data.frame(p1 = p[, 1], p2 = p[, 2], p3 = p[, 3], row.names = tree$tip.label)
  d[sample(n, 10), ] <- NA
  run <- function() said(impute(d, tree, multi_proportion_groups = list(diet = c("p1", "p2", "p3")),
                                seed = 1, verbose = FALSE, gnn = FALSE))
  withr::with_options(list(pigauto.joint_model = "shared"), off <- run())
  version_b()
  on <- run()
  expect_length(grep("could not be fitted", on$w), 0L)
  expect_length(grep("Not in the joint model", on$m), 0L)
  expect_identical(on$value$fit$baseline_full$path[["diet"]], "two_part")
  expect_identical(off$value$fit$baseline_full$path[["diet"]], "multi_proportion_bm")
})

test_that("no note on equal predictions within a species when every row gets its own", {
  skip_on_covr()   # (minutes with the unoptimised code of a coverage run; the package checks run it)
  skip_on_cran()
  version_b()
  g <- honest_data(rows = 3L, n = 50)
  cv <- data.frame(x = rnorm(nrow(g$d)))
  r <- said(fill(g, c("a", "b", "f"), covariates = cv))
  expect_length(grep("same prediction", r$w), 0L)
  # a class also follows its row: its covariate and the other traits measured in it
  p <- r$value$prediction
  expect_true(all(p$se[, c("a", "b")] > 0))      # a standard error for each row (#315)
  sp <- r$value$data$obs_species
  spread <- function(v) max(tapply(v, sp, function(x) diff(range(x))))
  expect_gt(spread(p$probabilities$f), 0.01)
  expect_gt(spread(p$imputed$a), 0.01)
})

# ---- 3. trouble in the fit is visible --------------------------------------

test_that("draws from a fit that did not converge are not recommended for pooling", {
  skip_on_cran()
  version_b()
  g <- honest_data()
  d <- g$d[1:3]
  mi <- function(...) multi_impute(d, g$tree, m = 3L, species_col = "species", seed = 1L,
                                   log_transform = FALSE, verbose = FALSE, draws_method = "joint")
  slope <- function(x) stats::lm(a ~ b, x)
  good <- mi()
  expect_output(print(good), "with_imputations(mi, f) then pool_mi()", fixed = TRUE)
  expect_no_warning(with_imputations(good, slope))
  real <- .joint_pmm_tree
  local_mocked_bindings(.joint_pmm_tree = function(...) {
    f <- real(...); f$converged <- FALSE; f
  })
  bad <- said(mi())
  expect_match(bad$w, "did not fully converge", all = FALSE)
  out <- paste(capture.output(print(bad$value)), collapse = "\n")
  expect_match(out, "Converged: NO")
  expect_match(out, "not recommended")
  expect_false(grepl("pool_mi", out))
  expect_warning(with_imputations(bad$value, slope), "did not converge")
})

test_that("when the joint fit fails, multi_impute() stops and names the chain", {
  version_b()
  g <- honest_data()
  local_mocked_bindings(.joint_pmm_tree = function(...) NULL,
                        .multi_impute_posterior = function(...) "the chain ran")
  for (how in c("auto", "joint")) {
    expect_error(multi_impute(g$d[1:3], g$tree, m = 3L, species_col = "species", verbose = FALSE,
                              draws_method = how), "could not be fitted.*draws_method = \"posterior\"")
  }
})

test_that("impute() says which of its two fits had trouble", {
  skip_on_cran()
  version_b()
  g <- honest_data()
  real <- .fit_baseline_latent
  trouble <- function(where, what) function(data, tree, splits = NULL, ...) {
    f <- real(data, tree, splits, ...)
    if (is.null(splits) != (where == "table")) return(f)
    if (what == "fails") return(NULL)
    f$fit$converged <- FALSE
    f
  }
  run <- function(where, what) {
    local_mocked_bindings(.fit_baseline_latent = trouble(where, what))
    grep("joint model for all traits", said(fill(g, c("a", "b")))$w, value = TRUE)
  }
  expect_match(run("table", "stops early"), "filled values come from its last step")
  expect_match(run("table", "fails"), "could not be fitted to these data")
  expect_match(run("check", "stops early"), "gives the filled values.*did not fully converge")
  expect_match(run("check", "fails"), "gives the filled values.*older method was used there")
})

test_that("multi_impute_trees() names the trees with trouble, once", {
  skip_on_cran()
  version_b()
  g <- honest_data()
  trees <- list(g$tree, g$tree, g$tree)
  run <- function(...) said(multi_impute_trees(g$d[1:3], trees, m_per_tree = 1L,
                                               species_col = "species", log_transform = FALSE,
                                               verbose = FALSE, seed = 1L, ..., draws_method = "mc_dropout"))
  expect_length(grep("older model", run(joint_refine_iter = 2L)$m), 1L)
  expect_length(grep("older model", run(joint_refine_iter = 2L, share_gnn = FALSE)$m), 1L)
  real <- .fit_baseline_latent; calls <- 0L
  local_mocked_bindings(.fit_baseline_latent = function(...) {
    f <- real(...); calls <<- calls + 1L
    if (calls == 4L) f$fit$converged <- FALSE     # two fits on the reference tree, then the trees
    f
  })
  w <- grep("converge", run()$w, value = TRUE)
  expect_length(w, 1L)
  expect_match(w, "tree(s) 2.", fixed = TRUE)
})

# ---- 4. ordered classes: expected value, same class --------------------------

test_that("an ordered class is filled with its expected value; the class is the median one", {
  skip_on_cran()
  version_b()
  g <- honest_data(seed = 23, n = 120)
  r <- quiet(fill(g, c("a", "b", "o")))
  lat <- quiet(.fit_baseline_latent(r$data, g$tree))
  tm <- Filter(function(tm) tm$name == "o", r$data$trait_map)[[1]]
  ev <- drop(lat$fit$prob$o %*% (0:2))
  got <- r$fit$baseline_full$mu[, "o"] * tm$sd + tm$mean
  expect_equal(got, ev[names(got)], tolerance = 1e-10)
  # (rarely not the one nearest to the expected value)
  gap <- is.na(r$data$X_scaled[, "o"])
  P <- lat$fit$prob$o
  off <- vapply(1:3, function(k) drop(P %*% abs(1:3 - k)), numeric(nrow(P)))   # expected classes off
  cls <- stats::setNames(max.col(-off, ties.method = "first") - 1L, rownames(P))
  filled <- stats::setNames(as.integer(r$prediction$imputed$o) - 1L, r$data$species_names)
  expect_identical(unname(filled[gap]), unname(cls[names(filled)][gap]))
  # measured cells keep their class, and an interval holds the filled class
  expect_equal(unname(got[!gap]), unname(filled[!gap]), tolerance = 1e-8)
  lo <- r$prediction$conformal_lower[, "o"]; hi <- r$prediction$conformal_upper[, "o"]
  expect_true(all(lo <= filled & filled <= hi, na.rm = TRUE))
})

test_that("AVONET Migration: the baseline is accurate, in either order of the levels", {
  skip_on_cran()
  skip_on_covr()   # (minutes with the unoptimised code of a coverage run; the package checks run it)
  version_b()
  traits <- avonet300
  rownames(traits) <- traits$Species_Key
  traits$Species_Key <- NULL
  one <- function(traits, seed) {
    pd <- quiet(preprocess_traits(traits, tree300))
    col <- pd$trait_map$Migration$latent_cols
    spl <- make_missing_splits(pd$X_scaled, missing_frac = 0.25, seed = seed,
                               trait_map = pd$trait_map)
    mu <- quiet(fit_baseline(pd, tree300, splits = spl))$mu
    cells <- spl$test_idx[(spl$test_idx - 1L) %/% nrow(mu) + 1L == col]
    list(mu = mu[, col], rmse = sqrt(mean((pd$X_scaled[cells] - mu[cells])^2)))
  }
  fits <- lapply(42:47, function(s) one(traits, s))
  # on 30 other splits: 0.88, and 0.99 when the most likely class was the fill
  expect_lt(mean(vapply(fits, `[[`, numeric(1), "rmse")), 0.93)
  traits$Migration <- factor(as.character(traits$Migration),
                             levels = rev(levels(traits$Migration)), ordered = TRUE)
  expect_equal(one(traits, 42)$mu, -fits[[1]]$mu, tolerance = 1e-4)
})

# ---- 5. coding, order and units ----------------------------------------------

test_that("a covariate with two values gives the same fills as factor, 0/1, TRUE/FALSE or 10/20", {
  skip_on_covr()   # (minutes with the unoptimised code of a coverage run; the package checks run it)
  skip_on_cran()
  version_b()
  for (rows in c(1L, 3L)) {
    g <- honest_data(seed = 31, n = 80, rows = rows)
    N <- nrow(g$d)
    grp <- sample(c("m", "s"), N, TRUE)              # differs between rows of a species
    g$d$a <- g$d$a + 1.5 * (grp == "s")
    run <- function(x) quiet(fill(g, c("a", "b", "f"), covariates = data.frame(x = x)))
    ref <- run(factor(grp))
    for (x in list(as.numeric(grp == "s"), as.numeric(grp == "m"), grp == "s",
                   ifelse(grp == "s", 20, 10))) {
      r <- run(x)
      expect_equal(r$completed, ref$completed, tolerance = 0.01)   # (random draws)
      # (random draws: turning the covariate round turns some of them, and the largest of 240 such changes was 0.0225)
      expect_lt(max(abs(r$prediction$probabilities$f - ref$prediction$probabilities$f)), 0.04)
    }
    if (rows > 1L) {
      # the effect within species is used for a factor too
      expect_true(any(ref$fit$baseline_full$row_shift[, 1L] != 0))
    }
  }
})

test_that("order of columns, rows and classes, and units, do not change the fills", {
  skip_on_covr()   # (minutes with the unoptimised code of a coverage run; the package checks run it)
  skip_on_cran()
  version_b()
  g <- honest_data(seed = 41, n = 70)
  ref <- quiet(fill(g))
  same <- function(r, back = identity) {
    x <- back(r$completed)[names(ref$completed)]
    for (nm in names(x)) {
      if (is.factor(x[[nm]])) expect_identical(as.character(x[[nm]]), as.character(ref$completed[[nm]]))
    }
    expect_equal(x$a, ref$completed$a, tolerance = 1e-6)
    expect_equal(x$b, ref$completed$b, tolerance = 1e-6)
  }
  same(quiet(fill(g, c("k", "o", "f", "b", "a"))))
  i <- sample(nrow(g$d))
  h <- g; h$d <- g$d[i, ]
  same(quiet(fill(h)), function(x) x[order(i), ])
  h <- g; h$d$a <- g$d$a * 1000 + 7
  same(quiet(fill(h)), function(x) { x$a <- (x$a - 7) / 1000; x })
  h <- g; h$d$k <- factor(as.character(g$d$k), levels = c("w", "u", "v"))
  same(quiet(fill(h)))
})

# ---- 6. public fields are plain ----------------------------------------------

test_that("predict_method_by_trait is a plain named character vector", {
  version_b()
  g <- honest_data(n = 40)
  r <- quiet(fill(g))
  for (x in list(r$fit$baseline$predict_method_by_trait, r$fit$baseline_full$predict_method_by_trait,
                 r$fit$model_config$predict_method_by_trait)) {
    expect_identical(x, c(a = "exact", b = "exact", f = "exact", o = "exact", k = "exact"))
  }
  lat <- r$fit$baseline_full$joint_latent
  expect_identical(rownames(lat$Sigma_phy)[1:4], c("a", "b", "f", "o"))
  expect_identical(rownames(lat$Sigma_phy), names(lat$lambda))
  expect_true(lat$converged)
})

# ---- after the independent check --------------------------------------------

test_that("draws of an ordered class are centred on the filled class", {
  # A species between the two outer classes: the expected class is the middle.
  tm <- list(name = "o", type = "ordinal", levels = c("lo", "mid", "hi"),
             latent_cols = 1L, mean = 1, sd = 1)
  n <- 400L
  pred <- list(imputed = data.frame(o = factor(rep("hi", n), levels = tm$levels, ordered = TRUE)),
               imputed_latent = matrix(0.51, n, 1), se_latent = matrix(0.3, n, 1),
               probabilities = list(), conformal_scores = NULL, expected_class = TRUE)
  mask <- matrix(TRUE, n, 1, dimnames = list(NULL, "o"))
  out <- .sample_conformal_draw(pred, mask, list(tm), seed_i = 1)
  expect_gt(mean(out$o == "hi"), 0.9)
  version_b()
  p <- quiet(fill(honest_data()))$prediction
  expect_true(p$expected_class)
  options(pigauto.joint_model = "shared")
  expect_null(quiet(fill(honest_data()))$prediction$expected_class)
})

test_that("a table without any trait for the joint model is not called a failed fit", {
  version_b()
  g <- honest_data()
  g$d$f <- factor(ifelse(is.na(g$d$f), NA, "no"), levels = c("no", "yes"))
  r <- said(fill(g, "f"))
  expect_true(any(grepl("Not in the joint model", r$m)))
  expect_false(any(grepl("could not be fitted", r$w)))
})

test_that("posterior_control is named when the chosen draws do not use it", {
  g <- honest_data()
  r <- said(multi_impute(g$d, g$tree, m = 2L, species_col = "species", seed = 1,
                         draws_method = "conformal", verbose = FALSE, log_transform = FALSE,
                         posterior_control = list(n_iter = 10L)))
  expect_length(grep("posterior_control", r$m), 1L)
})

test_that("a very slow fit is announced, and only that", {
  expect_silent(.say_slow(1000, 20, TRUE, 2L))
  expect_message(.say_slow(10000, 28, FALSE, 2L), "28 columns.*10,000 species.*roughly 7 minutes to 21 minutes")
  expect_message(.say_slow(100000, 11, FALSE, 2L), "roughly 13 minutes to 2\\.6 hours")
  expect_message(.say_slow(100000, 60, FALSE, 2L), "roughly 4\\.4 hours to")
  expect_silent(.say_slow(100000, 2, FALSE, 2L))
  expect_message(.say_slow(50000, 11, FALSE, 12L), "roughly 38 minutes to 3\\.1 hours")
  expect_message(.say_slow(10000, 28, FALSE, 2L), class = "pigauto_model_note")
})

test_that("a trait that is constant within species does not stop the fit", {
  version_b()
  set.seed(5); n <- 60; tree <- ape::rcoal(n)
  z <- (t(chol(stats::cov2cor(ape::vcv(tree)) + diag(1e-8, n))) %*% matrix(rnorm(3 * n), n)) %*%
    chol(matrix(0.5, 3, 3) + diag(0.5, 3))
  z <- z[rep(seq_len(n), each = 3), ]; N <- 3 * n
  d <- data.frame(species = rep(tree$tip.label, each = 3), a = z[, 1] + rnorm(N, 0, 0.5),
                  b = z[, 2] + rnorm(N, 0, 0.5), const = z[, 3])
  d$b[sample(N, 40)] <- NA; d$const[d$species %in% tree$tip.label[1:12]] <- NA
  r <- said(impute(d, tree, species_col = "species", log_transform = FALSE, seed = 1, verbose = FALSE))
  expect_false(any(grepl("could not be fitted", r$w)))
  v <- r$value$completed$const
  expect_equal(v[!is.na(d$const)], d$const[!is.na(d$const)])
  # one value per species in the filled rows as well, and close to the truth
  expect_lt(max(tapply(v, d$species, function(x) diff(range(x)))), 1e-3)
  gap <- is.na(d$const)
  expect_lt(sqrt(mean((v - z[, 3])[gap]^2)), 0.9 * stats::sd(z[, 3]))
})
