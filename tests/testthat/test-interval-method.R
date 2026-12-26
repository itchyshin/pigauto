# interval_method = "se": value plus or minus 1.96 baseline SEs, for the cells where the SE describes the prediction.

make_interval_data <- function(n = 80L, seed = 1L) {
  withr::local_seed(seed)
  tree <- ape::rcoal(n, tip.label = paste0("sp", seq_len(n)))
  L <- t(chol(ape::vcv(tree) / max(diag(ape::vcv(tree)))))
  z <- L %*% matrix(stats::rnorm(n * 3L), n)
  # centred, so it has negative values and is not logged
  df <- data.frame(plain = 2 * (z[, 1L] - mean(z[, 1L])), logged = exp(3 + z[, 2L]),
                   number = as.integer(round(exp(2 + z[, 3L]))),
                   row.names = tree$tip.label)
  df$plain[1:12] <- NA; df$logged[9:20] <- NA; df$number[15:25] <- NA
  list(df = df, tree = tree)
}

fit_interval <- function(d, ..., seed = 1L) {
  suppressMessages(impute(d$df, d$tree, gnn = FALSE, verbose = FALSE, seed = seed,
                          min_val_cells = 1L, ...))
}

test_that("the default is \"se\", and only the bounds differ under \"conformal\"", {
  d <- make_interval_data()
  base <- fit_interval(d, interval_method = "conformal")$prediction
  explicit <- fit_interval(d)$prediction
  se <- fit_interval(d, interval_method = "se")$prediction
  expect_identical(se$conformal_lower, explicit$conformal_lower)
  expect_identical(se$conformal_upper, explicit$conformal_upper)
  expect_true(all(base$interval_method == "conformal"))
  for (slot in c("imputed", "se", "se_latent", "conformal_scores", "imputed_latent")) {
    expect_identical(se[[slot]], base[[slot]])
  }
  expect_false(isTRUE(all.equal(se$conformal_lower[, "plain"], base$conformal_lower[, "plain"])))
})

test_that("bounds equal the value plus or minus 1.96 SE on the model scale", {
  d <- make_interval_data()
  p <- fit_interval(d, interval_method = "se")$prediction
  expect_identical(unname(p$interval_method[c("plain", "logged", "number")]),
                   c("se", "se", "se"))
  for (nm in c("plain", "logged")) {
    tm <- p$trait_map[[which(vapply(p$trait_map, `[[`, "", "name") == nm)]]
    miss <- which(is.na(d$df[[nm]]))
    mid <- p$imputed_latent[miss, tm$latent_cols]; se <- p$se_latent[miss, tm$latent_cols]
    expect_true(all(se > 0))
    back <- function(x) { x <- x * tm$sd + tm$mean; if (isTRUE(tm$log_transform)) exp(x) else x }
    expect_equal(unname(p$conformal_lower[miss, nm]), unname(back(mid - 1.96 * se)))
    expect_equal(unname(p$conformal_upper[miss, nm]), unname(back(mid + 1.96 * se)))
  }
  expect_true(p$trait_map[["logged"]]$log_transform)
  expect_false(isTRUE(p$trait_map[["plain"]]$log_transform))
})

test_that("a count trait keeps its conformal interval in the older model", {
  withr::local_options(pigauto.joint_model = "shared")
  d <- make_interval_data()
  a <- fit_interval(d, interval_method = "conformal")$prediction; b <- fit_interval(d, interval_method = "se")$prediction
  expect_identical(a$conformal_lower[, "number"], b$conformal_lower[, "number"])
  expect_identical(a$conformal_upper[, "number"], b$conformal_upper[, "number"])
})

test_that("a measured value has an interval of zero width at the value", {
  d <- make_interval_data()
  p <- fit_interval(d, interval_method = "se")$prediction
  seen <- which(!is.na(d$df$plain))
  expect_equal(unname(p$conformal_lower[seen, "plain"]), d$df$plain[seen], tolerance = 1e-4)
  expect_equal(unname(p$conformal_upper[seen, "plain"]), d$df$plain[seen], tolerance = 1e-4)
})

test_that("extra stochastic draws do not widen the interval", {
  d <- make_interval_data()
  res <- fit_interval(d, interval_method = "se")
  one <- predict(res$fit)
  many <- predict(res$fit, n_imputations = 5L)
  w <- function(p) unname(p$conformal_upper[1:12, "plain"] - p$conformal_lower[1:12, "plain"])
  expect_equal(w(many), w(one))
})

test_that("held-out predictions use the held-out fit's SE", {
  d <- make_interval_data()
  res <- fit_interval(d, interval_method = "se")
  p <- predict(res$fit, evaluation = TRUE)
  expect_identical(p$interval_method[["plain"]], "se")
  n <- nrow(d$df); held <- res$fit$splits$val_idx; held <- held[held <= n]
  tm <- p$trait_map[["plain"]]
  expect_equal(unname(p$conformal_upper[held, "plain"] - p$conformal_lower[held, "plain"]),
               unname(2 * 1.96 * res$fit$baseline$se[held, 1L] * tm$sd))
  expect_true(all(res$fit$baseline$se[held, 1L] > 0))
})

test_that("a prediction that is not the plain baseline keeps the conformal interval", {
  d <- make_interval_data()
  fit <- fit_interval(d, interval_method = "se")$fit
  if (is.null(fit$mean_baseline_per_col)) fit$mean_baseline_per_col <- rep(0, length(fit$r_cal_bm))
  method <- function(bm, mean) {
    fit$r_cal_bm[1L] <- bm; fit$r_cal_mean[1L] <- mean
    predict(fit)$interval_method[["plain"]]
  }
  expect_identical(method(1, 0), "se")
  expect_identical(method(0.8, 0), "conformal")
  expect_identical(method(1, 0.2), "conformal")
})

test_that("a baseline supplied by the caller keeps the conformal interval", {
  d <- make_interval_data()
  fit <- fit_interval(d, interval_method = "se")$fit
  p <- predict(fit, baseline_override = fit$baseline_full[c("mu", "se")])
  expect_true(all(p$interval_method == "conformal"))
})

test_that("the interval does not need a conformal score", {
  withr::local_options(pigauto.joint_model = "shared")   # so that a count has no valid SE
  d <- make_interval_data()
  none <- fit_interval(d, interval_method = "se", missing_frac = 0)
  expect_null(none$fit$conformal_scores)
  p <- none$prediction
  expect_true(all(is.finite(p$conformal_lower[, c("plain", "logged")])))
  expect_true(all(is.na(p$conformal_lower[, "number"])))
  expect_identical(p$interval_method[["number"]], NA_character_)
  expect_null(fit_interval(d, missing_frac = 0, interval_method = "conformal")$prediction$conformal_lower)

  fit <- fit_interval(d, interval_method = "se")$fit
  fit$conformal_scores[["plain"]] <- NA
  expect_true(all(is.finite(predict(fit)$conformal_upper[, "plain"])))
})

test_that("only continuous traits change in a mixed table of the older model", {
  withr::local_options(pigauto.joint_model = "shared")
  d <- make_interval_data()
  z <- withr::with_seed(2L, stats::rnorm(nrow(d$df)))
  d$df$ord <- ordered(cut(z, 3L, labels = c("a", "b", "c")))
  d$df$prop <- stats::plogis(z)
  d$df$zi <- as.integer(ifelse(z < 0, 0, round(exp(1 + z))))
  d$df[30:40, c("ord", "prop", "zi")] <- NA
  run <- function(...) suppressWarnings(fit_interval(
    d, trait_types = c(prop = "proportion", zi = "zi_count"), ...))$prediction
  a <- run(interval_method = "conformal"); b <- run(interval_method = "se")
  others <- c("number", "ord", "prop", "zi")
  expect_true(all(b$interval_method[others] == "conformal"))
  expect_identical(a$conformal_lower[, others], b$conformal_lower[, others])
  expect_identical(unname(b$interval_method[c("plain", "logged")]), c("se", "se"))
})

test_that("outputs built from the bounds say which rule was used", {
  d <- make_interval_data()
  cv <- function(...) suppressWarnings(suppressMessages(cross_validate(
    preprocess_traits(d$df, d$tree), d$tree, k = 3L, gnn = FALSE, seeds = 1L,
    verbose = FALSE, ...)))
  withr::local_options(pigauto.joint_model = "shared")   # so that a count has no valid SE
  a <- cv(interval_method = "conformal"); b <- cv(interval_method = "se")
  expect_identical(unique(a$conformal_coverage$interval_method), "conformal")
  expect_output(print(a), "Conformal coverage")
  expect_setequal(b$conformal_coverage$interval_method, c("se", "conformal"))
  expect_output(print(b), "Interval coverage")
  mi <- suppressWarnings(suppressMessages(multi_impute(
    d$df, d$tree, m = 2L, draws_method = "conformal", gnn = FALSE, verbose = FALSE,
    seed = 3L, interval_method = "se")))
  expect_identical(mi$interval_method[["plain"]], "se")
})

test_that("unsupported fits warn and keep the conformal interval", {
  withr::local_options(pigauto.joint_model = "shared")   # the joint model for all traits has row SEs
  d <- make_interval_data()
  two <- rbind(cbind(species = rownames(d$df), d$df), cbind(species = rownames(d$df), d$df))
  rownames(two) <- NULL
  expect_warning(
    r <- suppressMessages(impute(two, d$tree, species_col = "species", gnn = FALSE,
                                 verbose = FALSE, seed = 1L, interval_method = "se")),
    "interval_method = \"se\"")
  expect_true(all(r$prediction$interval_method == "conformal"))
  cov <- data.frame(w = seq_len(nrow(d$df)) / 10, row.names = rownames(d$df))
  w <- testthat::capture_warnings(
    r <- fit_interval(d, covariates = cov, interval_method = "se"))
  expect_true(any(grepl("interval_method = \"se\"", w)))
  expect_true(all(r$prediction$interval_method == "conformal"))
})

test_that("older fits, a wrong choice and conformal draws behave as before", {
  d <- make_interval_data()
  res <- fit_interval(d, interval_method = "conformal")
  old <- res$fit; old$interval_method <- NULL
  expect_identical(predict(old)$conformal_lower, res$prediction$conformal_lower)
  expect_error(fit_interval(d, interval_method = "wrong"), "should be one of")
  draw <- function(...) suppressWarnings(suppressMessages(
    multi_impute(d$df, d$tree, m = 2L, draws_method = "conformal", gnn = FALSE,
                 verbose = FALSE, seed = 3L, ...)))$datasets
  expect_identical(draw(), draw(interval_method = "se"))
})

test_that("printing says which rule made the intervals", {
  d <- make_interval_data()
  expect_output(print(fit_interval(d, interval_method = "se")$prediction),
                "value \\+/- 1.96 SE \\(log scale for logged traits\\): plain, logged")
  expect_output(print(fit_interval(d, interval_method = "conformal")$prediction), "Conformal 95% intervals: yes")
})
