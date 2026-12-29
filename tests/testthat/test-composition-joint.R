# Compositions in the joint model for all traits (R/composition.R).

# A composition of K parts that follows the tree and goes with `size`.
cj_data <- function(n = 80L, K = 3L, seed = 1L, rows = 1L, holes = 0.25) {
  set.seed(seed)
  tree <- ape::rcoal(n)
  L <- t(chol(0.8 * stats::cov2cor(ape::vcv(tree)) + 0.2 * diag(n)))
  draw <- function() drop(L %*% stats::rnorm(n))
  lat <- cbind(draw(), vapply(seq_len(K - 1L), function(j) draw(), numeric(n)))
  lat[, -1L] <- lat[, -1L] + 0.8 * lat[, 1L]
  sp <- rep(seq_len(n), each = rows)
  clr <- cbind(lat[, -1L, drop = FALSE], 0)[sp, , drop = FALSE] * 0.6 +
    matrix(stats::rnorm(n * rows * K, 0, 0.2), n * rows)
  share <- exp(clr) / rowSums(exp(clr))
  df <- data.frame(size = lat[sp, 1L] + stats::rnorm(n * rows, 0, 0.3))
  parts <- paste0("p", seq_len(K))
  df[parts] <- as.data.frame(share)
  truth <- df
  df[sample(nrow(df), round(holes * nrow(df))), parts] <- NA
  df$size[sample(nrow(df), round(0.1 * nrow(df)))] <- NA
  if (rows == 1L) rownames(df) <- rownames(truth) <- tree$tip.label
  else { df <- data.frame(species = tree$tip.label[sp], df) }
  list(tree = tree, df = df, truth = truth, parts = parts)
}

cj_impute <- function(x, groups = list(diet = x$parts), ...) {
  suppressMessages(impute(x$df, x$tree, multi_proportion_groups = groups, seed = 1,
                          verbose = FALSE, ...))
}
cj_aitchison <- function(x, fit) {
  gone <- is.na(x$df$p1)
  clr <- function(m) { l <- log(pmax(as.matrix(m), 1e-6)); l - rowMeans(l) }
  mean(sqrt(rowSums((clr(fit$completed[gone, x$parts]) - clr(x$truth[gone, x$parts]))^2)))
}

test_that("the columns of a composition give the data back", {
  x <- cj_data(K = 4L)
  d <- preprocess_traits(x$df, x$tree, multi_proportion_groups = list(diet = x$parts))
  cm <- pigauto:::.composition_in(d)
  expect_identical(ncol(cm$data$X_scaled), ncol(d$X_scaled) - 1L)
  back <- pigauto:::.composition_back(cm$data$X_scaled, cm)
  expect_equal(unname(back), unname(d$X_scaled[, colnames(back)]), tolerance = 1e-10)
})

test_that("impute() fills a composition from the joint model and uses the other traits", {
  x <- cj_data()
  fit <- cj_impute(x)
  b <- fit$fit$baseline_full
  expect_identical(unname(b$path), c("two_part", "two_part"))
  expect_length(b$joint_latent$traits_not_in_model, 0L)
  expect_equal(unname(rowSums(fit$completed[x$parts])), rep(1, nrow(x$df)), tolerance = 1e-8)
  lc <- fit$data$trait_map[[which(vapply(fit$data$trait_map, `[[`, "", "name") == "diet")]]$latent_cols
  expect_true(all(is.finite(b$se[, lc])) && all(b$lambda_per_trait[lc] >= 0 & b$lambda_per_trait[lc] <= 1))
  gone <- rownames(x$df)[is.na(x$df$p1)]
  expect_true(all(b$se[gone, lc] > 0))
  # one part at a time, without the other traits, was the older route
  older <- cj_impute(x, trait_model = "older")
  expect_identical(older$fit$baseline_full$path[["diet"]], "multi_proportion_bm")
  expect_lt(cj_aitchison(x, fit), cj_aitchison(x, older))
})

test_that("the order of the parts changes neither the fills nor their SEs", {
  x <- cj_data(K = 4L)
  a <- cj_impute(x)
  turned <- cj_impute(x, groups = list(diet = x$parts[c(3, 1, 4, 2)]))
  expect_equal(turned$completed[x$parts], a$completed[x$parts], tolerance = 1e-6)
  se <- function(f) {
    tm <- Filter(function(t) t$name == "diet", f$data$trait_map)[[1L]]
    out <- f$fit$baseline_full$se[, tm$latent_cols, drop = FALSE]
    colnames(out) <- tm$input_cols
    out[, x$parts]
  }
  expect_equal(se(turned), se(a), tolerance = 1e-6)
})

test_that("a partly measured row keeps its measured parts", {
  x <- cj_data()
  x$df[1L, ] <- x$truth[1L, ]; x$df$p3[1L] <- NA
  x$df$p1[2L] <- x$truth$p1[2L]; x$df$p2[2L] <- x$df$p3[2L] <- NA
  fit <- cj_impute(x)
  expect_identical(fit$completed$p1[1:2], x$truth$p1[1:2])
  expect_equal(unname(rowSums(fit$completed[1:2, x$parts])), c(1, 1), tolerance = 1e-8)
})

test_that("multi_impute() draws compositions with one row per species", {
  x <- cj_data()
  mi <- suppressMessages(multi_impute(x$df, x$tree, m = 20L, seed = 1, verbose = FALSE,
                                      multi_proportion_groups = list(diet = x$parts)))
  expect_identical(mi$draws_method, "joint")
  for (d in mi$datasets[1:3]) expect_equal(unname(rowSums(d[x$parts])), rep(1, nrow(x$df)), tolerance = 1e-8)
  expect_equal(unname(rowSums(mi$pooled_point[x$parts])), rep(1, nrow(x$df)), tolerance = 1e-8)
  gone <- which(is.na(x$df$p1))
  expect_true(all(mi$se[gone, "p1"] > 0))
  ci <- mi$posterior$cell_interval
  one <- ci[ci$trait == "p2", ]
  expect_identical(sort(one$row), gone)
  expect_true(all(one$lower > 0 & one$upper < 1 & one$lower < one$upper))
  expect_true(all(x$parts %in% names(mi$posterior$params$lambda)))
  pooled <- pool_mi(suppressWarnings(with_imputations(mi, function(d) stats::lm(size ~ log(p1 / p3), data = d))))
  expect_true(all(is.finite(pooled$estimate)) && all(pooled$std.error > 0))
})

test_that("several rows per species take compositions in both functions", {
  x <- cj_data(n = 60L, rows = 3L)
  fit <- cj_impute(x, species_col = "species")
  expect_identical(unname(fit$fit$baseline_full$path), c("two_part", "two_part"))
  expect_equal(unname(rowSums(fit$completed[x$parts])), rep(1, nrow(x$df)), tolerance = 1e-8)
  lc <- Filter(function(t) t$name == "diet", fit$data$trait_map)[[1L]]$latent_cols
  expect_true(all(fit$fit$baseline_full$row_se[, lc] >= 0, na.rm = TRUE))
  expect_true(any(is.finite(fit$fit$baseline_full$row_se[, lc])))
  expect_match(fit$prediction$se_note, "No SE for diet: the parts of a composition")
  mi <- suppressMessages(multi_impute(x$df, x$tree, m = 5L, seed = 1, verbose = FALSE, species_col = "species",
                                      multi_proportion_groups = list(diet = x$parts)))
  for (d in mi$datasets) expect_equal(unname(rowSums(d[x$parts])), rep(1, nrow(x$df)), tolerance = 1e-8)
  expect_identical(mi$datasets[[1]]$size[!is.na(x$df$size)], x$df$size[!is.na(x$df$size)])
  expect_error(multi_impute(x$df, x$tree, m = 2L, species_col = "species", row_group = "species",
                            multi_proportion_groups = list(diet = x$parts)), "species")
})

test_that("a composition with too few complete rows keeps the older route", {
  x <- cj_data(n = 30L)
  x$df[-(1:2), x$parts] <- NA
  d <- preprocess_traits(x$df, x$tree, multi_proportion_groups = list(diet = x$parts))
  expect_null(pigauto:::.composition_in(d))
  expect_error(suppressMessages(multi_impute(x$df, x$tree, m = 2L, verbose = FALSE,
                                             multi_proportion_groups = list(diet = x$parts))), "diet")
})
