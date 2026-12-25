# Issue 315: SEs of single rows from the joint model for all traits (version B).
row_se_data <- function(n = 40L, seed = 315L) {
  withr::with_seed(seed, {
    tree <- ape::rcoal(n)
    sp <- rep(seq_len(n), rep_len(c(1L, 3L, 5L, 2L), n))
    N <- length(sp)
    s <- t(chol(ape::vcv(tree, corr = TRUE))) %*% matrix(stats::rnorm(2 * n), n)
    e <- matrix(stats::rnorm(2 * N), N) %*% chol(matrix(c(1, 0.6, 0.6, 1), 2)) * 0.6
    d <- data.frame(species = tree$tip.label[sp], s[sp, ] + e)
    names(d) <- c("species", "x", "y")
    truth <- d
    d$x[seq(2L, N, 5L)] <- NA; d$y[seq(4L, N, 5L)] <- NA
    d$x[sp %in% 3:6] <- NA
  })
  list(tree = tree, d = d, truth = truth)
}
row_se_fill <- function(g, ...) {
  withr::local_options(pigauto.mar_shift = TRUE, pigauto.joint_model = NULL)
  suppressMessages(suppressWarnings(impute(g$d, g$tree, species_col = "species",
    log_transform = FALSE, seed = 1L, verbose = FALSE, ...)))
}

test_that("the fill and SE of a row are those of the full normal model", {
  skip_on_cran()
  g <- row_se_data()
  pd <- suppressMessages(preprocess_traits(g$d, g$tree, species_col = "species",
                                           log_transform = FALSE))
  lat <- .fit_baseline_latent(pd, g$tree)
  X <- pd$X_scaled; sp <- as.integer(pd$obs_to_species); n <- length(pd$species_names)
  r <- lapply(1:2, function(j) .latent_rows(X[, j], sp, n))
  rows <- .latent_row_messages(X, sp, n, vapply(r, `[[`, 0, "within"))
  # all cells in one vector, trait after trait
  N <- nrow(X); cell <- cbind(row = rep(seq_len(N), 2), trait = rep(1:2, each = N))
  R <- ape::vcv(g$tree, corr = TRUE)[pd$species_names, pd$species_names]
  s <- sp[cell[, 1]]; k <- cell[, 2]
  V <- lat$fit$Sigma_phy[k, k] * R[s, s] + lat$fit$Sigma_res[k, k] * outer(s, s, `==`) +
    rows$W[k, k] * outer(cell[, 1], cell[, 1], `==`)
  D <- cbind(k == 1, k == 2) + 0
  seen <- which(!is.na(X)); hid <- which(is.na(X))
  Vi <- solve(V[seen, seen]); G <- solve(t(D[seen, ]) %*% Vi %*% D[seen, ])
  beta <- G %*% t(D[seen, ]) %*% Vi %*% X[seen]
  B <- V[hid, seen] %*% Vi
  A <- D[hid, ] - B %*% D[seen, ]
  mean_full <- drop(D[hid, ] %*% beta + B %*% (X[seen] - D[seen, ] %*% beta))
  var_full <- diag(V[hid, hid] - B %*% V[seen, hid] + A %*% G %*% t(A))
  expect_equal(unname((lat$mu[sp, ] + lat$row_shift)[hid]), unname(mean_full), tolerance = 1e-5)
  # On top of that: estimated covariances (`extra`) and a spread within species
  # that is itself estimated from few rows (`more`).
  species_var <- lat$fit$species_cov[, c(1, 4)]
  extra <- pmax(lat$fit$var - species_var, 0)[cbind(s, k)[hid, ]]
  q <- !is.na(X[cbind(cell[hid, 1], 3 - k[hid])])
  W <- rows$W
  own <- ifelse(q, diag(W)[k[hid]] - W[1, 2]^2 / diag(W)[3 - k[hid]], diag(W)[k[hid]])
  df <- ifelse(q, min(rows$df[1, 2], r[[1]]$df, r[[2]]$df), c(r[[1]]$df, r[[2]]$df)[k[hid]])
  more <- own * (df * (df - 1) / ((df - q - 1) * (df - q - 2)) - 1)
  expect_equal(unname(lat$row_se[hid]^2), unname(var_full + extra + more), tolerance = 1e-4)
})

test_that("numeric traits have SEs, coverage and SE intervals for single rows", {
  skip_on_cran()
  g <- row_se_data()
  r <- row_se_fill(g, interval_method = "se")
  p <- r$prediction
  expect_null(p$se_note)
  expect_true(all(is.finite(p$se)) && all(p$se > 0))
  expect_true(all(is.finite(r$evaluation$coverage_95)))
  expect_identical(unname(p$interval_method), c("se", "se"))
  expect_equal(p$conformal_upper - p$conformal_lower, 2 * 1.96 * p$se, tolerance = 1e-6,
               ignore_attr = TRUE)
  # a species without any x is less certain than one with rows
  sp <- p$obs_species; none <- sp %in% g$tree$tip.label[3:6]
  expect_gt(min(p$se[none, "x"]), min(p$se[!none, "x"]))
  # the same SEs from several draws, which use them
  many <- predict(r$fit, n_imputations = 3L)
  expect_equal(many$se_latent, p$se_latent, tolerance = 1e-6)
  spread <- many$imputed_datasets[[1L]]$x - p$imputed$x
  expect_equal(stats::sd(spread / p$se[, "x"]), 1, tolerance = 0.3)
})

test_that("draws use the row SE when a trait has no conformal score", {
  skip_on_cran()
  withr::local_options(pigauto.mar_shift = TRUE, pigauto.joint_model = NULL)
  g <- row_se_data()
  mi <- suppressMessages(suppressWarnings(multi_impute(
    g$d, g$tree, species_col = "species", m = 2L, draws_method = "conformal",
    missing_frac = 0, log_transform = FALSE, seed = 1L, verbose = FALSE)))
  hid <- is.na(g$d$x)
  expect_true(all(mi$datasets[[1L]]$x[hid] != mi$datasets[[2L]]$x[hid]))
})

test_that("too few repeated rows, the network and the older model keep NA", {
  skip_on_cran()
  g <- row_se_data()
  few <- g
  twice <- duplicated(g$d$species) & !g$d$species %in% g$tree$tip.label[2:4]
  few$d <- g$d[!twice, ]
  r <- row_se_fill(few)
  expect_true(all(is.na(r$prediction$se)))
  expect_match(r$prediction$se_note, "Observation-level SEs are unavailable")
  # one trait only
  g$d$o <- ordered(cut(g$truth$y, c(-Inf, -0.5, 0.5, Inf), labels = c("a", "b", "c")))
  g$d$o[7] <- NA
  p <- row_se_fill(g)$prediction
  expect_match(p$se_note, "rows (o);", fixed = TRUE)
  expect_true(all(is.na(p$se[, "o"])) && all(is.finite(p$se[, c("x", "y")])))
  # the older model names the way to get them
  withr::local_options(pigauto.mar_shift = NULL)
  old <- suppressMessages(suppressWarnings(impute(g$d[1:3], g$tree, species_col = "species",
    log_transform = FALSE, seed = 1L, verbose = FALSE, interval_method = "se")))
  expect_true(all(is.na(old$prediction$se)))
  expect_match(old$prediction$se_note, "pigauto.mar_shift = TRUE", fixed = TRUE)
  expect_false("se" %in% old$prediction$interval_method)
})
