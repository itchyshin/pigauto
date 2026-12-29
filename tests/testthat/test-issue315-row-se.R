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
  # (see test-review12.R for a check of `extra` by itself)
  extra <- .par_row_var(lat$fit, X, sp, rows$W, rows$df, 1:2)[cbind(cell[, 1], k)[hid, ]]
  q <- !is.na(X[cbind(cell[hid, 1], 3 - k[hid])])
  W <- rows$W
  own <- ifelse(q, diag(W)[k[hid]] - W[1, 2]^2 / diag(W)[3 - k[hid]], diag(W)[k[hid]])
  df <- ifelse(q, min(rows$df[1, 2], r[[1]]$df, r[[2]]$df), c(r[[1]]$df, r[[2]]$df)[k[hid]])
  more <- own * (df * (df - 1) / ((df - q - 1) * (df - q - 2)) - 1)
  expect_equal(unname(lat$row_se_model[hid]^2), unname(var_full + extra + more), tolerance = 1e-4)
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
  withr::local_options(pigauto.row_model = "means")   # (the model for species means, still the way out)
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
  withr::local_options(pigauto.mar_shift = FALSE)
  old <- suppressMessages(suppressWarnings(impute(g$d[1:3], g$tree, species_col = "species",
    log_transform = FALSE, seed = 1L, verbose = FALSE, interval_method = "se")))
  expect_true(all(is.na(old$prediction$se)))
  expect_match(old$prediction$se_note, "trait_model = \"joint\"", fixed = TRUE)
  expect_false("se" %in% old$prediction$interval_method)
})

test_that("the covariance within rows is the restricted maximum likelihood one", {
  set.seed(7); n <- 25L; K <- 3L
  W0 <- matrix(c(1, 0.8, 0.5, 0.8, 1, 0.6, 0.5, 0.6, 1), K)
  sp <- rep(seq_len(n), sample(2:5, n, replace = TRUE)); N <- length(sp)
  V <- matrix(rnorm(n * K), n)[sp, ] + matrix(rnorm(N * K), N) %*% chol(W0)
  V[sample(length(V), 40)] <- NA
  seen <- !is.na(V); Z <- V; Z[!seen] <- 0; storage.mode(seen) <- "integer"
  est <- within_rows_cpp(Z, seen, sp - 1L, n, diag(K), 0, 2000L, 1e-9)
  expect_true(est$converged)
  # -2 log restricted likelihood of all measured cells, with a free mean per
  # species and trait, from its definition
  cell <- which(!is.na(V), arr.ind = TRUE); y <- V[cell]
  D <- model.matrix(~ 0 + factor(paste(sp[cell[, 1]], cell[, 2])))
  same <- outer(cell[, 1], cell[, 1], "==")
  dev <- function(W) {
    S <- W[cell[, 2], cell[, 2]] * same; Si <- solve(S); G <- t(D) %*% Si %*% D
    r <- y - D %*% solve(G, t(D) %*% Si %*% y)
    drop(determinant(S)$modulus + determinant(G)$modulus + t(r) %*% Si %*% r)
  }
  # flat at the estimate: every direction, forward and back
  at <- which(upper.tri(diag(K), diag = TRUE), arr.ind = TRUE); h <- 1e-4
  slope <- apply(at, 1, function(k) {
    E <- matrix(0, K, K); E[k[1], k[2]] <- E[k[2], k[1]] <- h
    (dev(est$W + E) - dev(est$W - E)) / (2 * h)
  })
  expect_lt(max(abs(slope)), 1e-3)
})

test_that("SEs of rows hold when correlations taken pair by pair do not go together", {
  skip_on_covr()   # (minutes with the unoptimised code of a coverage run; the package checks run it)
  skip_on_cran()
  # head, trunk and tail add up to the total length, and gaps are scattered
  hit <- vapply(1:6, function(seed) {
    set.seed(4100 + seed); n <- 60L
    tree <- ape::rcoal(n); sp <- rep(seq_len(n), sample(1:8, n, replace = TRUE)); N <- length(sp)
    part <- exp(sweep(0.25 * matrix(rnorm(n * 3), n)[sp, ] + 0.08 * matrix(rnorm(N * 3), N), 2,
                      log(c(20, 60, 50)), "+"))
    y <- log(cbind(part, rowSums(part)))
    d <- data.frame(species = tree$tip.label[sp], y); names(d)[-1] <- c("head", "trunk", "tail", "total")
    gap <- matrix(runif(N * 4) < 0.2, N); d[-1][gap] <- NA
    r <- row_se_fill(list(d = d, tree = tree), missing_frac = 0)
    se <- r$prediction$se; se[r$data$input_row_order, ] <- se
    mean((abs(as.matrix(r$completed[-1]) - y) < 1.96 * as.matrix(se))[gap], na.rm = TRUE)
  }, 0)
  expect_gt(min(hit), 0.88)
  expect_gt(mean(hit), 0.92)
})

test_that("the note says why a trait constant within species has no SE", {
  withr::local_options(pigauto.row_model = "means")   # (the model for species means, still the way out)
  skip_on_cran()
  g <- row_se_data()
  g$d$size <- rnorm(40)[match(g$d$species, g$tree$tip.label)]; g$d$size[c(2, 9)] <- NA
  p <- row_se_fill(g)$prediction
  expect_true(all(is.na(p$se[, "size"]))); expect_true(all(is.finite(p$se[, "x"])))
  expect_match(p$se_note, "same in all rows of a species", fixed = TRUE)
})
