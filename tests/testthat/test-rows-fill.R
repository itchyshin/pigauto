# With several rows per species, impute() fills a gap with the mean over the draws of the
# covariances, as multi_impute() does, not with the prediction at the best fit.

# y1 and y2 differ among the rows of a species, `mass` has one value per species; `lam`: the share
# of the species variance that follows the tree. 1 in 5 species has no `mass`.
mass_table <- function(seed, S = 30L, per = 4L, lam = 0.9) {
  set.seed(seed)
  tree <- ape::rcoal(S); L <- t(chol(stats::cov2cor(ape::vcv(tree)) + diag(1e-10, S)))
  sp <- rep(tree$tip.label, each = per); i <- rep(seq_len(S), each = per); n <- length(sp)
  R <- chol(matrix(c(1, 0.6, 0.6, 0.6, 1, 0.6, 0.6, 0.6, 1), 3))
  A <- sqrt(lam) * (L %*% matrix(stats::rnorm(3 * S), S)) %*% R + sqrt(1 - lam) * matrix(stats::rnorm(3 * S), S) %*% R
  e <- matrix(stats::rnorm(2 * n), n) %*% chol(matrix(c(1, 0.5, 0.5, 1), 2)) * 0.6
  d <- data.frame(species = sp, y1 = 10 + A[i, 1] + e[, 1], y2 = 5 + A[i, 2] + e[, 2], mass = 3 + A[i, 3])
  none <- sample(tree$tip.label, round(S / 5)); d$mass[sp %in% none] <- NA
  d$mass[!sp %in% none & stats::runif(n) < 0.2] <- NA
  d$y1[stats::runif(n) < 0.2] <- NA; d$y2[stats::runif(n) < 0.2] <- NA
  d$y1[sp %in% sample(setdiff(tree$tip.label, none), round(S / 8))] <- NA
  list(d = `rownames<-`(d[sample(n), ], NULL), tree = tree, none = none)
}
mass_fill <- function(x, ...) {
  suppressWarnings(suppressMessages(impute(x$d, x$tree, species_col = "species", log_transform = FALSE, verbose = FALSE, ...)))$completed
}
# the model impute() fits to such a table
mass_model <- function(x) {
  data <- preprocess_traits(x$d, x$tree, species_col = "species", log_transform = FALSE)
  data$row_spec <- list(); seen <- data$X_scaled; fx <- .rt_fixed(seen, data)
  data$X_scaled <- fx$X; data$row_fixed <- fx$k
  d <- .rt_data(data, x$tree)
  list(data = data, seen = seen, fx = fx, d = d, f = .rm_fit(d))
}
# conditional means of every cell from the joint normal at fixed covariances, the effects with
# their prior (flat for the intercepts): dense matrices, none of the code of the package
dense_mean <- function(d, m, C) {
  K <- d$K; p <- ncol(d$X); sp <- d$sp; i <- seq_len(K)
  V <- kronecker(m$SP[i, i], C[sp, sp]) + kronecker(m$SS[i, i], outer(sp, sp, `==`) * 1) + kronecker(m$W, diag(nrow(d$Y)))
  X <- kronecker(diag(K), d$X); y <- as.vector(d$Y); o <- which(!is.na(y)); Vi <- solve(V[o, o]); Xo <- X[o, , drop = FALSE]
  b <- solve(t(Xo) %*% Vi %*% Xo + diag(rep(d$prior, K), K * p), t(Xo) %*% Vi %*% y[o])
  matrix(X %*% b + V[, o] %*% (Vi %*% (y[o] - Xo %*% b)), nrow(d$Y))
}
# (in standard units, as the model holds them, on the columns and rows of the table given by the user)
in_table <- function(M, s, x) {
  ir <- s$data$input_row_order; M <- s$fx$spread(M)
  out <- vapply(seq_along(s$data$trait_map), function(k) M[, k] * s$data$trait_map[[k]]$sd + s$data$trait_map[[k]]$mean, numeric(nrow(M)))
  `colnames<-`(out[order(ir), ], c("y1", "y2", "mass"))
}

test_that("the fill of repeated rows is the mean over the covariance draws of the exact conditional mean", {
  skip_on_cran()
  x <- mass_table(48L); s <- mass_model(x); d <- s$d
  C <- ape::vcv(ape::keep.tip(x$tree, s$data$species_names)); C <- C / max(diag(C))
  ch <- .rt_chains(s$data, d, s$f); expect_true(ch$ok)
  P <- .rm_pick(ch, .rt_n_draws(d, ch))
  M <- Reduce(`+`, lapply(seq_len(nrow(P)), function(i) dense_mean(d, s$f$pr$mats(P[i, ]), C))) / nrow(P)
  want <- in_table(M, s, x); got <- mass_fill(x)
  for (k in c("y1", "y2")) { gap <- is.na(x$d[[k]]); expect_equal(got[[k]][gap], want[gap, k], tolerance = 1e-6) }
  gap <- x$d$species %in% x$none
  expect_equal(got$mass[gap], want[gap, "mass"], tolerance = 1e-6)
  # (a gap in a species with a measured value gets that value)
  known <- !is.na(x$d$mass); part <- is.na(x$d$mass) & !gap
  expect_equal(got$mass[part], x$d$mass[known][match(x$d$species[part], x$d$species[known])])
})

test_that("impute() and multi_impute() agree where one value per species is poorly known", {
  skip_on_cran()
  x <- mass_table(48L); gap <- x$d$species %in% x$none
  mi <- suppressWarnings(suppressMessages(multi_impute(x$d, x$tree, m = 400, species_col = "species", log_transform = FALSE,
                                                       seed = 1, verbose = FALSE)))
  M <- vapply(mi$datasets, `[[`, numeric(nrow(x$d)), "mass")[gap, ]
  # (with the prediction at the best fit the median was 0.35)
  expect_lt(stats::median(abs(mass_fill(x)$mass[gap] - rowMeans(M)) / apply(M, 1L, stats::sd)), 0.15)
})

test_that("the fill of repeated rows is the same for any number of threads", {
  skip_on_cran()
  x <- mass_table(3L)
  expect_identical(mass_fill(x, seed = 2, threads = 1), mass_fill(x, seed = 2, threads = 2))
})

test_that("draws that did not settle leave the fill at the best fit", {
  skip_on_cran()
  x <- mass_table(48L); s <- mass_model(x); d <- s$d
  want <- in_table(.rm_predict(d, s$f)$mu, s, x)
  sampler <- .rt_sampler()
  testthat::local_mocked_bindings(.rt_sampler = function() function(...) { ch <- sampler(...); ch$ok <- FALSE; ch })
  got <- mass_fill(x)
  gap <- is.na(x$d$y1); expect_equal(got$y1[gap], want[gap, "y1"], tolerance = 1e-8)
  gap <- x$d$species %in% x$none; expect_equal(got$mass[gap], want[gap, "mass"], tolerance = 1e-8)
})
