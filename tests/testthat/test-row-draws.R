# Draws of the model for rows guided by the REML fit (R/row_draws.R)

rd_case <- function(K = 2L, slopes = FALSE, single = FALSE, G = 0L) {
  set.seed(5); S <- 25L; tree <- ape::rphylo(S, 1, 0); sp <- if (single) seq_len(S) else rep(seq_len(S), each = 4L); n <- length(sp)
  z <- stats::rnorm(n); Y <- matrix(stats::rnorm(S * K), S)[sp, , drop = FALSE] + matrix(stats::rnorm(n * K), n) + 0.3 * z
  Y[sample(length(Y), n %/% 5L)] <- NA
  d <- .rm_data(Y, cbind(1, z), sp, tree, if (slopes) z, if (G) rep_len(seq_len(G), n))
  d$single <- single; d$thin <- rep(FALSE, K); d$slope_col <- 2L; d
}

test_that("the coordinates carry the prior of the chains, and the score is exact", {
  for (a in list(list(), list(K = 1L, slopes = TRUE), list(single = TRUE), list(G = 5L))) {
    d <- do.call(rd_case, a); pr <- .rm_par(d); co <- .rm_coord(d, pr); at <- .rm_target(d, pr, co)
    set.seed(2); v <- stats::rnorm(co$n, 0, 0.6)
    num <- vapply(seq_along(v), function(j) { e <- replace(0 * v, j, 1e-5); (at(v + e)$lp - at(v - e)$lp) / 2e-5 }, 0)
    expect_equal(at(v)$g, num, tolerance = 1e-5)
    expect_equal(at(v, FALSE)$lp, at(v)$lp)
    w <- v; k <- c(co$share, which(!pr$is_sd)); w[k] <- pmin(pmax(v[k], -1.5), 1.5)
    expect_equal(co$start(co$th(v)), w, tolerance = 1e-8)
    # half-normal SDs: mean square 1 in units of the prior; tree and non-tree SD of an effect uncorrelated
    X <- t(apply(matrix(stats::rnorm(4000L * co$n), 4000L), 1L, co$th))
    s <- sweep(X[, pr$is_sd], 2L, 2.5 * pr$scale[pr$is_sd], "/")
    expect_equal(colMeans(s^2), rep(1, ncol(s)), tolerance = 0.12)
    expect_lt(max(abs(stats::cor(s)[upper.tri(diag(ncol(s)))])), 0.07)
  }
})

test_that("points with next to no residual variance are left out, not trusted", {
  # at such points the likelihood once came out as +5e11 in place of -79
  d <- rd_case(single = TRUE); pr <- .rm_par(d); co <- .rm_coord(d, pr); at <- .rm_target(d, pr, co)
  v <- numeric(co$n); expect_true(is.finite(at(v)$lp))
  for (s in 3:8) expect_lt(at(replace(v, co$share[2L], s))$lp, at(v)$lp + 50)
  expect_identical(at(replace(v, co$share[2L], 6))$lp, -Inf)
})

test_that("weighted draws, fitted draws and guided chains give the posterior of the Markov chains", {
  skip_on_cran()
  d <- rd_case(); f <- .rm_fit(d)
  look <- function(ch) {
    P <- do.call(rbind, ch$par); P <- P[round(seq(1, nrow(P), length.out = 600L)), ]
    q <- apply(P, 1L, function(th) { m <- f$pr$mats(th); c(log(diag(m$SP + m$SS)), log(diag(m$W)), stats::cov2cor(m$W)[1L, 2L]) })
    cbind(rowMeans(q), apply(q, 1L, stats::sd))
  }
  set.seed(1); a <- .rm_chains(d, f, need = 600L); b <- .rm_draws(d, f, need = 600L); g <- .rm_draws(d, f, need = 600L, few = 0L)
  testthat::local_mocked_bindings(.fit_sampler = function(...) stop("no"))
  h <- .rm_draws(d, f, need = 600L, few = 0L)
  expect_identical(c(b$way, g$way, h$way), c("weighted", "fitted", "guided")); expect_true(a$ok && b$ok && g$ok && h$ok)
  for (x in list(b, g, h)) {
    expect_lt(max(abs(look(x)[, 1L] - look(a)[, 1L]) / look(a)[, 2L]), 0.25)
    expect_equal(look(x)[, 2L], look(a)[, 2L], tolerance = 0.15)
    expect_equal(colMeans(x$slope), colMeans(a$slope), tolerance = 0.1)
  }
})

test_that("multi_impute() fills repeated rows from these draws, counts and proportions too", {
  skip_on_cran()
  set.seed(3); S <- 30L; tree <- ape::rphylo(S, 1, 0); sp <- rep(tree$tip.label, each = 3L); u <- stats::rnorm(S)[rep(seq_len(S), each = 3L)]
  x <- data.frame(species = sp, size = u + stats::rnorm(90L), eggs = stats::rpois(90L, exp(1 + 0.4 * u)), share = stats::plogis(u + stats::rnorm(90L)))
  x$size[1:10] <- NA; x$eggs[8:20] <- NA; x$share[30:40] <- NA
  mi <- suppressMessages(multi_impute(x, tree, m = 5L, species_col = "species", trait_types = c(share = "proportion"), seed = 1L, verbose = FALSE))
  expect_true(mi$posterior$sampling$ok); expect_true(mi$posterior$sampling$way %in% c("weighted", "fitted"))
  for (t in mi$datasets) {
    expect_false(anyNA(t)); expect_true(all(t$eggs >= 0 & t$eggs == round(t$eggs))); expect_true(all(t$share > 0 & t$share < 1))
    expect_identical(t$size[11:90], x$size[11:90])
  }
})

test_that("the fitted normal distribution finds a normal target exactly, and says when it did not settle", {
  A <- crossprod(matrix(c(2, 1, 0, 0, 1, 1, 1, 0, 3), 3)) + diag(3); m <- c(1, -2, 0.5)
  at <- function(v, score = TRUE) { g <- -drop(A %*% (v - m)); list(lp = sum(g * (v - m)) / 2, g = g) }
  set.seed(1); s <- .fit_sampler(at, numeric(3))
  expect_true(s$ok); expect_equal(s$m, m, tolerance = 1e-4); expect_equal(tcrossprod(s$C), solve(A), tolerance = 1e-3)
  x <- s$draw(20000L); expect_equal(colMeans(x), m, tolerance = 0.03); expect_equal(stats::cov(x), solve(A), tolerance = 0.05)
  # a skewed target: the log of a gamma variable, whose highest point is not its mean
  skew <- function(v, score = TRUE) list(lp = 3 * v - exp(v), g = 3 - exp(v))
  s <- .fit_sampler(skew, 0); expect_true(s$ok); expect_equal(s$m, digamma(3), tolerance = 0.1)
  # nothing to stand on: no draws at all, or not ok
  s <- .fit_sampler(function(v, score = TRUE) if (abs(v) > 0.01) list(lp = -Inf, g = 0) else list(lp = 0, g = 0), 0)
  expect_false(isTRUE(s$ok))
})

test_that("an error in the exact steps leads on to the guided chains", {
  skip_on_cran()
  d <- rd_case(); f <- .rm_fit(d)
  testthat::local_mocked_bindings(.fit_sampler = function(...) list(ok = TRUE, exact = function(n) stop("no"), moved = function() 1))
  set.seed(1); expect_identical(.rm_draws(d, f, few = 0L)$way, "guided")
})
