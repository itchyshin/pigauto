# The compiled pass against brute force: likelihood, effects, scores, fills.
rm_example <- function(K, slopes, groups, seed, S = 14L) {
  set.seed(seed)
  tree <- ape::rtree(S)                                   # tips of different depth
  sp <- sample(c(1L, 2L, rep(3:(S - 1L), sample(1:5, S - 3L, TRUE))))   # last species without rows
  n <- length(sp); z <- stats::rnorm(n)
  Y <- matrix(stats::rnorm(n * K), n); Y[sample(length(Y), round(length(Y) / 5))] <- NA
  X <- cbind(1, z, stats::rnorm(S)[sp])
  grp <- if (groups) c(sample(4L, n - 1L, TRUE), 5L)
  d <- .rm_data(Y, X, sp, tree, if (slopes) z, grp)
  pr <- .rm_par(d); th <- pr$start + stats::rnorm(length(pr$start), 0, 0.3)
  list(d = d, pr = pr, th = th, tree = tree)
}
rm_dense <- function(d, m, tree) {
  K <- d$K; S <- d$S; D <- nrow(m$SP); p <- ncol(d$X); n <- nrow(d$Y); R <- stats::cov2cor(ape::vcv(tree))
  r <- rep(seq_len(n), K); k <- rep(seq_len(K), each = n)
  Z <- matrix(0, n * K, D * S); Z[cbind(seq_along(r), (k - 1) * S + d$sp[r])] <- 1
  if (d$slopes) Z[cbind(seq_along(r), (K + k - 1) * S + d$sp[r])] <- d$z[r]
  X <- matrix(0, n * K, K * p); for (i in seq_along(r)) X[i, (k[i] - 1) * p + seq_len(p)] <- d$X[r[i], ]
  V <- Z %*% (m$SP %x% R + m$SS %x% diag(S)) %*% t(Z) + m$W[k, k] * outer(r, r, "==")
  if (d$G) V <- V + m$SG[k, k] * outer(d$grp[r], d$grp[r], "==")
  Pr <- diag(rep(d$prior, K)); o <- which(!is.na(d$Y)); y <- d$Y[o]; Vi <- solve(V[o, o]); Xo <- X[o, ]
  A <- t(Xo) %*% Vi %*% Xo + Pr; b <- drop(solve(A, t(Xo) %*% Vi %*% y)); e <- y - Xo %*% b
  ll <- -0.5 * (determinant(V[o, o])$modulus + determinant(A)$modulus + sum(y * (Vi %*% e)))
  # every cell from the measured cells of all other columns of its row and all other rows
  mu <- va <- numeric(n * K)
  for (i in seq_along(mu)) if (is.na(d$Y[i])) {
    w <- V[i, o] %*% Vi; g <- X[i, ] - drop(w %*% Xo)
    mu[i] <- sum(X[i, ] * b) + w %*% e; va[i] <- V[i, i] - w %*% V[o, i] + g %*% solve(A, g)
  }
  list(ll = as.numeric(ll), b = b, mu = mu, va = va)
}
cases <- expand.grid(K = 1:3, slopes = c(FALSE, TRUE), groups = c(FALSE, TRUE))

test_that("the pass over the tree equals brute force", {
  for (i in seq_len(nrow(cases))) {
    x <- rm_example(cases$K[i], cases$slopes[i], cases$groups[i], i); m <- x$pr$mats(x$th)
    f <- c(list(mats = m), .rm_pass(x$d, m, 1L)); a <- rm_dense(x$d, m, x$tree); gap <- is.na(x$d$Y)
    expect_equal(f$ll, a$ll, tolerance = 1e-8)
    expect_equal(.rm_pass(x$d, m, 0L)$ll, f$ll, tolerance = 1e-12)
    expect_equal(f$b[seq_along(a$b)], a$b, tolerance = 1e-8)
    q <- .rm_predict(x$d, f)
    expect_equal(q$mu[gap], a$mu[gap], tolerance = 1e-8)
    expect_equal(q$var[gap], a$va[gap], tolerance = 1e-8)
  }
})

test_that("the scores are the derivatives of the likelihood, also at zero variances", {
  for (i in seq_len(nrow(cases))) for (zero in c(FALSE, TRUE)) {
    x <- rm_example(cases$K[i], cases$slopes[i], cases$groups[i], 20 + i); th <- x$th
    if (zero) th[1L] <- 0
    g <- .rm_score(x$d, x$pr, th)$g
    num <- vapply(seq_along(th), function(j) { h <- replace(numeric(length(th)), j, 1e-5)
      (.rm_pass(x$d, x$pr$mats(th + h))$ll - .rm_pass(x$d, x$pr$mats(th - h))$ll) / 2e-5 }, 0)
    expect_equal(g, num, tolerance = 1e-5)
  }
})

test_that("draws of the gaps have the mean and variance of the model", {
  x <- rm_example(2L, TRUE, TRUE, 77); m <- x$pr$mats(x$th); gap <- is.na(x$d$Y)
  a <- rm_dense(x$d, m, x$tree); set.seed(1)
  s <- replicate(4000, .rm_complete(x$d, x$th, x$pr)[gap])
  expect_lt(max(abs(rowMeans(s) - a$mu[gap]) / sqrt(a$va[gap] / 4000)), 4.5)
  expect_lt(max(abs(apply(s, 1L, stats::var) / a$va[gap] - 1)), 0.12)
})

test_that("a trait with one value per species says nothing about a single row", {
  set.seed(3); tree <- ape::rtree(30); sp <- rep(1:30, each = 3); u <- stats::rnorm(30)
  Y <- cbind(u[sp] + stats::rnorm(90), u[sp] + stats::rnorm(30)[sp]); Y[duplicated(sp), 2L] <- NA; Y[1:3, 1L] <- NA
  d <- .rm_data(Y, matrix(1, 90L, 1L), sp, tree); d$flat <- 2L; f <- .rm_fit(d); W <- f$mats$W
  expect_equal(W[1L, 2L], 0); expect_equal(W[2L, 2L], (0.01 * d$sdy[2L])^2)
  expect_equal(diff(range(.rm_predict(d, f)$mu[1:3, 1L])), 0, tolerance = 1e-8)
  # the draws keep to it, in R and in C++ alike
  co <- .rm_coord(d, f$pr); v <- co$start(f$par) + 0.2
  a <- .rm_target(d, f$pr, co)(v); b <- .rm_target_r(d, f$pr, co)(v)
  expect_equal(a$lp, b$lp, tolerance = 1e-8); expect_equal(a$g, b$g, tolerance = 1e-6)
  s <- .rm_draws(d, f); expect_true(s$ok); expect_equal(f$pr$mats(s$par[[1L]][7L, ])$W[1L, 2L], 0)
})

test_that("an extreme covariate in a row without measurements does not shrink its effect", {
  set.seed(4); tree <- ape::rtree(30); sp <- rep(1:30, each = 3); x <- stats::rnorm(90); y <- 2 * x + stats::rnorm(30)[sp] + stats::rnorm(90, 0, 0.3)
  y[1L] <- NA; x[1L] <- 1e4
  f <- .rm_fit(.rm_data(matrix(y), cbind(1, x), sp, tree)); expect_equal(f$b[2L], 2, tolerance = 0.05)
})

test_that("more trait columns than the model takes: the message says the limit and what to do", {
  set.seed(1); tree <- ape::rcoal(20L); sp <- rep(1:20, each = 3L); z <- stats::rnorm(60L)
  table_of <- function(K) matrix(stats::rnorm(60L * K), 60L)
  expect_error(.rm_data(table_of(25L), matrix(1, 60L, 1L), sp, tree), "at most 24 trait columns, or 12 with `species_slopes`")
  expect_error(.rm_data(table_of(13L), matrix(1, 60L, 1L), sp, tree, z = z), "has 13. Use fewer traits or leave out `species_slopes`")
  expect_no_error(.rm_data(table_of(12L), matrix(1, 60L, 1L), sp, tree, z = z))
  x <- data.frame(species = tree$tip.label[sp], table_of(13L)); x$X1[1L] <- NA
  expect_error(suppressMessages(multi_impute(x, tree, m = 2L, species_col = "species", covariates = data.frame(z = z),
                                             species_slopes = "z", verbose = FALSE)), "leave out `species_slopes`")
})

test_that("an interrupt stops the compiled draws before all of them are done", {
  skip_on_covr()   # (minutes with the unoptimised code of a coverage run; the package checks run it)
  skip_on_cran(); skip_on_os("windows")
  set.seed(2); tree <- ape::rcoal(200L); sp <- rep(1:200, each = 3L)
  Y <- matrix(stats::rnorm(600L * 4L), 600L); Y[sample(length(Y), 400L)] <- NA
  d <- .rm_data(Y, matrix(1, 600L, 1L), sp, tree); pr <- .rm_par(d); co <- .rm_coord(d, pr)
  old <- .thread_state$budget; on.exit(.thread_state$budget <- old)
  for (threads in c(1L, 3L)) {
    .thread_state$budget <- threads; at <- .rm_target(d, pr, co); V <- matrix(0, co$n, 10000L)   # (long enough to time: 1,000 draws take 0.1 s on a fast Mac)
    full <- system.time(attr(at, "slopes")(V))[["elapsed"]]
    system(sprintf("(sleep %.2f; kill -INT %d) &", full / 8, Sys.getpid()))
    began <- Sys.time()
    got <- tryCatch({ attr(at, "slopes")(V); "finished" }, interrupt = function(e) "stopped")
    expect_identical(got, "stopped")
    expect_lt(as.numeric(Sys.time() - began, units = "secs"), full / 2)
  }
})
