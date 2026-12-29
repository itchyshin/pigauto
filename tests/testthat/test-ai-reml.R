# Average information of the model for rows (row_info_cpp(), row_curve_cpp()), and the compiled exact steps

ai_case <- function(n, K, slopes = FALSE, single = FALSE, covariates = 1L, seed = 1L) {
  set.seed(seed); tree <- ape::rtree(n); sp <- rep(seq_len(n), each = if (single) 1L else 3L); N <- length(sp)
  z <- if (slopes) stats::rnorm(N)
  Y <- matrix(stats::rnorm(N * K), N) + matrix(stats::rnorm(n * K), n)[sp, , drop = FALSE]; Y[matrix(stats::runif(N * K) < 0.25, N)] <- NA
  d <- .rm_data(Y, cbind(1, matrix(stats::rnorm(N * covariates), N)), sp, tree, z = z); d$single <- single; d$thin <- rep(FALSE, K)
  d$tree <- tree; d
}
lower <- function(M) M[lower.tri(M, TRUE)]

test_that("average information equals that of dense matrices, and the curvature that of finite differences", {
  for (a in list(list(12L, 2L), list(12L, 2L, slopes = TRUE), list(20L, 3L, single = TRUE), list(10L, 1L, covariates = 3L))) {
    d <- do.call(ai_case, a); pr <- .rm_par(d); plan <- .rm_plan(d); dims <- as.integer(pr$dims); K <- d$K; D <- pr$dims[[1L]]; n <- d$S; N <- nrow(d$Y)
    th <- pr$start * stats::runif(length(pr$start), 0.8, 1.3) + ifelse(pr$is_sd, 0, stats::rnorm(length(pr$start), 0, 0.3))
    r <- row_info_cpp(plan, th, dims, TRUE); m <- pr$mats(th); A <- stats::cov2cor(ape::vcv(d$tree))
    y <- as.vector(t(d$Y)); o <- which(!is.na(y)); y <- y[o]
    Z <- do.call(rbind, lapply(seq_len(N), function(i) {
      B <- matrix(0, K, D * n); at <- (d$sp[i] - 1L) * D + seq_len(K); B[cbind(seq_len(K), at)] <- 1
      if (d$slopes) B[cbind(seq_len(K), at + K)] <- d$z[i]
      B
    }))[o, ]
    X <- do.call(rbind, lapply(seq_len(N), function(i) kronecker(diag(K), d$X[i, , drop = FALSE])))[o, , drop = FALSE]
    V <- Z %*% (kronecker(A, m$SP) + kronecker(diag(n), m$SS)) %*% t(Z) + kronecker(diag(N), m$W)[o, o]
    Vi <- solve(V); P <- Vi - Vi %*% X %*% solve(t(X) %*% Vi %*% X + diag(rep(d$prior, K), ncol(X)), t(X) %*% Vi)
    entry <- function(k) unlist(lapply(seq_len(k), function(l) lapply(l:k, function(q) { E <- matrix(0, k, k); E[q, l] <- E[l, q] <- 1; E })), FALSE)
    dV <- c(lapply(entry(D), function(E) Z %*% kronecker(A, E) %*% t(Z)), if (!d$single) lapply(entry(D), function(E) Z %*% kronecker(diag(n), E) %*% t(Z)),
            lapply(entry(K), function(E) kronecker(diag(N), E)[o, o]))
    R <- vapply(dV, function(M) drop(M %*% (P %*% y)), numeric(length(y))); AI <- t(R) %*% P %*% R / 2
    expect_equal(r$AI, AI, tolerance = 1e-9, ignore_attr = TRUE)
    # observed information = twice the average minus the expected one
    PV <- lapply(dV, function(M) P %*% M); EI <- outer(seq_along(dV), seq_along(dV), Vectorize(function(i, j) sum(PV[[i]] * t(PV[[j]])) / 2))
    step <- function(f) vapply(seq_along(th), function(j) { e <- 1e-5; (f(replace(th, j, th[j] + e)) - f(replace(th, j, th[j] - e))) / (2 * e) }, f(th))
    J <- step(function(t) { m <- pr$mats(t); c(lower(m$SP), if (!d$single) lower(m$SS), lower(m$W)) })
    H <- -step(function(t) row_theta_cpp(plan, t, dims, TRUE)$g)
    expect_equal(r$H + t(J) %*% (AI - EI) %*% J, H, tolerance = 1e-6, ignore_attr = TRUE)
  }
})

test_that("the curvature in the coordinates of the draws follows from that in the parameters", {
  d <- ai_case(15L, 3L); pr <- .rm_par(d); co <- .rm_coord(d, pr); set.seed(3); v <- stats::rnorm(co$n, 0, 0.5); e <- 1e-5
  r <- row_info_cpp(.rm_plan(d), co$th(v), as.integer(pr$dims))
  J <- vapply(seq_along(v), function(j) co$back(v, replace(0 * v, j, 1)) + v, v)
  R <- vapply(seq_along(v), function(j) (co$back(replace(v, j, v[j] + e), r$g) - co$back(replace(v, j, v[j] - e), r$g)) / (2 * e), v)
  expect_equal(.rm_curve(d, pr, co)(v), J %*% r$H %*% t(J) - (R + t(R)) / 2, tolerance = 1e-7, ignore_attr = TRUE)
  expect_null(.rm_curve(d, pr, co)(replace(v, 1L, 50)))
  d$G <- 3L; expect_null(.rm_curve(d, pr, co))
})

test_that("the search with average information ends at the best fit of a search without", {
  skip_on_cran()
  for (s in 1:4) {
    d <- ai_case(40L, 3L, covariates = 2L, seed = s); a <- .rm_fit(d)
    b <- with_mocked_bindings(.rm_fit(d), row_info_cpp = function(...) list(H = NULL))
    expect_gt(a$ll, b$ll - 1e-3); expect_true(a$converged)
  }
})

test_that("compiled steps equal the steps in R, for any number of threads", {
  d <- ai_case(30L, 2L, covariates = 0L); d$X <- d$X[, 1L, drop = FALSE]; d$prior <- d$prior[1L]
  f <- .rm_fit(d); co <- .rm_coord(d, f$pr); v <- co$start(f$par); curve <- .rm_curve(d, f$pr, co)
  old <- .thread_state$budget; on.exit(.thread_state$budget <- old)
  go <- function(n) {
    .thread_state$budget <- if (n) n else 1L; at <- .rm_target(d, f$pr, co); if (!n) attributes(at) <- NULL
    set.seed(4); .fit_sampler(at, v, curve = curve)$exact(45L)
  }
  one <- go(1L); expect_equal(one, go(0L), tolerance = 1e-7); expect_identical(one, go(3L))
})

test_that("slopes drawn along with the covariances leave the covariances as they were", {
  skip_on_covr()   # (minutes with the unoptimised code of a coverage run; the package checks run it)
  skip_on_cran()
  d <- ai_case(60L, 2L, covariates = 3L); f <- .rm_fit(d); co <- .rm_coord(d, f$pr); at <- .rm_target(d, f$pr, co)
  g <- .fit_sampler(at, co$start(f$par), curve = .rm_curve(d, f$pr, co)); expect_equal(attr(at, "extra"), 6L)
  set.seed(1); a <- g$exact(2000L); environment(attr(at, "walk"))$extra <- 0L; whole <- at; attr(whole, "extra") <- 0L
  set.seed(2); b <- .fit_sampler(whole, co$start(f$par), curve = .rm_curve(d, f$pr, co))$exact(2000L)
  look <- function(X) t(apply(X, 1L, function(v) { m <- f$pr$mats(co$th(v)); c(log(diag(m$SP + m$SS)), diag(m$SP) / diag(m$SP + m$SS), log(diag(m$W)), stats::cov2cor(m$W)[2L]) }))
  a <- look(a); b <- look(b)
  expect_lt(max(abs(colMeans(a) - colMeans(b)) / apply(b, 2L, stats::sd)), 0.15)
  expect_equal(apply(a, 2L, stats::sd), apply(b, 2L, stats::sd), tolerance = 0.1)
})

test_that("draws with a yes/no trait survive when the class step does not settle at the centre", {
  skip_on_cran()
  set.seed(4); tree <- ape::rphylo(60, 1, 0)
  y <- replicate(3, as.numeric(ape::rTraitCont(tree)) + stats::rnorm(60)); y[cbind(sample(60, 30), rep(1:3, 10))] <- NA
  d <- data.frame(y, row.names = tree$tip.label); d$X2 <- factor(ifelse(d$X2 > 0, "b", "a"))
  ns <- asNamespace("pigauto"); old <- get(".fit_sampler", ns); late <- FALSE
  plan <- get(".tree_target_plan", ns)
  testthat::local_mocked_bindings(
    .fit_sampler = function(...) { r <- old(...); late <<- TRUE; r$m <- r$m + 1e-6; r },
    .tree_target_plan = function(...) if (late) { late <<- FALSE; NULL } else plan(...), .package = "pigauto")
  mi <- suppressWarnings(suppressMessages(multi_impute(d, tree, m = 3L, log_transform = FALSE, verbose = FALSE, seed = 1L)))
  expect_length(mi$datasets, 3L)
  expect_false(anyNA(mi$datasets[[1L]]))
})

test_that("few rows for many covariates: the slopes are averaged out, so that the draws move", {
  skip_on_covr()   # (minutes with the unoptimised code of a coverage run; the package checks run it)
  skip_on_cran()
  # A reviewer found draws that stayed where the normal distribution put them (36 rows, 3 traits, 5 covariates).
  set.seed(8); n <- 12L; tree <- ape::rcoal(n); sp <- rep(seq_len(n), each = 3L); N <- length(sp)
  Y <- matrix(stats::rnorm(n * 3), n)[sp, ] + matrix(stats::rnorm(N * 3), N) %*% chol(0.6 * diag(3) + 0.3)
  C <- as.data.frame(matrix(stats::rnorm(N * 7), N)); Y <- Y + 0.3 * C[[1L]]; Y[matrix(stats::runif(N * 3) < 0.25, N)] <- NA
  d <- data.frame(species = tree$tip.label[sp], Y)
  data <- suppressMessages(preprocess_traits(d, tree, species_col = "species", log_transform = FALSE, covariates = C))
  d <- .rt_data(.rt_mark(data, NULL, rows = TRUE), tree)
  f <- .rm_fit(d); co <- .rm_coord(d, f$pr); at <- .rm_target(d, f$pr, co)
  expect_gt(attr(at, "extra"), 0)
  g <- .fit_sampler(at, co$start(f$par), curve = .rm_curve(d, f$pr, co))
  a <- g$exact(400L)
  expect_gt(g$moved(), 0.7)
  expect_identical(environment(g$exact)$extra, 0L)
  # close to many more steps
  b <- g$exact(400L, turns = 20L)
  expect_lt(max(abs(colMeans(a) - colMeans(b)) / apply(b, 2L, stats::sd)), 0.3)
  expect_equal(dim(a), c(400L, length(f$par)))
})

test_that("with many columns the search on the factors ends as high as the one with the curvature", {
  skip_on_cran()
  d <- ai_case(60L, 5L, slopes = TRUE, seed = 2L)
  calls <- 0L; real <- row_info_cpp
  testthat::local_mocked_bindings(row_info_cpp = function(...) { calls <<- calls + 1L; real(...) })
  a <- .rm_fit(d); quick <- calls
  testthat::local_mocked_bindings(.rm_climb = function(...) NULL)
  calls <- 0L; b <- .rm_fit(d)
  expect_gt(a$ll, b$ll - 0.01); expect_true(a$converged)
  expect_lt(quick, calls / 3)
})

test_that("a trait of three classes: the draws take their steps, with a length that fits", {
  skip_on_cran()
  # Steps of the usual length were taken in 1 turn of 7, and nothing said so.
  set.seed(1); n <- 60L; tree <- ape::rphylo(n, 1, 0)
  U <- chol(matrix(0.5, 5, 5) + diag(0.5, 5)); Z <- 0.7 * t(chol(stats::cov2cor(ape::vcv(tree)))) %*% matrix(stats::rnorm(n * 5), n) %*% U + 0.7 * matrix(stats::rnorm(n * 5), n) %*% U
  d <- data.frame(x1 = Z[, 1], x2 = Z[, 2], k = factor(letters[max.col(Z[, 3:5])]), row.names = tree$tip.label)
  for (j in 1:3) d[sample(n, 12L), j] <- NA
  old <- .fit_sampler; g <- NULL
  testthat::local_mocked_bindings(.fit_sampler = function(...) g <<- old(...), .package = "pigauto")
  expect_no_warning(mi <- suppressMessages(multi_impute(d, tree, m = 10L, log_transform = FALSE, verbose = FALSE, seed = 1L)))
  expect_identical(mi$posterior$sampling$way, "fitted")
  expect_gt(g$moved(), 0.35)
})

test_that("a table with few repeats whose best fit has row correlations of 1 is still fitted", {
  # 30 species and 6 repeated rows, 4 traits, 3 covariates: the matrices could not be inverted there, and both functions stopped.
  set.seed(3); n <- 30L; tree <- ape::rcoal(n); sp <- c(seq_len(n), sample(n, 6L)); N <- length(sp)
  Y <- matrix(stats::rnorm(n * 4L), n)[sp, ] + matrix(stats::rnorm(N * 4L), N) %*% chol(0.6 * diag(4L) + 0.4)
  C <- as.data.frame(matrix(stats::rnorm(N * 3L), N)); Y <- Y + 0.3 * C[[1L]]; Y[matrix(stats::runif(N * 4L) < 0.2, N)] <- NA
  d <- data.frame(species = tree$tip.label[sp], Y)
  data <- suppressMessages(preprocess_traits(d, tree, species_col = "species", log_transform = FALSE, covariates = C))
  f <- .rm_fit(.rt_data(.rt_mark(data, NULL, rows = TRUE), tree))
  expect_true(is.finite(f$ll))
  expect_true(all(eigen(f$mats$W, only.values = TRUE)$values > 0))
})

test_that("many covariate columns in a small table give no draws far out of range, and a warning", {
  # A reviewer found draws of 1e7 where the largest value was 8: a factor with 24 levels, 30 species, 60 rows.
  set.seed(2); n <- 30L; tree <- ape::rcoal(n); sp <- rep(seq_len(n), each = 2L); N <- 2L * n
  site <- factor(sample(rep_len(paste0("s", 1:24), N))); eff <- stats::rnorm(24L, 0, 0.7)
  Y <- (t(chol(stats::cov2cor(ape::vcv(tree)))) %*% matrix(stats::rnorm(2L * n), n))[sp, ] + 0.6 * matrix(stats::rnorm(2L * N), N) + eff[site]
  gap <- matrix(stats::runif(2L * N) < 0.25, N); Y[gap] <- NA; colnames(Y) <- c("a", "b")
  d <- data.frame(species = tree$tip.label[sp], Y)
  expect_warning(mi <- suppressMessages(multi_impute(d, tree, m = 50L, species_col = "species", covariates = data.frame(site = site),
                                                     log_transform = FALSE, seed = 1, verbose = FALSE)), "covariate columns")
  expect_warning(suppressMessages(impute(d, tree, species_col = "species", covariates = data.frame(site = site), log_transform = FALSE,
                                         seed = 1, verbose = FALSE)), "covariate columns")
  Z <- vapply(mi$datasets, function(x) as.matrix(x[, c("a", "b")])[gap], numeric(sum(gap)))
  expect_lt(max(abs(Z)), 5 * max(abs(Y), na.rm = TRUE))
})
