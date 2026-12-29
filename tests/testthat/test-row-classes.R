# Yes/no, ordered, unordered and zero-heavy traits in several rows per species (R/row_classes.R).

# Columns of the model: x, yes/no, three ordered classes, three unordered classes; 1 to 4 rows per species.
cl_table <- function(S = 25L, seed = 1L, per = 3L) {
  set.seed(seed)
  tree <- ape::rcoal(S); tree$edge.length <- tree$edge.length / max(ape::node.depth.edgelength(tree))
  n <- if (length(per) > 1L) per else sample(seq_len(per + 1L), S, TRUE)
  sp <- rep(tree$tip.label, n); N <- length(sp); at <- match(sp, tree$tip.label)
  R <- t(chol(ape::vcv(tree)))
  latent <- function(load) drop(R %*% stats::rnorm(S))[at] * load + stats::rnorm(S, sd = .4)[at] + stats::rnorm(N)
  a <- latent(1.2); b <- latent(1.2); u <- cbind(latent(1), latent(1), latent(1))
  full <- data.frame(species = sp, x = a + stats::rnorm(N, sd = .5),
                     yes = factor(c("no", "yes")[1 + (b + .5 * a > 0)], levels = c("no", "yes")),
                     size = factor(c("lo", "mid", "hi")[1 + findInterval(a, c(-.7, .7))], levels = c("lo", "mid", "hi"), ordered = TRUE),
                     kind = factor(c("p", "q", "r")[max.col(u)], levels = c("p", "q", "r")),
                     n = as.integer(stats::rpois(N, exp(1 + .4 * b))),
                     share = stats::plogis(a / 2), z = as.integer(ifelse(a + stats::rnorm(N) > -.3, 1 + stats::rpois(N, 3), 0)))
  u2 <- matrix(stats::rgamma(3L * N, 2), N); u2 <- u2 / rowSums(u2)
  full$p1 <- u2[, 1]; full$p2 <- u2[, 2]; full$p3 <- u2[, 3]
  d <- full
  for (v in setdiff(names(d), c("species", "p1", "p2", "p3"))) d[[v]][sample(N, N %/% 4L)] <- NA
  d[sample(N, N %/% 4L), c("p1", "p2", "p3")] <- NA
  list(d = d, full = full, tree = tree, x = data.frame(temp = stats::rnorm(N)))
}
cl_prepared <- function(x, cols, ...) {
  pd <- suppressMessages(preprocess_traits(x$d[c("species", cols)], x$tree, species_col = "species", log_transform = FALSE, ...))
  pd$row_spec <- list(); pd
}

test_that("noise on single cells: none changes nothing, and the likelihood is that of the dense covariance", {
  x <- cl_table(8L); d <- .cl_data(cl_prepared(x, c("x", "yes")), x$tree)
  pr <- .rm_par(d); m <- pr$mats(pr$start + seq(-.2, .2, length.out = length(pr$start)))
  zero <- matrix(0, nrow(d$Y), ncol(d$Y))
  a <- .rm_pass(d, m, 1L); b <- .rm_pass(d, m, 1L, zero)
  expect_identical(b[names(a)], a)
  noise <- zero; noise[, 2L] <- seq(.2, 2, length.out = nrow(zero))
  # dense: cells in the order trait by trait, intercepts with a flat prior
  Y <- d$Y; y <- as.vector(Y); on <- !is.na(y); R <- stats::cov2cor(ape::vcv(x$tree))[d$sp, d$sp]; same <- outer(d$sp, d$sp, "==")
  dense <- function(m) {
    V <- kronecker(m$SP, R) + kronecker(m$SS, same * 1) + kronecker(m$W, diag(nrow(Y))) + diag(as.vector(noise))
    V <- V[on, on]; X <- kronecker(diag(2L), matrix(1, nrow(Y), 1L))[on, ]; Vi <- solve(V)
    A <- crossprod(X, Vi %*% X); r <- y[on] - X %*% solve(A, crossprod(X, Vi %*% y[on]))
    -0.5 * as.numeric(determinant(V)$modulus + determinant(A)$modulus + crossprod(r, Vi %*% r))
  }
  m2 <- pr$mats(pr$start + .3)
  expect_equal(.rm_pass(d, m2, 0L, noise)$ll - .rm_pass(d, m, 0L, noise)$ll, dense(m2) - dense(m), tolerance = 1e-8)
})

test_that("the score of the EP evidence agrees with finite differences", {
  x <- cl_table(12L); d <- .cl_data(cl_prepared(x, c("x", "yes", "size", "kind")), x$tree)
  mo <- .cl_model(d); set.seed(1); v <- mo$start + stats::rnorm(mo$n, sd = .2)
  at <- function(v) .cl_ep(d, mo$mats(v), mo$cuts(v), near = 1e-10, most = 2000L)
  g <- mo$back(v, at(v)) + v
  num <- vapply(seq_len(mo$n), function(j) { h <- replace(numeric(mo$n), j, 1e-5); (at(v + h)$lZ - at(v - h)$lZ) / 2e-5 }, 0)
  expect_equal(g, num, tolerance = 1e-5)
})

test_that("Gibbs draws of the classes agree with a sampler on the dense covariance", {
  x <- cl_table(6L, per = c(3L, 2L, 2L, 1L, 3L, 1L)); d <- .cl_data(cl_prepared(x, c("x", "yes")), x$tree)
  mo <- .cl_model(d); v <- mo$start; v[seq_len(mo$nf)] <- .4; m <- mo$mats(v)
  set.seed(2); f <- list(mo = mo, v = v, ep = .cl_ep(d, m, mo$cuts(v)))
  miss <- which(is.na(d$obs[, 2L])); n <- nrow(d$obs)
  got <- numeric(length(miss)); it <- 0L
  .cl_walk(d, f, matrix(v, 4000L, mo$n, byrow = TRUE), function(i, m, cuts, Z, fit) {
    cd <- .cl_cond(Z, fit, m$W, 2L, miss); got <<- got + stats::pnorm(cd$mean / sqrt(cd$var)); it <<- i
  }, sweeps = 2L)
  got <- got / it
  # dense: intercepts integrated out of the precision, one cell at a time
  R <- stats::cov2cor(ape::vcv(x$tree))[d$sp, d$sp]; same <- outer(d$sp, d$sp, "==")
  V <- kronecker(m$SP, R) + kronecker(m$SS, same * 1) + kronecker(m$W, diag(n))
  X <- kronecker(diag(2L), matrix(1, n, 1L)); Vi <- solve(V)
  P <- Vi - Vi %*% X %*% solve(t(X) %*% Vi %*% X, t(X) %*% Vi)
  y <- as.vector(d$obs); seen <- !is.na(y[n + seq_len(n)]); xs <- !is.na(y[seq_len(n)])
  # (cells of x that are missing are drawn too, without bounds)
  lo <- c(rep(-Inf, n), ifelse(seen & y[n + seq_len(n)] == 2, 0, -Inf)); hi <- c(rep(Inf, n), ifelse(seen & y[n + seq_len(n)] == 1, 0, Inf))
  free <- c(which(!xs), n + seq_len(n)); w <- ifelse(is.na(y), 0, y); w[n + seq_len(n)] <- ifelse(seen, ifelse(y[n + seq_len(n)] == 2, .5, -.5), 0)
  acc <- numeric(length(miss))
  for (it in 1:12000) {
    for (i in free) {
      at <- w[i] - sum(P[i, ] * w) / P[i, i]; s <- sqrt(1 / P[i, i])
      w[i] <- if (is.finite(lo[i]) || is.finite(hi[i])) .cl_tn(at, s, lo[i], hi[i]) else stats::rnorm(1, at, s)
    }
    if (it > 500) acc <- acc + vapply(n + miss, function(i) stats::pnorm((w[i] - sum(P[i, ] * w) / P[i, i]) * sqrt(P[i, i])), 0)
  }
  expect_lt(max(abs(got - acc / 11500)), 0.03)
})

test_that("impute() and multi_impute() give the same probabilities, and every gap one class", {
  skip_on_covr()   # (minutes with the unoptimised code of a coverage run; the package checks run it)
  skip_on_cran()
  x <- cl_table(40L)
  cols <- c("species", "x", "yes", "size", "kind")
  fill <- function() impute(x$d[cols], x$tree, species_col = "species", log_transform = FALSE, verbose = FALSE, seed = 1)
  r <- suppressWarnings(suppressMessages(fill()))
  expect_identical(suppressWarnings(suppressMessages(fill()))$completed, r$completed)
  mi <- suppressWarnings(suppressMessages(multi_impute(x$d[cols], x$tree, m = 400L, species_col = "species",
                                                       log_transform = FALSE, seed = 2)))
  for (v in c("yes", "kind")) {
    gap <- which(is.na(x$d[[v]])); P <- r$prediction$probabilities[[v]]; at <- match(gap, r$data$input_row_order)
    P <- if (is.matrix(P)) P[at, ] else cbind(1 - P[at], P[at])
    Q <- vapply(levels(x$d[[v]]), function(l) rowMeans(vapply(mi$datasets, function(d) d[[v]][gap] == l, logical(length(gap)))), numeric(length(gap)))
    expect_equal(unname(rowSums(Q)), rep(1, length(gap)))
    # (400 tables: the SD of a share is at most 0.025; impute() averages 500 draws)
    expect_lt(max(abs(P - Q)), 0.15)
    expect_lt(mean(abs(P - Q)), 0.03)
  }
  expect_false(anyNA(r$completed[cols]))
  expect_false(anyNA(mi$datasets[[1L]][cols]))
})

test_that("every pair of trait types is filled by both functions, with and without covariates", {
  skip_on_covr()   # (minutes with the unoptimised code of a coverage run; the package checks run it)
  skip_on_cran()
  x <- cl_table(40L, seed = 3L)
  types <- c(x = "continuous", n = "count", share = "proportion", yes = "binary", size = "ordinal", kind = "categorical",
             z = "zi_count", comp = "multi_proportion")
  pairs <- utils::combn(names(types), 2L, simplify = FALSE)
  for (i in seq_along(pairs)) {
    cols <- unlist(lapply(pairs[[i]], function(v) if (v == "comp") c("p1", "p2", "p3") else v))
    args <- list(x$d[c("species", cols)], x$tree, species_col = "species", log_transform = FALSE, seed = 1L)
    if ("comp" %in% pairs[[i]]) args$multi_proportion_groups <- list(comp = c("p1", "p2", "p3"))
    args$trait_types <- c(share = "proportion", z = "zi_count")[intersect(c("share", "z"), cols)]
    if (i %% 2L) args$covariates <- x$x
    note <- paste(c(pairs[[i]], if (i %% 2L) "with a covariate"), collapse = " ")
    r <- suppressWarnings(suppressMessages(do.call(impute, c(args, verbose = FALSE))))
    expect_false(anyNA(r$completed[cols]), info = note)
    for (v in cols) expect_equal(r$completed[[v]][!is.na(x$d[[v]])], x$d[[v]][!is.na(x$d[[v]])], info = paste(note, v))
    mi <- suppressWarnings(suppressMessages(do.call(multi_impute, c(args, m = 3L, verbose = FALSE))))
    expect_identical(mi$draws_method, "joint", info = note)
    expect_false(anyNA(mi$datasets[[3L]][cols]), info = note)
  }
})

test_that("a class that nobody has, two classes, one class and a class that never differs within species", {
  skip_on_cran()
  x <- cl_table(30L, per = rep(3L, 30L))
  d <- x$d[c("species", "x", "kind", "size", "yes")]
  d$kind[which(d$kind == "r")] <- "p"                 # "r" is a level that nobody has
  d$size[which(d$size == "mid")] <- "lo"
  d$yes <- factor(ifelse(is.na(d$yes), NA, "no"), levels = c("no", "yes"))
  run <- function(f, ...) suppressWarnings(suppressMessages(f(d, x$tree, species_col = "species", log_transform = FALSE, seed = 1L, ...)))
  r <- run(impute, verbose = FALSE); mi <- run(multi_impute, m = 5L, verbose = FALSE)
  for (t in c(list(r$completed), mi$datasets)) {
    expect_false(any(t$kind == "r")); expect_false(any(t$size == "mid")); expect_true(all(t$yes == "no"))
  }
  # one value per species: every row of a species gets it
  by <- factor(c("a", "b"))[1 + (match(d$species, x$tree$tip.label) > 15L)]
  d$yes <- by; d$yes[seq(1, nrow(d), 4)] <- NA; d$yes[d$species == x$tree$tip.label[1L]] <- NA
  expect_message(mi <- suppressWarnings(multi_impute(d, x$tree, species_col = "species", log_transform = FALSE, m = 5L, seed = 1L)),
                 "One value per species: 'yes'")
  one <- function(t) all(tapply(as.character(t$yes), d$species, function(v) length(unique(v))) == 1L)
  expect_true(all(vapply(mi$datasets, one, NA)))
  r <- run(impute, verbose = FALSE)
  known <- !is.na(d$yes) | d$species != x$tree$tip.label[1L]
  expect_identical(as.character(r$completed$yes)[known], as.character(by)[known])
})

test_that("requests that the model for rows cannot take stop with the same message in both functions", {
  x <- cl_table(12L)
  d <- x$d[c("species", "x", "yes")]; cov <- data.frame(temp = x$x$temp, site = rep_len(c("a", "b", "c"), nrow(d)))
  for (f in list(impute, multi_impute)) {
    expect_error(suppressMessages(f(d, x$tree, species_col = "species", covariates = cov, species_slopes = "temp")),
                 "Species slopes and group effects work for numeric traits only. Leave out yes \\(binary\\)")
    expect_error(suppressMessages(f(d, x$tree, species_col = "species", covariates = cov, row_group = "site")),
                 "Species slopes and group effects work for numeric traits only")
  }
  many <- cl_table(60L)
  big <- many$d[c("species", "x")]; big$lots <- factor(sample(sprintf("c%02d", 1:26), nrow(big), TRUE))
  pd <- suppressMessages(preprocess_traits(big, many$tree, species_col = "species")); pd$row_spec <- list()
  expect_error(.cl_data(pd, many$tree), "at most 24 columns.*'lots' alone needs 25: merge its rare classes")
  few <- d; few$yes[-(1:2)] <- NA
  expect_error(suppressWarnings(suppressMessages(multi_impute(few, x$tree, species_col = "species"))),
               "3 or more measured values of every trait. Too few: yes")
})

test_that("the slope of the target is that of its value, also for a class that never differs within a species", {
  # The row SD and row correlations of such a trait are held fixed, but had a slope. multi_impute() then made no
  # data sets in 1 of 5 tables.
  set.seed(4); n <- 40L; tree <- ape::rcoal(n); sp <- rep(seq_len(n), each = 3L)
  L <- t(chol(ape::vcv(tree) / max(ape::vcv(tree)))) %*% matrix(stats::rnorm(n * 3L), n)
  d <- data.frame(species = tree$tip.label[sp], x = L[sp, 1L] + stats::rnorm(3L * n, sd = 0.5),
                  b = factor(ifelse(L[sp, 1L] + L[sp, 2L] > 0, "u", "v")),
                  o = cut(L[sp, 3L] + stats::rnorm(3L * n), c(-Inf, -0.5, 0.5, Inf), labels = c("p", "q", "r"), ordered_result = TRUE))
  for (j in 2:4) d[sample(3L * n, 25L), j] <- NA
  real <- .fit_sampler; at <- m <- NULL
  testthat::local_mocked_bindings(.fit_sampler = function(at, v, ...) { at <<- at; m <<- v; real(at, v, ...) })
  mi <- suppressWarnings(suppressMessages(multi_impute(d, tree, species_col = "species", m = 3L, seed = 1, log_transform = FALSE, verbose = FALSE)))
  expect_s3_class(mi, "pigauto_mi")
  v <- m + 0.2 * stats::rnorm(length(m)); h <- 1e-3
  by_hand <- vapply(seq_along(v), function(j) (at(replace(v, j, v[j] + h))$lp - at(replace(v, j, v[j] - h))$lp) / (2 * h), 0)
  expect_lt(max(abs(at(v)$g - by_hand)), 0.02)
})

test_that("with several rows per species, every trait type gets an interval from the standard error of each gap", {
  set.seed(8); n <- 40L; tree <- ape::rcoal(n); sp <- rep(seq_len(n), each = 3L); N <- 3L * n
  L <- (t(chol(stats::cov2cor(ape::vcv(tree)))) %*% matrix(stats::rnorm(n * 4L), n))[sp, ] + 0.6 * matrix(stats::rnorm(N * 4L), N)
  num <- data.frame(species = tree$tip.label[sp], x = L[, 1L], n = as.integer(stats::rpois(N, exp(2 + 0.5 * L[, 2L]))), p = stats::plogis(L[, 3L]))
  cls <- data.frame(num[1:2], o = cut(L[, 2L], c(-Inf, -0.5, 0.5, Inf), labels = c("a", "b", "c"), ordered_result = TRUE),
                    z = as.integer(ifelse(L[, 4L] > -0.4, 1 + stats::rpois(N, exp(1.5 + 0.4 * L[, 1L])), 0)))
  for (d in list(num, cls)) {
    new <- sp %in% 1:6
    for (j in names(d)[3:4]) d[new | stats::runif(N) < 0.2, j] <- NA
    r <- suppressWarnings(suppressMessages(impute(d, tree, species_col = "species", trait_types = c(p = "proportion", z = "zi_count")[intersect(c("p", "z"), names(d))],
                                                  log_transform = FALSE, verbose = FALSE, seed = 1)))
    q <- r$prediction; tr <- names(d)[3:4]
    expect_true(all(q$interval_method[tr] == "se"))
    for (j in tr) {
      gap <- is.na(r$data$X_scaled[, if (j == "z") r$data$trait_map[[which(names(r$data$trait_map) == j)]]$latent_cols[2L] else r$data$trait_map[[which(names(r$data$trait_map) == j)]]$latent_cols[1L]])
      expect_false(anyNA(q$interval_lower[gap, j])); expect_true(all(q$interval_upper[gap, j] >= q$interval_lower[gap, j]))
    }
  }
})

test_that("few counts above 0 of a zero-heavy trait give a warning before draws go far out of range", {
  set.seed(1); tree <- ape::rcoal(50); z <- integer(50); z[c(3, 11, 25, 40)] <- c(2L, 8L, 4L, 5L)
  d <- data.frame(x = stats::rnorm(50), z = z, row.names = tree$tip.label); d$z[c(1, 2, 30)] <- NA
  expect_warning(suppressMessages(multi_impute(d, tree, trait_types = c(z = "zi_count"), m = 3L, seed = 1, verbose = FALSE)),
                 "'z' has only 4 counts above 0")
})
