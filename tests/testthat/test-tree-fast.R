# The faster C++ code for one row per species gives the numbers of the code it stands in for.

fast_case <- function(n, k, rx = 1L, sites = FALSE, block = FALSE, seed = 1) {
  set.seed(seed)
  tree <- ape::rcoal(n); top <- .tree2_topology(tree)
  y <- matrix(rnorm(n * k), n, k); y[runif(n * k) < 0.25] <- NA; y[1L, ] <- NA
  A <- t(chol(crossprod(matrix(rnorm(k * k), k)) / k + diag(0.2, k)))
  E <- crossprod(matrix(rnorm(k * k), k)) / k + diag(0.1, k)
  nz <- matrix(0, n, k); if (sites) nz[, k] <- rexp(n) * (runif(n) < 0.7)
  nf <- matrix(0, 0L, 0L)
  if (block) {
    nf <- matrix(0, n, k * k)
    for (b in seq_len(n)) { V <- crossprod(matrix(rnorm(k * k), k)) * 0.05; nf[b, ] <- V; nz[b, ] <- diag(V) }
  }
  X <- cbind(1, matrix(rnorm(n * (rx - 1L)), n))
  list(y, A, E, nz, nf, X, top$parent, top$child, top$edge_length, top$sqrt_depth)
}

test_that("tree_score_fast_cpp() gives the likelihood, scores and means of tree_reml2_score_cpp()", {
  skip_if_not_installed("ape")
  for (k in c(1L, 2L, 3L, 5L, 8L, 9L)) for (kind in 1:4) {
    x <- fast_case(40L, k, rx = if (kind == 2L) 3L else 1L, sites = kind == 3L, block = kind == 4L, seed = 10L * k + kind)
    a <- do.call(tree_reml2_score_cpp, c(x, FALSE)); b <- do.call(tree_score_fast_cpp, c(x, FALSE))
    expect_equal(b$nll, a$nll, tolerance = 1e-12)
    expect_equal(do.call(tree_score_fast_cpp, c(x, TRUE))$nll, a$nll, tolerance = 1e-12)
    for (what in c("grad_A", "grad_E", "beta", "mu", "var")) {
      expect_equal(as.vector(b[[what]]), as.vector(a[[what]]), tolerance = 1e-9, info = paste(k, kind, what))
    }
  }
})

test_that("the target of the covariance draws in C++ gives the numbers of the R code", {
  skip_if_not_installed("ape")
  set.seed(4); n <- 60L
  tree <- ape::rcoal(n); tree$tip.label <- paste0("s", seq_len(n))
  z <- ape::rTraitCont(tree) %o% c(1, 0.6, -0.3) + matrix(rnorm(3L * n, 0, 0.3), n)
  z[cbind(sample(n, 30L, TRUE), sample(3L, 30L, TRUE))] <- NA
  df <- data.frame(a = z[, 1L], b = z[, 2L], c = z[, 3L], row.names = tree$tip.label)
  target <- function(cpp) {
    old <- options(pigauto.draw_cpp = cpp); on.exit(options(old))
    # (whichever sampler is given the target first)
    seen <- function(at, start, ...) {
      signalCondition(structure(class = c("target_seen", "condition"),
                                list(message = "", call = NULL, at = at, v = if (is.list(start)) start$v else start)))
    }
    testthat::local_mocked_bindings(.profile_sampler = seen)
    testthat::local_mocked_bindings(.fit_sampler = seen)
    tryCatch(suppressWarnings(suppressMessages(multi_impute(df, tree, m = 5L, verbose = FALSE, seed = 1))),
             target_seen = function(c) c)
  }
  r <- target(FALSE); f <- target(TRUE)
  expect_s3_class(r, "target_seen"); expect_s3_class(f, "target_seen")
  expect_null(attr(r$at, "many")); expect_true(is.function(attr(f$at, "many")))
  set.seed(5); V <- rbind(r$v, t(r$v + matrix(rnorm(20L * length(r$v), 0, 0.3), length(r$v))))
  for (i in seq_len(nrow(V))) {
    a <- r$at(V[i, ]); b <- f$at(V[i, ])
    expect_equal(b$lp, a$lp, tolerance = 1e-10); expect_equal(b$g, a$g, tolerance = 1e-8)
    expect_equal(f$at(V[i, ], FALSE)$lp, r$at(V[i, ], FALSE)$lp, tolerance = 1e-10)
  }
  expect_equal(attr(f$at, "many")(V), apply(V, 1L, function(v) f$at(v, FALSE)$lp), tolerance = 1e-14)
  # The curvature. Its parts other than the likelihood's second derivatives are exact: with those taken from
  # differences of the scores of the likelihood, it is minus the derivative of the slope.
  e <- environment(f$at); v <- r$v; p <- length(v); K <- 3L; h <- 1e-4
  H <- .tree_target_curve(e$plan, e$en, v)
  expect_equal(H, t(H), tolerance = 1e-12)
  expect_true(all(eigen(H, symmetric = TRUE, only.values = TRUE)$values > 0))
  a <- tree_target_curve_cpp(e$plan, v)
  per_element <- function(sc) {       # d likelihood = sum over the lower triangles of this times d covariance
    unlist(lapply(1:2, function(part) { G <- matrix(sc[(part - 1L) * K * K + seq_len(K * K)], K); (2 * G - diag(diag(G), K))[lower.tri(G, diag = TRUE)] }))
  }
  shift <- function(j, by) replace(v, j, v[j] + by)
  dG <- vapply(seq_len(p), function(j) {
    (per_element(tree_target_curve_cpp(e$plan, shift(j, h))$scores) - per_element(tree_target_curve_cpp(e$plan, shift(j, -h))$scores)) / (2 * h)
  }, numeric(p))
  seen <- crossprod(a$D, dG) - (a$R + t(a$R)) / 2
  slope <- vapply(seq_len(p), function(j) (f$at(shift(j, h))$g - f$at(shift(j, -h))$g) / (2 * h), numeric(p))
  expect_equal((seen + t(seen)) / 2, -(slope + t(slope)) / 2, tolerance = 1e-5)
  # outside the bounds of the search both say so
  far <- r$v; far[1L] <- 40
  expect_false(is.finite(r$at(far)$lp)); expect_false(is.finite(f$at(far)$lp))
})

test_that("row_predict_cpp() gives the numbers of .rm_predict_r()", {
  skip_if_not_installed("ape")
  set.seed(6); S <- 25L; tree <- ape::rcoal(S); tree$tip.label <- paste0("s", seq_len(S))
  sp <- sample(tree$tip.label, 90L, TRUE); u <- ape::rTraitCont(tree)[sp]
  df <- data.frame(species = sp, a = u + rnorm(90L, 0, 0.4), b = 0.5 * u + rnorm(90L, 0, 0.4), c = rnorm(90L))
  df$a[sample(90L, 15L)] <- NA; df$b[sample(90L, 15L)] <- NA
  seen <- NULL
  testthat::local_mocked_bindings(.rm_predict = function(d, f) {
    if (is.null(seen)) seen <<- list(d = d, f = f)
    .rm_predict_r(d, f)
  })
  suppressWarnings(suppressMessages(impute(df, tree, species_col = "species", verbose = FALSE, seed = 1)))
  skip_if(is.null(seen), "the model for several rows per species was not used")
  a <- .rm_predict_r(seen$d, seen$f)
  b <- row_predict_cpp(seen$d$Y, seen$d$X, if (seen$d$slopes) as.numeric(seen$d$z) else numeric(0), as.integer(seen$d$sp) - 1L,
                       if (seen$d$G) as.integer(seen$d$grp) - 1L else integer(0), as.integer(seen$d$G), isTRUE(seen$d$slopes),
                       as.integer(seen$d$S), seen$f$u, seen$f$b, seen$f$uv, seen$f$Vb, seen$f$mats$W)
  for (what in c("mu", "var", "u", "fit")) expect_equal(unname(b[[what]]), unname(a[[what]]), tolerance = 1e-9, info = what)
})

# The target that multi_impute() hands to .fit_sampler(), with the routes to its compiled steps
steps_case <- function(classes) {
  set.seed(11); tree <- ape::rphylo(60L, 1, 0); y <- vapply(1:3, function(k) ape::rTraitCont(tree), numeric(60L)) + matrix(rnorm(180L, 0, 0.5), 60L)
  y <- y + y[, 1L]; y[matrix(runif(180L) < 0.2, 60L)] <- NA; df <- data.frame(y, row.names = tree$tip.label)
  if (classes) df$X2 <- factor(ifelse(df$X2 > 0, "yes", "no"))
  old <- .fit_sampler; got <- NULL
  testthat::local_mocked_bindings(.fit_sampler = function(at, ...) { g <- old(at, ...); got <<- list(at = at, g = g); g })
  fill <- function(threads) suppressWarnings(suppressMessages(multi_impute(df, tree, m = 5L, verbose = FALSE, seed = 1, threads = threads)))
  fill(1L); got
}

test_that("compiled turns equal those in R, and do not depend on the number of threads", {
  s <- steps_case(FALSE); at <- s$at; expect_true(is.function(attr(at, "leap"))); expect_null(attr(at, "value"))
  e <- environment(s$g$exact); old <- .thread_state$budget; on.exit(.thread_state$budget <- old)
  .thread_state$budget <- 1L; set.seed(2); a <- s$g$exact(7L); .thread_state$budget <- 3L; set.seed(2); b <- s$g$exact(7L)
  expect_identical(a, b)
  plain <- at; attributes(plain) <- NULL; e$at <- plain; set.seed(2); expect_equal(s$g$exact(7L), a, tolerance = 1e-7)
})

test_that("with classes, quick steps and an exact test give the draws of exact steps", {
  skip_on_covr()   # (minutes with the unoptimised code of a coverage run; the package checks run it)
  skip_on_cran()
  s <- steps_case(TRUE); at <- s$at; expect_true(is.function(attr(at, "leap"))); expect_true(is.function(attr(at, "value")))
  # the direction is that of the target itself at the centre, where the pseudo-values were made
  g <- s$g; p <- length(g$m); one <- attr(at, "leap")(g$m, g$C, matrix(0, p, 1L), matrix(0, p, 1L), 0, 0L, matrix(0, p, 0L), numeric(0), matrix(0, 0L, 0L))
  expect_equal(drop(one$g), drop(crossprod(g$C, at(g$m)$g)), tolerance = 0.02)
  e <- environment(g$exact); set.seed(3); a <- g$exact(1500L); plain <- at; attributes(plain) <- NULL; e$at <- plain; set.seed(4); b <- g$exact(400L)
  expect_lt(max(abs(colMeans(a) - colMeans(b)) / apply(b, 2L, sd)), 0.25)
  expect_equal(apply(a, 2L, sd), apply(b, 2L, sd), tolerance = 0.12)
})
