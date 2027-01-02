# Threshold traits: the EP evidence and the weighted draws that use it
# (dev/reml_profile/classes.md).

# log of the integral over a flat mean of P(all cells in their intervals): the cells one
# after another, each given those before it (Genz 1992), 2e5 random points.
orthant_exact <- function(lo, hi, V, N = 2e5) {
  L <- t(chol(V)); mu <- stats::runif(N, -8, 8); E <- matrix(0, N, nrow(V)); lw <- rep(log(16), N)
  for (i in seq_len(nrow(V))) {
    m <- mu + drop(E %*% L[i, ])
    a <- stats::pnorm((lo[i] - m) / L[i, i]); b <- stats::pnorm((hi[i] - m) / L[i, i]); p <- pmax(b - a, 1e-300)
    lw <- lw + log(p); E[, i] <- pmin(pmax(stats::qnorm(a + stats::runif(N) * p), -30), 30)
  }
  max(lw) + log(mean(exp(lw - max(lw))))
}
class_table <- function(n, seed, C = 2L) {
  withr::local_seed(seed)
  tree <- ape::rcoal(n); R <- stats::cov2cor(ape::vcv(tree))
  Z <- (sqrt(0.6) * t(chol(R + diag(1e-9, n))) %*% matrix(stats::rnorm(2 * n), n) +
          sqrt(0.4) * matrix(stats::rnorm(2 * n), n)) %*% chol(matrix(c(1, 0.5, 0.5, 1), 2))
  L <- cbind(y = Z[, 1], a = findInterval(Z[, 2], if (C == 2L) 0 else c(-0.5, 0.5)) + 1)
  rownames(L) <- tree$tip.label
  list(L = L, tree = tree, R = R, cuts = list(NULL, if (C == 2L) 0 else c(-0.5, 0.5)))
}

test_that("the EP evidence is close to direct integration for one trait", {
  for (C in 2:3) {
    s <- class_table(8L, 3L, C); L <- s$L[, "a", drop = FALSE]
    f <- .joint_pmm_tree(L, s$tree, cuts = s$cuts[2L]); en <- f$engine
    ct <- c(-Inf, f$cuts[[1L]], Inf)                     # (with three classes their distance is fitted)
    for (l in c(0.02, 0.5, 0.95)) {
      set.seed(1)
      want <- orthant_exact(ct[L[, 1]], ct[L[, 1] + 1], l * s$R + (1 - l) * diag(8L))
      expect_equal(-en$ep$evidence(log(sqrt(c(l, 1 - l))))$nll, want, tolerance = 0.15 / abs(want))
      if (l < 0.6) expect_equal(-en$ep$evidence(log(sqrt(c(l, 1 - l))))$nll, want, tolerance = 0.03 / abs(want))
    }
  }
})

test_that("with threshold traits value and slope belong together, and the start does not matter", {
  s <- class_table(30L, 1L, 3L); s$L[c(2, 9), 2] <- NA; s$L[5:7, 1] <- NA
  en <- .joint_pmm_tree(s$L, s$tree, cuts = s$cuts)$engine; x <- en$par + 0.1
  a <- en$ep$score(x)
  num <- vapply(seq_along(x), function(j) {
    h <- 1e-4 * (seq_along(x) == j); (en$ep$score(x + h)$f - en$ep$score(x - h)$f) / 2e-4
  }, 0)
  expect_equal(a$g, num, tolerance = 1e-5)
  for (far in c(-1, 1)) en$ep$score(en$par + far)
  expect_equal(en$ep$value(x), a$f, tolerance = 1e-5)
  # the log length of a row of a threshold trait is a normal variable of its own
  k <- c(2L, 3L, 5L, 6L); y <- x; y[k[c(1, 3)]] <- y[k[c(1, 3)]] * exp(0.3); y[k[c(2, 4)]] <- y[k[c(2, 4)]] + 0.3
  len <- function(x) log(sum(x[k[c(1, 3)]]^2) + sum(exp(2 * x[k[c(2, 4)]])))
  expect_equal(en$ep$score(y)$f - len(y)^2 / 2, a$f - len(x)^2 / 2, tolerance = 1e-7)
})

test_that("weighted draws for one yes/no trait follow the evidence on a grid", {
  s <- class_table(40L, 2L); L <- s$L[, "a", drop = FALSE]; L[4:8, 1] <- NA
  f <- .joint_pmm_tree(L, s$tree, cuts = s$cuts[2L]); en <- f$engine
  l <- stats::qbeta((1:200 - 0.5) / 200, 0.5, 0.5); l <- pmin(pmax(l, 1e-5), 1 - 1e-5)
  w <- vapply(l, function(l) -en$ep$evidence(log(sqrt(c(l, 1 - l))), 1e-4)$nll, 0)
  w <- exp(w - max(w)); w <- w / sum(w)
  set.seed(4); expect_no_message(d <- .joint_pmm_tree_draws(f, 2000L, sampler = "profile"))
  lam <- apply(attr(d, "par"), 1L, function(x) { m <- en$mats(x); m$Sp[1] / (m$Sp[1] + m$Sr[1]) })
  expect_equal(mean(lam), sum(w * l), tolerance = 0.04 / sum(w * l))
  expect_true(attr(d, "sampling")$ok)
  expect_identical(unname(d[[1L]][-(4:8), 1L]), unname(L[-(4:8), 1L]))
  expect_true(all(unlist(lapply(d[1:5], function(x) x[4:8, 1L])) %in% 1:2))
})

test_that("weighted draws run for a measured, a yes/no and a class trait", {
  skip_on_cran(); skip_on_covr()
  s <- class_table(50L, 6L); withr::local_seed(7)
  cl <- 1 + diag(3)[max.col(cbind(s$L[, 1], matrix(stats::rnorm(100), 50))), ]
  L <- cbind(s$L, cl); L[1:6, 1] <- L[7:12, 2] <- L[13:18, 3:5] <- NA; colnames(L) <- letters[1:5]
  f <- .joint_pmm_tree(L, s$tree, cuts = c(s$cuts, list(0, 0, 0)), prior_group = c(NA, NA, 3, 3, 3), trait = c(1, 2, 3, 3, 3))
  d <- .joint_pmm_tree_draws(f, 5L, sampler = "profile", control = list(size = 300L, rounds = 1L, fallback = FALSE))
  expect_length(d, 5L); expect_false(anyNA(d[[5L]])); expect_true(all(is.finite(attr(d, "par"))))
  expect_false(is.null(attr(d, "profile")$khat))
  # before: a normal distribution around the fit, still the default
  expect_null(attr(.joint_pmm_tree_draws(f, 2L), "profile"))
})
