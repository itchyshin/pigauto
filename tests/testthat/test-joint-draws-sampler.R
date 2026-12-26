# The chain behind the joint draws against numerical integration.

# One trait, last species hidden: posterior mean of the fill and probability
# of a tree share below one half, by summing over a grid of the two standard
# deviations (their total flat in its log, the tree share Beta(1/2, 1/2)).
draws_target <- function(x, tree) {
  n <- length(x); o <- seq_len(n - 1L)
  R <- stats::cov2cor(ape::vcv(tree))[names(x), names(x)]
  y <- as.numeric(scale(x[o]))
  Q <- qr.Q(qr(matrix(1, n - 1L)), complete = TRUE)[, -1L]
  eg <- eigen(t(Q) %*% R[o, o] %*% Q, symmetric = TRUE)
  ys <- drop(t(eg$vectors) %*% crossprod(Q, y))^2
  g <- exp(2 * seq(-6.975, 4, by = 0.05))
  lw <- outer(g, g, function(p, r) {
    -0.5 * Reduce(`+`, lapply(seq_along(ys), function(j) {
      v <- p * eg$values[j] + r; log(v) + ys[j] / v
    }))
  })
  lam <- outer(g, g, function(p, r) p / (p + r))
  lw <- lw + log(lam * outer(g, g, function(p, r) r / (p + r))) / 2
  w <- exp(lw - max(lw)); w <- w / sum(w)
  at <- seq(0, 1 - 1e-9, length.out = 401)
  fill <- vapply(at, function(l) {
    V <- solve(l * R[o, o] + (1 - l) * diag(n - 1L)); m <- sum(V %*% y) / sum(V)
    m + drop(l * R[n, o] %*% V %*% (y - m))
  }, 0)
  c(fill = sum(w * stats::approx(at, fill, lam, rule = 2)$y) * stats::sd(x[o]) + mean(x[o]),
    low = sum(w[lam < 0.5]))
}

test_that("draws reach both ends of the tree signal", {
  skip_on_covr()   # (minutes with the unoptimised code of a coverage run; the package checks run it)
  tree <- ape::read.tree(text = "((a:1,b:9):9,(c:1,d:1):9,(e:1,f:1):9,(g:1,h:1):9);")
  tables <- list(c(-1, -.5, 0, .5, 1, .5, 2, NA),      # the fit says signal 1
                 c(1, -1, 2, -2, 1.5, -1, 0.3, NA))    # and here 0
  for (k in 1:2) {
    x <- stats::setNames(tables[[k]], letters[1:8]); tg <- draws_target(x, tree)
    if (k == 1L) expect_equal(tg[["fill"]], 1.4103, tolerance = 1e-3)
    f <- .joint_pmm_tree(matrix(x, dimnames = list(names(x), "a")), tree)
    m0 <- f$engine$mats; lam <- numeric(0)
    f$engine$mats <- function(p) { m <- m0(p); lam <<- c(lam, m$Sp[1] / (m$Sp[1] + m$Sr[1])); m }
    set.seed(8); d <- .joint_pmm_tree_draws(f, 1500L)
    v <- vapply(d, function(z) z[8, 1], 0)
    expect_lt(abs(mean(v) - tg[["fill"]]), 0.1 * stats::sd(v))
    expect_equal(mean(lam < 0.5), tg[["low"]], tolerance = 0.05 / tg[["low"]])
    expect_lt(attr(d, "sampling")$rhat, 1.1)
  }
})

test_that("chains that disagree are reported", {
  set.seed(1); a <- lapply(1:4, function(i) matrix(rnorm(200), 100))
  expect_lt(.chain_agreement(a)$rhat, 1.05)
  a[[2]][, 2] <- a[[2]][, 2] + 3
  expect_gt(.chain_agreement(a)$rhat, 1.3)
  withr::local_options(pigauto.mar_shift = TRUE)
  tr <- ape::rtree(20); d <- data.frame(x = c(NA, rnorm(19)), row.names = tr$tip.label)
  run <- function() multi_impute(d, tr, m = 3L, seed = 1, log_transform = FALSE, verbose = FALSE,
                                draws_method = "joint")
  mi <- run()
  expect_true(mi$posterior$sampling$ok)
  expect_output(print(mi), "R-hat")
  local_mocked_bindings(.chain_agreement = function(x) list(chains = 4L, rhat = 3, ess = 1))
  expect_warning(mi <- run(), "did not settle")
  expect_false(mi$posterior$sampling$ok)
  expect_true(mi$posterior$converged)
})
