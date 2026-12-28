# Weighted independent draws of the covariances (R/joint_profile_draws.R).

profile_table <- function(n, K, seed, miss = 0.3, rho = 0.6) {
  set.seed(seed)
  tree <- ape::rcoal(n)
  R <- matrix(rho, K, K); diag(R) <- 1
  Y <- t(chol(stats::cov2cor(ape::vcv(tree)) + diag(1e-8, n))) %*% matrix(rnorm(n * K), n) %*% chol(R) +
    0.7 * matrix(rnorm(n * K), n) %*% chol(R)
  Y[sample.int(n * K, round(miss * n * K))] <- NA
  dimnames(Y) <- list(tree$tip.label, letters[seq_len(K)])
  list(Y = Y, tree = tree)
}

test_that("the coordinates of the shares are exact", {
  y <- c(-0.4, 0.3, 0.2, -1.1, 0.7, -3); iP <- c(1L, 3L); iE <- c(4L, 6L)
  v <- .share_y_to_v(y, iP, iE)
  expect_equal(.share_v_to_y(v, iP, iE)$y, y)
  expect_equal(sin(pi / 2 * pnorm(v[iE]))^2, 1 / (1 + exp(2 * (y[iE] - y[iP]))))
  J <- vapply(1:6, function(j) { h <- 1e-5 * (1:6 == j)
    (.share_v_to_y(v + h, iP, iE)$y - .share_v_to_y(v - h, iP, iE)$y) / 2e-5 }, y)
  jac <- function(v) .share_v_to_y(v, iP, iE)$jac
  far <- v; far[iE] <- c(-6, 5)
  Jf <- vapply(1:6, function(j) { h <- 1e-5 * (1:6 == j)
    (.share_v_to_y(far + h, iP, iE)$y - .share_v_to_y(far - h, iP, iE)$y) / 2e-5 }, y)
  expect_equal(jac(v) - jac(far), log(abs(det(J))) - log(abs(det(Jf))), tolerance = 1e-5)
  # slope of f(y) + Jacobian, with f(y) = -sum((y - 1)^2) / 2
  f <- function(v) { a <- .share_v_to_y(v, iP, iE); -sum((a$y - 1)^2) / 2 + a$jac }
  num <- vapply(1:6, function(j) { h <- 1e-5 * (1:6 == j); (f(v + h) - f(v - h)) / 2e-5 }, 0)
  expect_equal(.share_score(v, 1 - y, iP, iE), num, tolerance = 1e-6)
})

test_that("the smoothed weights know good proposals from bad ones", {
  set.seed(1); x <- rnorm(4000)
  good <- .psis_weights(dnorm(x, 0.2, 0.9, log = TRUE) - dnorm(x, log = TRUE))
  expect_lt(good$khat, 0.5); expect_gt(good$ess, 2500)
  expect_equal(sum(good$w * x), 0.2, tolerance = 0.1); expect_equal(sum(good$w), 1)
  bad <- .psis_weights(dnorm(x, 0, 3, log = TRUE) - dnorm(x, log = TRUE))
  expect_gt(bad$khat, 0.7)
  expect_equal(.psis_weights(rep(-3, 100))$ess, 100)
  none <- .psis_weights(rep(-Inf, 100)); expect_identical(none$khat, Inf); expect_identical(none$ess, 0)
})

test_that("bending a coordinate and back is exact", {
  set.seed(2); X <- cbind(rexp(500), rnorm(500)); b <- .bend_fit(X, rep(1 / 500, 500))
  u <- .bend(X, b)
  expect_equal(.unbend(u$U, b), X, ignore_attr = TRUE)
  h <- 1e-6; num <- log((.bend(X + rep(c(h, 0), each = 500), b)$U[, 1] - u$U[, 1]) / h) +
    log((.bend(X + rep(c(0, h), each = 500), b)$U[, 2] - u$U[, 2]) / h)
  expect_equal(u$jac, num, tolerance = 1e-4)
  expect_gt(b["e", 1], 0.1); expect_lt(abs(b["e", 2]), 0.15)
})

test_that("the value alone is the value that comes with the score", {
  for (K in 1:3) {
    s <- profile_table(30, K, K); en <- .joint_pmm_tree(s$Y, s$tree)$engine
    q <- en$par + 0.1
    expect_equal(en$value(q, en$hyper), en$score(q, en$hyper)$f)
    expect_identical(en$value(q + 200, en$hyper), Inf)
  }
})

test_that("weighted draws reach both ends of the tree signal", {
  tree <- ape::read.tree(text = "((a:1,b:9):9,(c:1,d:1):9,(e:1,f:1):9,(g:1,h:1):9);")
  tables <- list(c(-1, -.5, 0, .5, 1, .5, 2, NA), c(1, -1, 2, -2, 1.5, -1, 0.3, NA))
  for (x in tables) {
    x <- stats::setNames(x, letters[1:8]); tg <- draws_target(x, tree)
    f <- .joint_pmm_tree(matrix(x, dimnames = list(names(x), "a")), tree)
    set.seed(8)
    expect_no_message(d <- .joint_pmm_tree_draws(f, 1500L, sampler = "profile"))
    v <- vapply(d, function(z) z[8, 1], 0)
    expect_lt(abs(mean(v) - tg[["fill"]]), 0.1 * stats::sd(v))
    lam <- 1 / (1 + exp(2 * (attr(d, "par")[, 2] - attr(d, "par")[, 1])))
    expect_equal(mean(lam < 0.5), tg[["low"]], tolerance = 0.06 / tg[["low"]])
    expect_true(attr(d, "sampling")$ok)
    expect_null(attr(d, "sampling")$rhat)
    expect_equal(unname(d[[1]][1:7, 1]), unname(x[1:7]))
  }
})

test_that("weighted draws, their way out and the chains agree", {
  skip_on_cran(); skip_on_covr()
  s <- profile_table(60, 2, 4); f <- .joint_pmm_tree(s$Y, s$tree)
  what <- function(d) t(apply(attr(d, "par"), 1L, function(x) {
    m <- f$engine$mats(x); S <- m$Sp + m$Sr
    c(diag(m$Sp) / diag(S), log(diag(S)), S[1, 2] / sqrt(S[1, 1] * S[2, 2]))
  }))
  expect_identical(eval(formals(.joint_pmm_tree_draws)$sampler)[1L], "chain")
  set.seed(1); a <- what(.joint_pmm_tree_draws(f, 1500L))
  set.seed(2); b <- what(d <- .joint_pmm_tree_draws(f, 1500L, sampler = "profile"))
  expect_identical(attr(d, "sampling")$way, "fitted")
  set.seed(4); w <- what(d <- .joint_pmm_tree_draws(f, 1500L, sampler = "profile", control = list(size = 400L)))
  expect_lt(attr(d, "profile")$khat, 0.7)
  set.seed(3)
  expect_message(d <- .joint_pmm_tree_draws(f, 1500L, sampler = "profile",
                                            control = list(design = "laplace", rounds = 0L, need = Inf)),
                 "not good enough")
  c <- what(d); expect_lt(attr(d, "sampling")$rhat, 1.1)
  for (z in list(b, w, c)) {
    expect_lt(max(abs(colMeans(z) - colMeans(a)) / apply(a, 2, sd)), 0.2)
    expect_lt(max(abs(log(apply(z, 2, sd) / apply(a, 2, sd)))), 0.2)
  }
})

test_that("a pass is taken back when later points fail the check, and a large m does not ask for the impossible", {
  at <- function(v, slope = TRUE) list(lp = -sum(v^2) / 2, g = -v)
  start <- list(v = c(0.1, 0.1), V = diag(2)); i <- 0L; said <- NULL
  true_weights <- .psis_weights
  local_mocked_bindings(.psis_weights = function(lw) {
    i <<- i + 1L; w <- true_weights(lw); w$khat <- said[min(i, length(said))]; w$ess <- 300; w })
  run <- function(k, ...) { i <<- 0L; said <<- k; set.seed(1); .profile_sampler(at, start, 1:2, 20L, rounds = 3L, ...) }
  expect_false(run(c(0.2, 0.9), aim = 800)$ok)
  expect_true(run(c(0.9, 0.2), aim = 800)$ok)
  one <- run(c(0.2, 0.9)); expect_true(one$ok); expect_equal(one$rounds, 0)   # (stops at the first pass when that is enough)
})

test_that("densities kept from earlier rounds give the weights of a full recomputation", {
  # A skewed target, so that the later proposals are bent mixtures.
  at <- function(v, slope = TRUE) list(lp = -sum(exp(v) - v) - (v[1] - v[2])^2, g = 1 - exp(v) - 2 * (v[1] - v[2]) * c(1, -1))
  sample0 <- .mix_sample; unbend0 <- .unbend; density0 <- .mix_density
  mixes <- bends <- list(); rows <- 0
  local_mocked_bindings(
    .mix_sample = function(n, comp) { mixes <<- c(mixes, list(comp)); sample0(n, comp) },
    .unbend = function(U, bend) { bends <<- c(bends, list(bend)); unbend0(U, bend) },
    .mix_density = function(X, comp) { rows <<- rows + nrow(X); density0(X, comp) })
  set.seed(3)
  p <- .profile_sampler(at, list(v = c(0.1, 0.1), V = diag(2)), 1:2, 20L, rounds = 3L, size = 500L, aim = Inf)
  expect_identical(p$rounds, 3L); expect_length(mixes, 4L); expect_identical(nrow(p$v), 2000L)
  expect_false(is.null(bends[[4]]))
  D <- vapply(1:4, function(k) { u <- .bend(p$v, bends[k][[1]]); density0(u$U, mixes[[k]])$log + u$jac }, numeric(2000))
  lp <- apply(p$v, 1, function(v) at(v)$lp); mx <- apply(D, 1, max)
  expect_equal(p$lw, lp - (mx + log(rowMeans(exp(D - mx)))), tolerance = 1e-12)
  # Rows of density: 500 * (1 + 3 + 5 + 7), and at most 2 * (500 + 1000 + 1500) in the refits. All again in each
  # round would be 500 * (1 + 4 + 9 + 16) before any refit.
  expect_lte(rows, 14000)
})

test_that("many draws pass the same check", {
  at <- function(v, slope = TRUE) list(lp = -sum(v^2) / 2, g = -v)
  set.seed(1)
  p <- .profile_sampler(at, list(v = c(0.1, 0.1), V = diag(2)), 1:2, 5000L)
  expect_true(p$ok); expect_gte(p$ess, 1000)
  expect_true(.chains_ok(list(rhat = 1.01, ess = 500), 5000)); expect_false(.chains_ok(list(rhat = 1.01, ess = 300), 5000))
  expect_false(.chains_ok(list(rhat = 1.01, ess = 15), 20))
})
