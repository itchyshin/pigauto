# The cut points of an ordered trait are fitted, one row per species too.

cuts_table <- function(n = 400L, at = c(-1, 0.2, 0.6, 1.5), signal = 0.9, seed = 1) {
  set.seed(seed); tr <- ape::rcoal(n)
  z <- sqrt(signal) * drop(t(chol(stats::cov2cor(ape::vcv(tr)) + diag(1e-9, n))) %*% rnorm(n)) + sqrt(1 - signal) * rnorm(n)
  list(tree = tr, L = matrix(findInterval(z, at) + 1, n, 1L, dimnames = list(tr$tip.label, "y")))
}
freq_cuts <- function(L, K) qnorm(cumsum(tabulate(L, K))[-K] / sum(!is.na(L)))

test_that("every distance between cut points is at its most likely value", {
  s <- cuts_table(); K <- 5L; ct0 <- freq_cuts(s$L, K)
  f <- .joint_pmm_tree(s$L, s$tree, cuts = list(ct0), par_var = FALSE)
  expect_true(f$converged)
  e <- environment(f$engine$pass); cav <- e$cavity(e$evaluate(f$engine$par)); sdv <- sqrt(cav$v)
  at <- f$cuts[[1]]; expect_equal(at[1], ct0[1]); expect_false(is.unsorted(at, strictly = TRUE))
  ll <- function(g) { ct <- c(-Inf, at[1] + c(0, cumsum(exp(g))), Inf); -sum(log(pnorm((ct[e$u_cls + 1L] - cav$m) / sdv) - pnorm((ct[e$u_cls] - cav$m) / sdv))) }
  top <- optim(log(diff(at)), ll, method = "BFGS", control = list(reltol = 1e-14))$par
  expect_equal(diff(at), exp(top), tolerance = 2e-3)
  # not only one common scale: the ratios of the distances change too
  expect_gt(diff(range(log(diff(at) / diff(ct0)))), 0.01)
})

test_that("with values in two classes nothing is fitted, and an empty class stays empty", {
  s <- cuts_table(120L, c(0, 0.8))
  L <- s$L; L[L == 3] <- NA
  ct <- pmin(pmax(freq_cuts(L, 3L), -8), 8)
  f <- .joint_pmm_tree(L, s$tree, cuts = list(ct), par_var = FALSE)
  expect_equal(f$cuts[[1]], ct)
  s <- cuts_table(200L, c(-0.5, 0.3, 1)); L <- s$L; L[L == 2] <- NA      # class 2 of 4 is never seen
  ct <- freq_cuts(L, 4L) + 1e-6 * 1:3
  f <- .joint_pmm_tree(L, s$tree, cuts = list(ct), par_var = FALSE)
  expect_equal(diff(f$cuts[[1]])[1], 1e-6, tolerance = 1e-3)
  expect_lt(max(f$prob$y[is.na(L), 2]), 1e-5)
})

test_that("the order of the classes can be turned round", {
  s <- cuts_table(150L, c(-0.5, 0.6, 1.2)); L <- s$L; L[1:30] <- NA
  a <- .joint_pmm_tree(L, s$tree, cuts = list(freq_cuts(L, 4L)), par_var = FALSE)
  b <- .joint_pmm_tree(5 - L, s$tree, cuts = list(freq_cuts(5 - L, 4L)), par_var = FALSE)
  expect_equal(unname(a$prob$y), unname(b$prob$y[, 4:1]), tolerance = 2e-3)
  expect_equal(a$lambda, b$lambda, tolerance = 2e-3)
})

test_that("lambda of an ordered trait is not too low", {
  skip_on_cran()
  at <- vapply(1:12, function(i) { s <- cuts_table(300L, c(-0.3, 0.5), 0.7, i); .joint_pmm_tree(s$L, s$tree, cuts = list(freq_cuts(s$L, 3L)), par_var = FALSE)$lambda[[1]] }, 0)
  expect_gt(mean(at), 0.58); expect_lt(mean(at), 0.82)
})
