# Extracted from test-issue379-shift.R:781

# prequel ----------------------------------------------------------------------
sim379 <- function(n, lam, rho, seed, mar = TRUE) {
  set.seed(seed)
  tree <- ape::rphylo(n, 1, 0)
  C0 <- stats::cov2cor(ape::vcv(tree))
  half <- function(l) { R <- l * C0; diag(R) <- 1; t(chol(R)) }
  z <- matrix(stats::rnorm(2 * n), n)
  y1 <- drop(half(lam[1]) %*% z[, 1])
  y2 <- drop(half(lam[2]) %*% (rho * z[, 1] + sqrt(1 - rho^2) * z[, 2]))
  miss <- if (mar) stats::runif(n) < stats::plogis(-0.4 + 2 * y1) else stats::runif(n) < 0.3
  d <- data.frame(y1 = y1, y2 = y2, row.names = tree$tip.label)
  d$y2[miss] <- NA
  list(d = d, tree = tree, miss = miss, truth = y2, R = C0)
}
local_shift_opts <- function(..., .env = parent.frame()) {
  withr::local_options(list(pigauto.mar_shift = NULL, pigauto.joint_model = NULL,
                            pigauto.route_margin_se = NULL,
                            pigauto.route_curve_guard = NULL), .local_envir = .env)
  withr::local_options(list(...), .local_envir = .env)
}
dense379 <- function(Y, R, Sp, Se) {
  n <- nrow(Y); K <- ncol(Y)
  o <- which(!is.na(Y)); m <- which(is.na(Y))
  V <- kronecker(Sp, R) + kronecker(Se, diag(n))
  X <- kronecker(diag(K), rep(1, n))
  Vi <- solve(V[o, o]); Vb <- solve(crossprod(X[o, ], Vi %*% X[o, ]))
  beta <- drop(Vb %*% crossprod(X[o, ], Vi %*% Y[o]))
  W <- V[m, o] %*% Vi; D <- X[m, ] - W %*% X[o, ]
  list(beta = beta, mu = drop(X[m, ] %*% beta + W %*% (Y[o] - X[o, ] %*% beta)),
       cov = V[m, m] - W %*% V[o, m] + D %*% Vb %*% t(D))
}
sim379mix <- function(n, seed) {
  set.seed(seed)
  tree <- ape::rphylo(n, 1, 0)
  R <- stats::cov2cor(ape::vcv(tree))
  Cp <- matrix(c(1, .6, .5, .6, 1, .4, .5, .4, 1), 3)
  Ce <- matrix(c(1, .5, -.3, .5, 1, .2, -.3, .2, 1), 3)
  lam <- c(.3, .7, .5)
  Z <- t(chol(R)) %*% matrix(stats::rnorm(n * 3), n) %*% chol(Cp * tcrossprod(sqrt(lam))) +
    matrix(stats::rnorm(n * 3), n) %*% chol(Ce * tcrossprod(sqrt(1 - lam)))
  L <- cbind(x = Z[, 1], b = (Z[, 2] > 0.3) + 1, o = findInterval(Z[, 3], c(-0.8, 0, 0.9)) + 1)
  rownames(L) <- tree$tip.label
  hid <- matrix(stats::runif(n * 3) < 0.25, n, 3)
  truth <- L; L[hid] <- NA
  cuts <- list(NULL, 0, stats::qnorm(cumsum(table(factor(L[, 3], 1:4))) / sum(!is.na(L[, 3])))[1:3])
  list(L = L, truth = truth, hid = hid, tree = tree, cuts = cuts, R = R)
}
mix379 <- function(seed, n = 200) {
  set.seed(seed)
  tree <- ape::rcoal(n)
  tree$edge.length <- tree$edge.length / max(ape::node.depth.edgelength(tree))
  list(tree = tree, C = t(chol(ape::vcv(tree))), n = n)
}
lv379 <- function(k, K) factor(paste0("L", k), levels = paste0("L", seq_len(K)))
imp379 <- function(d, tree, ...) {
  suppressWarnings(suppressMessages(impute(d, tree, verbose = FALSE, seed = 1, ...)))
}

# test -------------------------------------------------------------------------
skip_on_cran()
set.seed(95)
n <- 70
tree <- ape::rcoal(n)
ch <- t(chol(stats::cov2cor(ape::vcv(tree))))
a <- sqrt(0.5) * drop(ch %*% rnorm(n)) + sqrt(0.5) * rnorm(n)
b <- 0.7 * a + 0.7 * rnorm(n)
d <- data.frame(a = a, b = b,
                  g = factor(ifelse(a + rnorm(n) > 0, "yes", "no")),
                  k = factor(c("u", "v", "w")[1 + (b > -0.4) + (b > 0.4)]),
                  row.names = tree$tip.label)
d$a[1:12] <- NA
d$b[8:20] <- NA
d$g[15:30] <- NA
d$k[25:40] <- NA
withr::local_options(pigauto.joint_model = "two_part")
run <- function(seed) suppressWarnings(
    impute(d, tree, gnn = FALSE, seed = seed, verbose = FALSE, log_transform = FALSE))
r1 <- run(1L)
r2 <- run(2024L)
expect_identical(r1$completed, r2$completed)
expect_identical(r1$prediction$probabilities, r2$prediction$probabilities)
expect_identical(r1$baseline$mu, r2$baseline$mu)
