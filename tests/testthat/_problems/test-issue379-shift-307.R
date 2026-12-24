# Extracted from test-issue379-shift.R:307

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

# test -------------------------------------------------------------------------
skip_on_cran()
mk <- function(seed, n, C) {
    set.seed(seed); K <- ncol(C)
    tree <- ape::rcoal(n); ch <- t(chol(stats::cov2cor(ape::vcv(tree))))
    Z <- sqrt(0.5) * ch %*% matrix(rnorm(n * K), n) %*% chol(C) +
      sqrt(0.5) * matrix(rnorm(n * K), n) %*% chol(C)
    L <- Z; L[runif(n * K) < 0.3] <- NA
    dimnames(L) <- list(tree$tip.label, paste0("t", seq_len(K)))
    list(L = L, tree = tree, Z = Z)
  }
err <- function(f, g) sqrt(mean((f$mu - g$Z)[is.na(g$L)]^2))
g <- mk(71, 100, diag(6))
f <- .joint_pmm_tree(g$L, g$tree)
f0 <- .joint_pmm_tree(g$L, g$tree, shrink = FALSE)
expect_lt(f$prior$total[["m"]], 0.15)
expect_lt(f$prior$total[["tau"]], 0.15)
expect_lt(err(f, g), err(f0, g))
expect_lt(max(abs(stats::cov2cor(f$Sigma_phy + f$Sigma_res)[upper.tri(diag(6))])), 0.1)
