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
