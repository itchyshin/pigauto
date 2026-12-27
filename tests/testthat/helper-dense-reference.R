# The older model's one-trait steps from the n x n table R = phylo_cor_matrix(tree), as the package made them before
# it worked along the tree. Reference for test-tree-kernel.R; the package does not use this code.

.dense_at <- function(y, R, lambda, nugget) {
  o <- which(!is.na(y)); n_o <- length(o)
  Rl <- lambda * R; diag(Rl) <- 1
  L <- chol(Rl[o, o] + diag(nugget, n_o))
  inv <- function(b) backsolve(L, forwardsolve(t(L), b))
  a <- inv(rep(1, n_o)); mean <- sum(inv(y[o])) / sum(a)
  e <- y[o] - mean; s2 <- sum(e * inv(e)) / (n_o - 1)
  list(o = o, L = L, inv = inv, a = a, mean = mean, e = e, s2 = s2, Rl = Rl)
}

# Fills and standard errors at a fixed lambda.
.dense_fill <- function(y, R, lambda, nugget) {
  d <- .dense_at(y, R, lambda, nugget); m <- which(is.na(y))
  h <- colSums(forwardsolve(t(d$L), t(d$Rl[m, d$o, drop = FALSE]))^2)
  mu <- y; mu[m] <- d$mean + drop(d$Rl[m, d$o, drop = FALSE] %*% d$inv(d$e))
  se <- 0 * replace(y, m, 0); se[m] <- sqrt(d$s2 * pmax(1 - h, 0))
  list(mu = mu, se = se)
}

# Restricted likelihood without its constants, by Cholesky.
.dense_nll <- function(y, R, lambda, nugget) {
  d <- .dense_at(y, R, lambda, nugget)
  0.5 * ((length(d$o) - 1) * log(d$s2) + 2 * sum(log(diag(d$L))) + log(sum(d$a)))
}
