# Independent trait vectors on branches, correlated by Sigma. The terminal
# variance and depth normalization match tree_reml_cpp on non-ultrametric trees.
.sparse_simulate <- function(top, Sigma, lambda, innovations = NULL) {
  n <- top$n_tip
  k <- ncol(Sigma)
  b <- top$child
  v <- lambda * top$edge_length
  tip <- b <= n
  v[tip] <- v[tip] + (1 - lambda) * top$sqrt_depth[b[tip]]^2
  if (is.null(innovations)) {
    innovations <- matrix(stats::rnorm(length(b) * k), length(b), k)
  }
  increment <- sqrt(v) * (innovations %*% chol(Sigma))
  state <- matrix(0, top$n_node, k)
  for (e in seq_along(b)) {
    state[b[e], ] <- state[top$parent[e], ] + increment[e, ]
  }
  state[seq_len(n), , drop = FALSE] / top$sqrt_depth
}

# Universal kriging adjustment. If P predicts missing cells from observed
# cells, return P y_obs + (z_mis - P z_obs). Using the GLS intercept in P
# integrates mean uncertainty and keeps dependence across species and traits.
.sparse_adjust <- function(y, top, Sigma, lambda, z) {
  corrected <- tree_reml_cpp(y - z, t(chol(Sigma)), top$parent, top$child,
                             top$edge_length, top$sqrt_depth, lambda, TRUE)
  out <- y
  missing <- is.na(y)
  out[missing] <- z[missing] + corrected$mu[missing]
  out
}

.sparse_refit <- function(y, top, i, fit = .tree_reml) {
  tryCatch({
    model <- fit(y, top)
    if (model$boundary) stop("trait covariance reached a numerical bound")
    model
  }, error = function(e) {
    stop("Sparse Joint bootstrap refit ", i, " failed: ", conditionMessage(e),
         ". No completed datasets returned.", call. = FALSE)
  })
}

.sparse_reml_draws <- function(y, binary, top, m, ix, verbose, refit, base = NULL) {
  # Continuous traits have already been standardized by .sparse_mi().
  # Match the binary score convention of .sparse_joint_fit().
  prevalence <- colMeans(y, na.rm = TRUE)
  if (any(binary)) y[, binary] <- scale(y[, binary, drop = FALSE])
  if (is.null(base)) base <- .tree_reml(y, top)
  if (base$boundary) stop("Sparse Joint trait covariance reached a numerical bound.")
  missing <- is.na(y)
  decode <- which(binary & colSums(missing) > 0)
  draws <- vector("list", m)
  lambda <- numeric(m)
  for (i in seq_len(m)) {
    model <- base
    if (refit) {
      if (verbose) message("Sparse Joint bootstrap refit ", i, " of ", m)
      # Simulate the fitted Gaussian working model, then reapply the input
      # mask. Re-thresholding binary scores here would attenuate signal twice.
      sim <- sweep(.sparse_simulate(top, base$Sigma, base$lambda), 2, base$beta, "+")
      sim[missing] <- NA_real_
      model <- .sparse_refit(sim, top, i)
    }
    lambda[i] <- model$lambda
    S <- model$Sigma
    z <- .sparse_simulate(top, S, lambda[i])
    d <- .sparse_adjust(y, top, S, lambda[i], z)
    if (length(decode)) {
      # Use the intercept from the original observations for this covariance.
      beta <- if (!refit) base$beta else tree_reml_cpp(y, t(chol(S)), top$parent, top$child, top$edge_length,
                            top$sqrt_depth, lambda[i], FALSE)$beta
      for (j in decode) {
        rows <- missing[, j]
        a <- stats::qnorm(prevalence[j])
        r <- stats::dnorm(a) / sqrt(prevalence[j] * (1 - prevalence[j]))
        # A noisy threshold gives the marginal .tree_binary_probability().
        d[rows, j] <- a + r * (d[rows, j] - beta[j]) / sqrt(S[j,j]) +
          sqrt(1 - r^2) * stats::rnorm(sum(rows))
      }
    }
    if (!all(is.finite(d))) stop("Non-finite REML draw ", i, ".")
    draws[[i]] <- d[ix, , drop = FALSE]
  }
  list(draws = draws, lambda = base$lambda,
       refits = if (refit) data.frame(lambda = lambda,
                           at_bound = lambda <= .0001 | lambda >= .9999))
}
