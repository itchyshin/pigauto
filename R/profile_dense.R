# Dense evaluation of the joint profile model. This opt-in Classic route
# differs from the default Classic single-pass covariance estimator.
.profile_dense_R <- function(top) {
  # Working-space preflight for explicit dense matrices. No engine switch.
  if (12 * 8 * as.double(top$n_tip)^2 > 1024^3) {
    stop("Classic profile would exceed the 1 GiB dense workspace estimate. ",
         "Use engine = 'sparse_joint' for a large tree.")
  }
  ids <- top$tree$tip.label
  stats::cov2cor(ape::vcv(top$tree)[ids, ids, drop = FALSE])
}

.profile_dense_at <- function(lambda, x, pairs, R) {
  K <- lambda * R
  diag(K) <- 1
  # Restricted determinant and centered GLS scatter, one intercept per trait.
  stats_at <- function(z) {
    use <- is.finite(z[, 1])
    U <- chol(K[use, use, drop = FALSE])
    H <- forwardsolve(t(U), cbind(1, z[use, , drop = FALSE]))
    h <- H[, 1]
    Z <- H[, -1, drop = FALSE]
    g <- sum(h^2)
    list(logdet = 2 * sum(log(diag(U))) + log(g),
         scatter = crossprod(Z - h %*% (crossprod(h, Z) / g)))
  }
  x_fit <- stats_at(x)
  y_fit <- stats_at(pairs)
  sx <- x_fit$scatter[1, 1]
  G <- y_fit$scatter
  dx <- nrow(x) - 1
  dy <- sum(is.finite(pairs[, 2])) - 1
  marginal_nll <- .5 * (x_fit$logdet + dx * log(2 * pi) + sx)
  joint_nll <- y_fit$logdet + dy * log(2 * pi) + .5 * sum(diag(G))
  .joint_profile_stats(dx, dy, sx, G, marginal_nll, joint_nll)
}

# Joint universal kriging after conditioning Y on the complete predictor X.
# For the simulated residual the same fitted GLS intercept is subtracted.
.profile_dense_adjust <- function(y, R, lambda, slope, sim) {
  obs <- is.finite(y[, 1])
  K <- lambda * R
  diag(K) <- 1
  U <- chol(K[obs, obs, drop = FALSE])
  e <- y - sim
  e <- e[, 1] - slope * e[, 2]
  W <- backsolve(U, forwardsolve(t(U), cbind(1, e[obs])))
  alpha <- sum(W[, 2]) / sum(W[, 1])
  y[!obs, 1] <- sim[!obs, 1] + slope * (y[!obs, 2] - sim[!obs, 2]) +
    alpha + drop(K[!obs, obs, drop = FALSE] %*% (W[, 2] - alpha * W[, 1]))
  y
}

.profile_dense_mode <- function(z, R) {
  pairs <- z[, 2:1, drop = FALSE]
  pairs[is.na(z[, 1]), 1] <- NA_real_
  at <- function(lambda) .profile_dense_at(lambda, z[, 2, drop = FALSE], pairs, R)
  nodes <- c(.0001, seq(.1, .9, .1), .95, .98, .99, .995, .999, .9999)
  objective <- function(lambda) unname(at(lambda)[["nll"]])
  values <- vapply(nodes, objective, numeric(1))
  modes <- which(values <= c(Inf, head(values, -1L)) &
                   values <= c(tail(values, -1L), Inf))
  candidates <- vapply(modes, function(i) {
    fit <- stats::optimize(objective, nodes[c(max(1L, i - 1L),
                                              min(length(nodes), i + 1L))], tol = 1e-9)
    if (fit$objective < values[i]) fit$minimum else nodes[i]
  }, numeric(1))
  lambda <- candidates[which.min(vapply(candidates, objective, numeric(1)))]
  pars <- at(lambda)
  vx <- exp(2 * pars[["log_x"]])
  slope <- pars[["slope"]]
  ve <- exp(2 * pars[["log_error"]])
  list(lambda = lambda, slope = slope, ve = ve,
       Sigma = matrix(c(ve + slope^2 * vx, slope * vx, slope * vx, vx), 2L))
}

.profile_dense_reml <- function(y, top, m, ix, refit, analytic, base = NULL) {
  order <- c(which(colSums(is.na(y)) > 0), which(colSums(is.na(y)) == 0))
  z <- y[, order, drop = FALSE]
  R <- .profile_dense_R(top)
  if (is.null(base)) base <- .profile_dense_mode(z, R)
  missing <- is.na(z[, 1])
  if (analytic) {
    K <- base$lambda * R
    diag(K) <- 1
    U <- chol(K[!missing, !missing, drop = FALSE])
    H <- forwardsolve(t(U), K[!missing, missing, drop = FALSE])
    h <- forwardsolve(t(U), rep(1, sum(!missing)))
    variance <- base$ve * (1 - colSums(H^2) +
                             (1 - drop(crossprod(h, H)))^2 / sum(h^2))
    sd <- matrix(0, nrow(z), 2L)
    sd[missing, 1] <- sqrt(variance)
    mu <- .profile_dense_adjust(z, R, base$lambda, base$slope, matrix(0, nrow(z), 2L))
    return(list(draws = list(mu[ix, order, drop = FALSE]),
                sd = sd[ix, order, drop = FALSE], lambda = base$lambda, base = base))
  }
  draws <- vector("list", m)
  lambda <- numeric(m)
  for (i in seq_len(m)) {
    model <- base
    if (refit) {
      sim <- .sparse_simulate(top, base$Sigma, base$lambda)
      sim[missing, 1] <- NA_real_
      model <- .profile_dense_mode(sim, R)
    }
    lambda[i] <- model$lambda
    sim <- .sparse_simulate(top, model$Sigma, model$lambda)
    d <- .profile_dense_adjust(z, R, model$lambda, model$slope, sim)
    draws[[i]] <- d[ix, order, drop = FALSE]
  }
  list(draws = draws, lambda = base$lambda,
       refits = if (refit) data.frame(lambda = lambda,
                          at_bound = lambda <= .0001 | lambda >= .9999))
}
