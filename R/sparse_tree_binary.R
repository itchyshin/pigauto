# Univariate phylogenetic probit with a fixed root and unit marginal
# variance for observation noise. For tip i,
#   P(Y_i = 1 | u_i) = Phi(beta + u_i / sqrt(depth_i)).
# Raw branch increments of u have variance phy_var * branch length.
# The latent effect u / sqrt(depth) therefore has covariance phy_var * R.
#
# For z = (2y - 1) * eta, the log likelihood is log(Phi(z)).
# Its score and negative curvature in eta are s * r and r * (r + z),
# where s = 2y - 1 and r = phi(z) / Phi(z).
.sparse_tree_probit_site <- function(eta, sign_y) {
  z <- sign_y * eta
  log_probability <- stats::pnorm(z, log.p = TRUE)
  ratio <- exp(stats::dnorm(z, log = TRUE) - log_probability)
  shift <- ratio + z

  # In the far left tail r is nearly -z. Use the expansion of r + z
  # directly to avoid catastrophic cancellation in the curvature.
  tail <- z < -20
  if (any(tail)) {
    inverse <- -1 / z[tail]
    square <- inverse^2
    shift[tail] <- inverse * (1 + square * (-2 + square *
      (10 + square * (-74 + 706 * square))))
    ratio[tail] <- -z[tail] + shift[tail]
  }
  list(log_probability = log_probability, gradient = sign_y * ratio,
       weight = pmin(1, pmax(0, ratio * shift)))
}

# Exact expectation of Phi(eta) under the Gaussian Laplace approximation
# to the conditional latent effect, for fixed fitted parameters.
.sparse_tree_probit_predict <- function(latent_mean, latent_variance) {
  stats::pnorm(latent_mean / sqrt(1 + latent_variance))
}

.sparse_tree_binary_mode <- function(topology, y, intercept, phy_var,
                                      variance = FALSE) {
  tips <- seq_len(topology$n_tip)
  observed <- which(!is.na(y))
  sign_y <- 2 * y[observed] - 1
  depth_scale <- topology$sqrt_depth
  observed_depth <- depth_scale[observed]
  edge_variance <- phy_var * topology$edge_length
  if (any(!is.finite(edge_variance) | edge_variance <= 0)) {
    return(NULL)
  }

  log_posterior <- function(mode, log_probability) {
    increment <- mode[topology$child] - mode[topology$parent]
    sum(log_probability) - 0.5 * sum(increment^2 / edge_variance)
  }

  mode <- numeric(topology$n_node)
  precision <- rhs <- numeric(topology$n_tip)
  for (iteration in seq_len(50L)) {
    scaled_mode <- mode[observed] / observed_depth
    site <- .sparse_tree_probit_site(intercept + scaled_mode, sign_y)
    current <- log_posterior(mode, site$log_probability)
    # Translate the likelihood's quadratic approximation into raw
    # tree coordinates. Unobserved tips have zero precision and RHS.
    precision[observed] <- site$weight / observed_depth^2
    rhs[observed] <- (site$gradient + site$weight * scaled_mode) / observed_depth
    if (!is.finite(current) || any(!is.finite(precision)) ||
        any(!is.finite(rhs))) {
      return(NULL)
    }
    update <- .sparse_tree_condition(topology, precision, rhs, phy_var,
                                     variance = FALSE)
    direction <- update$mean - mode
    largest_change <- max(abs(direction[tips] / depth_scale))
    tolerance <- 1e-8 * (1 + max(abs(mode[tips] / depth_scale)))
    if (!is.finite(largest_change)) return(NULL)
    if (largest_change <= tolerance) {
      # The Hessian and the objective refer to the converged iterate.
      # Integrating the Gaussian posterior precision contributes
      # -1/2 log(det(Q_posterior) / det(Q_prior)).
      uncertainty <- if (variance) {
        .sparse_tree_condition(topology, precision, rhs, phy_var)$variance[tips] /
          depth_scale^2
      } else NULL
      log_likelihood <- current - 0.5 * update$log_det_ratio
      if (!is.finite(log_likelihood) ||
          any(!is.finite(uncertainty) | uncertainty < 0)) return(NULL)
      return(list(latent_mean = intercept + mode[tips] / depth_scale,
                  latent_variance = uncertainty,
                  log_likelihood = log_likelihood,
                  iterations = iteration))
    }

    # Damped Newton. Refuse an unconverged mode rather than treating a
    # failed iteration as an evaluated likelihood. The tiny allowance
    # accounts for rounding in a sum over many log-likelihood terms.
    accepted <- FALSE
    step <- 1
    for (backtrack in seq_len(24L)) {
      next_mode <- mode + step * direction
      next_eta <- intercept + next_mode[observed] / observed_depth
      proposed <- log_posterior(
        next_mode, stats::pnorm(sign_y * next_eta, log.p = TRUE)
      )
      if (is.finite(proposed) && proposed >= current - 1e-12 * (1 + abs(current))) {
        mode <- next_mode
        accepted <- TRUE
        break
      }
      step <- step / 2
    }
    if (!accepted) return(NULL)
  }
  NULL
}

# Fit beta and phy_var by maximizing the approximate marginal likelihood.
# Work with beta / sqrt(1 + phy_var), the marginal probit intercept, so the
# intercept has a comparable scale as phylogenetic variance varies. Bounds
# keep the optimization away from numerically degenerate regimes. Report
# which bound was reached, especially for effectively independent traits.
# The prediction variance is for a binary response at fitted parameters.
# Neither the approximation nor this variance propagates parameter
# uncertainty or supplies downstream multiple-imputation draws.
.sparse_tree_binary <- function(topology, y, target_rows = NULL) {
  rows <- .sparse_tree_input(topology, y, target_rows)
  observed <- y[!is.na(y)]
  if (any(!observed %in% c(0, 1))) {
    stop("Binary observations must be coded as 0 or 1.", call. = FALSE)
  }
  predicted <- as.numeric(y[rows])
  missing <- is.na(predicted)
  out <- list(status = "ok", rows = rows, predicted = predicted,
              variance = predicted * (1 - predicted),
              latent_mean = rep(NA_real_, length(rows)),
              latent_variance = rep(NA_real_, length(rows)), parameters = NULL)
  if (!length(observed)) {
    out$status <- "no_observations"
    return(out)
  }
  if (length(unique(observed)) < 2L) {
    out$status <- "one_class"
    return(out)
  }
  if (!any(missing)) return(out)

  # With at most one observed tip in each root-child subtree, observed
  # states are independent with one marginal probit intercept. They
  # cannot identify separate phylogenetic variation. The Laplace
  # approximation alone can introduce spurious curvature in this case.
  subtree_observed <- integer(topology$n_node)
  subtree_observed[seq_len(topology$n_tip)] <- !is.na(y)
  for (i in rev(seq_along(topology$child))) {
    p <- topology$parent[i]
    subtree_observed[p] <- subtree_observed[p] + subtree_observed[topology$child[i]]
  }
  root_branches <- topology$child[topology$parent == topology$root]
  if (all(subtree_observed[root_branches] < 2L)) {
    out$status <- "unidentified_variance_components"
    return(out)
  }

  lower <- c(marginal_intercept = -8, log_phy_var = -12)
  upper <- c(marginal_intercept = 8, log_phy_var = 6)
  start <- c(marginal_intercept = stats::qnorm(mean(observed)), log_phy_var = 0)
  evaluate <- function(theta, variance = FALSE) {
    phy_var <- exp(theta[2L])
    intercept <- theta[1L] * sqrt(1 + phy_var)
    .sparse_tree_binary_mode(topology, y, intercept, phy_var, variance)
  }
  objective <- function(theta) {
    mode <- evaluate(theta)
    if (is.null(mode)) return(1e20)
    -mode$log_likelihood
  }
  optimum <- stats::optim(
    start, objective, method = "L-BFGS-B", lower = lower, upper = upper,
    control = list(maxit = 100L, factr = 1e7, pgtol = 1e-5, ndeps = c(1e-3, 1e-3))
  )
  out$parameters <- list(
    optimizer_convergence = optimum$convergence,
    optimizer_message = optimum$message,
    lower_bounds = lower, upper_bounds = upper
  )
  if (optimum$convergence != 0L || !is.finite(optimum$value)) {
    out$status <- "optimization_failed"
    return(out)
  }
  mode <- evaluate(optimum$par, variance = TRUE)
  if (is.null(mode)) {
    out$status <- "laplace_mode_failed"
    return(out)
  }

  theta <- optimum$par
  phy_var <- unname(exp(theta[2L]))
  probability <- .sparse_tree_probit_predict(mode$latent_mean[rows[missing]],
                                             mode$latent_variance[rows[missing]])
  out$predicted[missing] <- probability
  out$variance[missing] <- probability * (1 - probability)
  out$latent_mean <- mode$latent_mean[rows]
  out$latent_variance <- mode$latent_variance[rows]
  binding <- abs(theta - lower) <= 1e-6 | abs(theta - upper) <= 1e-6
  out$parameters <- c(out$parameters, list(
    intercept = unname(theta[1L]) * sqrt(1 + phy_var),
    phy_var = phy_var, log_likelihood = mode$log_likelihood,
    mode_iterations = mode$iterations, at_bounds = names(theta)[binding]
  ))
  out
}
