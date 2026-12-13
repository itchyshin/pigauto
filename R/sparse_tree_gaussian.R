# One Gaussian trait on a normalized Brownian tree. At a fixed lambda,
# Var(y) = total_var * [lambda * R + (1 - lambda) * I], where R is the
# correlation corresponding to the tree's Brownian covariance. Work at
# unit total_var and profile it after estimating the intercept by GLS.
.sparse_tree_gaussian_at <- function(topology, y, rows, lambda,
                                     total_var = NULL, mu = NULL) {
  observed <- which(!is.na(y))
  df <- length(observed) - 1L
  offset <- mean(y[observed])
  nugget <- 1 - lambda
  depth <- topology$sqrt_depth
  site_precision <- numeric(length(y))
  site_precision[observed] <- 1 / (nugget * depth[observed]^2)
  site_rhs <- matrix(0, length(y), 2L)
  response <- cbind(y[observed] - offset, 1)
  site_rhs[observed, ] <- response * (depth[observed] * site_precision[observed])

  conditioned <- .sparse_tree_condition(topology, site_precision, site_rhs, lambda,
                                          variance = length(rows) > 0L)
  node_mean <- conditioned$mean

  # The quadratic form x'V^-1 x equals the penalized Gaussian energy at
  # the conditional node means. Computing both energies avoids subtracting
  # nearly equal numbers when the observation nugget is small.
  residual <- (response - node_mean[observed, , drop = FALSE] / depth[observed]) /
    sqrt(nugget)
  branch <- if (lambda > 0) {
    (node_mean[topology$child, , drop = FALSE] -
       node_mean[topology$parent, , drop = FALSE]) /
      sqrt(lambda * topology$edge_length)
  } else {
    matrix(numeric(), nrow = 0L, ncol = 2L)
  }
  information <- sum(residual[, 2L]^2) + sum(branch[, 2L]^2)
  estimate_mean <- is.null(mu)
  shift <- if (estimate_mean) {
    (sum(residual[, 1L] * residual[, 2L]) +
       sum(branch[, 1L] * branch[, 2L])) / information
  } else {
    mu - offset
  }
  sum_squares <- sum((residual[, 1L] - shift * residual[, 2L])^2) +
    sum((branch[, 1L] - shift * branch[, 2L])^2)
  if (is.null(total_var)) total_var <- sum_squares / df
  mean <- offset + shift
  log_det <- length(observed) * log(nugget) + conditioned$log_det_ratio
  loglik <- -0.5 * (df * log(2 * pi * total_var) +
    sum_squares / total_var + log_det + log(information))

  if (!length(rows)) {
    return(list(loglik = loglik, mean = mean, total_var = total_var))
  }
  intercept_coefficient <- 1 - node_mean[rows, 2L] / depth[rows]
  predicted <- offset + node_mean[rows, 1L] / depth[rows] +
    shift * intercept_coefficient
  variance <- conditioned$variance[rows] / depth[rows]^2 + nugget
  if (estimate_mean) {
    variance <- variance + intercept_coefficient^2 / information
  }
  list(loglik = loglik, mean = mean, total_var = total_var,
       predicted = predicted, variance = total_var * variance)
}

# Local internal REML pilot. The upper lambda cap preserves a positive
# observation nugget and is reported explicitly. Intervals concern a future
# measurement at a missing tip, with GLS intercept uncertainty and treating
# the estimated variance components as fixed.
.sparse_tree_gaussian <- function(topology, y, target_rows = NULL) {
  rows <- .sparse_tree_input(topology, y, target_rows)
  y <- as.numeric(y)
  available <- !is.na(y[rows])
  result <- list(status = "not_needed", rows = rows, predicted = y[rows],
                 variance = ifelse(available, 0, NA_real_), parameters = NULL,
                 reml_loglik = NA_real_, boundary = NA_character_)
  missing <- rows[!available]
  if (!length(missing)) return(result)

  observed <- y[!is.na(y)]
  if (length(observed) < 3L) {
    result$status <- "insufficient_observations"
    return(result)
  }
  if (all(observed == observed[1L])) {
    result$status <- "constant_observations"
    return(result)
  }

  upper <- 1 - 1e-6
  grid <- seq(0, upper, length.out = 9L)
  objective <- function(lambda) {
    .sparse_tree_gaussian_at(topology, y, integer(), lambda)$loglik
  }
  scores <- vapply(grid, objective, numeric(1))
  if (any(!is.finite(scores))) {
    result$status <- "numerical_failure"
    return(result)
  }
  # A flat profile can occur on a star tree or when the observed tips
  # do not contain informative off-diagonal correlations.
  if (diff(range(scores)) < 1e-8) {
    result$status <- "unidentified_variance_components"
    return(result)
  }

  # Locate promising brackets before refinement so the whole profile is
  # not assumed unimodal. Include exact endpoints among the candidates.
  from_left <- c(-Inf, scores[-length(scores)])
  from_right <- c(scores[-1L], -Inf)
  peaks <- which(scores >= from_left & scores >= from_right)
  best <- which.max(scores)
  lambda <- grid[best]
  score <- scores[best]
  for (i in peaks) {
    bracket <- grid[c(max(1L, i - 1L), min(length(grid), i + 1L))]
    refined <- stats::optimize(objective, bracket, maximum = TRUE, tol = 1e-9)
    if (refined$objective > score + 1e-10) {
      lambda <- refined$maximum
      score <- refined$objective
    }
  }
  fitted <- .sparse_tree_gaussian_at(topology, y, missing, lambda)
  if (any(!is.finite(fitted$predicted)) || any(!is.finite(fitted$variance)) ||
      any(fitted$variance <= 0)) {
    result$status <- "numerical_failure"
    return(result)
  }

  result$status <- "ok"
  result$predicted[!available] <- fitted$predicted
  result$variance[!available] <- fitted$variance
  result$parameters <- c(mean = fitted$mean, phy_var = fitted$total_var * lambda,
                          residual_var = fitted$total_var * (1 - lambda),
                          lambda = lambda, total_var = fitted$total_var)
  result$reml_loglik <- fitted$loglik
  result$boundary <- if (lambda == 0) "lambda_zero" else if (lambda == upper) {
    "lambda_upper_cap"
  } else {
    "interior"
  }
  result
}
