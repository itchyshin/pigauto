#' @useDynLib pigauto, .registration = TRUE
#' @importFrom Rcpp evalCpp
NULL

# Direct restricted likelihood on observed cells. The small Cholesky block
# is parameterized by log diagonal and unconstrained off-diagonal entries.
.tree_reml <- function(L, top) {
  k <- ncol(L)
  lower <- lower.tri(diag(k), diag = TRUE)
  diagonal <- diag(k)[lower] == 1
  index <- seq_along(diagonal)
  start <- c(rep(0,length(index)), .5)
  scale <- sum(is.finite(L))
  previous <- cached <- NULL
  evaluate <- function(par, predict = FALSE) {
    if (!predict && identical(previous,par)) return(cached)
    A <- matrix(0, k, k)
    a <- par[index]
    a[diagonal] <- exp(a[diagonal])
    A[lower] <- a
    lambda <- par[length(par)]
    ans <- tree_reml_cpp(L,A,top$parent,top$child,top$edge_length,
                         top$sqrt_depth,lambda,predict)
    g <- ans$grad[lower]
    g[diagonal] <- g[diagonal] * a[diagonal]
    ans$gradient <- c(g,ans$lambda_grad)/scale
    ans$objective <- ans$nll/scale
    ans$Sigma <- tcrossprod(A)
    ans$lambda <- lambda
    previous <<- par
    cached <<- ans
    ans
  }
  lower_bound <- c(rep(-5, length(index)), .0001)
  upper_bound <- c(ifelse(diagonal, 3, 5), .9999)
  solve_joint <- function(initial, refine = FALSE) {
    fit <- stats::optim(initial, function(x) evaluate(x)$objective,
                        function(x) evaluate(x)$gradient, method = "L-BFGS-B",
                        lower = lower_bound, upper = upper_bound,
                        control = list(maxit = 500L,
                                       factr = if (refine) 1e3 else 1e7,
                                       pgtol = if (refine) 1e-8 else 1e-6))
    converged <- fit$convergence == 0L
    # A strict inward restart can encounter line-search precision at a
    # constrained stationary endpoint. Check the actual projected score
    # before treating that restart as a candidate.
    at_lambda_limit <- tail(fit$par, 1L) %in% c(.0001, .9999)
    if (refine && fit$convergence == 52L && at_lambda_limit &&
        is.finite(fit$value)) {
      score <- evaluate(fit$par)$gradient
      score[fit$par == lower_bound & score > 0] <- 0
      score[fit$par == upper_bound & score < 0] <- 0
      converged <- all(is.finite(score)) && max(abs(score)) <= 1e-7
    }
    if (!converged || !is.finite(fit$value)) {
      # A failed inward restart is only a search for a better interior mode.
      # Mark it as never better so the converged first fit is kept.
      if (refine) {
        fit$value <- Inf
        return(fit)
      }
      stop("Sparse Joint REML did not converge. Inspect trait variation and overlap.")
    }
    fit
  }
  fit <- solve_joint(start)
  evaluations <- fit$counts[1]
  # An outward score at an endpoint need not rule out a better interior
  # mode. Refit all covariance parameters jointly from two inward starts.
  # Retain a genuine boundary solution on a numerical tie.
  lambda <- fit$par[length(start)]
  if (lambda <= .0001001 || lambda >= .9998999) {
    initial <- fit$par
    for (distance in c(.01, .1)) {
      initial[length(start)] <- if (lambda < .5) distance else 1 - distance
      candidate <- solve_joint(initial, refine = TRUE)
      evaluations <- evaluations + candidate$counts[1]
      if ((fit$value - candidate$value) * scale > 1e-8) fit <- candidate
    }
  }
  out <- evaluate(fit$par,TRUE)
  if (any(!is.finite(out$mu)) || any(!is.finite(out$var)) ||
      any(out$var[is.na(L)]<=0)) stop("Invalid Sparse Joint prediction variance.")
  out$boundary <- any(abs(fit$par[index]) >= 4.9999) ||
    any(fit$par[index][diagonal] >= 2.9999)
  out$evaluations <- unname(evaluations)
  out
}

# Binary observations are standardized conditional liability scores.
# Their correlation with a standard normal liability is phi(z)/sqrt(pq).
# Map the predicted standardized score back through the threshold,
# retaining the unexplained variance and the observed training prevalence.
.tree_binary_probability <- function(mu, variance, beta, sigma2, prevalence) {
  z <- stats::qnorm(prevalence)
  r <- stats::dnorm(z)/sqrt(prevalence*(1-prevalence))
  stats::pnorm((z + r*(mu-beta)/sqrt(sigma2)) /
                 sqrt(1-r^2+r^2*variance/sigma2))
}
