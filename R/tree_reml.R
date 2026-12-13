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
  fit <- stats::optim(start, function(x) evaluate(x)$objective,
                     function(x) evaluate(x)$gradient, method="L-BFGS-B",
                     lower=c(rep(-5,length(index)),.0001),
                     upper=c(ifelse(diagonal,3,5),.9999),
                     control=list(maxit=500L,factr=1e7,pgtol=1e-6))
  if (fit$convergence != 0L || !is.finite(fit$value)) {
    stop("Sparse Joint REML did not converge. Inspect trait variation and overlap.")
  }
  out <- evaluate(fit$par,TRUE)
  if (any(!is.finite(out$mu)) || any(!is.finite(out$var)) ||
      any(out$var[is.na(L)]<=0)) stop("Invalid Sparse Joint prediction variance.")
  out$boundary <- any(abs(fit$par[index]) >= 4.9999) ||
    any(fit$par[index][diagonal] >= 2.9999)
  out$evaluations <- unname(fit$counts[1])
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
