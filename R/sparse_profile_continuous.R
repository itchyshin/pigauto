# Experimental continuous profile. Fixed-lambda log-Cholesky fits and conditional observed curvature.
.sparse_profile_engine <- function(y, t) {
  k <- ncol(y)
  lt <- lower.tri(diag(k), diag = TRUE)
  d <- diag(k)[lt] == 1
  if (k < 2 || any(colSums(!is.na(y)) < 10) || any(!is.finite(y[!is.na(y)]))) stop("Profile needs at least ten finite values for every trait.")
  lo <- rep(-5, sum(lt))
  hi <- ifelse(d, 3, 5)
  mat <- function(a) {
    L <- matrix(0, k, k)
    a[d] <- exp(a[d])
    L[lt] <- a
    L
  }
  vec <- function(S) {
    a <- t(chol(S))[lt]
    a[d] <- log(a[d])
    a
  }
  calls <- retry <- 0L
  eval <- function(a, l, pr = FALSE) {
    L <- mat(a)
    z <- tree_reml_cpp(y, L, t$parent, t$child, t$edge_length, t$sqrt_depth, l, pr)
    calls <<- calls + 1L
    g <- z$grad[lt]
    g[d] <- g[d] * exp(a[d])
    z$g <- g
    z
  }
  at <- function(l, start) {
    prev <- res <- NULL
    obj <- function(a) {
      if (!identical(a, prev)) {
        res <<- eval(a, l)
        prev <<- a
      }
      res
    }
    scale <- sum(!is.na(y))
    fit <- stats::optim(start, function(a) obj(a)$nll / scale, function(a) obj(a)$g / scale, method = "L-BFGS-B", lower = lo, upper = hi, control = list(factr = 1e3, pgtol = 1e-8, maxit = 250))
    if (fit$convergence != 0 || !is.finite(fit$value) || max(abs(obj(fit$par)$g)) / scale > 1e-5) {
      retry <<- retry + 1L
      r <- stats::nlminb(fit$par, function(a) obj(a)$nll / scale, function(a) obj(a)$g / scale, lower = lo, upper = hi, control = list(rel.tol = 1e-11))
      if (r$convergence != 0 || !is.finite(r$objective) || max(abs(obj(r$par)$g)) / scale > 1e-5) stop("Conditional profile optimization failed.")
      fit$par <- r$par
      fit$value <- r$objective
    }
    if (any(fit$par < lo + 1e-4 | fit$par > hi - 1e-4)) stop("Profile covariance reached a numerical limit.")
    list(a = fit$par, nll = fit$value * scale)
  }
  # Differentiate the unscaled score at fixed lambda for the conditional information.
  hess <- function(a, l) {
    H <- vapply(seq_along(a), function(j) {
      b <- a
      b[j] <- b[j] + 1e-4
      u <- eval(b, l)$g
      b[j] <- a[j] - 1e-4
      (u - eval(b, l)$g) / 2e-4
    }, numeric(length(a)))
    if (max(abs(H - t(H))) > 1e-5 * max(abs(H)) || rcond(H) < 1e-8) stop("Unreliable profile curvature.")
    H <- (H + t(H)) / 2
    chol(H)
    H
  }
  list(at = at, mat = mat, vec = vec, eval = eval, hess = hess, count = function() calls, retries = function() retry)
}
.sparse_profile_continuous <- function(y, t, m, ix) {
  f <- .tree_reml(y, t)
  if (f$boundary) stop("mode covariance limit")
  E <- .sparse_profile_engine(y, t)
  start <- E$vec(f$Sigma)
  center <- E$at(f$lambda, start)
  grid <- function(n) {
    # Quadratic change of variable from each side to concentrate nodes near the MLE
    u <- .sparse_profile_nodes(0, 1, n)
    g <- do.call(rbind, lapply(c(.0001, .9999) - f$lambda, function(span) {
      if (span != 0) cbind(l = f$lambda + span * u[, 1]^2, w = abs(span) * 2 * u[, 1] * u[, 2])
    }))
    l <- g[, 1]
    a <- center$a
    v <- numeric(length(l))
    A <- matrix(0, length(a), length(l))
    for (j in order(l)) {
      if (l[j] < .0001 || l[j] > .9999) stop("lambda bounds")
      z <- E$at(l[j], a)
      v[j] <- z$nll
      a <- A[, j] <- z$a
    }
    if (min(v) < center$nll - .001) stop("Profile found a better mode than joint REML.")
    if (any(!is.finite(v)) || diff(range(v)) < 1e-8) stop("Cannot identify lambda on this tree.")
    w <- g[, 2] * exp(min(v) - v)
    w <- w / sum(w)
    mom <- as.vector(rbind(l, l^2, A, A^2) %*% w)
    list(w = w, A = A, l = l, mom = mom)
  }
  coarse <- grid(12L)
  for (n in c(24L, 48L, 96L)) {
    g <- grid(n)
    err <- max(abs(g$mom - coarse$mom))
    ok <- is.finite(err) && err < 2e-5 && sum(g$w^2) < 1 / 3
    if (ok) break
    coarse <- g
  }
  if (!ok) stop("Profile quadrature did not stabilize.")
  # Compute curvature once per sampled node and solve R x = z for precision R^T R.
  ind <- sample.int(length(g$l), m, replace = TRUE, prob = g$w)
  A <- g$A[, ind, drop = FALSE]
  for (j in unique(ind)) {
    I <- which(ind == j)
    R <- chol(E$hess(g$A[, j], g$l[j]))
    A[, I] <- A[, I, drop = FALSE] + backsolve(R, matrix(stats::rnorm(nrow(A) * length(I)), nrow(A)))
  }
  draws <- lapply(seq_len(m), function(i) {
    S <- tcrossprod(E$mat(A[, i]))
    l <- g$l[ind[i]]
    if (!all(is.finite(S)) || rcond(S) < 1e-10) stop("Singular profile draw covariance.")
    .sparse_adjust(y, t, S, l, .sparse_simulate(t, S, l))[ix, , drop = FALSE]
  })
  list(draws = draws, diagnostics = list(lambda_mode = f$lambda, lambda_mean = g$mom[1], at_bound = f$lambda %in% c(.0001, .9999), nodes = length(g$w), grid_error = err, calls = E$count(), retries = E$retries()))
}
