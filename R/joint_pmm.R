# Joint route with a tree part and a non-tree part per trait (issue 379).
#
# The exact route conditions on vec(L) ~ MVN(mu, Sigma %x% R(lambda)) with ONE
# lambda for all traits. When traits differ in tree signal that model is wrong,
# and the automatic route choice then prefers the per-column route, which
# ignores the other traits and is shifted when gaps depend on them.
#
# Here
#
#   L = 1 mu' + A + E,   A ~ MN(0, R, Sigma_phy),   E ~ MN(0, I, Sigma_res),
#
# so that Var(vec L) = Sigma_phy %x% R + Sigma_res %x% I (the multivariate
# phylogenetic mixed model). Trait k has its own
# lambda_k = Sigma_phy[k,k] / (Sigma_phy[k,k] + Sigma_res[k,k]). The shared-
# lambda model is the special case Sigma_phy = lambda Sigma,
# Sigma_res = (1 - lambda) Sigma; the per-column route is the special case of
# two diagonal matrices. Both current routes are therefore nested in it.
#
# Fit: EM for REML (`reml = TRUE`, the default; ML otherwise) on the observed cells. With o the observed cells (row r_o, trait
# c_o), V = Sigma_phy[c,c] * R[r,r] + Sigma_res[c,c] * 1(r = r'),
# alpha = V^{-1}(y - mu):
#   E(A) = R[, r] (alpha * Sigma_phy[c, ]),   R^{-1} E(A) = rowsum of the same
#   E(A' R^{-1} A) = E(A)' R^{-1} E(A) + n Sigma_phy
#                    - Sigma_phy[, c] (V^{-1} * R[r,r]) Sigma_phy[c, ]
# and the same for E with 1(r = r') in place of R. No inverse of R is needed.
# The means are the GLS means at the current covariance. Each covariance
# update is pulled towards its own starting value with weight `nu` species.
# The start is the shared-lambda estimate split by the per-trait lambdas, so
# with little data the fit stays near the simpler model it contains. (Pulling
# towards a diagonal instead would shrink the slope on the other traits, which
# is a shift in the direction this route is meant to remove.)
#
# Cost: one dense Cholesky of the observed cells per iteration, O(N_obs^3).
# Returns NULL (the caller keeps the shared-lambda route) above `max_obs`
# observed cells, when a trait has fewer than 3 observed cells, or on any
# numerical failure.
#
# @param L       n x K matrix, NA at hidden cells (not centred).
# @param R       n x n tree correlation matrix, rows as L.
# @param Sigma   K x K total covariance to start from.
# @param lambda  length-K starting lambdas.
# @return list(mu, var, mean, Sigma_phy, Sigma_res, lambda, n_iter, converged)
#   with `mu`/`var` n x K (observed cells returned as given, variance 0).
#' @noRd
.joint_pmm <- function(L, R, Sigma, lambda, eps = 1e-8, max_iter = 200L,
                       tol = 1e-4, max_obs = 2000L, nu = ncol(L) + 2,
                       reml = TRUE) {
  n <- nrow(L); K <- ncol(L)
  obs <- which(!is.na(L)); N <- length(obs)
  if (K < 2L || N > max_obs || N == n * K) return(NULL)
  r <- ((obs - 1L) %% n) + 1L
  cc <- ((obs - 1L) %/% n) + 1L
  if (any(tabulate(cc, K) < 3L)) return(NULL)
  y <- L[obs]
  Rrr <- R[r, r, drop = FALSE]
  same <- outer(r, r, "==") * 1
  X <- matrix(0, N, K); X[cbind(seq_len(N), cc)] <- 1

  lam <- pmin(pmax(ifelse(is.finite(lambda), lambda, 0.5), 0.05), 0.95)
  Sigma <- .mvn_ensure_pd((Sigma + t(Sigma)) / 2, eps = eps)
  Sp <- Sigma * tcrossprod(sqrt(lam))
  Sr <- Sigma * tcrossprod(sqrt(1 - lam))
  prior_p <- Sp; prior_r <- Sr

  solve_at <- function(Sp, Sr) {
    V <- Sp[cc, cc] * Rrr + Sr[cc, cc] * same
    Vinv <- chol2inv(chol(V))
    XVX <- crossprod(X, Vinv %*% X)
    V_mu <- solve((XVX + t(XVX)) / 2)
    mu <- as.numeric(V_mu %*% crossprod(X, Vinv %*% y))
    # REML: the traces use P = V^{-1} - V^{-1} X (X'V^{-1}X)^{-1} X'V^{-1}
    # (the means are profiled out), and alpha = V^{-1}(y - X mu) = P y.
    VX <- Vinv %*% X
    list(Vinv = Vinv, P = if (reml) Vinv - VX %*% V_mu %*% t(VX) else Vinv,
         mu = mu, V_mu = V_mu, alpha = as.numeric(Vinv %*% (y - mu[cc])))
  }
  row_sum <- function(M) {
    out <- matrix(0, n, K)
    rs <- rowsum(M, r)
    out[as.integer(rownames(rs)), ] <- rs
    out
  }
  step <- function(Sp, Sr) {
    s <- solve_at(Sp, Sr)
    P <- Sp[cc, , drop = FALSE]; Q <- Sr[cc, , drop = FALSE]
    aP <- s$alpha * P
    A_hat <- R[, r, drop = FALSE] %*% aP
    Sp_new <- (crossprod(A_hat, row_sum(aP)) + n * Sp -
                 crossprod(P, (s$P * Rrr) %*% P) + nu * prior_p) / (n + nu)
    E_hat <- row_sum(s$alpha * Q)
    Sr_new <- (crossprod(E_hat) + n * Sr -
                 crossprod(Q, (s$P * same) %*% Q) + nu * prior_r) / (n + nu)
    list(Sp = .mvn_ensure_pd((Sp_new + t(Sp_new)) / 2, eps = eps),
         Sr = .mvn_ensure_pd((Sr_new + t(Sr_new)) / 2, eps = eps))
  }

  converged <- FALSE
  it <- 0L   # max_iter = 0: conditional mean and variance at the start values
  for (it in seq_len(max_iter)) {
    new <- tryCatch(step(Sp, Sr), error = function(e) NULL)
    if (is.null(new) || !all(is.finite(new$Sp)) || !all(is.finite(new$Sr))) {
      return(NULL)
    }
    scale <- sqrt(outer(diag(new$Sp + new$Sr), diag(new$Sp + new$Sr)))
    delta <- max(abs(new$Sp - Sp) / scale, abs(new$Sr - Sr) / scale)
    Sp <- new$Sp; Sr <- new$Sr
    if (delta < tol) { converged <- TRUE; break }
  }

  s <- tryCatch(solve_at(Sp, Sr), error = function(e) NULL)
  if (is.null(s) || !all(is.finite(s$mu)) || !all(is.finite(s$V_mu))) return(NULL)
  mis <- which(is.na(L))
  ri <- ((mis - 1L) %% n) + 1L
  ci <- ((mis - 1L) %/% n) + 1L
  G <- Sp[ci, cc, drop = FALSE] * R[ri, r, drop = FALSE] +
    Sr[ci, cc, drop = FALSE] * outer(ri, r, "==")
  GV <- G %*% s$Vinv
  mu <- L; var <- matrix(0, n, K, dimnames = dimnames(L))
  mu[mis] <- s$mu[ci] + as.numeric(G %*% s$alpha)
  # Estimated means: d = x - X' V^{-1} g, extra variance d' V_mu d.
  D <- -GV %*% X
  D[cbind(seq_along(mis), ci)] <- D[cbind(seq_along(mis), ci)] + 1
  var[mis] <- pmax(diag(Sp)[ci] + diag(Sr)[ci] - rowSums(GV * G), 0) +
    rowSums((D %*% s$V_mu) * D)
  if (!all(is.finite(mu)) || !all(is.finite(var))) return(NULL)
  nm <- colnames(L)
  dimnames(Sp) <- dimnames(Sr) <- list(nm, nm)
  list(mu = mu, var = var, mean = stats::setNames(s$mu, nm),
       Sigma_phy = Sp, Sigma_res = Sr,
       lambda = stats::setNames(diag(Sp) / (diag(Sp) + diag(Sr)), nm),
       n_iter = it, converged = converged)
}

# Options for the issue-379 shift work. All are off unless
# `options(pigauto.mar_shift = TRUE)`, or the single option is set.
#   pigauto.joint_model      covariance model of the exact route:
#                            "shared" (one lambda; the default for now),
#                            "two_part" (`.joint_pmm()`; what mar_shift uses)
#   pigauto.route_margin_se  "auto" takes the per-column route only when its
#                            validation loss is lower by this many paired SE
#   pigauto.route_curve_guard  drop that margin for a trait whose relation to
#                            the other traits is curved
#' @noRd
.pigauto_shift_opt <- function(name) {
  on <- isTRUE(getOption("pigauto.mar_shift", FALSE))
  switch(name,
    model = {
      m <- getOption("pigauto.joint_model", if (on) "two_part" else "shared")
      if (identical(m, "two_part")) m else "shared"
    },
    margin = {
      m <- getOption("pigauto.route_margin_se", if (on) 2 else 0)
      if (is.numeric(m) && length(m) == 1L && is.finite(m) && m > 0) m else 0
    },
    guard = isTRUE(getOption("pigauto.route_curve_guard", on)))
}

# Is trait `col` curved in the other numeric traits? GLS F test of their
# squares, after whitening by R(lambda) of this trait. Rows with any of
# these cells missing are left out. FALSE when it cannot be tested.
#' @noRd
.pigauto_curve_flag <- function(X, col, other, R, lambda, alpha = 0.01) {
  if (!length(other) || is.null(R) || nrow(X) != nrow(R)) return(FALSE)
  ok <- stats::complete.cases(X[, c(col, other), drop = FALSE])
  p <- length(other)
  if (sum(ok) < 2L * p + 11L) return(FALSE)
  Z <- scale(X[ok, other, drop = FALSE])
  if (!all(is.finite(Z))) return(FALSE)
  lambda <- if (is.finite(lambda)) min(max(lambda, 0), 1) else 1
  V <- lambda * R[ok, ok, drop = FALSE]; diag(V) <- 1
  U <- tryCatch(chol(V), error = function(e) NULL)
  if (is.null(U)) return(FALSE)
  white <- function(M) backsolve(U, M, transpose = TRUE)
  yw <- white(X[ok, col])
  X0 <- white(cbind(1, Z)); X1 <- white(cbind(1, Z, Z^2))
  rss0 <- sum(stats::lm.fit(X0, yw)$residuals^2)
  f1 <- stats::lm.fit(X1, yw)
  df1 <- sum(ok) - f1$rank
  if (df1 < 5L || f1$rank <= p + 1L) return(FALSE)
  rss1 <- sum(f1$residuals^2)
  q <- f1$rank - (p + 1L)
  Fst <- ((rss0 - rss1) / q) / (rss1 / df1)
  is.finite(Fst) && stats::pf(Fst, q, df1, lower.tail = FALSE) < alpha
}
