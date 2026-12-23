# R/joint_sigma_em.R
#
# Trait covariance Sigma for the exact joint route when cells are missing:
# maximum likelihood, lightly shrunk when `nu` > 0.
#
# Model:  vec(L) ~ MVN(0, Sigma %x% R),  L is n x K with missing cells.
#
# EM with the tips as complete data has the M-step
#
#   Sigma_jk = (1/n) [ E(L_j)' R^{-1} E(L_k)
#                      + sum_{a,b} R^{-1}_ab Cov(L_aj, L_bk | observed) ].
#
# The second term is a sum over PAIRS of hidden tips weighted by R^{-1}. Adding
# the hidden cells' own variances instead leaves most of it out, which made
# Sigma (and every standard error built on it) too small.
#
# R^{-1} is dense, so both terms are computed on the extended tree (tips plus
# non-root internal nodes), where the precision Q is sparse:
#
#   E_ext = E(Z)' Q E(Z) + T,   T_jk = sum_{a,b} Q_ab Cov(Z_aj, Z_bk | observed).
#
# Given the tips, the internal nodes add exactly n_int * Sigma to E_ext, so
#
#   Sigma_new = (E_ext - n_int * Sigma) / n
#
# is the tip-level M-step above, with its convergence rate.
#
# T needs entries of the inverse of P_uu = (Sigma^{-1} %x% Q)[unknown, unknown].
# They are not formed. With Sigma^{-1} = A M A' at M = I,
#
#   d log|P_uu| / dM = A' T A,
#
# and log|P_uu| is one sparse Cholesky. A central difference over the
# K (K + 1) / 2 directions of M therefore gives T. Because M = I in these
# coordinates, the step is well scaled however correlated the traits are.
#
# Shrinkage. Plain ML (nu = 0) overfits when a trait has few observed cells:
# correlations run to +/-1 and the standard errors collapse. With nu > 0 the
# M-step is
#
#   Sigma_new = (E_ext - n_int * Sigma + nu * diag(prior_var)) / (n + nu),
#
# as if nu further species had been seen with uncorrelated traits. This is the
# posterior mode under an inverse-Wishart prior with scale nu * diag(prior_var).
# Its effect falls as n grows. The caller uses nu = K + 2 and each trait's own
# REML variance.
#
# Joint means (issue 379, `joint_mean = TRUE`).
#
# Model:  vec(L) ~ MVN(vec(1 mu'), Sigma %x% R). Centring each trait at a GLS
# mean computed from its own observed cells is not maximum likelihood when a
# trait's gaps depend on another trait: the observed cells of that trait are a
# selected sample and its own mean is shifted. Given Sigma, the ML mean has a
# closed form, the GLS mean under the covariance of ALL observed cells,
#
#   mu(Sigma) = (X_o' M X_o)^{-1} X_o' M z_o,   M = P_oo - P_ou P_uu^{-1} P_uo,
#
# with P = Sigma^{-1} %x% Q, X_o the design of the means (the tip scale
# `tip_sqrt_d` in a cell's own trait column, zero elsewhere) and z_o the
# observed cells. M is the precision of the observed cells, so no inverse of
# an observed block is formed: K + 1 solves with the factor of P_uu that the
# E-step already has. Each iteration sets mu to mu(Sigma) (a conditional
# maximisation of the observed-data likelihood), then runs the E-step and the
# Sigma M-step about that mu. No step lowers the observed-data likelihood
# with the shrinkage penalty (ECME; Liu & Rubin 1994).
#
# The returned mean then has variance V_mu = (X_o' M X_o)^{-1}, which the
# conditional variance of a hidden cell given KNOWN means leaves out. With
# g_c = d E(L_c | observed, mu) / d mu = x_c + (P_uu^{-1} P_uo X_o)_c, the
# extra variance of hidden cell c is g_c' V_mu g_c (`var_mean`). This is the
# variance under a flat prior on mu, the usual BLUP prediction variance.
#
# @param L          n x K matrix, NA at missing cells, rows in tip order,
#                   already centred (at starting means when `joint_mean`).
# @param joint_mean estimate the K means jointly with Sigma. The result then
#                   carries `mu` (shift to ADD to the caller's centring),
#                   `mu_var` (K x K) and `var_mean` (n x K, extra variance of
#                   each hidden cell from estimating the means).
# @param Sigma      K x K starting value.
# @param henderson  output of build_henderson_S_inv(tree).
# @param max_cells  return NULL above this many unknown cells; the same limit
#                   as exact_conditional_mvn(), which could not use Sigma there.
# @param nu,prior_var  prior weight in species, and K prior variances.
# @return list(Sigma, n_iter, converged), or NULL if it could not be computed.
.joint_sigma_em <- function(L, Sigma, henderson, cor_scale = TRUE, eps = 1e-8,
                            max_iter = 200L, tol = 1e-4, max_cells = 20000L,
                            nu = 0, prior_var = rep(1, ncol(L)),
                            joint_mean = FALSE) {
  n <- nrow(L); K <- ncol(L)
  if (is.null(henderson) || henderson$n_tips != n) return(NULL)
  N <- henderson$N
  n_int <- N - n
  tips <- henderson$tip_idx

  Z <- matrix(NA_real_, N, K)
  Z[tips, ] <- if (isTRUE(cor_scale)) L * henderson$tip_sqrt_d else L
  unk <- which(is.na(Z)); obs <- which(!is.na(Z))
  if (length(unk) > max_cells || !length(obs)) return(NULL)
  Q <- methods::as(henderson$Q, "generalMatrix")

  # log|P_uu| for any W = Sigma^{-1}: only the values change between calls, so
  # keep the pattern, the Q value and the trait pair of every stored entry.
  pattern <- function(rows, cols, upper) {
    values <- Matrix::kronecker(matrix(1, K, K), Q)[rows, cols, drop = FALSE]
    pairs  <- Matrix::kronecker(matrix(as.numeric(seq_len(K^2)), K, K),
                                methods::as(Q != 0, "dMatrix"))[rows, cols, drop = FALSE]
    if (upper) {
      values <- Matrix::forceSymmetric(values, "U")
      pairs  <- Matrix::forceSymmetric(pairs, "U")
    }
    stopifnot(identical(values@i, pairs@i), identical(values@p, pairs@p))
    list(mat = values, q = values@x, pair = as.integer(pairs@x))
  }
  uu <- pattern(unk, unk, upper = TRUE)
  uo <- pattern(unk, obs, upper = FALSE)
  fill <- function(pat, W) {
    out <- pat$mat
    out@x <- pat$q * W[pat$pair]
    out
  }
  factor_uu <- NULL
  chol_at <- function(W) {
    P <- fill(uu, W)
    if (is.null(factor_uu)) {
      factor_uu <<- Matrix::Cholesky(P, LDL = FALSE, super = FALSE)
      factor_uu
    } else {
      Matrix::update(factor_uu, P)
    }
  }
  # log|P_uu|: in a simplicial LL' factor the first stored entry of each column
  # is the diagonal. Reading it directly avoids converting the factor to a
  # sparse matrix, which took over half the time.
  logdet <- function(ch) {
    2 * sum(log(ch@x[ch@p[seq_along(unk)] + 1L]))
  }

  # Design of the means: a tip cell of trait p has the tip scale in column p.
  s_tip <- if (isTRUE(cor_scale)) henderson$tip_sqrt_d else rep(1, n)
  X_all <- lapply(seq_len(K), function(p) {
    X <- matrix(0, N, K); X[tips, p] <- s_tip; X
  })
  X_o <- vapply(X_all, function(X) X[obs], numeric(length(obs)))
  X_u <- vapply(X_all, function(X) X[unk], numeric(length(unk)))
  X_m <- matrix(0, N, K); X_m[obs] <- rowSums(X_o)   # scale at observed cells
  Z_0 <- Z; Z_0[unk] <- 0
  XQX <- as.matrix(Matrix::crossprod(X_m, Q %*% X_m))
  XQZ <- as.matrix(Matrix::crossprod(X_m, Q %*% Z_0))
  # A trait without any observed cell (validation cells can take the last ones)
  # has no mean to estimate: it stays at the caller's centre.
  free <- colSums(X_o != 0) > 0
  # GLS means given W = Sigma^{-1}, with the solves the E-step needs.
  gls_mean <- function(W) {
    ch <- chol_at(W)
    P_uo <- fill(uo, W)
    B <- as.matrix(P_uo %*% X_o)
    sol <- as.matrix(Matrix::solve(ch, cbind(B, as.numeric(P_uo %*% Z[obs]))))
    H <- sol[, seq_len(K), drop = FALSE]; h0 <- sol[, K + 1L]
    XMX <- W * XQX - crossprod(B, H)
    XMz <- rowSums(W * XQZ) - as.numeric(crossprod(B, h0))
    XMX <- (XMX + t(XMX)) / 2
    V <- matrix(0, K, K)
    V[free, free] <- solve(XMX[free, free, drop = FALSE])
    list(mu = as.numeric(V %*% XMz), V = V, H = H, h0 = h0)
  }

  h <- 1e-4
  mu <- rep(0, K)
  step <- function(Sigma) {
    W <- solve(Sigma)
    W <- (W + t(W)) / 2
    A <- t(chol(W))
    Z_hat <- Z
    if (isTRUE(joint_mean)) {
      g <- gls_mean(W)
      mu <<- g$mu
      Z_hat[obs] <- Z[obs] - as.numeric(X_o %*% mu)
      Z_hat[unk] <- -(g$h0 - as.numeric(g$H %*% mu))
    } else {
      Z_hat[unk] <- -as.numeric(Matrix::solve(chol_at(W), fill(uo, W) %*% Z[obs]))
    }
    G <- matrix(0, K, K)
    for (j in seq_len(K)) for (k in j:K) {
      E <- matrix(0, K, K); E[j, k] <- 1; E[k, j] <- 1
      D <- A %*% E %*% t(A)
      up <- logdet(chol_at(W + h * D))
      down <- logdet(chol_at(W - h * D))
      # An off-diagonal direction moves two symmetric entries at once.
      G[j, k] <- G[k, j] <- (up - down) / (2 * h) / (if (j == k) 1 else 2)
    }
    A_inv <- solve(A)
    E_ext <- as.matrix(Matrix::crossprod(Z_hat, Q %*% Z_hat)) + t(A_inv) %*% G %*% A_inv
    out <- (E_ext - n_int * Sigma + nu * diag(prior_var, K)) / (n + nu)
    (out + t(out)) / 2
  }

  Sigma <- .mvn_ensure_pd((Sigma + t(Sigma)) / 2, eps = eps)
  converged <- FALSE
  for (it in seq_len(max_iter)) {
    mu_old <- mu
    Sigma_new <- tryCatch(step(Sigma), error = function(e) NULL)
    if (is.null(Sigma_new) || !all(is.finite(Sigma_new)) ||
        !all(is.finite(mu))) return(NULL)
    Sigma_new <- .mvn_ensure_pd(Sigma_new, eps = eps)
    # Change relative to each pair's scale, so small-variance traits count.
    scale <- sqrt(outer(diag(Sigma_new), diag(Sigma_new)))
    delta <- max(abs(Sigma_new - Sigma) / scale,
                 abs(mu - mu_old) / sqrt(diag(Sigma_new)))
    Sigma <- Sigma_new
    if (delta < tol) { converged <- TRUE; break }
  }
  dimnames(Sigma) <- list(colnames(L), colnames(L))
  out <- list(Sigma = Sigma, n_iter = it, converged = converged)
  if (isTRUE(joint_mean)) {
    # Means at the returned Sigma, their variance, and what that adds to the
    # variance of each hidden tip cell.
    W <- solve(Sigma); W <- (W + t(W)) / 2
    g <- tryCatch(gls_mean(W), error = function(e) NULL)
    if (is.null(g) || !all(is.finite(g$mu)) || !all(is.finite(g$V))) return(NULL)
    V_mu <- g$V
    G <- X_u + g$H
    extra <- matrix(0, N, K)
    extra[unk] <- rowSums((G %*% V_mu) * G)
    out$mu <- stats::setNames(g$mu, colnames(L))
    out$mu_var <- V_mu
    out$var_mean <- pmax(extra[tips, , drop = FALSE], 0) / s_tip^2
  }
  out
}
