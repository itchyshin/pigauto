# Reference models for the tests. The package does not use this code: it is a
# second, independent implementation of models that the package fits another
# way. devtools::load_all() also loads it, which script/mi_gls/ relies on.
#
#   .joint_pmm(), .joint_pmm_sparse()     the joint model with a tree part and a
#                                         non-tree part (dense EM, sparse search)
#   draw_conditional_bm(), .dcb_sigma_em() joint draws under Brownian motion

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
# @noRd
.joint_pmm <- function(L, R, Sigma, lambda, eps = 1e-8, max_iter = 200L,
                       tol = 1e-4, max_obs = 2000L, nu = ncol(L) + 2,
                       reml = TRUE, diag_target = FALSE) {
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
  if (isTRUE(diag_target)) {
    prior_p <- diag(diag(Sp), K); prior_r <- diag(diag(Sr), K)
  }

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

# ---- the same model at scale ------------------------------------------------
# `.joint_pmm()` factors the dense covariance of the observed cells at every
# EM step, O(N_obs^3), and EM is slow where the likelihood is flat. This
# version maximises the same penalised restricted likelihood with a
# quasi-Newton search and the sparse node precision of Hadfield & Nakagawa
# (2010) that `draws_method = "posterior"` already uses (R/mi_posterior.R):
#
#   objective(Sigma_phy, Sigma_res) = REML log-likelihood
#       - nu/2 * [ log|Sigma_phy| + tr(Sigma_phy^-1 Psi_phy) ]
#       - nu/2 * [ log|Sigma_res| + tr(Sigma_res^-1 Psi_res) ]
#
# `.mip_collapsed_ll()` with the means in the system integrates the tree
# effects and the means (flat prior): that is the restricted likelihood. The
# penalty is the one whose EM update is (S + nu Psi) / (n + nu), so the
# maximiser is the fixed point of `.joint_pmm()` with the same `nu` and Psi.
# Psi_phy and Psi_res are diagonal (each trait's variance split by its own
# lambda) and nu = 2: a weak penalty whose job is to keep both matrices
# positive definite. How far the between-trait covariances are pulled to zero
# is chosen from the data after the fit (`shrink`, below), and the variance
# of the fills includes the uncertainty of the covariance parameters
# (`par_var`, below).
# Parameters: the two Cholesky factors with log diagonals (K(K+1) numbers),
# forward-difference gradient, `stats::nlminb()`.
#
# Fills: posterior mean of tree effect and mean, then the within-species
# regression on the measured traits. Variance of the hidden cells M of a
# species with measured cells O:
#   Sigma_res[M|O] + B Cov(a_i + mu | y) B',  B = I[M, ] - Sigma_res[M,O] Sigma_res[O,O]^-1 I[O, ]
# with Cov(a_i + mu | y) = U_i' Lambda^-1 U_i from one sparse triangular solve
# per species with hidden cells. Estimation of the means is included.
#
# Rows of L must be in tree tip order. Returns NULL on any failure.
# @noRd
.joint_pmm_sparse <- function(L, tree, Sigma, lambda, eps = 1e-8,
                              nu = 2, iter_max = 300L,
                              rel_tol = 1e-9, start = NULL,
                              shrink = TRUE, par_var = TRUE) {
  n <- nrow(L); K <- ncol(L)
  if (K < 2L || !anyNA(L) || any(colSums(!is.na(L)) < 3L) ||
      !requireNamespace("Matrix", quietly = TRUE)) return(NULL)
  prob <- tryCatch(.mip_problem(L, tree), error = function(e) NULL)
  if (is.null(prob)) return(NULL)
  tpl <- .mip_template(prob, include_mu = TRUE)

  lam <- pmin(pmax(ifelse(is.finite(lambda), lambda, 0.5), 0.05), 0.95)
  Sigma <- .mvn_ensure_pd((Sigma + t(Sigma)) / 2, eps = eps)
  psi_p <- diag(diag(Sigma) * lam, K)
  psi_r <- diag(diag(Sigma) * (1 - lam), K)
  low <- lower.tri(diag(K), diag = TRUE); dg <- which(diag(K)[low] == 1)
  np <- sum(low)
  to_par <- function(S) { C <- t(chol(S)); v <- C[low]; v[dg] <- log(v[dg]); v }
  to_mat <- function(v) {
    v[dg] <- exp(v[dg]); C <- matrix(0, K, K); C[low] <- v; tcrossprod(C)
  }
  pen <- function(S, Psi) {
    -0.5 * nu * (as.numeric(determinant(S)$modulus) + sum(diag(solve(S, Psi))))
  }
  n_eval <- 0L
  obj <- function(par) {
    n_eval <<- n_eval + 1L
    Sp <- to_mat(par[seq_len(np)]); Sr <- to_mat(par[np + seq_len(np)])
    r <- tryCatch(.mip_collapsed_ll(prob, tpl, Sp, Sr), error = function(e) NULL)
    if (is.null(r) || !is.finite(r$ll)) return(1e100)
    tpl <<- r$tpl
    val <- -(r$ll + pen(Sp, psi_p) + pen(Sr, psi_r))
    if (is.finite(val)) val else 1e100
  }
  grad <- function(par) {
    f0 <- obj(par)
    vapply(seq_along(par), function(j) {
      h <- 1e-5 * max(1, abs(par[j])); p <- par; p[j] <- p[j] + h
      (obj(p) - f0) / h
    }, numeric(1))
  }
  par0 <- if (is.null(start)) {
    c(to_par(.mvn_ensure_pd(Sigma * tcrossprod(sqrt(lam)), eps)),
      to_par(.mvn_ensure_pd(Sigma * tcrossprod(sqrt(1 - lam)), eps)))
  } else {
    c(to_par(.mvn_ensure_pd(start$Sigma_phy, eps)), to_par(.mvn_ensure_pd(start$Sigma_res, eps)))
  }
  f_start <- obj(par0)
  if (f_start >= 1e100) return(NULL)
  opt <- if (iter_max < 1L) NULL else tryCatch(stats::nlminb(par0, obj, gradient = grad,
                                control = list(iter.max = iter_max,
                                               eval.max = 2L * iter_max,
                                               rel.tol = rel_tol)),
                  error = function(e) NULL)
  if (is.null(opt) || !is.finite(opt$objective) || opt$objective > f_start) {
    # No search asked for (iter_max = 0), or it failed: keep the start values.
    opt <- list(par = par0, objective = f_start, convergence = 1L, iterations = 0L)
  }
  # ---- uncertainty of the covariance parameters ---------------------------
  # H: observed information of the penalised restricted likelihood in the
  # search parameters (forward second differences), V = H^-1.
  p_all <- 2L * np
  V_par <- NULL
  if (iter_max >= 1L && (isTRUE(shrink) || isTRUE(par_var))) {
    V_par <- tryCatch({
      h <- 1e-3; f0 <- obj(opt$par)
      f1 <- vapply(seq_len(p_all), function(j) {
        q <- opt$par; q[j] <- q[j] + h; obj(q) }, numeric(1))
      H <- matrix(0, p_all, p_all)
      for (a in seq_len(p_all)) for (b in a:p_all) {
        q <- opt$par; q[a] <- q[a] + h; q[b] <- q[b] + h
        H[a, b] <- H[b, a] <- (obj(q) - f1[a] - f1[b] + f0) / h^2
      }
      eg <- eigen((H + t(H)) / 2, symmetric = TRUE)
      if (!all(is.finite(eg$values))) stop("H")
      ev <- pmax(eg$values, 1e-6 * max(eg$values))
      eg$vectors %*% (t(eg$vectors) / ev)
    }, error = function(e) NULL)
  }
  # ---- data-chosen shrinkage of the between-trait covariances -------------
  # r: the K(K-1)/2 TOTAL between-trait correlations (tree part plus non-tree
  # part; their split over the two parts is weakly identified and is not
  # what decides the fills; correlations, because the error of a covariance
  # is mostly a common scale error shared with the variances, which makes
  # strong correlations look uncertain). V_r by the delta method. Positive-part
  # James-Stein factor towards zero in the metric of V_r:
  # keep = 1 - (p - 2) / (r' V_r^-1 r), applied to the between-trait
  # covariances of both matrices. With unrelated traits r' V_r^-1 r is about
  # p and the covariances go to (nearly) zero; with related traits it is
  # large and they stay. Needs p >= 3, so K >= 3; K = 2 is not shrunk.
  up <- upper.tri(diag(K))
  off_of <- function(par) {
    stats::cov2cor(to_mat(par[seq_len(np)]) + to_mat(par[np + seq_len(np)]))[up]
  }
  keep <- 1
  if (isTRUE(shrink) && !is.null(V_par) && K >= 3L) {
    keep <- tryCatch({
      r0 <- off_of(opt$par)
      J <- vapply(seq_len(p_all), function(j) {
        q <- opt$par; q[j] <- q[j] + 1e-6; (off_of(q) - r0) / 1e-6
      }, numeric(length(r0)))
      Vr <- J %*% V_par %*% t(J)
      qf <- sum(r0 * solve(Vr, r0))
      if (is.finite(qf) && qf > 0) max(0, 1 - (length(r0) - 2) / qf) else 1
    }, error = function(e) 1)
  }
  mats <- function(par) {
    Sp <- to_mat(par[seq_len(np)]); Sr <- to_mat(par[np + seq_len(np)])
    Sp[row(Sp) != col(Sp)] <- keep * Sp[row(Sp) != col(Sp)]
    Sr[row(Sr) != col(Sr)] <- keep * Sr[row(Sr) != col(Sr)]
    list(Sp = Sp, Sr = Sr)
  }
  fill_at <- function(par) {
    m <- mats(par)
    lb <- .mip_lik_blocks(prob, m$Sr)
    tpl <<- .mip_refactor(tpl, m$Sp, lb)
    s <- .mip_amu(prob, tpl, .mip_linear(prob, tpl, lb), 0L)
    list(mu = .mip_fill_ymis(prob, s$a[seq_len(n), , drop = FALSE], s$mu, m$Sr,
                             draw = FALSE), mean = s$mu)
  }
  mis <- which(is.na(L))
  # First-order variance from estimating the covariance parameters
  # (Kackar & Harville 1984): g' V g, g = d fill / d parameters.
  extra <- tryCatch({
    if (!isTRUE(par_var) || is.null(V_par)) stop("off")
    m0 <- fill_at(opt$par)$mu[mis]
    G <- vapply(seq_len(p_all), function(j) {
      q <- opt$par; q[j] <- q[j] + 1e-4
      (fill_at(q)$mu[mis] - m0) / 1e-4
    }, numeric(length(mis)))
    G <- matrix(G, nrow = length(mis))
    pmax(rowSums((G %*% V_par) * G), 0)
  }, error = function(e) NULL)
  Sp <- mats(opt$par)$Sp; Sr <- mats(opt$par)$Sr

  out <- tryCatch({
    lb <- .mip_lik_blocks(prob, Sr)
    tpl <- .mip_refactor(tpl, Sp, lb)
    s <- .mip_amu(prob, tpl, .mip_linear(prob, tpl, lb), 0L)
    a_tip <- s$a[seq_len(n), , drop = FALSE]
    mu <- .mip_fill_ymis(prob, a_tip, s$mu, Sr, draw = FALSE)
    var <- matrix(0, n, K, dimnames = dimnames(L))
    N <- prob$N
    tips <- which(rowSums(is.na(L)) > 0)
    for (chunk in split(tips, ceiling(seq_along(tips) / 100))) {
      m <- length(chunk)
      # U_i: K columns per species, ones at its tree effect and at the mean.
      U <- Matrix::sparseMatrix(
        i = c(rep((chunk - 1L) * K, each = K) + seq_len(K),
              rep(N * K + seq_len(K), m)),
        j = rep(seq_len(m * K), 2L), x = 1, dims = c(tpl$n_sys, m * K))
      Z <- Matrix::solve(tpl$L, Matrix::solve(tpl$L, U, system = "P"), system = "L")
      G <- as.matrix(Matrix::crossprod(Z))
      for (q in seq_len(m)) {
        i <- chunk[q]; ix <- (q - 1L) * K + seq_len(K)
        M <- which(is.na(L[i, ])); O <- setdiff(seq_len(K), M)
        B <- diag(K)[M, , drop = FALSE]; Cm <- Sr[M, M, drop = FALSE]
        if (length(O)) {
          Bm <- Sr[M, O, drop = FALSE] %*% .mip_solve_spd(Sr[O, O, drop = FALSE])
          B[, O] <- -Bm
          Cm <- Cm - Bm %*% Sr[O, M, drop = FALSE]
        }
        var[i, M] <- pmax(diag(Cm), 0) + rowSums((B %*% G[ix, ix]) * B)
      }
    }
    if (!is.null(extra) && all(is.finite(extra))) var[mis] <- var[mis] + extra
    list(mu = mu, var = var, mean = s$mu)
  }, error = function(e) NULL)
  if (is.null(out) || !all(is.finite(out$mu)) || !all(is.finite(out$var))) return(NULL)
  dimnames(out$mu) <- dimnames(L)
  nm <- colnames(L)
  dimnames(Sp) <- dimnames(Sr) <- list(nm, nm)
  list(mu = out$mu, var = out$var, mean = stats::setNames(out$mean, nm),
       Sigma_phy = Sp, Sigma_res = Sr,
       lambda = stats::setNames(diag(Sp) / (diag(Sp) + diag(Sr)), nm),
       n_iter = opt$iterations, converged = identical(opt$convergence, 0L),
       objective = -opt$objective, n_eval = n_eval, cov_keep = keep,
       par_var_used = !is.null(extra))
}

# Prototype: JOINT proper draws from the multivariate-BM baseline posterior,
# for the mi-gls-attenuation investigation (arc/mi-gls-attenuation).
#
# Background (measured this session; see useful/mondrian-mi-se-justification.md
# "## Result" and script/mondrian_confirmation/13_mi_gls_attenuation_diag.R):
# with bivariate BM (rho = 0.7), x partly missing, y observed,
# multi_impute(draws_method = "conformal") halves the pooled PGLS slope of
# y ~ x (0.35 vs the true 0.70). Two compounding causes:
#
#   (a) CENTRE: the default predict_method = "per_column" baseline point
#       prediction is (near-)the x-only conditional mean, not the joint
#       (x, y) conditional mean -- residual SD 0.325 vs the joint-oracle
#       0.239.
#   (b) SPREAD: multi_impute()'s conformal-width draws sample each missing
#       cell independently (R/multi_impute.R, .sample_conformal_draw()) --
#       conformal draw SD 0.293 vs the proper joint-conditional SD 0.218,
#       AND draws are independent across tips, so downstream GLS sees no
#       phylogenetically-correlated imputation uncertainty at all.
#
# draw_conditional_bm() fixes both by sampling the missing latent cells
# JOINTLY (across tips AND traits at once) from the EXACT Gaussian
# conditional of vec(L) ~ MVN(0, Sigma %x% R) given all observed cells,
# where Sigma is by default the EM maximum-likelihood estimate of
# .dcb_sigma_em() below (sigma_method = "inhouse" takes the estimate of
# fit_mvn_bm_inhouse(), R/joint_mvn_solver.R, instead) and
# R = cov2cor(vcv(tree)) via the sparse Henderson-Nakagawa precision
# (R/henderson_s_inv.R).
#
# No GNN correction is applied, and nothing is taken from the fit but its
# data and tree: the draws come from this one fixed Gaussian model (Pagel's
# lambda 1, latent means 0). Its conditional mean is therefore close to, but
# not the same as, the fitted baseline that impute() uses when the gate is
# closed (r_cal = 0), which estimates lambda and the means. This prototype is
# the reference "proper MI" for the attenuation investigation, NOT a general
# replacement for multi_impute(). It is NOT wired into multi_impute().
#
# The mean computation mirrors exact_conditional_mvn() (R/exact_conditional.R)
# exactly (same index conventions, same sparse Kronecker precision), and is
# extended here to draw a full JOINT sample (not just report the marginal
# per-cell variance) via Matheron's conditional-simulation identity on the
# sparse Cholesky factor: for precision P_uu = L L^T (perm = FALSE, so no
# permutation bookkeeping is needed), x = L^{-T} w with w ~ N(0, I) satisfies
# Cov(x) = L^{-T} L^{-1} = P_uu^{-1} exactly, so mu_cond + x is a proper draw
# from N(mu_cond, P_uu^{-1}).

# ---- Internal: pull $data / $tree out of a pigauto_result-like object -----
.dcb_extract_data_tree <- function(fit_or_result) {
  data <- fit_or_result$data
  tree <- fit_or_result$tree
  if (is.null(data) || !inherits(data, "pigauto_data") || is.null(tree)) {
    stop("draw_conditional_bm(): `fit_or_result` must expose $data (a ",
         "pigauto_data object from preprocess_traits()) and $tree -- e.g. ",
         "the object returned by impute(). Got an object of class ",
         paste(class(fit_or_result), collapse = "/"), ".", call. = FALSE)
  }
  list(data = data, tree = tree)
}

# Joint conditional multivariate-BM draws (prototype, internal)
#
# Draws `m` proper completions of the missing continuous-trait cells,
# jointly across tips and traits, from the exact Gaussian conditional of
# the multivariate-BM baseline `vec(L) ~ MVN(0, Sigma \%x\% R)`. See the
# comment above for the investigation background.
#
# Continuous traits only (errors clearly otherwise); single observation
# per species only (errors on multi-obs data).
#
# @param fit_or_result An object exposing `$data` (a `pigauto_data` from
#   [preprocess_traits()]) and `$tree` -- typically the return value of
#   [impute()].
# @param m integer, number of joint draws (default `20L`).
# @param seed optional integer; when supplied, the whole batch of `m`
#   draws is generated from one reproducible `set.seed(seed)` call (draws
#   differ by column of the underlying random matrix, not by re-seeding
#   per draw).
# @param sigma_method `"em"` (default) estimates the trait covariance by
#   EM maximum likelihood with missing cells; `"inhouse"` reuses the
#   plug-in estimate from `fit_mvn_bm_inhouse(max_iter = 0)`, which shrinks
#   cross-trait covariance when several traits have missing cells.
# @param eps numeric ridge added to `Sigma` and to edge lengths before
#   inversion (default `1e-8`).
# @param max_cells integer safety cap on the number of unknown
#   (trait, extended-tree-node) cells; refuses rather than hangs on an
#   oversized problem (default `60000L`).
#
# @return A list of class `"pigauto_draws_conditional_bm"`:
#   \describe{
#     \item{`datasets`}{list of `m` data.frames, original scale, same
#       columns/rownames as `data$X_original`; observed cells preserved,
#       missing cells filled with the joint draw.}
#     \item{`latent_draws`}{list of `m` `n_species x K` z-scored latent
#       matrices (pre-decode); useful for testing/diagnostics against the
#       exact Gaussian conditional directly.}
#     \item{`mu_cond`}{`n_species x K` conditional mean of this Gaussian
#       model (z-scored latent), not the baseline fitted by [impute()];
#       observed cells echoed.}
#     \item{`sigma_hat`}{the `K x K` trait covariance estimate used (by
#       `sigma_method`).}
#     \item{`imputed_mask`}{`n_species x K` logical, `TRUE` where a cell
#       was originally missing.}
#     \item{`m`}{number of draws.}
#   }
# @keywords internal
# @noRd
draw_conditional_bm <- function(fit_or_result, m = 20L, seed = NULL,
                                 eps = 1e-8, max_cells = 60000L,
                                 sigma_method = c("em", "inhouse")) {
  sigma_method <- match.arg(sigma_method)
  if (!requireNamespace("Matrix", quietly = TRUE)) {
    stop("draw_conditional_bm() requires the 'Matrix' package.", call. = FALSE)
  }
  m <- .check_positive_integer(m, "m")

  dt   <- .dcb_extract_data_tree(fit_or_result)
  data <- dt$data
  tree <- dt$tree

  if (isTRUE(data$multi_obs)) {
    stop("draw_conditional_bm() supports single-observation-per-species ",
         "data only (multi_obs = FALSE). This prototype does not handle ",
         "the multi-obs aggregation path.", call. = FALSE)
  }

  trait_map  <- data$trait_map
  all_types  <- vapply(trait_map, `[[`, character(1), "type")
  bad_types  <- setdiff(unique(all_types), "continuous")
  if (length(bad_types) > 0L) {
    stop("draw_conditional_bm() supports continuous traits only. Found ",
         "non-continuous trait type(s): ", paste(bad_types, collapse = ", "),
         ". This is a prototype for the mi-gls-attenuation investigation, ",
         "not a general-purpose replacement for multi_impute().",
         call. = FALSE)
  }

  X <- data$X_scaled
  if (is.null(rownames(X))) rownames(X) <- data$species_names
  K <- ncol(X)
  n <- nrow(X)

  henderson <- build_henderson_S_inv(tree)
  if (henderson$n_tips != n) {
    stop("draw_conditional_bm(): tree tip count does not match the ",
         "preprocessed data (internal error).", call. = FALSE)
  }

  # Both covariance estimators require at least one observed cell.
  if (!any(!is.na(X))) {
    stop("draw_conditional_bm(): no observed cells to condition on.",
         call. = FALSE)
  }

  # ---- Sigma: reuse pigauto's own joint-MVN estimator, read-only ---------
  # fit_mvn_bm_inhouse() (R/joint_mvn_solver.R) is exactly what
  # fit_joint_mvn_baseline() calls internally. max_iter = 0L / predict_method
  # = "per_column" is its cheapest mode: it still returns the closed-form
  # matrix-normal Sigma_hat = (1/n) L_hat^T R^{-1} L_hat -- a GLS/REML-style
  # estimate against R = cov2cor(vcv(tree)) -- without running the (slower,
  # occasionally divergent) cross-trait EM refinement. The mean/variance it
  # also returns is NOT used here; the joint (not just per-cell) conditional
  # is built separately below because it needs the Cholesky factor itself,
  # not just its diagonal.
  if (identical(sigma_method, "inhouse")) {
    sig_fit <- fit_mvn_bm_inhouse(L = X, tree = tree, R = NULL, max_iter = 0L,
                                   predict_method = "per_column")
    Sigma <- sig_fit$pars$phylocov
  } else {
    # EM ML estimate (see .dcb_sigma_em): the plug-in "inhouse" estimate
    # shrinks cross-trait covariance when several traits have missing cells.
    R_tip <- stats::cov2cor(ape::vcv(tree))[rownames(X), rownames(X)]
    Sigma <- .dcb_sigma_em(X, R_tip)
  }
  Sigma <- (Sigma + t(Sigma)) / 2

  Sig_inv <- tryCatch(solve(Sigma + diag(eps, K)), error = function(e) NULL)
  if (is.null(Sig_inv)) {
    stop("draw_conditional_bm(): Sigma is numerically singular.",
         call. = FALSE)
  }
  Sig_inv <- (Sig_inv + t(Sig_inv)) / 2

  N     <- henderson$N
  Q     <- henderson$Q
  T_idx <- henderson$tip_idx
  I_idx <- henderson$int_idx
  cell_idx <- function(t, i) (t - 1L) * N + i

  obs_cells <- integer(0); obs_vals <- numeric(0)
  unk_cells <- integer(0)
  miss_row  <- integer(0); miss_col <- integer(0)

  for (t in seq_len(K)) {
    y  <- X[, t]
    o  <- which(!is.na(y))
    mi <- which(is.na(y))
    if (length(o)) {
      yo <- y[o] * henderson$tip_sqrt_d[o]
      obs_cells <- c(obs_cells, cell_idx(t, T_idx[o]))
      obs_vals  <- c(obs_vals, yo)
    }
    if (length(mi)) {
      unk_cells <- c(unk_cells, cell_idx(t, T_idx[mi]))
      miss_row  <- c(miss_row, mi)
      miss_col  <- c(miss_col, rep(t, length(mi)))
    }
  }
  n_miss_tip <- length(unk_cells)

  mu_full <- X
  if (n_miss_tip == 0L) {
    latent_list <- replicate(m, X, simplify = FALSE)
    datasets <- lapply(latent_list, function(Xk) {
      decoded <- .dcb_decode_latent(Xk, trait_map)
      build_completed(data$X_original, decoded, species_col = NULL,
                      input_row_order = NULL, trait_map = data$trait_map)$completed
    })
    return(structure(
      list(datasets = datasets, latent_draws = latent_list, mu_cond = mu_full,
           sigma_hat = Sigma, imputed_mask = matrix(FALSE, n, K,
                                                     dimnames = dimnames(X)),
           m = m),
      class = "pigauto_draws_conditional_bm"
    ))
  }
  for (t in seq_len(K)) unk_cells <- c(unk_cells, cell_idx(t, I_idx))
  n_unk <- length(unk_cells)
  if (n_unk > max_cells) {
    stop("draw_conditional_bm(): problem too large (", n_unk, " unknown ",
         "cells > max_cells = ", max_cells, "). Reduce K or n, or raise ",
         "max_cells.", call. = FALSE)
  }

  P <- Matrix::kronecker(Matrix::Matrix(Sig_inv, sparse = FALSE), Q)
  P_uu <- P[unk_cells, unk_cells, drop = FALSE]
  P_uo <- P[unk_cells, obs_cells, drop = FALSE]

  # perm = FALSE: skip the AMD/METIS fill-reducing permutation so the sparse
  # Cholesky factor can be used directly (system = "Lt") for Matheron's
  # conditional-simulation trick without a separate un-permute step. A
  # deliberate simplicity-over-speed trade-off for this prototype; fine at
  # the regime sizes here (n <= 1000, K = 2).
  chol_uu <- tryCatch(
    Matrix::Cholesky(Matrix::forceSymmetric(P_uu), LDL = FALSE, perm = FALSE),
    error = function(e) NULL)
  if (is.null(chol_uu)) {
    stop("draw_conditional_bm(): sparse Cholesky of the conditional ",
         "precision failed (Sigma or the tree may be degenerate).",
         call. = FALSE)
  }

  # Conditional mean -- identical formula to exact_conditional_mvn()'s mu.
  mu_v   <- as.numeric(Matrix::solve(chol_uu, -as.matrix(P_uo %*% obs_vals)))
  mu_tip <- mu_v[seq_len(n_miss_tip)]

  # m joint draws at once: W is n_unk x m, one column per draw, one
  # factorisation reused for all of them.
  if (!is.null(seed)) set.seed(as.integer(seed))
  W      <- matrix(stats::rnorm(n_unk * m), n_unk, m)
  Xdraw  <- as.matrix(Matrix::solve(chol_uu, W, system = "Lt"))
  draw_tip <- Xdraw[seq_len(n_miss_tip), , drop = FALSE]

  sd_r      <- henderson$tip_sqrt_d[miss_row]
  mu_orig   <- mu_tip / sd_r
  draw_orig <- draw_tip / sd_r   # recycled row-wise: nrow(draw_tip) == length(sd_r)

  if (!all(is.finite(mu_orig)) || !all(is.finite(draw_orig))) {
    stop("draw_conditional_bm(): non-finite draw produced (numerical ",
         "failure).", call. = FALSE)
  }

  mu_full[cbind(miss_row, miss_col)] <- mu_orig

  latent_list <- vector("list", m)
  for (k in seq_len(m)) {
    Xk <- X
    Xk[cbind(miss_row, miss_col)] <- mu_orig + draw_orig[, k]
    latent_list[[k]] <- Xk
  }

  datasets <- lapply(latent_list, function(Xk) {
    decoded <- .dcb_decode_latent(Xk, trait_map)
    build_completed(data$X_original, decoded, species_col = NULL,
                    input_row_order = NULL, trait_map = data$trait_map)$completed
  })

  imputed_mask <- matrix(FALSE, n, K, dimnames = dimnames(X))
  imputed_mask[cbind(miss_row, miss_col)] <- TRUE

  structure(
    list(datasets = datasets, latent_draws = latent_list, mu_cond = mu_full,
         sigma_hat = Sigma, imputed_mask = imputed_mask, m = m),
    class = "pigauto_draws_conditional_bm"
  )
}

# ---------------------------------------------------------------------------
# .dcb_sigma_em(L, R): EM maximum-likelihood estimate of the K x K trait
# covariance Sigma for vec(L) ~ MVN(0, Sigma %x% R) with missing cells.
#
# Why (2026-09-23, arc/mi-gls-attenuation): the plug-in estimate from
# fit_mvn_bm_inhouse(max_iter = 0) fills each column with its own per-column
# conditional mean, which carries no cross-trait information, and omits the
# conditional-covariance term. With 30% of both traits missing it shrank a
# true phylogenetic correlation of 0.67 to 0.46 (six trees, n = 300), and its
# EM option returned the same value. This estimator is the textbook EM for a
# matrix-normal model with missing entries:
#   E-step: mu_m = C_mo C_oo^{-1} l_o and V_m = C_mm - C_mo C_oo^{-1} C_om,
#           with C = Sigma %x% R;
#   M-step: Sigma_jk = (1/n) [ Lhat_j' R^{-1} Lhat_k
#                              + sum_{a,b} R^{-1}_ab V[(a,j), (b,k)] ].
# Dense linear algebra: intended for the prototype's sizes (n <= ~1000,
# K small). On complete data it returns the closed form in one step.
# ---------------------------------------------------------------------------
.dcb_sigma_em <- function(L, R, max_iter = 200L, tol = 1e-7) {
  L <- as.matrix(L); n <- nrow(L); K <- ncol(L)
  Rinv <- solve(R)
  miss <- is.na(L)
  Lf <- L
  for (j in seq_len(K)) Lf[miss[, j], j] <- 0
  Sigma <- crossprod(Lf, Rinv %*% Lf) / n
  if (!any(miss)) return((Sigma + t(Sigma)) / 2)
  diag(Sigma) <- pmax(diag(Sigma), 1e-6)
  v <- as.vector(L)
  m_idx <- which(is.na(v)); o_idx <- which(!is.na(v))
  tip_of <- ((seq_along(v) - 1L) %% n) + 1L
  trait_of <- ((seq_along(v) - 1L) %/% n) + 1L
  for (it in seq_len(max_iter)) {
    C <- kronecker(Sigma, R)
    C_oo <- C[o_idx, o_idx, drop = FALSE]
    C_mo <- C[m_idx, o_idx, drop = FALSE]
    A <- t(solve(C_oo, t(C_mo)))                 # C_mo C_oo^{-1}
    mu_m <- as.vector(A %*% v[o_idx])
    V_m <- C[m_idx, m_idx, drop = FALSE] - A %*% t(C_mo)
    Lhat <- L; Lhat[miss] <- mu_m
    S_new <- crossprod(Lhat, Rinv %*% Lhat)
    ta <- tip_of[m_idx]; tr <- trait_of[m_idx]
    W <- Rinv[ta, ta, drop = FALSE] * V_m                      # R^{-1}_ab V[(a,j),(b,k)]
    for (j in seq_len(K)) for (k in seq_len(K)) {
      S_new[j, k] <- S_new[j, k] + sum(W[tr == j, tr == k, drop = FALSE])
    }
    S_new <- (S_new + t(S_new)) / (2 * n)
    if (max(abs(S_new - Sigma)) < tol * max(1, max(abs(Sigma)))) {
      Sigma <- S_new; break
    }
    Sigma <- S_new
  }
  Sigma
}
