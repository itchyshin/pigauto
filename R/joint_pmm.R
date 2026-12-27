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

# Which model fills the table, read from the options:
#   pigauto.joint_model      "two_part" (the joint model for all traits in
#                            R/joint_latent_baseline.R; the default) or "shared"
#                            (the older model of 0.13.0: one lambda, or one
#                            trait at a time)
#   pigauto.mar_shift        the old switch: FALSE means "shared", when
#                            pigauto.joint_model is not set
# impute(), fit_pigauto() and the others choose the model once
# (`.pick_model()`) and hold it for the whole call (`.hold_model()`), so the
# held-out cells, the check fit and the filling fit cannot differ.
# Two options of the older model, both off unless set:
#   pigauto.route_margin_se  "auto" takes the per-column route only when its
#                            validation loss is lower by this many paired SE
#   pigauto.route_curve_guard  drop that margin for a trait whose relation to
#                            the other traits is curved
#' @noRd
.pigauto_shift_opt <- function(name) {
  switch(name,
    model = {
      m <- getOption("pigauto.joint_model",
                     if (isFALSE(getOption("pigauto.mar_shift"))) "shared" else "two_part")
      if (identical(m, "shared")) m else "two_part"
    },
    margin = {
      m <- getOption("pigauto.route_margin_se", 0)
      if (is.numeric(m) && length(m) == 1L && is.finite(m) && m > 0) m else 0
    },
    guard = isTRUE(getOption("pigauto.route_curve_guard", FALSE)))
}

# The model for one call: "two_part" (joint) or "shared" (older). An explicit
# `trait_model` decides; then a baseline that the user supplies; then the
# options; then the joint model, except with the neural network of 0.13.0
# (network = "legacy"), which has only been tested on top of the older model.
.pick_model <- function(trait_model, gnn = FALSE, baseline = NULL, network = "columns") {
  legacy <- isTRUE(gnn) && identical(network[1L], "legacy")
  trait_model <- match.arg(trait_model, c("auto", "joint", "older"))
  if (!is.null(baseline)) {   # ("fallback": the joint model was asked for)
    from <- if (is.null(baseline$joint_model)) "shared" else "two_part"
    if (trait_model != "auto" && (trait_model == "older") != (from == "shared")) {
      warning("The supplied 'baseline' comes from the ", if (from == "shared") "older" else "joint",
              " model, so trait_model = \"", trait_model, "\" is not used. Fit the baseline with ",
              "fit_baseline(..., trait_model = \"", trait_model, "\").", call. = FALSE)
    }
    if (legacy && trait_model == "auto" && from == "two_part" &&
        is.null(getOption("pigauto.joint_model"))) {
      message("The supplied 'baseline' comes from the joint model, so the network is trained on top of ",
              "that model, which is not tested enough. For the network of pigauto 0.13.0 fit the baseline ",
              "with fit_baseline(..., trait_model = \"older\").")
    }
    return(from)
  }
  switch(trait_model, joint = return("two_part"), older = return("shared"))
  opt <- getOption("pigauto.joint_model")
  if (!is.null(opt) && !identical(opt, "shared") && !identical(opt, "two_part")) {
    warning("options(pigauto.joint_model) must be \"two_part\" (joint model) or \"shared\" (older model). ",
            "Its present value is not known, so the joint model is used. ",
            "The argument trait_model is the simpler way to choose.", call. = FALSE)
  }
  set <- !is.null(opt) || !is.null(getOption("pigauto.mar_shift"))
  if (!is.null(getOption("pigauto.mar_shift"))) {
    .say_once("mar_shift", "options(pigauto.mar_shift) is no longer needed: the joint model ",
              "for all traits is the default. For the older model use trait_model = \"older\".")
  }
  if (!set && legacy) "shared" else .pigauto_shift_opt("model")
}
.hold_model <- function(model, env = parent.frame()) {
  withr::local_options(pigauto.joint_model = model, .local_envir = env)
}

# A message that is given once in a session (tests can empty `.said`).
.said <- new.env(parent = emptyenv())
.say_once <- function(key, ...) {
  if (exists(key, envir = .said, inherits = FALSE)) return(invisible())
  assign(key, TRUE, envir = .said)
  message(...)
}
.say_older_choice <- function(trait_model) {
  if (identical(trait_model, "older")) {
    .say_once("older", "trait_model = \"older\" is kept so that results of pigauto 0.13.0 can be ",
              "repeated. For new work leave it out: the joint model for all traits had smaller ",
              "shifts and errors in most of our tests.")
  }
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
#' @noRd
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
