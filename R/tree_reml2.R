#' @useDynLib pigauto, .registration = TRUE
#' @importFrom Rcpp evalCpp
NULL

# Tree in the form the compiled two-covariance pass needs: edges in preorder,
# root numbered n + 1, square roots of the root-to-tip distances. Tips are
# observed on the correlation scale (state / sqrt(depth)), which is
# phylo_cor_matrix() also on trees with unequal depths.
.tree2_topology <- function(tree) {
  tree <- ape::reorder.phylo(tree, "cladewise")
  n <- length(tree$tip.label)
  if (is.null(tree$edge.length) || any(!is.finite(tree$edge.length)) ||
      any(tree$edge.length < 0) || !n %in% setdiff(tree$edge[, 1L], tree$edge[, 2L]) - 1L) {
    stop("tree must be rooted with finite, nonnegative branch lengths.", call. = FALSE)
  }
  depth <- ape::node.depth.edgelength(tree)[seq_len(n)]
  if (any(depth <= 0)) stop("Every tip needs a positive root-to-tip distance.", call. = FALSE)
  list(tree = tree, n_tip = n, parent = tree$edge[, 1L], child = tree$edge[, 2L],
       edge_length = as.numeric(tree$edge.length), sqrt_depth = sqrt(depth))
}

# Moments of N(m, s^2) truncated to (lo, hi): log of the probability of the
# interval, mean and variance. Works on the log scale and from the tail the
# interval lies in, so it does not return NaN when the interval is far from m.
.tn_moments <- function(m, s, lo, hi) {
  a <- (lo - m) / s; b <- (hi - m) / s
  flip <- (a + b) > 0
  a2 <- ifelse(flip, -b, a); b2 <- ifelse(flip, -a, b)
  lpb <- stats::pnorm(b2, log.p = TRUE); lpa <- stats::pnorm(a2, log.p = TRUE)
  logZ <- lpb + log1p(-pmin(exp(lpa - lpb), 1 - 1e-300))
  ra <- ifelse(is.finite(a2), exp(stats::dnorm(a2, log = TRUE) - logZ), 0)
  rb <- ifelse(is.finite(b2), exp(stats::dnorm(b2, log = TRUE) - logZ), 0)
  d1 <- ra - rb
  v <- 1 + ifelse(is.finite(a2), a2 * ra, 0) - ifelse(is.finite(b2), b2 * rb, 0) - d1^2
  # far tail, one side open: the difference above cancels; use the limit
  far <- !is.finite(a2) & b2 < -30
  d1[far] <- b2[far] + 1 / b2[far]; v[far] <- 1 / b2[far]^2
  bad <- !is.finite(d1) | !is.finite(v)
  d1[bad] <- ((pmax(a2, -1e8) + pmin(b2, 1e8)) / 2)[bad]; v[bad] <- 1e-8
  v <- pmin(pmax(v, 1e-8), 1)
  list(logZ = logZ, mean = m + ifelse(flip, -1, 1) * s * d1, var = s^2 * v)
}

# One latent multivariate normal for measured and threshold traits, with a
# tree part and a non-tree part (Hadfield & Nakagawa 2010):
#
#   latent = 1 mu' + A + E,  A ~ MN(0, R, Sigma_phy),  E ~ MN(0, I, Sigma_res)
#
# Each trait has its own tree signal
# lambda_k = Sigma_phy[kk] / (Sigma_phy[kk] + Sigma_res[kk]).
#
# Measured traits are their latent values. A threshold trait (yes/no,
# ordered classes, one class against the rest) reports only the interval
# between two cut points that holds its latent value. Its latent scale is
# fixed by Sigma_phy[kk] + Sigma_res[kk] = 1; its mean is free; its cut points
# are given (`cuts`; 0 for yes/no).
#
# Fit: restricted likelihood with the compiled tree pass and its exact
# scores. The class information enters by expectation propagation: each
# measured threshold cell is replaced by a Gaussian site (a pseudo-value and
# its variance) whose product with the rest of the model has the mean and
# variance of the truncated distribution. At the fixed point of the sites
# the score of the Gaussian problem is the score of the approximate marginal
# likelihood (Seeger 2005; Rasmussen & Williams 2006, section 5.5), so the
# fit alternates site updates and a search over the covariances.
#
# After the fit, as in .joint_pmm_sparse(): positive-part James-Stein
# shrinkage of the total between-trait correlations (K >= 3) and first-order
# variance from estimating the covariance parameters (Kackar & Harville
# 1984), both with the sites held fixed.
#
# L: species x traits, NA at hidden cells; class index 1..C in threshold
# columns. Rows are matched to the tree by row names when these are the tip
# labels; otherwise they are taken to be in tip order.
# cuts: NULL (all measured) or a list with one entry per column: NULL for a
# measured trait, the C - 1 increasing cut points for a threshold trait.
# Sigma, lambda: start values and the diagonal targets of the weak penalty
# (nu); for threshold traits the start is variance 1.
# Repeated rows per species (all optional):
# obs_noise: matrix like L; a measured cell holds the mean of its rows and
#   obs_noise the variance of that mean (within-species variance / rows).
# counts: list with one entry per column; for a threshold trait a species x
#   classes matrix of the number of rows in each class (L then only says
#   which cells have rows).
# within: per column; a value above 0 for a threshold trait says its rows
#   are cut from species value + N(0, within). The repeated rows then fix
#   the scale, so the variance of the species value is free (not 1), as in a
#   probit model with a species effect. Cut points other than 0 are given
#   for a row with total variance 1 and are rescaled to the fitted variance.
# design: covariates in the mean of every trait; a numeric matrix with one
#   row per species (row names as in L), without the column of ones.
# Returns NULL when it cannot fit. mu and var: conditional mean and variance
# of the latent value (hidden cells; measured threshold cells too). prob:
# for each threshold trait the class probabilities of every species.
.joint_pmm_tree <- function(L, tree, Sigma = NULL, lambda = 0.5, eps = 1e-8, nu = 2,
                            iter_max = 500L, start = NULL, shrink = TRUE,
                            par_var = TRUE, cuts = NULL, max_outer = 50L,
                            tol = 1e-5, obs_noise = NULL, counts = NULL,
                            within = NULL, design = NULL) {
  n <- nrow(L); K <- ncol(L)
  if (K < 1L || any(colSums(!is.na(L)) < 3L)) return(NULL)
  thr <- if (is.null(cuts)) rep(FALSE, K) else !vapply(cuts, is.null, TRUE)
  if (length(thr) != K) return(NULL)
  top <- tryCatch(.tree2_topology(tree), error = function(e) NULL)
  if (is.null(top) || top$n_tip != n) return(NULL)
  ord <- seq_len(n)
  if (!is.null(rownames(L)) && setequal(rownames(L), top$tree$tip.label)) {
    ord <- match(top$tree$tip.label, rownames(L))
  }
  # Measured traits: work in units of their spread, so bounds mean the same
  # for every trait. Threshold traits: latent scale, variance 1.
  s <- apply(L, 2L, stats::sd, na.rm = TRUE); s[thr] <- 1
  if (any(!is.finite(s) | s <= 0)) return(NULL)
  Lo <- L[ord, , drop = FALSE]
  Y <- sweep(Lo, 2L, s, `/`)
  storage.mode(Y) <- "double"
  hidden <- is.na(Lo)
  noise <- matrix(0, n, K)
  fixed_noise <- matrix(FALSE, n, K)
  if (!is.null(obs_noise)) {
    on <- obs_noise[ord, , drop = FALSE]
    on <- sweep(on, 2L, s^2, `/`)
    on[!is.finite(on) | hidden] <- 0; on[, thr] <- 0
    noise <- on; fixed_noise <- on > 0
  }
  # ---- sites of the measured threshold cells ------------------------------
  # One site per (cell, class with rows). A row is cut from the species
  # value plus within-species noise, so the site sits on the row's latent
  # value; `mult` rows of a species in the same class share one site.
  site <- matrix(FALSE, n, K); site[, thr] <- !hidden[, thr]
  vw_col <- rep(0, K)
  if (!is.null(within)) vw_col[thr] <- pmax(within[thr], 0)
  unit <- thr & vw_col == 0          # threshold traits with total variance 1
  u_cell <- u_col <- integer(0); u_lo <- u_hi <- u_mult <- u_vw <- numeric(0)
  for (j in which(thr)) {
    ct <- c(-Inf, cuts[[j]], Inf); C <- length(ct) - 1L
    if (is.unsorted(cuts[[j]])) return(NULL)
    cm <- if (!is.null(counts) && !is.null(counts[[j]])) {
      counts[[j]][ord, , drop = FALSE]
    } else {
      cls <- as.integer(Lo[, j])
      if (any(!is.na(cls) & (cls < 1L | cls > C))) return(NULL)
      m <- matrix(0, n, C); m[cbind(which(!is.na(cls)), cls[!is.na(cls)])] <- 1; m
    }
    if (ncol(cm) != C) return(NULL)
    cm[hidden[, j], ] <- 0
    w <- which(cm > 0, arr.ind = TRUE)
    u_cell <- c(u_cell, (j - 1L) * n + w[, 1L]); u_col <- c(u_col, rep(j, nrow(w)))
    u_lo <- c(u_lo, ct[w[, 2L]]); u_hi <- c(u_hi, ct[w[, 2L] + 1L])
    u_mult <- c(u_mult, cm[w]); u_vw <- c(u_vw, rep(vw_col[j], nrow(w)))
  }
  any_site <- length(u_cell) > 0L
  u_lo0 <- u_lo; u_hi0 <- u_hi; cut_scale <- rep(1, K)
  # Cut points of a free-scale trait follow the fitted variance of a row.
  rescale_cuts <- function(par) {
    if (!any(thr & !unit)) return(invisible())
    fc <- factors(par)
    tot <- rowSums(fc$A^2) + rowSums(fc$C^2)
    cut_scale <<- ifelse(thr & !unit, sqrt(tot + vw_col), 1)
    u_lo <<- u_lo0 * cut_scale[u_col]; u_hi <<- u_hi0 * cut_scale[u_col]
  }
  tau <- nu_s <- numeric(length(u_cell))
  # Site of a row -> what the species value sees: precision 1 / (1/tau + vw).
  u_prec <- function() 1 / (1 / tau + u_vw)
  push_sites <- function() {
    pr <- u_mult * u_prec()
    P <- rowsum(pr, u_cell); M <- rowsum(pr * nu_s / tau, u_cell)
    cells <- as.integer(rownames(P))
    Y[cells] <<- M[, 1L] / P[, 1L]; noise[cells] <<- 1 / P[, 1L]
    last <<- NULL
  }
  set_sites <- function(m_cav, v_cav, damp = 1) {
    vr <- v_cav + u_vw
    tm <- .tn_moments(m_cav, sqrt(vr), u_lo, u_hi)
    t_new <- pmax(1 / tm$var - 1 / vr, 1e-8)
    n_new <- tm$mean / tm$var - m_cav / vr
    tau <<- (1 - damp) * tau + damp * t_new
    nu_s <<- (1 - damp) * nu_s + damp * n_new
    push_sites()
  }
  n_cell <- sum(!hidden)
  lam <- rep_len(pmin(pmax(ifelse(is.finite(lambda), lambda, 0.5), 0.05), 0.95), K)
  if (is.null(Sigma)) Sigma <- diag(s^2, K)
  Sigma <- .mvn_ensure_pd((Sigma + t(Sigma)) / 2, eps = eps) / tcrossprod(s)
  if (any(thr)) { d <- rep(1, K); d[thr] <- 1 / sqrt(diag(Sigma)[thr]); Sigma <- Sigma * tcrossprod(d) }
  psi_p <- diag(diag(Sigma) * lam, K); psi_r <- diag(diag(Sigma) * (1 - lam), K)

  low <- lower.tri(diag(K), diag = TRUE); dg <- which(diag(K)[low] == 1)
  np <- sum(low); p_all <- 2L * np
  raw_chol <- function(v) { v[dg] <- exp(v[dg]); C <- matrix(0, K, K); C[low] <- v; C }
  # Cholesky factors of the two covariances. Rows of threshold traits are
  # divided by their joint length, which makes their total variance 1.
  factors <- function(par) {
    A0 <- raw_chol(par[seq_len(np)]); C0 <- raw_chol(par[np + seq_len(np)])
    len <- rep(1, K)
    if (any(unit)) len[unit] <- sqrt(rowSums(A0^2) + rowSums(C0^2))[unit]
    list(A0 = A0, C0 = C0, len = len, A = A0 / len, C = C0 / len)
  }
  to_par <- function(S) { C <- t(chol(S)); v <- C[low]; v[dg] <- log(v[dg]); v }
  pen <- function(S, Psi) {       # value and derivative with respect to S
    Si <- chol2inv(chol(S))
    list(v = 0.5 * nu * (as.numeric(determinant(S)$modulus) + sum(Si * Psi)),
         g = 0.5 * nu * (Si - Si %*% Psi %*% Si))
  }
  Xd <- NULL
  if (!is.null(design)) {
    Xd <- cbind(1, as.matrix(design)[ord, , drop = FALSE])
    storage.mode(Xd) <- "double"
    if (anyNA(Xd) || qr(Xd)$rank < ncol(Xd)) return(NULL)
  }
  pass <- function(A, E, predict = FALSE, y = Y, nz = noise) {
    if (is.null(Xd)) {
      tree_reml2_sites_cpp(y, A, E, nz, top$parent, top$child, top$edge_length,
                           top$sqrt_depth, predict)
    } else {
      tree_reml2_design_cpp(y, A, E, nz, Xd, top$parent, top$child, top$edge_length,
                            top$sqrt_depth, predict)
    }
  }
  n_eval <- 0L; last <- NULL
  evaluate <- function(par) {
    if (!is.null(last) && identical(last$par, par)) return(last)
    n_eval <<- n_eval + 1L
    fc <- factors(par); A <- fc$A; C <- fc$C
    Sp <- tcrossprod(A); Sr <- tcrossprod(C)
    r <- tryCatch(pass(A, Sr), error = function(e) NULL)
    out <- list(par = par, f = Inf, g = rep(0, p_all))
    if (!is.null(r) && is.finite(r$nll)) {
      pp <- pen(Sp, psi_p); pr <- pen(Sr, psi_r)
      gA <- (r$grad_A + 2 * pp$g %*% A) * low
      gC <- (2 * (r$grad_E + pr$g) %*% C) * low
      f <- r$nll + pp$v + pr$v
      if (any(unit)) {
        # chain rule through the row lengths, and a ridge that pins the
        # (otherwise free) raw length at 1
        along <- rowSums(gA * A) + rowSums(gC * C)
        u <- log(fc$len^2)
        gA <- (gA - along * A * unit) / fc$len + (2 * u / fc$len^2) * fc$A0 * unit
        gC <- (gC - along * C * unit) / fc$len + (2 * u / fc$len^2) * fc$C0 * unit
        f <- f + sum(u^2) / 2
      }
      gA <- gA[low]; gC <- gC[low]
      gA[dg] <- gA[dg] * fc$A0[low][dg]; gC[dg] <- gC[dg] * fc$C0[low][dg]
      out$f <- f; out$g <- c(gA, gC)
      if (!is.finite(out$f) || any(!is.finite(out$g))) { out$f <- Inf; out$g <- rep(0, p_all) }
    }
    last <<- out
    out
  }
  par0 <- tryCatch(if (is.null(start)) {
    c(to_par(.mvn_ensure_pd(Sigma * tcrossprod(sqrt(lam)), eps)),
      to_par(.mvn_ensure_pd(Sigma * tcrossprod(sqrt(1 - lam)), eps)))
  } else {
    c(to_par(.mvn_ensure_pd(start$Sigma_phy / tcrossprod(s), eps)),
      to_par(.mvn_ensure_pd(start$Sigma_res / tcrossprod(s), eps)))
  }, error = function(e) NULL)
  if (is.null(par0)) return(NULL)
  # Start of the sites: the truncated moments under N(0, 1).
  if (any_site) set_sites(rep(0, length(u_cell)), rep(1, length(u_cell)))
  if (!is.finite(evaluate(par0)$f)) return(NULL)
  # Site updates at fixed covariances (parallel, damped).
  ep <- function(par, sweeps = 40L) {
    fc <- factors(par); A <- fc$A; Sr <- tcrossprod(fc$C)
    for (i in seq_len(sweeps)) {
      r <- tryCatch(pass(A, Sr, TRUE), error = function(e) NULL)
      if (is.null(r)) return(FALSE)
      v <- r$var[u_cell]; m <- r$mu[u_cell]
      pr <- u_prec()
      t_cav <- 1 / v - pr
      okc <- is.finite(t_cav) & t_cav > 1e-8
      v_cav <- ifelse(okc, 1 / t_cav, 1)
      m_cav <- ifelse(okc, v_cav * (m / v - pr * nu_s / tau), 0)
      old <- Y[site]
      set_sites(m_cav, v_cav, damp = 0.6)
      if (max(abs(Y[site] - old) / (1 + abs(old))) < tol) break
    }
    TRUE
  }
  # Standard deviations between exp(-7) and exp(4) trait SDs.
  bound <- function(d, o) { v <- rep(o, np); v[dg] <- d; rep(v, 2L) }
  search <- function(par, iters) tryCatch(
    stats::nlminb(pmin(pmax(par, bound(-7, -50)), bound(4, 50)),
                  function(p) { v <- evaluate(p)$f; if (is.finite(v)) v else 1e10 },
                  gradient = function(p) evaluate(p)$g,
                  lower = bound(-7, -50), upper = bound(4, 50),
                  control = list(iter.max = iters, eval.max = 2L * iters, rel.tol = 1e-11)),
    error = function(e) NULL)
  hat <- par0; n_iter <- 0L; conv <- iter_max < 1L; n_outer <- 0L
  if (iter_max >= 1L) {
    for (outer in seq_len(if (any_site) max_outer else 1L)) {
      n_outer <- outer
      rescale_cuts(hat)
      if (any_site && !ep(hat)) return(NULL)
      f0 <- evaluate(hat)$f
      opt <- search(hat, if (any_site) min(iter_max, 25L) else iter_max)
      if (is.null(opt) || !is.finite(opt$objective) || opt$objective > f0) {
        if (outer == 1L && !any_site) break
        if (is.null(opt)) break
      } else {
        step <- max(abs(opt$par - hat)); hat <- opt$par
        n_iter <- n_iter + opt$iterations
        conv <- identical(opt$convergence, 0L)
        if (!any_site || step < 10 * tol) break
      }
    }
  }
  if (any_site && !ep(hat, 200L)) return(NULL)
  f_hat <- evaluate(hat)$f

  # ---- information matrix: differences of the exact scores ----------------
  # (central; one-sided when there are many parameters, to halve the passes)
  central <- p_all <= 100L
  V_par <- NULL
  if (iter_max >= 1L) {
    V_par <- tryCatch({
      h <- 1e-4
      g0 <- evaluate(hat)$g
      H <- vapply(seq_len(p_all), function(j) {
        q1 <- hat; q1[j] <- q1[j] + h
        if (!central) return((evaluate(q1)$g - g0) / h)
        q2 <- hat; q2[j] <- q2[j] - h
        (evaluate(q1)$g - evaluate(q2)$g) / (2 * h)
      }, numeric(p_all))
      eg <- eigen((H + t(H)) / 2, symmetric = TRUE)
      if (!all(is.finite(eg$values))) stop("H")
      ev <- pmax(eg$values, 1e-6 * max(eg$values))
      eg$vectors %*% (t(eg$vectors) / ev)
    }, error = function(e) NULL)
    # One Newton step with that matrix: the search stops at a score of about
    # 1e-4, this brings it to about 1e-8.
    if (!is.null(V_par)) {
      q <- hat - drop(V_par %*% evaluate(hat)$g)
      if (all(q >= bound(-7, -50)) && all(q <= bound(4, 50)) &&
          isTRUE(evaluate(q)$f <= f_hat)) { hat <- q; f_hat <- evaluate(q)$f }
    }
  }
  score <- max(abs(evaluate(hat)$g))
  # ---- data-chosen shrinkage of the between-trait covariances -------------
  # See .joint_pmm_sparse(): James-Stein on the K(K-1)/2 total correlations.
  up <- upper.tri(diag(K))
  raw <- function(par) { fc <- factors(par); list(Sp = tcrossprod(fc$A), Sr = tcrossprod(fc$C)) }
  off_of <- function(par) { m <- raw(par); stats::cov2cor(m$Sp + m$Sr)[up] }
  keep <- 1
  if (isTRUE(shrink) && !is.null(V_par) && K >= 3L) {
    keep <- tryCatch({
      r0 <- off_of(hat)
      J <- vapply(seq_len(p_all), function(j) {
        q <- hat; q[j] <- q[j] + 1e-6; (off_of(q) - r0) / 1e-6
      }, numeric(length(r0)))
      qf <- sum(r0 * solve(J %*% V_par %*% t(J), r0))
      if (is.finite(qf) && qf > 0) max(0, 1 - (length(r0) - 2) / qf) else 1
    }, error = function(e) 1)
  }
  mats <- function(par) {
    m <- raw(par)
    m$Sp[row(m$Sp) != col(m$Sp)] <- keep * m$Sp[row(m$Sp) != col(m$Sp)]
    m$Sr[row(m$Sr) != col(m$Sr)] <- keep * m$Sr[row(m$Sr) != col(m$Sr)]
    m
  }
  fill_at <- function(par) { m <- mats(par); pass(t(chol(m$Sp)), m$Sr, TRUE) }
  out <- tryCatch(fill_at(hat), error = function(e) NULL)
  if (is.null(out)) return(NULL)
  mis <- which(hidden)
  # ---- variance from estimating the covariance parameters -----------------
  extra <- if (isTRUE(par_var) && !is.null(V_par) && length(mis)) tryCatch({
    G <- vapply(seq_len(p_all), function(j) {
      q1 <- hat; q1[j] <- q1[j] + 1e-4
      if (!central) return((fill_at(q1)$mu[mis] - out$mu[mis]) / 1e-4)
      q2 <- hat; q2[j] <- q2[j] - 1e-4
      (fill_at(q1)$mu[mis] - fill_at(q2)$mu[mis]) / 2e-4
    }, numeric(length(mis)))
    G <- matrix(G, nrow = length(mis))
    v <- pmax(rowSums((G %*% V_par) * G), 0)
    if (all(is.finite(v))) v else NULL
  }, error = function(e) NULL)
  var <- out$var
  if (!is.null(extra)) var[mis] <- var[mis] + extra
  if (!all(is.finite(out$mu)) || !all(is.finite(var)) || any(var[mis] < 0)) return(NULL)

  m <- mats(hat)
  back <- order(ord)
  nm <- colnames(L)
  ss <- tcrossprod(s)
  Sp <- m$Sp * ss; Sr <- m$Sr * ss
  dimnames(Sp) <- dimnames(Sr) <- list(nm, nm)
  # Class probabilities of the threshold traits.
  prob <- NULL
  if (any(thr)) {
    for (j in which(thr)) cuts[[j]] <- cuts[[j]] * cut_scale[j]
    prob <- lapply(which(thr), function(j) {
      ct <- c(-Inf, cuts[[j]], Inf)
      cdf <- vapply(ct, function(x) {
        stats::pnorm((x - out$mu[, j]) / sqrt(var[, j] + vw_col[j]))
      }, numeric(n))
      P <- cdf[, -1L, drop = FALSE] - cdf[, -length(ct), drop = FALSE]
      # One row per species: a measured cell is its class. With repeated
      # rows the probability is that of a further row of the species.
      if (is.null(counts) || is.null(counts[[j]])) {
        seen <- which(!hidden[, j])
        P[seen, ] <- 0; P[cbind(seen, as.integer(Lo[seen, j]))] <- 1
      }
      P <- P[back, , drop = FALSE]; rownames(P) <- rownames(L); P
    })
    names(prob) <- nm[thr]
  }
  mu <- sweep(out$mu, 2L, s, `*`)[back, , drop = FALSE]
  var <- sweep(var, 2L, s^2, `*`)[back, , drop = FALSE]
  dimnames(mu) <- dimnames(var) <- dimnames(L)
  exact <- !is.na(L); exact[, thr] <- FALSE
  exact[ord, ][fixed_noise] <- FALSE
  mu[exact] <- L[exact]                    # measured cells exactly as given
  # With a design: one column of coefficients per trait (first row the
  # intercept).
  cf <- if (is.null(Xd)) stats::setNames(drop(out$beta) * s, nm) else {
    sweep(matrix(out$beta, ncol(Xd), K, dimnames = list(c("(Intercept)", colnames(design)), nm)),
          2L, s, `*`)
  }
  list(mu = mu, var = var, mean = cf,
       Sigma_phy = Sp, Sigma_res = Sr,
       lambda = stats::setNames(diag(Sp) / (diag(Sp) + diag(Sr)), nm),
       prob = prob, n_iter = n_iter,
       converged = conv || score < 1e-3, n_outer = n_outer,
       objective = -f_hat, n_eval = n_eval, score = score, cov_keep = keep,
       par_var_used = !is.null(extra), cuts = cuts,
       engine = list(top = top, Y = Y, noise = noise, hidden = hidden, ord = ord,
                     scale = s, par = hat, V_par = V_par, mats = mats, pass = pass,
                     fill = out$mu, cuts = cuts, thr = thr, L = L, within = vw_col))
}

# Joint conditional draws of all hidden cells, across traits and species, from
# a .joint_pmm_tree() fit. Simulate a complete latent data set from the
# fitted model, fill its hidden cells from its own "measured" cells, and add
# the error of that fill to the real fill (conditional simulation; the error
# of a best linear unbiased prediction does not depend on the data). The
# means are treated as unknown, as in the restricted likelihood. Threshold
# traits are drawn on the latent scale with all other traits and then cut
# into classes. With par_draw the covariance parameters of each draw come
# from their approximate sampling distribution N(estimate, V), so the draws
# also carry their uncertainty.
# Returns a list of m matrices shaped like L (measured cells unchanged;
# class index in threshold columns); attribute "latent" of each holds the
# latent draw.
.joint_pmm_tree_draws <- function(fit, m = 1L, par_draw = TRUE) {
  en <- fit$engine; top <- en$top
  n <- nrow(en$Y); K <- ncol(en$Y); N <- length(top$child) + 1L
  mis <- en$hidden
  site <- en$noise > 0
  back <- order(en$ord)
  par_draw <- isTRUE(par_draw) && !is.null(en$V_par)
  if (par_draw) {
    eg <- eigen(en$V_par, symmetric = TRUE)
    root <- eg$vectors %*% (sqrt(pmax(eg$values, 0)) * t(eg$vectors))
  }
  sd_edge <- sqrt(top$edge_length)
  lapply(seq_len(m), function(i) {
    par <- en$par; base <- en$fill
    if (par_draw) {
      ok <- FALSE
      for (try in 1:20) {
        par <- en$par + drop(root %*% stats::rnorm(length(en$par)))
        b <- tryCatch({ mm <- en$mats(par); en$pass(t(chol(mm$Sp)), mm$Sr, TRUE)$mu },
                      error = function(e) NULL)
        if (!is.null(b) && all(is.finite(b))) { ok <- TRUE; base <- b; break }
      }
      if (!ok) par <- en$par
    }
    mm <- en$mats(par); A <- t(chol(mm$Sp))
    z <- matrix(0, N, K)
    step <- matrix(stats::rnorm((N - 1L) * K), N - 1L, K) * sd_edge
    for (e in seq_len(N - 1L)) z[top$child[e], ] <- z[top$parent[e], ] + step[e, ]
    full <- (z[seq_len(n), , drop = FALSE] %*% t(A)) / top$sqrt_depth +
      matrix(stats::rnorm(n * K), n, K) %*% chol(mm$Sr)
    seen <- full
    seen[site] <- seen[site] + sqrt(en$noise[site]) * stats::rnorm(sum(site))
    seen[mis] <- NA_real_
    err <- full - en$pass(A, mm$Sr, TRUE, y = seen)$mu
    lat <- en$Y; lat[mis] <- base[mis] + err[mis]
    lat <- sweep(lat, 2L, en$scale, `*`)[back, , drop = FALSE]
    d <- lat
    for (j in which(en$thr)) d[, j] <- findInterval(lat[, j], en$cuts[[j]]) + 1L
    d[!is.na(en$L)] <- en$L[!is.na(en$L)]
    dimnames(d) <- dimnames(lat) <- dimnames(fit$mu)
    attr(d, "latent") <- lat
    d
  })
}
