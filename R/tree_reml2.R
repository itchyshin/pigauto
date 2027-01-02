#' @useDynLib pigauto, .registration = TRUE
#' @importFrom Rcpp evalCpp
NULL

# Tree in the form the compiled two-covariance pass needs: edges in preorder,
# root numbered n + 1, square roots of the root-to-tip distances. Tips are
# observed on the correlation scale (state / sqrt(depth)), which is
# phylo_cor_matrix() also on trees with unequal depths.
.tree2_topology <- function(tree) {
  attr(tree, "order") <- NULL                # (it can be wrong after an edit of the branches)
  tree <- ape::reorder.phylo(tree, "cladewise")
  n <- length(tree$tip.label)
  if (is.null(tree$edge.length) || any(!is.finite(tree$edge.length)) ||
      any(tree$edge.length < 0) || !n %in% setdiff(tree$edge[, 1L], tree$edge[, 2L]) - 1L) {
    stop("tree must be rooted with finite, nonnegative branch lengths.", call. = FALSE)
  }
  # Only correlations are used, so the unit of the branches does not matter. In
  # a very large or small one the products below would overflow or vanish.
  # (a power of 4: the same digits, also of the square roots)
  top <- max(tree$edge.length)
  if (top > 0) tree$edge.length <- tree$edge.length / 4^floor(log2(top) / 2)
  depth <- ape::node.depth.edgelength(tree)[seq_len(n)]
  if (any(depth <= 0)) stop("Every tip needs a positive root-to-tip distance.", call. = FALSE)
  list(tree = tree, n_tip = n, parent = tree$edge[, 1L], child = tree$edge[, 2L],
       edge_length = as.numeric(tree$edge.length), sqrt_depth = sqrt(depth))
}

# Moments of N(m, s^2) truncated to (lo, hi): log of the probability of the
# interval, mean and variance. Works on the log scale and from the tail the
# interval lies in, so it does not return NaN when the interval is far from m.
.tn_moments <- function(m, s, lo, hi) {
  n <- max(length(m), length(s), length(lo), length(hi))
  tn_moments_cpp(rep_len(m, n), rep_len(s, n), rep_len(lo, n), rep_len(hi, n))      # (src/ep_sweep.cpp)
}

# The change in a covariate that its effect is for: from one value to the other
# when it has two, else one SD.
.effect_unit <- function(v) if (length(unique(v)) == 2L) diff(range(v)) else stats::sd(v)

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
# start at `cuts` (0 for yes/no), and the distances between them are fitted.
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
# Regulariser (inside the likelihood; one for both covariances). No penalty
# on the size of the variances. For every pair of traits, on the Fisher z
# scale:
#   total correlation (tree + non-tree covariance)  z_T ~ m_ij + tau_ij * t_df
#   tree minus non-tree correlation                 z_P - z_E ~ tau_d * t_df
# The total correlation is what the data know best, so a real link is seen
# there; the split of a link between the two parts is known much less well,
# so the two parts are taken to be alike unless the data say otherwise (they
# can still have opposite signs).
# Every pair of traits is first fitted alone, with normal priors (mean 0; SD 1
# for z_T, 0.5 for the difference). The prior of each value is then taken out of
# its own fitted value and variance (1 / v - 1 / sd^2: exactly the likelihood of
# that value with the other one averaged over its prior), the prior is estimated from all pairs
# together, as in a random-effects meta-analysis, and all traits are fitted
# together under that prior (df = Inf). For z_T every pair has its own centre
# m_ij and spread tau_ij (.z_prior_pairs()): unrelated traits are shrunk to no
# correlation, related traits to what one factor per group of traits would
# give, not to zero, and a strong pair among weak ones is left almost
# untouched. Which way a trait points does not matter. tau_d is one value.
# (This is the prior of the fit. The draws of multi_impute() use fixed, weaker ones: hyper$wide.)
# 0.01 * trace(R^-1) for each correlation matrix R keeps the covariances
# away from singular, and -1/2 log(share (1 - share)) keeps the tree share
# of each trait away from 0 and 1 (not for one trait alone: plain REML).
# After the fit: first-order variance from estimating the covariance
# parameters (Kackar & Harville 1984), with the sites held fixed.
#
# L: species x traits, NA at hidden cells; class index 1..C in threshold
# columns. Rows are matched to the tree by row names when these are the tip
# labels; otherwise they are taken to be in tip order.
# cuts: NULL (all measured) or a list with one entry per column: NULL for a
# measured trait, the C - 1 increasing cut points for a threshold trait. With
# values in three or more classes the distances between them are fitted (cut_at).
# Sigma, lambda: start values; for threshold traits the start is variance 1.
# shrink: FALSE keeps the prior of the first fit (no estimated prior).
# prior_group: optional integer per column; pairs of columns in the same
#   group (the class columns of one unordered trait, or the columns of one
#   composition) are left out of the prior and only get the envelope. The
#   columns of a group with a positive number are treated as classes of an
#   unordered trait; a negative number is a composition.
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
#   for a row with total variance 1; the distances between them are fitted.
# design: covariates in the mean of every trait; a numeric matrix with one
#   row per species (row names as in L), without the column of ones. A
#   factor comes with one column for every level, none left out; the prior of
#   the effects makes them identified and treats all levels alike.
# design_scale: per column of design, the change its effect is for (its prior
#   is N(0, 2.5^2) trait SDs). NULL: from one value to the other for a covariate
#   with two values, else one SD.
# trait: optional, the trait each column belongs to (several class columns, or
#   the zero/not-zero column and the size, are one trait). Used by the penalty
#   for many traits and to put traits into groups for the prior.
# sites: optional start of the sites, a list with one entry (tau, nu) per
#   threshold column, as `sites` of an earlier fit of that column.
# Returns NULL when it cannot fit. mu and var: conditional mean and variance
# of the latent value (hidden cells; measured threshold cells too). prob:
# for each threshold trait the class probabilities of every species.
.joint_pmm_tree <- function(L, tree, Sigma = NULL, lambda = 0.5, eps = 1e-8,
                            iter_max = 500L, start = NULL, shrink = TRUE,
                            prior_group = NULL, prior_df = 1,
                            par_var = TRUE, cuts = NULL, max_outer = 50L,
                            tol = 1e-5, obs_noise = NULL, counts = NULL,
                            within = NULL, design = NULL, obs_cov = NULL,
                            trait = NULL, sites = NULL, design_scale = NULL,
                            need_cov = FALSE) {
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
  # Measured traits are also centred, so that fills do not depend on the
  # units or on a large offset.
  s <- apply(L, 2L, stats::sd, na.rm = TRUE); s[thr] <- 1
  # Species means that are (nearly) equal, of rows that differ: the unit comes
  # from the error of the means.
  if (!is.null(obs_noise)) {
    err <- sqrt(colMeans(ifelse(is.na(L), NA, obs_noise), na.rm = TRUE)); err[!is.finite(err) | thr] <- 0
    s <- pmax(s, 1e-3 * err)
  }
  if (any(!is.finite(s) | s <= 0)) return(NULL)
  ctr <- colMeans(L, na.rm = TRUE); ctr[thr] <- 0
  Lo <- L[ord, , drop = FALSE]
  Y <- sweep(sweep(Lo, 2L, ctr, `-`), 2L, s, `/`)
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
  # Errors of the measured cells of one species that go together (rows of
  # a species whose traits are correlated within a row): the covariances,
  # one row per species, K x K column by column; the variances are in noise.
  noise_off <- NULL; dgK <- (seq_len(K) - 1L) * K + seq_len(K)
  if (!is.null(obs_cov) && K > 1L) {
    oc <- sweep(obs_cov[ord, , drop = FALSE], 2L, as.vector(tcrossprod(s)), `/`)
    gone <- hidden | !fixed_noise
    for (j in seq_len(K)) {                 # nothing for cells without such an error
      cols <- c((j - 1L) * K + seq_len(K), (seq_len(K) - 1L) * K + j)
      oc[gone[, j], cols] <- 0
    }
    oc[!is.finite(oc)] <- 0; oc[, dgK] <- 0
    if (any(oc != 0)) noise_off <- oc
  }
  # ---- sites of the measured threshold cells ------------------------------
  # One site per (cell, class with rows). A row is cut from the species
  # value plus within-species noise, so the site sits on the row's latent
  # value; `mult` rows of a species in the same class share one site.
  site <- matrix(FALSE, n, K); site[, thr] <- !hidden[, thr]
  vw_col <- rep(0, K)
  if (!is.null(within)) vw_col[thr] <- pmax(within[thr], 0)
  unit <- thr & vw_col == 0          # threshold traits with total variance 1
  u_cell <- u_col <- u_cls <- integer(0); u_lo <- u_hi <- u_mult <- u_vw <- numeric(0)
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
    u_cls <- c(u_cls, unname(w[, 2L])); u_lo <- c(u_lo, ct[w[, 2L]]); u_hi <- c(u_hi, ct[w[, 2L] + 1L])
    u_mult <- c(u_mult, cm[w]); u_vw <- c(u_vw, rep(vw_col[j], nrow(w)))
  }
  any_site <- length(u_cell) > 0L
  u_cell <- as.integer(u_cell); u_one <- unique(u_cell); u_at <- match(u_cell, u_one)
  u_lo0 <- u_lo; u_hi0 <- u_hi; cut_scale <- rep(1, K)
  # Cut points. Only the distances between them count: a shift of all of them is a
  # change of the free mean of the trait. So with values in two classes there is
  # nothing to fit, and the cut point follows the fitted variance of a row (cut_scale). With more
  # classes the first cut point stays where it is and every distance to the next one is a
  # parameter, at its most likely value (fit_cuts()), as in the threshold model of
  # Hadfield & Nakagawa (2010) and Mizuno et al. (2025). Set from the class frequencies
  # they would be too wide: relatives are alike, so the species differ less from each other than
  # the variance says. Cut points with no value between them move together.
  cut_at <- cuts; gap <- vector("list", K)
  for (j in which(thr)) {
    seen <- sort(unique(u_cls[u_col == j]))
    if (length(seen) > 2L) gap[[j]] <- pmin(pmax(findInterval(seq_along(cuts[[j]]), seen), 1L), length(seen) - 1L)
  }
  own_cuts <- lengths(gap) > 0L
  cuts_set <- any(own_cuts) && all(unit[thr])
  # The limits of the sites from cut_at.
  place_cuts <- function() for (j in which(own_cuts)) {
    i <- u_col == j; ct <- c(-Inf, cut_at[[j]], Inf)
    u_lo[i] <<- ct[u_cls[i]]; u_hi[i] <<- ct[u_cls[i] + 1L]
  }
  rescale_cuts <- function(par) {
    follow <- thr & !unit & !(own_cuts & cuts_set)
    if (!any(follow)) return(invisible())
    fc <- factors(par)
    tot <- rowSums(fc$A^2) + rowSums(fc$C^2)
    cut_scale[follow] <<- sqrt(tot + vw_col)[follow]
    cuts_set <<- TRUE
    u_lo <<- u_lo0 * cut_scale[u_col]; u_hi <<- u_hi0 * cut_scale[u_col]
    for (j in which(own_cuts)) cut_at[[j]] <<- cuts[[j]] * cut_scale[j]
  }
  tau <- nu_s <- numeric(length(u_cell))
  # Site of a row -> what the species value sees: precision 1 / (1/tau + vw).
  u_prec <- function() 1 / (1 / tau + u_vw)
  push_sites <- function() {
    pr <- u_mult * u_prec()
    v <- site_sums_cpp(pr, pr * nu_s / tau, u_at, length(u_one))
    Y[u_one] <<- v$value; noise[u_one] <<- v$noise
    last <<- NULL
  }
  # One Newton step for the distances between the cut points, on the likelihood of
  # the classes with what the rest of the model says about each row held fixed. At the
  # solution its slope is zero, so the scores of the covariances need no term for
  # it. Returns its size (largest change of a log distance).
  fit_cuts <- function(m_cav, v_cav) {
    if (!any(own_cuts) || !cuts_set) return(0)
    sdv <- sqrt(v_cav + u_vw)
    a <- (u_lo - m_cav) / sdv; b <- (u_hi - m_cav) / sdv
    logZ <- .tn_moments(m_cav, sdv, u_lo, u_hi)$logZ
    d <- function(z) {
      v <- ifelse(is.finite(z), exp(stats::dnorm(z, log = TRUE) - logZ) / sdv, 0)
      v[!is.finite(v)] <- 0; v
    }
    dl <- d(a); dh <- d(b)
    il <- dl^2 - ifelse(is.finite(a), a, 0) * dl / sdv; ih <- dh^2 + ifelse(is.finite(b), b, 0) * dh / sdv
    size <- 0
    for (j in which(own_cuts)) {
      i <- u_col == j; g <- gap[[j]]; G <- max(g); w <- u_mult[i]
      lo <- c(0L, g, 0L)[u_cls[i]]; hi <- c(0L, g, 0L)[u_cls[i] + 1L]      # (0: no cut point)
      tot <- function(v, by) { o <- numeric(G); u <- rowsum(v[by > 0L], by[by > 0L]); o[as.integer(rownames(u))] <- u; o }
      slope <- tot(w * dh[i], hi) - tot(w * dl[i], lo)
      H <- diag(tot(w * ih[i], hi) + tot(w * il[i], lo), G)
      two <- lo > 0L & hi > lo
      off <- tot((w * dl[i] * dh[i])[two], lo[two])
      for (k in seq_len(G - 1L)) H[k, k + 1L] <- H[k + 1L, k] <- -off[k]
      # from cut points to distances: cut point k is the first one plus the distances up to k
      J <- lower.tri(H, diag = TRUE)[, -1L, drop = FALSE] + 0
      first <- match(seq_len(G), g); last_of <- length(g) + 1L - match(seq_len(G), rev(g))
      at <- cut_at[[j]]; now <- at[first[-1L]] - at[last_of[-G]]
      HJ <- crossprod(J, H %*% J)
      to <- tryCatch(drop(solve(HJ + diag(1e-8 + 1e-8 * diag(HJ), G - 1L), crossprod(J, slope))), error = function(e) numeric(G - 1L))
      new <- now * pmin(pmax(1 + to / now, 0.8), 1.25)
      size <- max(size, abs(log(new / now)))
      cut_at[[j]] <<- at + drop(J %*% (new - now))[g]
    }
    place_cuts()
    size
  }
  new_sites <- function(m_cav, v_cav) {
    vr <- v_cav + u_vw
    tm <- .tn_moments(m_cav, sqrt(vr), u_lo, u_hi)
    list(tau = pmax(1 / tm$var - 1 / vr, 1e-8), nu = tm$mean / tm$var - m_cav / vr)
  }
  set_sites <- function(m_cav, v_cav, damp = 1) {
    fit_cuts(m_cav, v_cav)
    new <- new_sites(m_cav, v_cav)
    tau <<- (1 - damp) * tau + damp * new$tau
    nu_s <<- (1 - damp) * nu_s + damp * new$nu
    push_sites()
  }
  # What the rest of the model says about each row: conditional mean and
  # variance of a tree pass with the row's own site taken out.
  cavity <- function(r) site_cavity_cpp(r$mu, r$var, u_cell, tau, nu_s, u_vw)
  n_cell <- sum(!hidden)
  lam <- rep_len(pmin(pmax(ifelse(is.finite(lambda), lambda, 0.5), 0.05), 0.95), K)
  if (is.null(Sigma)) Sigma <- diag(s^2, K)
  Sigma <- .mvn_ensure_pd((Sigma + t(Sigma)) / 2 / tcrossprod(s), eps = eps)
  if (any(thr)) { d <- rep(1, K); d[thr] <- 1 / sqrt(diag(Sigma)[thr]); Sigma <- Sigma * tcrossprod(d) }
  # Pairs of traits under the estimated prior, and its current values.
  up <- upper.tri(diag(K))
  in_prior <- up
  if (!is.null(prior_group)) {
    same <- outer(prior_group, prior_group, function(a, b) !is.na(a) & !is.na(b) & a == b)
    in_prior <- up & !same
  }
  # First fit: normal priors (tau = NA): SD sd0[1] for the total
  # correlation, sd0[2] for tree minus non-tree, on the z scale.
  sd0 <- c(1, 0.5)
  # With two traits the draws do not take the two correlations as alike: SD 2. With more
  # traits this made intervals no better, so they keep the prior of the fit, and so does a zero-heavy
  # count alone (dev/reml_profile/prior.md). One unordered trait with three classes counts as two
  # columns with names of their own, so it takes SD 2 as well.
  # (option for study: another SD; "fit" for the prior of the fit)
  sd_gap <- getOption("pigauto.draw_diff", if (K == 2L && (is.null(trait) || trait[1L] != trait[2L])) 2 else "fit")
  if (identical(sd_gap, "fit")) sd_gap <- NULL
  hyper <- list(t = c(m = 0, tau = NA, df = prior_df), d = c(m = 0, tau = NA, df = prior_df))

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
  # Correlations of a covariance matrix on the z scale, and the derivative
  # with respect to S (symmetric G with d value = sum(G * dS)) of a function
  # whose derivative with respect to each z is dz.
  zmat <- function(S) {
    d <- sqrt(diag(S))
    r <- pmin(pmax(S / tcrossprod(d), -1 + 1e-10), 1 - 1e-10)
    list(d = d, r = r, z = atanh(r[up]))
  }
  zgrad <- function(zm, dz) {
    W <- matrix(0, K, K); W[up] <- dz / (1 - zm$r[up]^2); W <- W + t(W)
    G <- 0.5 * W / tcrossprod(zm$d)
    diag(G) <- -rowSums(W * zm$r) / (2 * zm$d^2)
    G
  }
  # Minus log density of e: normal with SD sd when tau is NA, else tau * t_df
  # (tau: one value, or one for each e).
  psi <- function(e, tau, sd, df = prior_df) {
    if (anyNA(tau)) return(list(v = sum(e^2) / (2 * sd^2), d = e / sd^2))
    if (is.infinite(df)) return(list(v = sum(e^2 / (2 * tau^2)), d = e / tau^2))
    t2 <- df * tau^2
    list(v = sum(0.5 * (df + 1) * log1p(e^2 / t2)), d = (df + 1) * e / (t2 + e^2))
  }
  # The same with the spread averaged over, up to a constant. First: a mixture of
  # normals with the spreads .z_spreads for each e, weight = pairs x spreads.
  # Second: one spread for all e, tau with prior weights w.
  psi_pairs <- function(e, weight) {
    s <- rep(.z_spreads, each = length(e))
    l <- log(weight) - log(s) - e^2 / (2 * s^2); top <- apply(l, 1L, max)
    q <- exp(l - top)
    list(v = -sum(top + log(rowSums(q))), d = e * rowSums(q / s^2) / rowSums(q))
  }
  psi_all <- function(e, tau, w, df) {
    each <- lapply(tau, function(t) psi(e, t, 1, df))
    l <- log(w) - length(e) * log(tau) - vapply(each, `[[`, 0, "v"); q <- exp(l - max(l))
    list(v = -max(l) - log(sum(q)),
         d = drop(vapply(each, function(p) p$d, numeric(length(e))) %*% q) / sum(q))
  }
  # Away from a singular correlation matrix R: ridge * trace(R^-1). With
  # many traits and gaps no species has all the traits, and the likelihood
  # then grows without limit towards a singular matrix; the trace stops
  # that and is next to nothing elsewhere. (A log determinant as well made
  # class probabilities too timid when a trait is predicted very well.)
  ridge <- getOption("pigauto.ridge", 0.01)                             # (option for study)
  # Too many traits for the species. 1 / (R^-1)[i, i] is the share of trait
  # i that the other K - 1 traits do not explain. Maximum likelihood
  # understates it, as a regression with K - 1 predictors does with its
  # residual variance, and with 20 traits and 60 species the fit took chance
  # for structure: it was 190 log-likelihood units above the truth and
  # predicted worse than one trait at a time. dfc * sum(log (R^-1)[i, i])
  # counters that by pulling the K - 1 regression coefficients of each
  # trait towards zero. As James and Stein showed, such a pull only pays
  # for more than two coefficients, by their number less two: K - 3 per
  # trait, shared by the tree and the non-tree matrix, so (K - 3) / 4 for
  # each and nothing with up to three traits (where it would only bias
  # slopes computed from the fills). With many species it is next to nothing.
  # K counts traits: the columns of one unordered trait say much the same
  # about another trait, so they are not that many separate coefficients.
  dfw <- getOption("pigauto.df_where", "parts")                      # (option for study)
  n_trait <- if (is.null(trait)) K else length(unique(trait))
  dfc <- if (dfw == "total") 0 else max(n_trait - 3, 0) / getOption("pigauto.df_pen_div", 4)
  dft <- if (dfw == "parts") 0 else max(n_trait - 3, 0) / getOption("pigauto.df_tot_div", 2)
  df_total <- function(S, zm) {
    if (dft == 0) return(list(v = 0, g = matrix(0, K, K)))
    Si <- chol2inv(chol(S)); d2 <- zm$d^2; di <- diag(Si)
    list(v = dft * sum(log(d2 * di)), g = dft * (diag(1 / d2, K) - Si %*% ((1 / di) * Si)))
  }
  off_edge <- function(S, zm, df = dfc) {
    Si <- chol2inv(chol(S)); d2 <- zm$d^2; di <- diag(Si)
    list(v = ridge * sum(d2 * di) + df * sum(log(d2 * di)),
         g = ridge * (diag(di, K) - Si %*% (d2 * Si)) +
           df * (diag(1 / d2, K) - Si %*% ((1 / di) * Si)))
  }
  inp <- in_prior[up]
  # A star tree: all branches go from the root to a tip, so that the tree part
  # and the non-tree part are the same thing.
  star <- all(top$edge_length[top$child > n] == 0)
  # Which way each trait points (+1 or -1); the centre m is for the
  # correlations after every trait is turned the same way. Set from the
  # pair estimates, so that the answer does not depend on how a trait is coded
  # (yes/no swapped, or a measurement taken with the other sign).
  way <- rep(1, sum(up))
  off <- rep(0, sum(up))      # centre of each pair, from the pair estimates (way is then 1 and m 0)
  # Minus log prior: value, and derivatives with respect to the two covariances.
  prior <- function(Sp, Sr, pairs = TRUE) {
    if (K < 2L) return(list(v = 0, gp = matrix(0, K, K), gr = matrix(0, K, K)))
    zp <- zmat(Sp); zr <- zmat(Sr); zt <- zmat(Sp + Sr)
    # (wide: the prior of a pair fitted alone, for the draws; see hyper_draw below)
    a <- if (isTRUE(hyper$wide)) {
      w <- psi(zt$z[inp], NA, sd0[1L]); w$d <- w$d * way[inp]; w        # (way: taken back below)
    } else if (is.null(hyper$mix)) {
      psi((way * zt$z - off)[inp] - hyper$t[["m"]], hyper$t[["tau"]], sd0[1L], hyper$t[["df"]])
    } else psi_pairs((way * zt$z - off)[inp], hyper$mix$weight)
    if (isTRUE(hyper$wide) && !is.null(sd_gap)) {
      b <- psi((zp$z - zr$z)[inp], NA, sd_gap)
    } else if (is.null(hyper$mix)) {
      b <- psi((zp$z - zr$z)[inp], hyper$d[["tau"]], sd0[2L], hyper$d[["df"]])
    } else {
      b <- psi_all((zp$z - zr$z)[inp], hyper$mix$tau, hyper$mix$tau_weight, hyper$d[["df"]])
    }
    dzt <- dzd <- numeric(length(inp)); if (pairs) { dzt[inp] <- way[inp] * a$d; dzd[inp] <- b$d }
    lt <- df_total(Sp + Sr, zt)
    # The draws of three and four traits keep the tree and the non-tree matrix as far from a singular one as
    # five traits do. Without this, a trait with little tree signal gave it all to another trait.
    dfn <- if (isTRUE(hyper$wide) && n_trait > 2) max(dfc, getOption("pigauto.draw_df", 0.5)) else dfc   # (option for study)
    gt <- zgrad(zt, dzt) + lt$g; lp <- off_edge(Sp, zp, dfn); lr <- off_edge(Sr, zr, dfn)
    list(v = (if (pairs) a$v + b$v else 0) + lp$v + lr$v + lt$v,
         gp = gt + zgrad(zp, dzd) + lp$g, gr = gt + zgrad(zr, -dzd) + lr$g)
  }
  Xd <- NULL
  if (!is.null(design)) {
    # In the units of the prior of the effects (add_effect_prior() in
    # src/tree_reml2.cpp). Columns that depend on each other are all kept:
    # only the intercept has no prior, so the effects are always identified,
    # and leaving one out would treat it differently from the others.
    Xs <- as.matrix(design)
    Xs <- scale(Xs, scale = design_scale %||% apply(Xs, 2L, .effect_unit))
    Xd <- cbind(1, Xs[ord, , drop = FALSE])
    storage.mode(Xd) <- "double"
    if (anyNA(Xd)) return(NULL)
    # The prior is no replacement for data: a trait needs more measured
    # species than independent coefficients.
    if (any(colSums(!is.na(L)) < qr(Xd)$rank + 2L)) return(NULL)
  }
  pass <- function(A, E, predict = FALSE, y = Y, nz = noise, nf = noise_off) {
    # (the same numbers in less time, for up to 16 columns whose errors do not go together)
    if (is.null(nf) && predict && K <= 16L) {
      return(c(tree_score_fast_cpp(y, A, E, nz, matrix(0, 0L, 0L), X1, top$parent, top$child, top$edge_length,
                                   top$sqrt_depth, FALSE, TRUE), list(lat_mu = matrix(0, 0L, 0L), lat_cov = matrix(0, 0L, 0L))))
    }
    if (!is.null(nf)) {
      nf[, dgK] <- nz
      tree_reml2_block_cpp(y, A, E, nz, nf, if (is.null(Xd)) matrix(1, n, 1L) else Xd,
                           top$parent, top$child, top$edge_length, top$sqrt_depth, predict)
    } else if (is.null(Xd)) {
      tree_reml2_sites_cpp(y, A, E, nz, top$parent, top$child, top$edge_length,
                           top$sqrt_depth, predict)
    } else {
      tree_reml2_design_cpp(y, A, E, nz, Xd, top$parent, top$child, top$edge_length,
                            top$sqrt_depth, predict)
    }
  }
  # Likelihood and scores only (the same numbers in about half the time; a
  # quarter for two traits), with the means of the hidden cells: for the
  # searches.
  X1 <- if (is.null(Xd)) matrix(1, n, 1L) else Xd
  # (tree_score_fast_cpp(): the same numbers as tree_reml2_score_cpp(), in half the time for 2 or 3 columns and
  # three quarters for 8; no faster beyond)
  score_cpp <- if (K <= 8L) tree_score_fast_cpp else tree_reml2_score_cpp
  score_pass <- function(A, E, value = FALSE, y = Y, nz = noise) {
    nf <- if (is.null(noise_off)) matrix(0, 0L, 0L) else noise_off
    score_cpp(y, A, E, nz, nf, X1, top$parent, top$child,
              top$edge_length, top$sqrt_depth, value)
  }
  n_eval <- 0L; last <- NULL
  evaluate <- function(par) {
    if (!is.null(last) && identical(last$par, par)) return(last)
    n_eval <<- n_eval + 1L; .still_running()
    fc <- factors(par); A <- fc$A; C <- fc$C
    Sp <- tcrossprod(A); Sr <- tcrossprod(C)
    r <- tryCatch(score_pass(A, Sr), error = function(e) NULL)
    out <- list(par = par, mu = r$mu, var = r$var, f = Inf, g = rep(0, p_all))
    if (!is.null(r) && is.finite(r$nll)) {
      fg <- tryCatch(objective(fc, Sp, Sr, r$nll, r$grad_A, r$grad_E), error = function(e) NULL)
      if (!is.null(fg) && is.finite(fg$f) && all(is.finite(fg$g))) {
        out$f <- fg$f; out$g <- fg$g; out$grad_A <- r$grad_A; out$grad_E <- r$grad_E
      }
    }
    last <<- out
    out
  }
  # Objective and score from the likelihood and its scores: the priors, the
  # shares of the tree part, and the chain rule to par.
  objective <- function(fc, Sp, Sr, nll, grad_A, grad_E, pairs = TRUE) {
    A <- fc$A; C <- fc$C
    pq <- prior(Sp, Sr, pairs)
    gA <- (grad_A + 2 * pq$gp %*% A) * low
    gC <- (2 * (grad_E + pq$gr) %*% C) * low
    # Shares of the tree part away from 0 and 1: -1/2 log(share (1 - share))
    # for every trait. It does not act on the total variance. One trait
    # alone has no correlations to protect and is plain REML. (On a star
    # tree the shares are not in the data: this alone then sets them.)
    dp <- diag(Sp); dr <- diag(Sr); wb <- if (K > 1L || star) 0.5 else 0
    bar_p <- diag(wb * (2 / (dp + dr) - 1 / dp), K); bar_r <- diag(wb * (2 / (dp + dr) - 1 / dr), K)
    gA <- gA + (2 * bar_p %*% A) * low; gC <- gC + (2 * bar_r %*% C) * low
    f <- nll + pq$v + wb * (2 * sum(log(dp + dr)) - sum(log(dp) + log(dr)))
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
    list(f = f, g = c(gA, gC))
  }
  # How the two covariances (lower triangles, one below the other) move with
  # each parameter. Parameter (i, j) of a factor moves row i of it, and with a
  # threshold trait the length of row i, so of both factors.
  cov_at <- matrix(0L, K, K); cov_at[low] <- seq_len(np); cov_at <- cov_at + t(cov_at) - diag(diag(cov_at), K)
  cov_ij <- which(low, arr.ind = TRUE)
  cov_jac <- function(fc) {
    D <- matrix(0, p_all, p_all)
    for (part in 0:1) for (h in seq_len(np)) {
      i <- cov_ij[h, 1L]; j <- cov_ij[h, 2L]
      raw_ij <- if (part) fc$C0[i, j] else fc$A0[i, j]
      by <- if (i == j) raw_ij else 1
      a <- cc <- numeric(K)
      if (part) cc[j] <- by / fc$len[i] else a[j] <- by / fc$len[i]
      if (unit[i]) {
        dl <- raw_ij * by / fc$len[i]^2
        a <- a - fc$A[i, ] * dl; cc <- cc - fc$C[i, ] * dl
      }
      dS <- drop(fc$A %*% a); dS[i] <- 2 * dS[i]; D[cov_at[i, ], part * np + h] <- dS
      dS <- drop(fc$C %*% cc); dS[i] <- 2 * dS[i]; D[np + cov_at[i, ], part * np + h] <- dS
    }
    D
  }
  # Curvature of the objective at par, with the sites held fixed, and the
  # derivatives of the hidden cells' means (`fills`), without a tree pass for
  # every parameter. The likelihood gives its average information (see
  # tree_reml2_info_cpp()). All the rest (priors, second derivatives of the
  # covariances) is by differences of the score with the two covariance scores
  # of the likelihood held fixed, which need no tree pass.
  average_info <- function(par, fills = FALSE, expected = FALSE, pairs = TRUE) {
    fc <- factors(par)
    if (expected) gP <- gE <- matrix(0, K, K) else {
      e <- evaluate(par); gP <- e$grad_A %*% solve(fc$A) / 2; gE <- e$grad_E
    }
    rest <- function(q) {
      fq <- factors(q)
      objective(fq, tcrossprod(fq$A), tcrossprod(fq$C), 0, 2 * gP %*% fq$A, gE, pairs)$g
    }
    g0 <- rest(par)
    R <- vapply(seq_len(p_all), function(j) { q <- par; q[j] <- q[j] + 1e-6; (rest(q) - g0) / 1e-6 }, numeric(p_all))
    D <- cov_jac(fc)
    nf <- if (is.null(noise_off)) matrix(0, 0L, 0L) else noise_off
    r <- tree_reml2_info_cpp(Y, fc$A, tcrossprod(fc$C), noise, nf, X1, top$parent, top$child,
                             top$edge_length, top$sqrt_depth, D, fills, expected)
    list(H = r$H + (R + t(R)) / 2, G = r$G)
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
  if (any_site && length(st <- unlist(lapply(sites, `[[`, "tau"))) == length(tau)) {
    tau <- st; nu_s <- unlist(lapply(sites, `[[`, "nu"))
    rescale_cuts(par0); push_sites()
  }
  if (!is.finite(evaluate(par0)$f)) return(NULL)
  # Site updates at fixed covariances (parallel, damped).
  ep <- function(par, sweeps = 40L, near = tol) {
    .still_running()
    fc <- factors(par); A <- fc$A; Sr <- tcrossprod(fc$C)
    # Fixed cut points: the loop below, compiled (src/ep_sweep.cpp)
    if (!(any(own_cuts) && cuts_set) && !isFALSE(getOption("pigauto.ep_compiled"))) {
      seen <- !is.null(last$mu) && identical(last$par, par)
      r <- ep_damped_cpp(Y, A, Sr, noise, if (is.null(noise_off)) matrix(0, 0L, 0L) else noise_off, X1,
                         top$parent, top$child, top$edge_length, top$sqrt_depth, u_cell, u_at, u_one, u_lo, u_hi, u_mult, u_vw,
                         tau, nu_s, if (seen) last$mu else numeric(), if (seen) last$var else numeric(), sweeps, 0.6, near, K <= 8L)
      if (r$steps > 0L) { tau <<- r$tau; nu_s <<- r$nu; Y <<- r$y; noise <<- r$noise; last <<- NULL }
      return(r$ok)
    }
    for (i in seq_len(sweeps)) {
      # (the likelihood at par, with these sites, has just made this pass)
      r <- if (i == 1L && !is.null(last$mu) && identical(last$par, par)) last else
        tryCatch(score_pass(A, Sr), error = function(e) NULL)
      if (is.null(r)) return(FALSE)
      cav <- cavity(r)
      old <- Y[site]
      set_sites(cav$m, cav$v, damp = 0.6)
      if (max(abs(Y[site] - old) / (1 + abs(old))) < near) break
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
  # Inverse curvature for the searches. Where the objective curves the wrong
  # way (heavy-tailed priors do, far out) the size of the curvature counts, so that
  # every step goes down and none is very long. `mu` shortens them further.
  search_curv <- function(x, mu = 0) tryCatch({
    eg <- eigen(average_info(x)$H, symmetric = TRUE)
    ev <- abs(eg$values) + mu
    eg$vectors %*% (t(eg$vectors) / pmax(ev, 1e-6 * max(ev)))
  }, error = function(e) NULL)
  # With sites, first choice: parameters and sites move together. Every tree
  # pass gives a Newton step for the parameters (curvature from
  # average_info()) and new values for the sites; both are taken at once and
  # the sequence is speeded up with the last few steps (Anderson 1965). It
  # ends where the slower search below ends: no score, sites that reproduce
  # themselves. FALSE when it does not get there; the next search
  # then starts from the best place it saw.
  together_search <- function(max_it = 60L) {
    lo <- bound(-7, -50); hi <- bound(4, 50)
    x <- pmin(pmax(hat, lo), hi)
    keep_sites <- list(tau, nu_s)
    w <- 1 / sqrt(length(tau)); ip <- seq_len(p_all)
    Z <- Fr <- Hi <- NULL; best <- Inf; back <- NULL; short <- 1; since <- 0L
    done <- tryCatch({
      rescale_cuts(x)
      ok <- FALSE
      for (it in seq_len(max_it)) {
        e <- evaluate(x)
        if (!is.finite(e$f)) stop("objective")
        if (is.null(Hi) || it %in% c(10L, 25L, 40L)) {
          Hi <- search_curv(x, if (it < 10L) 10 else 0)
          Z <- Fr <- back <- NULL; best <- Inf; short <- 1
        }
        held <- (x <= lo + 1e-12 & e$g > 0) | (x >= hi - 1e-12 & e$g < 0)
        g <- e$g; g[held] <- 0
        dir <- -drop(Hi %*% g); dir[held] <- 0
        dir <- dir * min(1, 0.3 / max(abs(dir), 1e-12))
        cav <- cavity(e); by <- fit_cuts(cav$m, cav$v); new <- new_sites(cav$m, cav$v)
        fr <- c(dir, w * (new$tau - tau), w * (new$nu - nu_s))
        if (!all(is.finite(fr))) stop("step")
        left <- max(abs(dir), abs(fr[-ip]) / w, by)
        z <- c(x, w * tau, w * nu_s)
        size <- sqrt(sum(fr^2))
        since <- since + 1L
        if ((size > 3 * best || since > 12L) && !is.null(back)) {
          since <- 0L
          # It went astray: back to the best place so far, forget the steps
          # in between, and go on with shorter ones.
          x <- back$x; tau <<- back$tau; nu_s <<- back$nu
          rescale_cuts(x); push_sites()
          fr <- back$fr; z <- back$z; Z <- Fr <- NULL
          short <- short / 2; best <- Inf
          if (short < 0.05) stop("steps")
        } else if (size < best) {
          since <- 0L; best <- size; back <- list(x = x, tau = tau, nu = nu_s, fr = fr, z = z)
        }
        Z <- cbind(Z, z); Fr <- cbind(Fr, fr)
        if (ncol(Z) > 6L) { Z <- Z[, -1L]; Fr <- Fr[, -1L] }
        step <- short * fr
        if (ncol(Z) > 1L) {
          dF <- Fr[, -1L, drop = FALSE] - Fr[, -ncol(Fr), drop = FALSE]
          dZ <- Z[, -1L, drop = FALSE] - Z[, -ncol(Z), drop = FALSE]
          a <- qr.coef(qr(dF), fr); a[is.na(a)] <- 0
          step <- step - drop((dZ + short * dF) %*% a)
        }
        # Done: nothing moves, nor would it further along the way it came
        # (on a flat ridge every step is small, far from the end).
        # One or two traits: closer, their ridges are the flattest.
        near <- if (K > 2L) 10 * tol else 0.1 * tol
        if (left < near && max(abs(step[ip])) < 10 * max(near, tol)) { ok <- TRUE; break }
        z <- z + step
        x <- pmin(pmax(z[ip], lo), hi)
        tau <<- pmax(z[p_all + seq_along(tau)] / w, 1e-8); nu_s <<- z[p_all + length(tau) + seq_along(tau)] / w
        rescale_cuts(x); push_sites()
      }
      n_iter <<- n_iter + it
      ok
    }, error = function(e) FALSE)
    if (done) hat <<- x else {
      if (is.null(back)) back <- list(x = hat, tau = keep_sites[[1L]], nu = keep_sites[[2L]])
      hat <<- back$x; tau <<- back$tau; nu_s <<- back$nu
      rescale_cuts(hat); push_sites()
    }
    done
  }
  # With sites, second choice: a quasi-Newton search with the sites settled
  # after every step, so that the scores are those of one smooth function of
  # the parameters. Its curvature can be far smaller than at fixed sites (a
  # zero-inflated count: whether it is zero, and its size when it is not), and
  # then the other searches circle round the solution. The function itself is
  # not at hand, so a step is judged by the slope along it.
  settled_search <- function(max_it = 60L) {
    lo <- bound(-7, -50); hi <- bound(4, 50)
    at <- function(x) {
      rescale_cuts(x)
      if (!ep(x, 100L, 0.01 * tol)) return(NULL)
      e <- evaluate(x)
      g <- e$g; g[(x <= lo + 1e-12 & g > 0) | (x >= hi - 1e-12 & g < 0)] <- 0
      if (is.finite(e$f)) list(x = x, g = g, tau = tau, nu = nu_s)
    }
    now <- at(pmin(pmax(hat, lo), hi)); Hi <- if (!is.null(now)) search_curv(now$x)
    for (it in seq_len(max_it)) {
      if (is.null(now) || is.null(Hi)) return(FALSE)
      dir <- -drop(Hi %*% now$g); slope <- sum(dir * now$g)
      if (max(abs(dir)) < tol) { hat <<- now$x; n_iter <<- n_iter + it; return(TRUE) }
      t <- min(1, 0.5 / max(abs(dir)))
      repeat {
        new <- at(pmin(pmax(now$x + t * dir, lo), hi))
        if (!is.null(new) && sum(new$g * dir) < -0.9 * slope) break     # (not far beyond the lowest point)
        t <- t / 3
        if (t < 1e-3) return(FALSE)
        tau <<- now$tau; nu_s <<- now$nu
        push_sites()
      }
      sv <- new$x - now$x; yv <- new$g - now$g; sy <- sum(sv * yv)
      if (sy > 0.1 * t * -slope * t) {
        Hy <- drop(Hi %*% yv)
        Hi <- Hi + ((sy + sum(yv * Hy)) / sy^2) * tcrossprod(sv) - (tcrossprod(Hy, sv) + tcrossprod(sv, Hy)) / sy
      } else Hi <- Hi + 2 * tcrossprod(sv) / (t * -slope * t)      # (hardly curved here: go further next time)
      now <- new
    }
    FALSE
  }
  # With sites, otherwise: one quasi-Newton search in which the sites follow the
  # covariances. After every step the sites are brought up to date (a few
  # sweeps; they are close already), and the curvature learned so far is
  # kept (differences of scores are taken at the same sites). Alternating
  # full site updates with a fresh search, as before, relearned the
  # curvature in every round and took ten times as many tree passes.
  H_keep <- NULL
  joint_search <- function(max_it) {
    lo <- bound(-7, -50); hi <- bound(4, 50)
    x <- pmin(pmax(hat, lo), hi)
    rescale_cuts(x)
    if (!ep(x)) return(NULL)
    e <- evaluate(x)
    if (!is.finite(e$f)) return(NULL)
    # The inverse curvature starts from the average information; the updates
    # below then learn what the moving sites add to it.
    Hi <- H_keep %||% search_curv(x)
    fresh <- is.null(Hi)
    if (fresh) Hi <- diag(p_all)
    done <- FALSE; it <- 0L
    while (it < max_it) {
      it <- it + 1L
      held <- (x <= lo + 1e-12 & e$g > 0) | (x >= hi - 1e-12 & e$g < 0)
      g <- e$g; g[held] <- 0
      dir <- -drop(Hi %*% g); dir[held] <- 0
      if (!all(is.finite(dir)) || sum(dir * g) > -1e-12 * sum(g^2)) {
        Hi <- diag(p_all); fresh <- TRUE; dir <- -g
      }
      t <- if (fresh) min(1, 0.5 / max(abs(dir), 1e-12)) else min(1, 2 / max(abs(dir), 1e-12))
      eq <- NULL
      repeat {
        q <- pmin(pmax(x + t * dir, lo), hi)
        eq <- evaluate(q)
        if (is.finite(eq$f) && eq$f <= e$f + 1e-4 * sum(g * (q - x))) break
        t <- t / 2
        if (t < 1e-10) { eq <- NULL; break }
      }
      if (is.null(eq)) {
        if (fresh) break
        Hi <- diag(p_all); fresh <- TRUE; next
      }
      sv <- q - x; yv <- eq$g - e$g
      sy <- sum(sv * yv)
      if (sy > 1e-10 * sqrt(sum(sv^2) * sum(yv^2))) {
        if (fresh) { Hi <- diag(sy / sum(yv^2), p_all); fresh <- FALSE }
        Hy <- drop(Hi %*% yv)
        Hi <- Hi + ((sy + sum(yv * Hy)) / sy^2) * tcrossprod(sv) -
          (tcrossprod(Hy, sv) + tcrossprod(sv, Hy)) / sy
      }
      x <- q
      # (the sites are brought up to date after every second step, and
      # after every step near the end)
      if (it %% 2L == 0L || max(abs(sv)) < 10 * tol) {
        old <- Y[site]
        rescale_cuts(x)
        if (!ep(x, 1L)) return(NULL)
        moved <- max(abs(Y[site] - old) / (1 + abs(old)))
        e <- evaluate(x)
        if (!is.finite(e$f)) return(NULL)
      } else { e <- eq; moved <- Inf }
      if (max(abs(sv)) < 10 * tol && moved < 10 * tol) { done <- TRUE; break }
    }
    H_keep <<- if (fresh) NULL else Hi
    list(par = x, iterations = it, converged = done)
  }
  # Search under an estimated prior, without sites. The priors are stiff
  # (a spread of 0.05 on the z scale is a precision of 400) and a
  # quasi-Newton search learns that slowly, pair by pair. Here the
  # curvature is put together: that of the data, as expected at the start
  # (H_data), plus that of the priors at the current values, which needs no
  # tree pass: each prior term is a function of one z, and the z are
  # functions of the parameters (prior_jac()).
  prior_parts <- function(par) {
    m <- raw(par)
    c((way * zmat(m$Sp + m$Sr)$z - off)[inp] - hyper$t[["m"]], (zmat(m$Sp)$z - zmat(m$Sr)$z)[inp])
  }
  # Derivatives of prior_parts(): one row for each of its values.
  prior_jac <- function(par) {
    fc <- factors(par); D <- cov_jac(fc)
    at <- which(up, arr.ind = TRUE)[inp, , drop = FALSE]
    dz <- function(S, D) {
      d <- 1 / diag(S); r <- zmat(S)$r[at]
      (sqrt(d[at[, 1L]] * d[at[, 2L]]) * D[cov_at[at], , drop = FALSE] -
         r / 2 * (d[at[, 1L]] * D[dg[at[, 1L]], , drop = FALSE] + d[at[, 2L]] * D[dg[at[, 2L]], , drop = FALSE])) / (1 - r^2)
    }
    Sp <- tcrossprod(fc$A); Sr <- tcrossprod(fc$C)
    Dp <- D[seq_len(np), , drop = FALSE]; Dr <- D[np + seq_len(np), , drop = FALSE]
    rbind(way[inp] * dz(Sp + Sr, Dp + Dr), dz(Sp, Dp) - dz(Sr, Dr))
  }
  prior_curv <- function(par) {
    e0 <- prior_parts(par)
    J <- prior_jac(par)
    h <- seq_len(sum(inp))
    # weight of each term: its curvature, or for a t term that of the
    # normal that touches it and lies above it
    wt <- function(e, hy, sd) {
      if (anyNA(hy[["tau"]])) return(rep(1 / sd^2, length(e)))
      if (is.infinite(hy[["df"]])) return(rep_len(1 / hy[["tau"]]^2, length(e)))
      (hy[["df"]] + 1) / (hy[["df"]] * hy[["tau"]]^2 + e^2)
    }
    crossprod(J * sqrt(c(wt(e0[h], hyper$t, sd0[1L]), wt(e0[-h], hyper$d, sd0[2L]))))
  }
  H_last <- NULL
  newton_search <- function(max_it = 60L) {
    lo <- bound(-7, -50); hi <- bound(4, 50)
    x <- pmin(pmax(hat, lo), hi)
    e <- evaluate(x)
    if (!is.finite(e$f)) return(FALSE)
    H_data <- average_info(x, expected = TRUE, pairs = FALSE)$H
    done <- FALSE
    for (it in seq_len(max_it)) {
      # (nearer by now: take it again; if still not there, by differences of
      # the scores, a tree pass for every parameter)
      if (it == 5L) H_data <- average_info(x, pairs = FALSE)$H
      if (it %in% c(18L, 30L, 45L)) {
        H <- vapply(seq_len(p_all), function(j) {
          q <- x; q[j] <- q[j] + 1e-4; (evaluate(q)$g - e$g) / 1e-4
        }, numeric(p_all))
        H_data <- (H + t(H)) / 2 - prior_curv(x)
      }
      held <- (x <= lo + 1e-12 & e$g > 0) | (x >= hi - 1e-12 & e$g < 0)
      g <- e$g; g[held] <- 0
      B <- H_data + prior_curv(x)
      dir <- tryCatch(-drop(chol2inv(chol(B)) %*% g), error = function(e) {
        tryCatch(-drop(inv_floor(B) %*% g), error = function(e) NULL)
      })
      if (is.null(dir) || !all(is.finite(dir))) break
      dir[held] <- 0
      if (sum(dir * g) >= 0) break
      t <- 1; eq <- NULL
      repeat {
        q <- pmin(pmax(x + t * dir, lo), hi)
        eq <- evaluate(q)
        if (is.finite(eq$f) && eq$f <= e$f + 1e-4 * sum(g * (q - x))) break
        t <- t / 2
        if (t < 1e-8) { eq <- NULL; break }
      }
      if (is.null(eq)) break
      step <- max(abs(q - x)); x <- q; e <- eq
      n_iter <<- n_iter + 1L
      if (step < 10 * tol) { done <- TRUE; break }
    }
    hat <<- x
    done
  }
  # The same with sites, from far away: damped steps (Levenberg-Marquardt),
  # each followed by one update of the sites, until a step promises less than
  # half a unit of the objective.
  approach <- function(max_it = 40L) {
    lo <- bound(-7, -50); hi <- bound(4, 50)
    x <- pmin(pmax(hat, lo), hi)
    rescale_cuts(x)
    if (!ep(x)) return(FALSE)
    e <- evaluate(x); mu <- 1
    for (it in seq_len(max_it)) {
      if (!is.finite(e$f)) return(FALSE)
      if (it %in% c(1L, 8L, 20L)) H_data <- average_info(x, expected = TRUE, pairs = FALSE)$H
      held <- (x <= lo + 1e-12 & e$g > 0) | (x >= hi - 1e-12 & e$g < 0)
      g <- e$g; g[held] <- 0
      B <- H_data + prior_curv(x)
      ok <- FALSE
      for (try in 1:20) {
        Bi <- tryCatch(chol2inv(chol(B + diag(mu, p_all))), error = function(e) NULL)
        if (!is.null(Bi)) {
          dir <- -drop(Bi %*% g); dir[held] <- 0
          q <- pmin(pmax(x + dir, lo), hi); eq <- evaluate(q)
          if (is.finite(eq$f) && eq$f <= e$f + 0.1 * sum(g * dir)) { ok <- TRUE; break }
        }
        mu <- 5 * mu
      }
      if (!ok) return(FALSE)
      x <- q; n_iter <<- n_iter + 1L
      rescale_cuts(x)
      if (!ep(x, 1L)) return(FALSE)
      e <- evaluate(x)
      if (try == 1L) mu <- mu / 5
      if (-sum(dir * g) < 0.5) { hat <<- x; return(TRUE) }
    }
    FALSE
  }
  mis <- which(hidden); dfill <- NULL
  hat <- par0; n_iter <- 0L; conv <- iter_max < 1L; n_outer <- 0L; msg <- ""
  f_hat <- NA_real_; V_par <- NULL
  # (information matrix: central differences of the exact scores; one-sided
  # when there are many parameters, to halve the passes)
  central <- p_all <= 100L && !any_site
  inv_floor <- function(H) {
    eg <- eigen(H, symmetric = TRUE)
    if (!all(is.finite(eg$values))) stop("H")
    ev <- pmax(eg$values, 1e-6 * max(eg$values))
    eg$vectors %*% (t(eg$vectors) / ev)
  }
  # With sites, the curvature at fixed sites can be negative along a direction
  # that the data say little about (is a count zero, and how large is it
  # when it is not). Inverted, that gives steps that leave the solution and
  # variances without bound. So along each direction the curvature is at least
  # a tenth of the expected information plus that of the priors.
  lifted <- FALSE
  lift <- function(H) {
    lifted <<- FALSE
    if (!any_site || K < 3L) return(H)
    tryCatch({
      B <- average_info(hat, expected = TRUE, pairs = FALSE)$H + prior_curv(hat)
      B <- (B + t(B)) / 2
      # (the other terms of the objective can make this one negative too)
      eb <- eigen(B, symmetric = TRUE)
      if (min(eb$values) <= 1e-8 * max(eb$values)) {
        B <- eb$vectors %*% (pmax(eb$values, 1e-3 * max(eb$values)) * t(eb$vectors))
      }
      R <- chol(B)
      Ri <- backsolve(R, diag(p_all))
      eg <- eigen(crossprod(Ri, H %*% Ri), symmetric = TRUE)
      if (min(eg$values) >= 0.1) return(H)
      lifted <<- TRUE
      Q <- crossprod(R, eg$vectors)
      Q %*% (pmax(eg$values, 0.1) * t(Q))
    }, error = function(e) H)
  }
  joint <- !identical(getOption("pigauto.joint_search"), FALSE)   # (FALSE: the older alternating search, for study)
  fit_once <- function(hess = TRUE, search_first = TRUE) {
    there <- FALSE         # (one or two traits: parameters and sites at the solution)
    if (!search_first) {
      conv <<- TRUE
    } else if (iter_max >= 1L && any_site && joint) {
      n_outer <<- n_outer + 1L
      near <- approach()
      if (near && (if (K > 2L) together_search(60L) else together_search(30L) || settled_search())) {
        conv <<- TRUE; there <- K <= 2L
      } else {
        H_keep <<- NULL
        opt <- joint_search(max(iter_max, 25L * max_outer))
        if (is.null(opt)) return(FALSE)
        hat <<- opt$par; n_iter <<- n_iter + opt$iterations
        conv <<- opt$converged
      }
      msg <<- "joint search"
    } else if (iter_max >= 1L) {
      # (without sites: the search is started again, up to three times,
      # when it stops at its iteration limit)
      for (outer in seq_len(if (any_site) max_outer else 3L)) {
        n_outer <<- n_outer + 1L
        rescale_cuts(hat)
        if (any_site && !ep(hat)) return(FALSE)
        f0 <- evaluate(hat)$f
        opt <- search(hat, if (any_site) min(iter_max, 25L) else iter_max)
        if (is.null(opt) || !is.finite(opt$objective) || opt$objective > f0) {
          if (outer == 1L && !any_site) break
          if (is.null(opt)) break
        } else {
          step <- max(abs(opt$par - hat)); hat <<- opt$par
          n_iter <<- n_iter + opt$iterations
          conv <<- identical(opt$convergence, 0L); msg <<- opt$message
          if ((!any_site && conv) || (any_site && step < 10 * tol)) break
        }
      }
    }
    if (any_site && !ep(hat, 200L)) return(FALSE)
    f_hat <<- evaluate(hat)$f
    V_par <<- NULL
    if (iter_max >= 1L && hess) {
      # Newton steps with the information matrix (differences of the exact
      # scores), halved until the objective falls. The search above stops
      # at a score of about 1e-4, or much earlier under a tight prior; this
      # brings it down. The last matrix is the one reported.
      # The same passes give the derivatives of the filled values, which the
      # variance of the fills needs below.
      info <- function() tryCatch({
        h <- 1e-4
        dfill <<- NULL
        e0 <- evaluate(hat); g0 <- e0$g
        G <- if (isTRUE(par_var)) matrix(0, length(mis), p_all)
        H <- vapply(seq_len(p_all), function(j) {
          q1 <- hat; q1[j] <- q1[j] + h
          e1 <- evaluate(q1)
          if (central) { q2 <- hat; q2[j] <- q2[j] - h; e2 <- evaluate(q2) } else e2 <- e0
          h2 <- if (central) 2 * h else h
          if (!is.null(G)) G[, j] <<- if (is.null(e1$mu) || is.null(e2$mu)) NA else (e1$mu[mis] - e2$mu[mis]) / h2
          (e1$g - e2$g) / h2
        }, numeric(p_all))
        if (!is.null(G)) dfill <<- list(par = hat, G = G)
        H_last <<- lift((H + t(H)) / 2)
        inv_floor(H_last)
      }, error = function(e) NULL)
      many <- p_all > 100L
      if (many) info <- function() tryCatch(inv_floor(average_info(hat)$H), error = function(e) NULL)
      V_par <<- info()
      far <- 0
      # With sites the steps and the site updates take turns until neither
      # moves, so that the answer does not depend on the path of the search.
      # Not for one or two traits whose search got there: on a flat ridge the
      # turns can lead away from the solution again, each further than the last.
      for (turn in seq_len(if (there) 0L else if (any_site) 12L else 1L)) {
        went <- 0
        if (!is.null(V_par)) for (step in seq_len(8L)) {
          g <- evaluate(hat)$g
          dir <- drop(V_par %*% g)
          if (sum(g * dir) < (if (any_site) tol^2 else 1e-6)) break
          moved <- FALSE
          for (half in 0:6) {
            q <- pmin(pmax(hat - dir / 2^half, bound(-7, -50)), bound(4, 50))
            if (isTRUE(evaluate(q)$f < f_hat)) {
              far <- far + max(abs(q - hat)); went <- max(went, max(abs(q - hat)))
              hat <<- q; f_hat <<- evaluate(q)$f; moved <- TRUE; break
            }
          }
          if (!moved) break
          # the matrix is kept while the steps are small
          if (far > 0.05) { V_par <<- info(); far <- 0; if (is.null(V_par)) break }
        }
        if (!any_site || is.null(V_par) || went < tol) break
        rescale_cuts(hat)
        if (!ep(hat, 200L)) return(FALSE)
        f_hat <<- evaluate(hat)$f
      }
      # With many parameters one tree pass for each is the slowest part of the
      # fit. The steps above then use the average information, and the matrix
      # reported is that one, corrected by differences of the scores along the
      # directions the data say least about (more of them with few species).
      if (many) V_par <<- tryCatch({
        ai <- average_info(hat, isTRUE(par_var))
        H <- ai$H; m <- min(max(50L, ceiling(3e4 / n)), p_all)
        Q <- eigen(H, symmetric = TRUE)$vectors[, p_all + 1L - seq_len(m), drop = FALSE]
        g0 <- evaluate(hat)$g
        B <- vapply(seq_len(m), function(j) (evaluate(hat + 1e-4 * Q[, j])$g - g0) / 1e-4, g0) - H %*% Q
        BQ <- crossprod(Q, B); BQ <- (BQ + t(BQ)) / 2
        H <- H + tcrossprod(B, Q) + tcrossprod(Q, B) - Q %*% BQ %*% t(Q)
        if (isTRUE(par_var)) dfill <<- list(par = hat, G = ai$G)
        H_last <<- lift(H)
        inv_floor(H_last)
      }, error = function(e) NULL)
    }
    TRUE
  }
  raw <- function(par) {
    fc <- factors(par); list(Sp = tcrossprod(fc$A), Sr = tcrossprod(fc$C), A = fc$A, C = fc$C)
  }
  # ---- first stage by pairs ------------------------------------------------
  # Every pair of traits is fitted alone (2 x 2 tree and non-tree
  # covariances, wide priors). The centre and spread of the prior come from
  # these pair estimates and their variances, and so does a start. Then two
  # searches for all traits together under that prior, one from the start
  # and one from "no correlations"; the lower objective is kept, so the fit
  # is never worse than separate fits by its own criterion. One long search
  # for all traits under wide priors, as before, did not settle with many
  # traits and few species.
  # With threshold traits the objective is not comparable between starts (the
  # sites differ), so there is one search, from the pair estimates. Taking
  # the pairs from a joint fit of all columns instead, as before, gave
  # correlations that the penalty for many traits had already pulled to zero;
  # the prior was then centred too low and pulled the strong ones down
  # (0.33 for a true 0.6 with seven mixed traits and 100 species).
  staged <- FALSE
  if (isTRUE(shrink) && iter_max >= 1L && sum(in_prior) >= 3L &&
      !identical(getOption("pigauto.pair_stage"), FALSE)) {
    ps <- tryCatch({
      pr <- which(in_prior, arr.ind = TRUE)
      zt <- zd <- vt <- vd <- rep(NA_real_, sum(up)); pos <- matrix(0L, K, K); pos[up] <- seq_len(sum(up))
      Rp <- Rr <- Rt <- diag(K); vp <- vr <- matrix(NA_real_, K, K)
      # Every trait alone first: its variance, tree signal and sites are
      # where the search of each of its pairs starts, without correlation.
      alone <- lapply(seq_len(K), function(a) {
        f <- .joint_pmm_tree(L[, a, drop = FALSE], tree, shrink = FALSE, par_var = FALSE, tol = 1e-3,
                             iter_max = iter_max, eps = eps,
                             obs_noise = if (!is.null(obs_noise)) obs_noise[, a, drop = FALSE],
                             design = design, design_scale = design_scale, cuts = if (!is.null(cuts)) cuts[a],
                             counts = if (!is.null(counts)) counts[a],
                             within = if (!is.null(within)) within[a])
        if (is.null(f)) return(NULL)
        list(total = f$Sigma_phy[1L] + f$Sigma_res[1L],
             lambda = min(max(f$lambda[[1L]], 0.05), 0.95), sites = f$sites)
      })
      for (i in seq_len(nrow(pr))) {
        ab <- pr[i, ]
        one <- alone[ab]; known <- !vapply(one, is.null, TRUE)
        f <- .joint_pmm_tree(L[, ab, drop = FALSE], tree, shrink = FALSE, par_var = FALSE,
                             Sigma = if (all(known)) diag(vapply(one, `[[`, 0, "total")),
                             lambda = if (all(known)) vapply(one, `[[`, 0, "lambda") else 0.5,
                             sites = if (all(known)) lapply(one[thr[ab]], `[[`, "sites"),
                             iter_max = iter_max, eps = eps,
                             obs_noise = if (!is.null(obs_noise)) obs_noise[, ab, drop = FALSE],
                             obs_cov = if (!is.null(obs_cov)) obs_cov[, c(ab[1L] + K * (ab - 1L), ab[2L] + K * (ab - 1L))[c(1L, 3L, 2L, 4L)], drop = FALSE],
                             design = design, design_scale = design_scale, cuts = if (!is.null(cuts)) cuts[ab],
                             counts = if (!is.null(counts)) counts[ab],
                             within = if (!is.null(within)) within[ab])
        if (is.null(f) || is.null(f$engine$V_par)) next
        en <- f$engine
        zz <- function(par) {
          m <- en$mats(par); cc <- function(S) atanh(pmin(pmax(S[1, 2] / sqrt(S[1, 1] * S[2, 2]), -1 + 1e-10), 1 - 1e-10))
          c(cc(m$Sp + m$Sr), cc(m$Sp) - cc(m$Sr))
        }
        z0 <- zz(en$par)
        J <- vapply(seq_along(en$par), function(j) { q <- en$par; q[j] <- q[j] + 1e-6; (zz(q) - z0) / 1e-6 }, numeric(2))
        v <- rowSums((J %*% en$V_par) * J)
        pl <- 1 / v - 1 / sd0^2                       # the wide priors taken out again
        k <- pos[ab[1], ab[2]]
        zt[k] <- z0[1] / (v[1] * pl[1]); zd[k] <- z0[2] / (v[2] * pl[2])
        vt[k] <- if (is.finite(pl[1]) && pl[1] >= 0.05 / sd0[1]^2) 1 / pl[1] else NA
        vd[k] <- if (is.finite(pl[2]) && pl[2] >= 0.05 / sd0[2]^2) 1 / pl[2] else NA
        m <- en$mats(en$par); a <- ab[1]; b <- ab[2]
        Rp[a, b] <- Rp[b, a] <- stats::cov2cor(m$Sp)[1, 2]
        Rr[a, b] <- Rr[b, a] <- stats::cov2cor(m$Sr)[1, 2]
        Rt[a, b] <- Rt[b, a] <- stats::cov2cor(m$Sp + m$Sr)[1, 2]
        vp[a, b] <- m$Sp[1, 1]; vp[b, a] <- m$Sp[2, 2]; vr[a, b] <- m$Sr[1, 1]; vr[b, a] <- m$Sr[2, 2]
      }
      # The curvature of a likelihood of a few values can be sharp by chance. No
      # correlation is better known than from independent species: variance of
      # its Fisher z 1 / (n - 3), with n the values of the rarer trait.
      n_obs <- colSums(!is.na(L))
      least <- 1 / pmax(outer(n_obs, n_obs, pmin)[up] - 3, 1)
      vt <- pmax(vt, least); vd <- pmax(vd, least)
      if (sum(!is.na(vt)) < 3L) stop("pairs")
      v1 <- eigen(Rt, symmetric = TRUE)$vectors[, 1L]; v1 <- ifelse(v1 < 0, -1, 1)
      wy <- tcrossprod(v1)[up]
      pp <- .z_prior_pairs(zt, vt, inp, K, wy, if (is.null(trait)) seq_len(K) else trait,
                           if (is.null(prior_group)) rep(FALSE, K) else !is.na(prior_group) & prior_group > 0)
      # Tree minus non-tree: the spread from a fit with heavy tails (the
      # variances of these differences are rough, and a normal fit takes the
      # rough ones for spread), the prior itself normal with that spread.
      hy <- list(t = list(m = 0, tau = pp$spread[inp], df = Inf),
                 d = c(.z_prior_fit(zd[inp], vd[inp], 1, centre = 0), df = getOption("pigauto.diff_df", Inf)))
      # That spread is not known exactly, least of all from a handful of
      # pairs, and its most likely value is then too small as often as not
      # (it can be zero when the true one is not). In place of the most
      # likely value: its mean over the marginal likelihood, with every
      # spread from 0 to 1 equally likely beforehand (Gelman 2006, for
      # the same problem with few groups). With many pairs the two agree.
      tg <- exp(seq(log(0.02), 0, length.out = 30L))
      mean_tau <- function(z, v, df, m) {
        nl <- vapply(tg, function(t) .z_prior_nll(z, v, df, m, t), 0)
        w <- exp(-(nl - min(nl))) * tg            # (equal steps of log tau: weight tau for a flat prior of tau)
        sum(w * tg) / sum(w)
      }
      hy$d[["tau"]] <- mean_tau(zd[inp], vd[inp], 1, 0)
      # With few pairs a small spread is also found by chance. As in the
      # James-Stein estimator, the share of the prior in a typical pair is
      # at most (p - 2) / p with p pairs (v typical = median variance), but
      # it never gets wider than for a pair fitted alone: a difference is
      # poorly known, and traits that are not related lose by a wide one.
      p <- sum(is.finite(vd[inp]))
      fl <- if (p <= 2L) sd0[2L] else min(sd0[2L], sqrt(2 * stats::median(vd[inp], na.rm = TRUE) / (p - 2)))
      hy$d[["tau"]] <- max(hy$d[["tau"]], fl)
      if (!is.null(hf <- getOption("pigauto.hyper_fix"))) hy <- hf            # (for study)
      # Start: variances as the pairs give them on average; correlations
      # of the pairs, pulled towards the centre as a normal prior of the
      # estimated spread would on average.
      pull <- mean(c((1 / hy$t[["tau"]]^2) / (1 / vt[inp] + 1 / hy$t[["tau"]]^2),
                     (1 / hy$d[["tau"]]^2) / (1 / vd[inp] + 1 / hy$d[["tau"]]^2)), na.rm = TRUE)
      if (!is.finite(pull)) pull <- 1
      dp <- sqrt(pmax(rowMeans(vp, na.rm = TRUE), 1e-4)); dr <- sqrt(pmax(rowMeans(vr, na.rm = TRUE), 1e-4))
      centre <- diag(K); centre[up] <- tanh(pp$centre)
      centre[low] <- t(centre)[low]
      # Only one of the C classes of an unordered trait can hold, so its
      # columns start with a correlation near the lowest possible, -1 / (C - 1).
      apart <- matrix(NA_real_, K, K)
      if (!is.null(prior_group)) for (g in unique(prior_group[which(prior_group > 0)])) {
        at <- which(prior_group == g); apart[at, at] <- -0.9 / max(length(at) - 1, 1)
      }
      diag(apart) <- NA
      mix <- function(R, d) {
        R <- (1 - pull) * R + pull * centre
        R[!is.na(apart)] <- apart[!is.na(apart)]
        stats::cov2cor(.mvn_ensure_pd(R, eps = 0.05)) * tcrossprod(d)
      }
      if (isTRUE(getOption("pigauto.trace"))) message("  pair stage done, pull ", round(pull, 3))
      list(hyper = hy, off = pp$centre, weight = pp$weight[inp, , drop = FALSE],
           prior_weight = pp$prior_weight[inp, , drop = FALSE], pull = pull, floor = fl,
           stat = list(zd = zd[inp], vd = vd[inp]),
           start = c(to_par(mix(Rp, dp)), to_par(mix(Rr, dr))),
           # the same correlations in both parts, each trait with its own
           # tree signal: the model of one correlation matrix
           common = c(to_par(mix(Rt, dp)), to_par(mix(Rt, dr))),
           flat = c(to_par(diag(dp^2, K)), to_par(diag(dr^2, K))))
    }, error = function(e) NULL)
    if (!is.null(ps)) {
      off <- ps$off
      tight <- min(ps$hyper$t[["tau"]], ps$hyper$d[["tau"]]) < 0.1
      best <- NULL
      which_start <- getOption("pigauto.pair_starts", "both")       # (for study)
      t_pairs <- proc.time()[[3L]]
      # (from "no correlations" first; the start from the pairs is tried
      # when it is a different one, that is when the prior leaves something
      # of the pair estimates)
      # One search, from the best of three starts by the objective itself:
      # no correlations; the pair estimates pulled as the prior would; one
      # correlation matrix for both parts with each trait's own tree
      # signal. The search only ever goes down, so the fit is never worse
      # than "no correlations" by its own criterion.
      starts <- list(flat = ps$flat, pairs = ps$start, common = ps$common, given = par0)
      if (any_site) {
        hyper <- ps$hyper; hat <- ps$start; last <- NULL; H_keep <- NULL
        staged <- fit_once(); starts <- list()
      } else starts <- if (which_start == "both") starts[c("flat", "pairs", "common")] else starts[which_start]
      if (length(starts) > 1L) {
        hyper <- ps$hyper; last <- NULL
        f0 <- vapply(starts, function(st) { v <- tryCatch(evaluate(st)$f, error = function(e) Inf); if (is.finite(v)) v else Inf }, 0)
        if (isTRUE(getOption("pigauto.trace"))) message("  objective at the starts: ", paste(names(f0), format(f0, digits = 8), collapse = ", "))
        starts <- starts[which.min(f0)]
      }
      for (st in starts) {
        hat <- st; ok <- TRUE
        hyper <- ps$hyper; last <- NULL
        if (isTRUE(getOption("pigauto.trace"))) message("  objective at the start: ", format(evaluate(st)$f, digits = 9))
        settled <- tryCatch(newton_search(), error = function(e) FALSE)
        if (!settled) {
          hat <- st
          for (wide in if (tight) c(4, 2, 1) else 1) {
            hyper <- lapply(ps$hyper, function(q) { q[["tau"]] <- min(1, wide * q[["tau"]]); q })
            last <- NULL
            ok <- fit_once(hess = FALSE)
            if (!ok) break
          }
        }
        if (isTRUE(getOption("pigauto.trace"))) message("  newton settled: ", settled)
        hyper <- ps$hyper; last <- NULL
        f <- evaluate(hat)$f
        if (isTRUE(getOption("pigauto.trace"))) message("  start: objective ", format(f, digits = 9), " at ", round(proc.time()[[3L]] - t_pairs, 1), " s, evaluations ", n_eval)
        if (ok && is.finite(f) && (is.null(best) || f < best$f)) best <- list(hat = hat, f = f, settled = settled)
      }
      if (!is.null(best)) {
        hat <- best$hat; last <- NULL
        staged <- fit_once(search_first = !isTRUE(best$settled))
      }
      if (!staged) {
        hyper <- list(t = c(m = 0, tau = NA, df = prior_df), d = c(m = 0, tau = NA, df = prior_df)); off[] <- 0
        hat <- par0; last <- NULL; V_par <- NULL; H_keep <- NULL; dfill <- NULL
      }
    }
  }
  if (!staged && !fit_once()) return(NULL)
  # ---- prior of the correlations estimated from all pairs, then refit -----
  # (only when the pair stage could not be done)
  if (!staged && isTRUE(shrink) && iter_max >= 1L && !is.null(V_par) && sum(in_prior) >= 3L) {
    new <- tryCatch({
      # Turn the traits along the main axis of their total correlations.
      m0 <- raw(hat)
      v1 <- eigen(stats::cov2cor(m0$Sp + m0$Sr), symmetric = TRUE)$vectors[, 1L]
      v1 <- ifelse(v1 < 0, -1, 1)
      way_new <- tcrossprod(v1)[up]
      z_of <- function(par) {
        m <- raw(par)
        c((way_new * zmat(m$Sp + m$Sr)$z)[inp], (zmat(m$Sp)$z - zmat(m$Sr)$z)[inp])
      }
      z0 <- z_of(hat)
      J <- vapply(seq_len(p_all), function(j) {
        q <- hat; q[j] <- q[j] + 1e-6; (z_of(q) - z0) / 1e-6
      }, numeric(length(z0)))
      vz <- rowSums((J %*% V_par) * J)
      h <- seq_len(sum(inp))
      # Take the first priors out again: what the data alone say.
      s0 <- rep(sd0, each = length(h))
      pl <- 1 / vz - 1 / s0^2
      z0 <- z0 / (vz * pl); vz <- 1 / pl
      vz[!is.finite(pl) | pl < 0.05 / s0^2] <- NA     # nothing known about this pair
      # A centre away from zero has to pay for the K - 1 choices of which
      # way the traits point (log 2 each): turning the traits makes even
      # unrelated ones look a little alike.
      t1 <- .z_prior_fit(z0[h], vz[h], prior_df)
      t0 <- .z_prior_fit(z0[h], vz[h], prior_df, centre = 0)
      if (attr(t0, "nll") <= attr(t1, "nll") + (K - 1) * log(2)) t1 <- t0
      list(hyper = list(t = c(t1, df = prior_df), d = c(.z_prior_fit(z0[-h], vz[-h], prior_df, centre = 0), df = prior_df)),
           way = way_new)
    }, error = function(e) NULL)
    if (!is.null(new)) {
      keep_fit <- list(hat = hat, f = f_hat, V = V_par, hyper = hyper)
      way <- new$way
      # A tight estimated prior makes the search stiff: without sites it
      # is then tightened in three steps. (With sites the joint search
      # takes it in one.)
      ok <- TRUE
      tight <- min(new$hyper$t[["tau"]], new$hyper$d[["tau"]]) < 0.1
      for (wide in if (tight && !any_site) c(4, 2, 1) else 1) {
        hyper <- lapply(new$hyper, function(q) { q[["tau"]] <- min(1, wide * q[["tau"]]); q })
        last <- NULL
        ok <- fit_once(hess = wide == 1)
        if (!ok) break
      }
      if (!ok) {                    # back to the first fit
        hyper <- keep_fit$hyper; hat <- keep_fit$hat; V_par <- keep_fit$V; last <- NULL; dfill <- NULL
        way[] <- 1
        f_hat <- evaluate(hat)$f
      }
    }
  }
  # The objective at other parameters, under the fitted prior or one of the
  # mixture (for the draws, which correct their normal proposals with it).
  # The limits here are only for the arithmetic, and wider than those of the
  # search: the prior of the tree shares leaves next to nothing beyond them.
  hyper_fit <- hyper
  dfc_fit <- dfc
  nll_at <- function(par, hy = NULL, shrunk = TRUE) {
    if (any(par < bound(-15, -100)) || any(par > bound(6, 100))) return(Inf)
    hyper <<- if (is.null(hy)) hyper_fit else hy; last <<- NULL
    if (!shrunk) dfc <<- 0
    v <- tryCatch(evaluate(par)$f, error = function(e) Inf)
    hyper <<- hyper_fit; last <<- NULL; dfc <<- dfc_fit
    if (is.finite(v)) v else Inf
  }
  # The same without the way down of the tree pass (for many points).
  value_at <- function(par, hy = NULL, shrunk = TRUE) {
    if (any(par < bound(-15, -100)) || any(par > bound(6, 100))) return(Inf)
    hyper <<- if (is.null(hy)) hyper_fit else hy
    if (!shrunk) dfc <<- 0
    v <- tryCatch({
      fc <- factors(par); Sr <- tcrossprod(fc$C); O <- matrix(0, K, K)
      objective(fc, tcrossprod(fc$A), Sr, score_pass(fc$A, Sr, TRUE)$nll, O, O)$f
    }, error = function(e) Inf)
    hyper <<- hyper_fit; dfc <<- dfc_fit
    if (is.finite(v)) v else Inf
  }
  # The same with the score.
  score_at <- function(par, hy = NULL, shrunk = TRUE) {
    if (any(par < bound(-15, -100)) || any(par > bound(6, 100))) return(list(f = Inf))
    hyper <<- if (is.null(hy)) hyper_fit else hy; last <<- NULL
    if (!shrunk) dfc <<- 0
    v <- tryCatch(evaluate(par)[c("f", "g")], error = function(e) list(f = Inf))
    hyper <<- hyper_fit; last <<- NULL; dfc <<- dfc_fit
    v
  }
  # ---- the objective with threshold traits ----------------------------------
  # Minus the log of the EP evidence in place of minus the log-likelihood (derived
  # in dev/reml_profile/classes.md). With the sites at their fixed point for these
  # covariances,
  #   log Z = log-likelihood of the pseudo-values y_i, with their variances 1 / tau_i
  #           + sum_i log P(lo_i < N(m_i, v_i) < hi_i) - log N(y_i; m_i, v_i + 1 / tau_i),
  # m_i and v_i the cavity moments. It is comparable between covariances, and its
  # slope is that of the first term with the sites held fixed. Sites that are off
  # by d change it by d^2 only, so a value needs few sweeps. They start from those of
  # the nearest covariances seen before, and are speeded up (Anderson 1965).
  # Only for traits with total variance 1 (one row per species).
  ep_seen <- list(); ep_passes <- 0L
  # Sites that pull against each other (relatives of different classes, two traits that
  # disagree at a correlation near 1) swing to and fro when all move at once; then the
  # steps are made shorter.
  ep_settle <- function(par, near) {
    way1 <- 1L
    for (r in ep_ready) if (r$near == near && identical(r$par, par)) {      # (ep_ahead() has been here)
      if (is.null(r$e)) way1 <- 2L else {
        tau <<- r$tau; nu_s <<- r$nu; Y[u_cell] <<- nu_s / tau; noise[u_cell] <<- 1 / tau
        return(r$e)
      }
    }
    for (way in way1:3) {
      e <- ep_sweeps(par, near, c(40L, 100L, 400L)[way], c(1, 0.3, 0.1)[way], c(6L, 3L, 1L)[way])
      if (!is.null(e)) return(e)
    }
    NULL
  }
  # The first of these ways for several parameters at once, each on a core of its own, for ep_settle() to pick up. All of
  # them start from sites seen before this call, so the number of cores does not change the result.
  ep_ready <- list()
  ep_ahead <- function(pars, near) {
    ep_ready <<- list(); if (K > 16L) return(invisible(NULL))
    ok <- vapply(pars, function(p) all(is.finite(p)) && all(p >= bound(-15, -100)) && all(p <= bound(6, 100)), NA)
    pars <- pars[ok]; if (!length(pars)) return(invisible(NULL))
    fcs <- lapply(pars, factors); Sr <- lapply(fcs, function(f) tcrossprod(f$C)); each <- function(x) vapply(x, as.numeric, numeric(K * K))
    at <- Map(ep_place, fcs, Sr); from <- lapply(at, function(a) ep_nearest(a) %||% list(tau = tau, nu = nu_s))
    .still_running()
    r <- ep_sweeps_many_cpp(Y, matrix(each(lapply(fcs, `[[`, "A")), K * K), matrix(each(Sr), K * K), noise,
                            if (is.null(noise_off)) matrix(0, 0L, 0L) else noise_off, X1, top$parent, top$child, top$edge_length, top$sqrt_depth,
                            u_cell, u_lo, u_hi, do.call(cbind, lapply(from, `[[`, "tau")), do.call(cbind, lapply(from, `[[`, "nu")),
                            40L, 1, 6L, near, .thread_state$budget %||% 1L)
    ep_passes <<- ep_passes + sum(r$passes)
    ep_ready <<- lapply(seq_along(pars), function(i) {
      if (is.na(r$nll[i])) return(list(par = pars[[i]], near = near))
      list(par = pars[[i]], near = near, tau = r$tau[, i], nu = r$nu[, i],
           e = list(nll = r$nll[i], grad_A = matrix(r$grad_A[, i], K), grad_E = matrix(r$grad_E[, i], K)))
    })
    for (i in seq_along(pars)) if (!is.null(ep_ready[[i]]$e)) ep_keep(at[[i]], ep_ready[[i]]$tau, ep_ready[[i]]$nu)
    invisible(NULL)
  }
  ep_place <- function(fc, Sr) c((fc$A %*% t(fc$A))[low], Sr[low])
  ep_nearest <- function(at) if (length(ep_seen)) ep_seen[[which.min(vapply(ep_seen, function(e) sum((e$at - at)^2), 0))]]
  ep_keep <- function(at, tau, nu) {
    ep_seen <<- c(ep_seen, list(list(at = at, tau = tau, nu = nu)))
    if (length(ep_seen) > 100L) ep_seen <<- ep_seen[-1L]
  }
  ep_sweeps <- function(par, near, sweeps, damp, keep) {
    fc <- factors(par); Sr <- tcrossprod(fc$C)
    at <- ep_place(fc, Sr)
    if (!is.null(e <- ep_nearest(at))) { tau <<- e$tau; nu_s <<- e$nu }
    # (the sweeps themselves: src/ep_sweep.cpp)
    .still_running()
    r <- ep_sweeps_cpp(Y, fc$A, Sr, noise, if (is.null(noise_off)) matrix(0, 0L, 0L) else noise_off, X1,
                       top$parent, top$child, top$edge_length, top$sqrt_depth,
                       u_cell, u_lo, u_hi, tau, nu_s, sweeps, damp, keep, near)
    tau <<- r$tau; nu_s <<- r$nu; Y <<- r$y; noise <<- r$noise; ep_passes <<- ep_passes + r$passes
    if (nzchar(r$error)) stop(r$error, call. = FALSE)
    if (is.null(r$nll)) return(NULL)
    ep_keep(at, tau, nu_s)
    r[c("nll", "grad_A", "grad_E")]
  }
  # (skip: do not look further when the priors alone are above this)
  ep_at <- function(par, hy = NULL, shrunk = TRUE, near = 1e-7, skip = Inf, evidence = TRUE) {
    if (any(par < bound(-15, -100)) || any(par > bound(6, 100))) return(list(f = Inf))
    hyper <<- if (is.null(hy)) hyper_fit else hy
    if (!shrunk) dfc <<- 0
    v <- tryCatch({
      fc <- factors(par); Sp <- tcrossprod(fc$A); Sr <- tcrossprod(fc$C); O <- matrix(0, K, K)
      v <- objective(fc, Sp, Sr, 0, O, O)
      if (evidence) {
        if (!isTRUE(v$f < skip)) stop("prior")
        e <- ep_settle(par, near)
        v <- objective(fc, Sp, Sr, e$nll, e$grad_A, e$grad_E)
      }
      if (is.finite(v$f) && all(is.finite(v$g))) v else list(f = Inf)
    }, error = function(e) list(f = Inf))
    hyper <<- hyper_fit; dfc <<- dfc_fit
    v
  }
  has_ep <- any_site && all(unit[u_col]) && all(u_mult == 1)
  ep_engine <- if (has_ep) list(
    score = function(par, ...) ep_at(par, ...),
    value = function(par, ...) ep_at(par, ..., near = 0.02)$f,
    prior = function(par, ...) ep_at(par, ..., evidence = FALSE)$f,
    # Minus log evidence alone, and the pseudo-values with their variances.
    evidence = function(par, near = 1e-9) ep_settle(par, near),
    sites = function(par, near = 1e-4) { if (is.null(ep_settle(par, near))) NULL else list(Y = Y, noise = noise) },
    ahead = ep_ahead,
    passes = function() ep_passes)
  # ---- the prior's centre and spread are estimates too ----------------------
  # The spreads of the total correlations are a mixture, estimated from the pairs
  # (.z_mix()); that of the differences between tree and non-tree part has its
  # marginal likelihood taken on a grid. A fixed set of values is read off both
  # (equal steps of the cumulative weight, so nothing is random here). For
  # each value: where the fit would sit under that prior and its covariance,
  # by one Newton step from the fit (data curvature kept, prior curvature and
  # score exchanged; no tree pass). Fills use the pooled covariance, draws
  # pick one of the values each.
  mix <- NULL
  # (Not when the curvature had to be lifted: without the fitted prior there is
  # then nothing to say how far a value may go.)
  if (staged && !lifted && !is.null(V_par) && !is.null(H_last) &&
      !identical(getOption("pigauto.hyper_mix"), FALSE)) mix <- tryCatch({
    st <- ps$stat; nd <- 16L
    e0 <- prior_parts(hat)
    J <- prior_jac(hat); h <- seq_len(sum(inp))
    zt_hat <- e0[h]; zd_hat <- e0[-h]
    wt <- function(e, tau, df) if (is.infinite(df)) rep_len(1 / tau^2, length(e)) else (df + 1) / (df * tau^2 + e^2)
    H0 <- H_last - crossprod(J * sqrt(c(wt(e0[h], hyper$t[["tau"]], hyper$t[["df"]]),
                                        wt(e0[-h], hyper$d[["tau"]], hyper$d[["df"]]))))
    # (the curvature of the data alone can have directions that curve the
    # wrong way where the data say little; they are set flat, so that a
    # wide prior cannot send the step far away)
    eg0 <- eigen(H0, symmetric = TRUE)
    H0 <- eg0$vectors %*% (pmax(eg0$values, 0) * t(eg0$vectors))
    g0 <- c(wt(e0[h], hyper$t[["tau"]], hyper$t[["df"]]) * e0[h],
            wt(e0[-h], hyper$d[["tau"]], hyper$d[["df"]]) * e0[-h])
    taus <- exp(seq(log(0.05), 0, length.out = 12L)); tau_prior <- taus / sum(taus)
    # (weights: marginal likelihood times a flat prior of the spread; the
    # grid has equal steps of its logarithm, hence the factor tau)
    wgt <- function(nll, tau) { w <- exp(-(nll - min(nll))) * tau; w / sum(w) }
    w_d <- wgt(vapply(taus, function(t) .z_prior_nll(st$zd, st$vd, 1, 0, t), 0), taus)
    taus <- pmax(taus, ps$floor)
    pick <- function(w, u) findInterval(u, cumsum(w), rightmost.closed = TRUE) + 1L
    # one spread per pair for each value, by the probabilities of the spreads
    # of that pair; the pairs start at different places of the sequence
    at <- outer(seq_along(h), seq_len(nd), function(p, i) (p * 0.618034 + (i - 0.5) / nd) %% 1)
    n_s <- length(.z_spreads)
    cum <- t(apply(ps$weight, 1L, cumsum))
    tau_t <- vapply(seq_len(nd), function(i) .z_spreads[pmin(rowSums(cum < at[, i]) + 1L, n_s)], numeric(length(h)))
    tau_t <- matrix(tau_t, nrow = length(h))
    id <- pmin(pick(w_d, (((seq_len(nd) * 7L) %% nd) + 0.5) / nd), length(taus))
    lo <- bound(-7, -50); hi <- bound(4, 50)
    # (wide: for the draws, see hyper_draw below. The penalty of three and four traits is in the choice of the step,
    # not in its direction or spread.)
    parts_of <- function(wide = FALSE) lapply(seq_len(nd), function(i) {
      if (wide) { tau_t[, i] <- sd0[1L]; zt_hat <- zt_hat + off[inp] }
      w1 <- c(wt(zt_hat, tau_t[, i], Inf),
              if (wide && !is.null(sd_gap)) wt(zd_hat, sd_gap, Inf) else wt(zd_hat, taus[id[i]], hyper$d[["df"]]))
      V <- inv_floor(H0 + crossprod(J * sqrt(w1)))
      shift <- drop(V %*% crossprod(J, w1 * c(zt_hat, zd_hat) - g0))
      hy <- list(t = list(m = 0, tau = tau_t[, i], df = Inf),
                 d = c(m = 0, tau = taus[id[i]], df = hyper$d[["df"]]), wide = wide)
      # The step is kept only as far as it lowers the objective under this
      # prior: halved until it does, and not taken at all otherwise.
      f_fit <- nll_at(hat, hy); par <- hat
      for (t in c(1, 0.5, 0.25, 0.125)) {
        q <- pmin(pmax(hat - t * shift, lo), hi)
        if (nll_at(q, hy) <= f_fit) { par <- q; break }
      }
      list(par = par, V = V, hyper = hy)
    })
    parts <- parts_of()
    P <- vapply(parts, `[[`, numeric(p_all), "par")
    V_all <- Reduce(`+`, lapply(parts, `[[`, "V")) / nd + tcrossprod(P - rowMeans(P)) / nd
    list(parts = parts_of, V = V_all,
         hyper = c(hyper_fit, list(mix = list(weight = ps$prior_weight, tau = taus, tau_weight = tau_prior))))
  }, error = function(e) NULL)
  V_fit <- V_par
  if (!is.null(mix)) V_par <- mix$V
  # Prior of the draws. The fit takes the centre and the spread of the correlations
  # from the same pairs, which gives good fills, but as a prior of the draws it uses
  # these data twice: with three traits a 95% interval of a correlation held the true one in 50% to 80%
  # of simulated tables. The draws so take each total correlation as in a pair fitted
  # alone, Fisher z ~ N(0, 1), and with two traits tree minus non-tree ~ N(0, 2^2) (sd_gap;
  # dev/reml_profile/prior.md).
  hyper_draw <- if (is.null(mix)) hyper_fit else mix$hyper
  hyper_draw$wide <- !identical(getOption("pigauto.draw_prior"), "fit")       # (option for study)
  # Largest score among the parameters that are not held by a bound.
  free <- hat > bound(-7, -50) + 1e-6 & hat < bound(4, 50) - 1e-6
  score <- max(abs(evaluate(hat)$g[free]), 0)
  # Expected further fall of the objective from one Newton step. Below 0.001
  # of a log-likelihood unit the fit is taken as converged, also when the
  # search stopped for another reason (stiff priors do that).
  decrement <- if (is.null(V_fit)) NA_real_ else {
    g <- evaluate(hat)$g * free; sum(g * drop(V_fit %*% g))
  }
  mats <- raw
  fill_at <- function(par) { m <- mats(par); pass(m$A, m$Sr, TRUE) }
  out <- tryCatch(fill_at(hat), error = function(e) NULL)
  if (is.null(out)) return(NULL)
  # ---- variance from estimating the covariance parameters -----------------
  mu_at <- function(par) { m <- mats(par); score_pass(m$A, m$Sr)$mu }
  extra <- if (isTRUE(par_var) && !is.null(V_par) && length(mis)) tryCatch({
    # The derivatives of the fills taken with the last information matrix,
    # when the fit has hardly moved since.
    same <- !is.null(dfill) && max(abs(dfill$par - hat)) < 0.01 && all(is.finite(dfill$G))
    if (same) {
      v <- pmax(rowSums((dfill$G %*% V_par) * dfill$G), 0)
    } else if (p_all <= 100L) {
      G <- vapply(seq_len(p_all), function(j) {
        q1 <- hat; q1[j] <- q1[j] + 1e-4
        if (!central) return((mu_at(q1)[mis] - out$mu[mis]) / 1e-4)
        q2 <- hat; q2[j] <- q2[j] - 1e-4
        (mu_at(q1)[mis] - mu_at(q2)[mis]) / 2e-4
      }, numeric(length(mis)))
      G <- matrix(G, nrow = length(mis))
      v <- pmax(rowSums((G %*% V_par) * G), 0)
    } else {
      # Many parameters: along the main axes of their covariance only,
      # those that carry 99.9% of it (one tree pass each, not one per
      # parameter).
      eg <- eigen(V_par, symmetric = TRUE)
      keep <- seq_len(which(cumsum(eg$values) >= 0.999 * sum(eg$values))[1L])
      G <- vapply(keep, function(j) {
        (mu_at(hat + 1e-4 * eg$vectors[, j])[mis] - out$mu[mis]) / 1e-4
      }, numeric(length(mis)))
      G <- matrix(G, nrow = length(mis))
      v <- pmax(drop(G^2 %*% eg$values[keep]), 0)
    }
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
    for (j in which(thr)) cuts[[j]] <- if (own_cuts[j]) cut_at[[j]] else cuts[[j]] * cut_scale[j]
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
  mu <- sweep(sweep(out$mu, 2L, s, `*`), 2L, ctr, `+`)[back, , drop = FALSE]
  var <- sweep(var, 2L, s^2, `*`)[back, , drop = FALSE]
  dimnames(mu) <- dimnames(var) <- dimnames(L)
  exact <- !is.na(L); exact[, thr] <- FALSE
  exact[ord, ][fixed_noise] <- FALSE
  mu[exact] <- L[exact]                    # measured cells exactly as given
  # With a design: one column of coefficients per trait (first row the
  # intercept).
  cf <- if (is.null(Xd)) stats::setNames(drop(out$beta) * s + ctr, nm) else {
    b <- matrix(out$beta, ncol(Xd), K)
    b[-1L, ] <- b[-1L, , drop = FALSE] / attr(Xs, "scaled:scale")
    b[1L, ] <- b[1L, ] - attr(Xs, "scaled:center") %*% b[-1L, , drop = FALSE]
    b <- sweep(matrix(b, ncol(Xd), K,
                      dimnames = list(c("(Intercept)", colnames(design)), nm)), 2L, s, `*`)
    b[1L, ] <- b[1L, ] + ctr
    b
  }
  # Covariance of the values of one species between traits (given the
  # fitted covariances), when the errors of a species go together.
  if (need_cov && !length(out$lat_cov)) {
    nf <- matrix(0, n, K * K); nf[, dgK] <- noise
    out$lat_cov <- tryCatch(
      tree_reml2_block_cpp(Y, m$A, m$Sr, noise, nf, X1, top$parent, top$child, top$edge_length,
                           top$sqrt_depth, TRUE)$lat_cov, error = function(e) NULL)
  }
  row_cov <- if (!is.null(out$lat_cov) && length(out$lat_cov)) {
    sweep(out$lat_cov, 2L, as.vector(tcrossprod(s)), `*`)[back, , drop = FALSE]
  }
  list(mu = mu, var = var, mean = cf, species_cov = row_cov,
       Sigma_phy = Sp, Sigma_res = Sr,
       lambda = stats::setNames(if (star) rep(NA_real_, K) else diag(Sp) / (diag(Sp) + diag(Sr)), nm),
       prob = prob, n_iter = n_iter, message = msg,
       converged = conv || score < 1e-3 || isTRUE(decrement < 1e-3),
       decrement = decrement, n_outer = n_outer,
       objective = -f_hat, n_eval = n_eval, score = score,
       # total: typical size and spread; centre: of the Fisher z of each pair of
       # traits, with its sign
       prior = list(total = c(m = if (staged) stats::median(abs(off[inp])) else hyper$t[["m"]],
                              tau = stats::median(hyper$t[["tau"]])),
                    centre = if (K > 1L) {
                      M <- matrix(0, K, K, dimnames = list(nm, nm))
                      M[up] <- ifelse(inp, way * (hyper$t[["m"]] + off), NA)
                      M + t(M)
                    },
                    difference = hyper$d[c("m", "tau")],
                    df = c(total = hyper$t[["df"]], difference = hyper$d[["df"]])),
       par_var_used = !is.null(extra), cuts = cuts,
       # (the part of var that comes from estimating the covariances)
       par_extra = if (!is.null(extra)) {
         e <- matrix(0, n, K); e[mis] <- extra
         sweep(e, 2L, s^2, `*`)[back, , drop = FALSE]
       },
       sites = if (any_site) list(tau = tau, nu = nu_s),
       engine = list(top = top, Y = Y, Xd = Xd, noise = noise, noise_off = noise_off, hidden = hidden, ord = ord,
                     scale = s, centre = ctr, par = hat, V_par = V_par, mix = if (!is.null(mix)) function() mix$parts(hyper_draw$wide), mats = mats, pass = pass, score_pass = score_pass, nll = if (!any_site) nll_at,
                     score = if (!any_site) score_at,
                     value = if (!any_site) value_at, ep = ep_engine, unit = unit, hyper = hyper_draw,
                     # log of the reference prior of the two covariance matrices,
                     # |S|^(-(K + 1) / 2) each, in the coordinates of par (the
                     # logs of the diagonal of the factor and its other elements).
                     # With one trait the objective has no term for the tree
                     # share (plain REML). The draws need the one that several
                     # traits have: with a flat prior of the logit of the share
                     # they would depend on the bounds of the search.
                     log_ref = function(par) {
                       sum((1 - seq_len(K)) * (par[dg] + par[np + dg])) +
                         if (K == 1L && !star) sum(par) - log(sum(exp(2 * par))) else 0
                     },
                     score_ref = function(par) {
                       g <- numeric(2L * np); g[c(dg, np + dg)] <- 1 - seq_len(K)
                       if (K == 1L && !star) g <- g + 1 - 2 * exp(2 * par) / sum(exp(2 * par))
                       g
                     },
                     # (what the priors of score() and value() are made of, for the same target in C++)
                     target = list(inp = inp, way = way, off = off, sd_gap = sd_gap, ridge = ridge, dfc = dfc_fit, dft = dft,
                                   n_trait = n_trait, star = star, X1 = X1),
                     fill = out$mu, cuts = cuts, thr = thr, L = L, within = vw_col))
}

# The data and priors of the target of the draws of the covariances for tree_target_cpp(), from the engine
# of a .joint_pmm_tree() fit. NULL where that target is not written in C++ (classes, options for study).
.tree_target_plan <- function(en, classes = FALSE) {
  tg <- en$target; h <- en$hyper; K <- ncol(en$Y)
  if (is.null(tg) || is.null(en$score) || (any(en$unit) && !classes) || K > 16L || tg$dft != 0) return(NULL)
  wide <- isTRUE(h$wide); mix <- h$mix; m <- sum(tg$inp)
  mode_a <- if (wide) 0L else if (is.null(mix)) 1L else 2L
  mode_b <- if (wide && !is.null(tg$sd_gap)) 0L else if (is.null(mix)) 1L else 2L
  if (mode_a == 2L && (!is.matrix(mix$weight) || nrow(mix$weight) != m)) return(NULL)
  num <- function(x) as.numeric(x %||% 0)
  tryCatch(tree_target_plan_cpp(list(
    y = en$Y, noise = en$noise, nfull = if (is.null(en$noise_off)) matrix(0, 0L, 0L) else en$noise_off, X = tg$X1,
    parent = en$top$parent, child = en$top$child, edge = en$top$edge_length, depth = en$top$sqrt_depth,
    star = tg$star, inp = as.integer(tg$inp), way = as.numeric(tg$way), off = as.numeric(tg$off),
    mode_a = mode_a, mode_b = mode_b, m_t = h$t[["m"]], tau_t = h$t[["tau"]], df_t = h$t[["df"]],
    sd_gap = num(tg$sd_gap), tau_d = h$d[["tau"]], df_d = h$d[["df"]],
    ridge = tg$ridge, wb = if (K > 1L || tg$star) 0.5 else 0,
    dfn = if (wide && tg$n_trait > 2) max(tg$dfc, getOption("pigauto.draw_df", 0.5)) else tg$dfc,
    weight = if (mode_a == 2L) mix$weight else matrix(0, 0L, 0L), spreads = .z_spreads,
    mix_tau = num(mix$tau), mix_w = num(mix$tau_weight))), error = function(e) NULL)
}

# Curvature of the target of the draws at v, in the coordinates of the draws: minus the second derivatives of the
# log target, with the average information (Gilmour, Thompson & Cullis 1995; tree_reml2_info_cpp()) in place of
# the second derivatives of the likelihood with respect to the two covariances. All the rest is exact up to
# central differences of exact slopes, which need no tree pass: the priors, the change of coordinates, and
# the second derivatives of the covariances times the scores of the likelihood (tree_target_curve_cpp()).
# One tree pass for the scores and one batch of passes for the information, whatever the number of coordinates.
# NULL where the target is not defined around v.
.tree_target_curve <- function(plan, en, v) {
  a <- tree_target_curve_cpp(plan, v)
  if (!isTRUE(a$ok)) return(NULL)
  nf <- if (is.null(en$noise_off)) matrix(0, 0L, 0L) else en$noise_off
  H <- tryCatch(tree_reml2_info_cpp(en$Y, a$A, a$E, en$noise, nf, en$target$X1, en$top$parent, en$top$child,
                                    en$top$edge_length, en$top$sqrt_depth, a$D, FALSE, FALSE)$H, error = function(e) NULL)
  if (is.null(H) || any(!is.finite(H))) return(NULL)
  H - (a$R + t(a$R)) / 2
}

# Joint conditional draws of all hidden cells, across traits and species, from
# a .joint_pmm_tree() fit. Simulate a complete latent data set from the
# fitted model, fill its hidden cells from its own "measured" cells, and add
# the error of that fill to the real fill (conditional simulation; the error
# of a best linear unbiased prediction does not depend on the data). With one row
# per species both fills are one: they are linear in the measured cells, so the
# fill of (real - simulated) is their difference, and the short tree pass of the
# searches gives it. The
# means are treated as unknown, as in the restricted likelihood. Threshold
# traits are drawn on the latent scale with all other traits and then cut
# into classes. With par_draw the covariance parameters of each draw come
# from a Markov chain on their posterior (with threshold traits, whose
# likelihood is approximate: from N(estimate, V)), so the draws also carry
# their uncertainty.
# Returns a list of m matrices shaped like L (measured cells unchanged;
# class index in threshold columns); attribute "latent" of each holds the
# latent draw.
# sampler: "chain", or "profile" for independent draws of the covariance
# parameters from the same target by importance sampling
# (R/joint_profile_draws.R; with the chains as the way out when its check fails).
# control: further arguments of .profile_sampler(), and fallback: "warm" (the
# default: .warm_chains()), "chain" (the chains below), or FALSE to keep the weighted
# draws whatever the check says (for study).
# each: what to do with a draw as soon as it is made; its values are returned in place
# of the draws.
# one_pass: FALSE for the two fills one after the other, as with several rows per species (for tests).
.joint_pmm_tree_draws <- function(fit, m = 1L, par_draw = TRUE, sampler = c("chain", "profile"),
                                  control = list(), each = identity, one_pass = NULL, verbose = FALSE) {
  sampler <- match.arg(sampler)
  en <- fit$engine; top <- en$top
  n <- nrow(en$Y); K <- ncol(en$Y); N <- length(top$child) + 1L
  mis <- en$hidden
  site <- en$noise > 0
  back <- order(en$ord)
  par_draw <- isTRUE(par_draw) && !is.null(en$V_par)
  # A normal draw of the covariance parameters around the fit is not enough:
  # where the data say little, the normal approximation has long arms that the
  # real posterior does not have (a variance drawn a thousand times too large).
  # The draws are therefore states of four Markov chains with the real posterior
  # as their target, started at different tree shares (see walk() below).
  # The posterior needs a prior of the covariances: flat in the coordinates
  # of the search would depend on the order of the traits and pulls slopes
  # towards zero. The reference prior |S|^(-(K + 1) / 2) of each matrix does
  # neither: with complete data it centres every regression of one trait on
  # others at its least-squares value.
  prop_of <- function(V) {
    eg <- eigen(V, symmetric = TRUE)
    eg$vectors %*% (sqrt(pmax(eg$values, 0)) * t(eg$vectors))
  }
  # Where the data hardly tell the tree part of a trait from its non-tree part,
  # the posterior has a long, bent arm towards a share of 0 or 1, and paths that
  # follow the slope take very long to walk along it.
  # So they take turns with steps for one trait at a time, small and large
  # ones, that need no approximation: a new tree share or total variance at
  # the same correlations, and a turn of its row in one of the two factors (new
  # correlations at the same variance). log_jac: what these changes of
  # coordinates add to the acceptance ratio.
  low <- lower.tri(diag(K), diag = TRUE); np <- sum(low); at_row <- row(low)[low]
  dg <- which(diag(K)[low] == 1)
  row_at <- function(k, part) (part - 1L) * np + which(at_row == k)  # (the last one: log of the diagonal)
  # Logit of the tree share, then log of the total variance, of every trait.
  log_vars <- function(x) {
    x[c(dg, np + dg)] <- exp(x[c(dg, np + dg)])
    v <- log(rowsum(x^2, at_row + rep(c(0L, K), each = np)))
    vp <- v[seq_len(K)]; vr <- v[K + seq_len(K)]
    c(vp - vr, pmax(vp, vr) + log1p(exp(-abs(vp - vr))))
  }
  # What is followed along a chain: the tree share of each trait, its log variance in
  # total and in both parts and, for each pair, the correlation and the part of it that the
  # tree makes, and the part it does not. Not the correlation inside either part:
  # where that part is hardly there, it can be anything and changes no draw.
  at_z <- which(upper.tri(diag(K)))
  monitor <- function(x) {
    m <- en$mats(x); v <- diag(m$Sp + m$Sr); u <- sqrt(outer(v, v))
    lg <- function(z) log(pmax(z, 1e-300))
    c(diag(m$Sp) / v, lg(v), lg(diag(m$Sp)), lg(diag(m$Sr)), (m$Sp / u)[at_z], (m$Sr / u)[at_z], ((m$Sp + m$Sr) / u)[at_z])
  }
  # Row k of the two factors times exp(by).
  rescale <- function(x, k, by) {
    for (part in 1:2) {
      i <- row_at(k, part)
      x[i[-k]] <- x[i[-k]] * exp(by[part]); x[i[k]] <- x[i[k]] + by[part]
    }
    x
  }
  # From one logit share to another at the same total variance.
  share_by <- function(from, to) {
    c(diff(stats::plogis(c(from, to), log.p = TRUE)), diff(stats::plogis(-c(from, to), log.p = TRUE))) / 2
  }
  n_seen <- colSums(!mis)
  turn_row <- function(x, k, part, size) {
    i <- row_at(k, part); r <- x[i]; r[k] <- exp(r[k]); len <- sqrt(sum(r^2))
    u <- r / len + size * stats::rnorm(k); u <- u / sqrt(sum(u^2))
    if (u[k] <= 0) return(NULL)
    x[i] <- c(len * u[-k], log(len * u[k]))
    list(x = x, log_jac = log(r[k] / len) - log(u[k]))
  }
  trait_step <- function(x, k) {
    kind <- sample.int(if (k == 1L) 2L else 4L, 1L); jac <- 0
    if (kind == 3L) return(turn_row(x, k, sample.int(2L, 1L), sample(c(0.1, 0.5), 1L)))
    # A trait without tree share says nothing about its correlations there, and
    # they must change for the share to rise: both at once.
    if (kind == 4L) {
      t <- turn_row(x, k, 1L, sample(c(0.5, 2), 1L))
      if (is.null(t)) return(NULL)
      x <- t$x; jac <- t$log_jac
    }
    by <- if (kind != 2L) {
      l <- log_vars(x)[k]; share_by(l, l + sample(c(1, 4, 15), 1L) * stats::rnorm(1L))
    } else rep(sample(c(1, 4), 1L) * stats::rnorm(1L) / sqrt(2 * n_seen[k]), 2L)
    list(x = rescale(x, k, by), log_jac = jac + (k - 1) * sum(by))
  }
  # The target averages over the spreads of the prior of the correlations: they
  # are estimates too, and chains that carry them along, or keep one set
  # of them each, move from one to another too slowly.
  ref <- !identical(getOption("pigauto.draw_ref"), FALSE)     # (FALSE: flat in the coordinates, for study)
  shr <- !identical(getOption("pigauto.draw_shrunk"), FALSE)  # (for study)
  # The paths below use other coordinates of the two factors: of row k the log
  # of its length and asinh(element / diagonal) of its other elements. In the
  # coordinates of the search the room of a trait's covariances shrinks with
  # its tree share, and paths get stuck where that is near zero.
  rows <- lapply(seq_len(2L * K) - 1L, function(h) row_at(h %% K + 1L, h %/% K + 1L))
  to_y <- function(x) {
    for (i in rows) {
      k <- length(i); w <- x[i[-k]] / exp(x[i[k]])
      x[i[k]] <- x[i[k]] + log1p(sum(w^2)) / 2; x[i[-k]] <- asinh(w)
    }
    x
  }
  # y to x, with the log Jacobian; and the score in y from that in x (v: at x).
  to_x <- function(y) {
    jac <- 0
    for (i in rows) {
      k <- length(i); w <- sinh(y[i[-k]]); d <- y[i[k]] - log1p(sum(w^2)) / 2
      jac <- jac + (k - 1) * d + sum(log(cosh(y[i[-k]])))
      y[i[k]] <- d; y[i[-k]] <- w * exp(d)
    }
    list(x = y, jac = jac)
  }
  score_y <- function(y, x, g) {
    for (i in rows) {
      k <- length(i); o <- i[-k]; w <- sinh(y[o]); ch <- cosh(y[o])
      along <- g[i[k]] + sum(x[o] * g[o]) + k - 1
      g[o] <- exp(x[i[k]]) * ch * g[o] - along * w * ch / (1 + sum(w^2)) + tanh(y[o])
      g[i[k]] <- along
    }
    g
  }
  V_y <- NULL
  root <- if (par_draw && !is.null(en$score)) {
    y0 <- to_y(en$par); D <- vapply(seq_along(y0), function(j) {
      h <- 1e-5 * (seq_along(y0) == j); (to_x(y0 + h)$x - to_x(y0 - h)$x) / 2e-5
    }, y0)
    B <- solve(D)
    V_y <- B %*% en$V_par %*% t(B)
    prop_of(V_y)
  }
  chains <- NULL
  # One turn of a chain: a step for each trait, and a path that follows the
  # slope of the log posterior (Hamiltonian Monte Carlo; Neal 2011). Its steps are
  # in units of `root`: the spread of the normal approximation, later mixed with
  # that of the first turns, which also set the step size and are not used.
  at <- function(ch, q) {
    v <- en$score(q, en$hyper, shr)
    ch$x <- q; ch$lp <- -v$f + (if (ref) en$log_ref(q) else 0)
    ch$g <- if (is.finite(v$f)) -v$g + (if (ref) en$score_ref(q) else 0)
    ch
  }
  at_y <- function(ch, y) {
    q <- to_x(y); ch <- at(ch, q$x)
    ch$y <- y; ch$ly <- ch$lp + q$jac
    if (is.finite(ch$lp)) ch$gy <- score_y(y, q$x, ch$g)
    ch
  }
  walk <- function(ch, turns, tune = FALSE) {
    for (i in seq_len(turns)) {
      for (k in seq_len(K)) {
        s <- trait_step(ch$x, k)
        if (is.null(s)) next
        new <- at(ch, s$x)
        if (is.finite(new$lp) && log(stats::runif(1)) < new$lp - ch$lp + s$log_jac) ch <- new
      }
      ch$y <- to_y(ch$x); ch$ly <- ch$lp + to_x(ch$y)$jac; ch$gy <- score_y(ch$y, ch$x, ch$g)
      new <- ch; p <- p0 <- stats::rnorm(length(ch$x))
      slow <- sample(c(1, 1, 1, 0.2), 1L)   # (some places are narrower than others)
      eps <- ch$b * slow; n_leap <- min(ceiling(stats::runif(1, 0.5, 2) / eps), 30L)
      for (l in seq_len(n_leap)) {
        p <- p + eps / 2 * drop(root %*% new$gy)
        new <- at_y(new, new$y + eps * drop(root %*% p))
        if (!is.finite(new$lp)) break
        p <- p + eps / 2 * drop(root %*% new$gy)
      }
      gain <- if (is.finite(new$lp)) new$ly - ch$ly + (sum(p0^2) - sum(p^2)) / 2 else -Inf
      if (is.nan(gain)) gain <- -Inf
      ok <- log(stats::runif(1)) < gain
      if (ok) ch <- new
      if (tune) {
        ch$seen <- c(ch$seen, list(ch$x))
        if (slow == 1) ch$b <- min(max(ch$b * exp((min(1, exp(gain)) - 0.75) / i^0.5), 0.005), 1.5)
      } else {
        ch$path <- c(ch$path, list(monitor(ch$x))); ch$n <- ch$n + c(1, ok)
      }
    }
    ch
  }
  start_chain <- function(i) {
    x <- en$par
    ch <- list(b = 0.5 / length(x)^0.25, n = c(0, 0))
    l <- log_vars(x); y <- x                        # tree shares 0.05, 0.27, 0.73, 0.95
    for (j in seq_len(K)) y <- rescale(y, j, share_by(l[j], c(-3, 1, -1, 3)[(i - 1L) %% 4L + 1L]))
    start <- at(ch, y)
    if (!is.finite(start$lp)) start <- at(ch, x)
    walk(start, 100L, tune = TRUE)
  }
  agreement <- function() {
    if (length(chains)) .chain_agreement(lapply(chains, function(ch) do.call(rbind, ch$path)))
  }
  turn <- 0L
  draw_par <- function() {
    if (is.null(chains)) {
      chains <<- lapply(1:4, start_chain)
      # The spread in all directions as the chains have seen it, mixed with that
      # of the normal approximation; then the step size again.
      Y <- do.call(rbind, lapply(chains, function(ch) {
        do.call(rbind, lapply(ch$seen[-seq_len(length(ch$seen) %/% 2L)], to_y))
      }))
      w <- nrow(Y) / (nrow(Y) + ncol(Y))
      root <<- prop_of(w * stats::cov(Y) + (1 - w) * V_y)
      chains <<- lapply(chains, function(ch) { ch$seen <- NULL; walk(ch, 40L, tune = TRUE) })
      # As long as they need, within limits.
      for (more in seq_len(if (length(en$par) <= 20L) 15L else if (length(en$par) <= 110L) 6L else 3L)) {
        chains <<- lapply(chains, function(ch) {
          ch$path <- ch$path[-seq_len(length(ch$path) %/% 2L)]; walk(ch, 60L)
        })
        if (.chains_ok(agreement(), m)) break
      }
    }
    k <- turn %% 4L + 1L; turn <<- turn + 1L
    chains[[k]] <<- walk(chains[[k]], 3L)
    chains[[k]]$x
  }
  # Independent draws in place of the chains.
  prof <- pool <- warm <- direct <- NULL
  if (par_draw && sampler == "profile" && !(is.null(en$score) && is.null(en$ep))) {
    # With threshold traits the likelihood is the EP evidence (dev/reml_profile/classes.md).
    # (Points where the priors alone say no are not worth the sweeps.)
    top_prior <- if (is.null(en$score)) en$ep$prior(en$par, en$hyper, shr)
    if (is.null(en$score)) en[c("score", "value")] <- en$ep[c("score", "value")]
    # The scale of a threshold trait is not in the model: its log total variance is
    # independent of all the rest, and stays at 0. (Kept for one trait alone, so that
    # there are two coordinates.)
    iP <- dg; iE <- np + dg
    free <- if (K > 1L) setdiff(seq_along(en$par), iP[en$unit]) else seq_along(en$par)
    whole <- function(v) replace(numeric(length(en$par)), free, v)
    from_v <- function(v) to_x(.share_v_to_y(whole(v), iP, iE)$y)$x
    at_v <- function(v, slope = TRUE) {
      v <- whole(v); a <- .share_v_to_y(v, iP, iE); q <- to_x(a$y)
      if (!all(is.finite(q$x))) return(list(lp = -Inf))
      if (!slope) {
        f <- if (is.null(top_prior)) en$value(q$x, en$hyper, shr) else en$value(q$x, en$hyper, shr, skip = top_prior + 70)
        return(list(lp = q$jac + a$jac - f + (if (ref) en$log_ref(q$x) else 0)))
      }
      ch <- at(list(), q$x)
      if (!is.finite(ch$lp)) return(list(lp = -Inf))
      list(lp = ch$lp + q$jac + a$jac, g = .share_score(v, score_y(a$y, q$x, ch$g), iP, iE)[free])
    }
    # Measured traits only: the same target in C++ (tree_target_cpp(); the R code above is its definition and
    # the way for everything else), with all the points of a round in one call.
    plan <- if (is.null(top_prior) && ref && shr && !identical(getOption("pigauto.draw_cpp"), FALSE)) .tree_target_plan(en)   # (option for study: FALSE for the R code)
    if (!is.null(plan)) {
      at_v <- function(v, slope = TRUE) tree_target_cpp(plan, v, slope)
      attr(at_v, "many") <- function(V) tree_target_many_cpp(plan, V)
    }
    # Minus the second derivatives of the log target at v, from one tree pass and the average information
    # (.tree_target_curve()), in place of a score for every coordinate.
    curve_v <- if (!is.null(plan)) function(v) .tree_target_curve(plan, en, v)
    # Exact steps in compiled code. With classes they follow the target with the pseudo-values of the classes held as
    # they are at the centre of the draws, which is one tree pass for a step in place of several; only the end of a turn
    # needs the EP evidence.
    leap <- function(plan) function(...) tree_walk_cpp(plan, free - 1L, ..., .thread_state$budget %||% 1L)
    if (!is.null(plan)) attr(at_v, "leap") <- leap(plan)
    if (!is.null(top_prior) && ref && shr) {
      near_ep <- 1e-3
      en$score <- function(par, ...) en$ep$score(par, ..., near = near_ep)
      held <- NULL; hold <- function(v) {
        if (is.null(held) || !identical(held$v, v)) {
          st <- tryCatch(en$ep$sites(from_v(v)), error = function(e) NULL); e <- en; if (!is.null(st)) e[c("Y", "noise")] <- st
          held <<- list(v = v, en = e, plan = if (!is.null(st)) .tree_target_plan(e, TRUE))
        }
        held
      }
      if (!is.null(hold(v0 <- .share_y_to_v(to_y(en$par), iP, iE)[free])$plan)) {
        attr(at_v, "leap") <- function(m, ...) leap(hold(m)$plan)(m, ...)
        attr(at_v, "value") <- function(v) at_v(v)$lp
        attr(at_v, "turns") <- 8L
        curve_v <- function(v) { h <- hold(v); if (!is.null(h$plan)) .tree_target_curve(h$plan, h$en, whole(v))[free, free, drop = FALSE] }
      }
    }
    v0 <- .share_y_to_v(to_y(en$par), iP, iE); v0[iE] <- pmin(pmax(v0[iE], -1.5), 1.5); v0 <- v0[free]
    # Draws from the normal distribution fitted to the target, each moved a few exact steps
    # (.fit_sampler()): as close to very long chains as the weighted draws, in a third to a tenth of
    # the time. The weighted draws are the way out, what `control` asks for (for study), and stay for
    # one trait: they are quick there and find a second peak of the tree share. With classes and
    # no compiled steps, every step costs EP sweeps over the tree, too many of them above 5,000 species.
    if (!length(control) && length(v0) > 2L && (is.null(top_prior) || n <= 5000L || !is.null(attr(at_v, "leap")))) {
      # (With many species the target is close to normal: there is little left for the steps to take away.)
      if (n > 5000L) attr(at_v, "turns") <- 2L
      # With classes every point is EP over the whole tree, and a run of exact steps for every draw takes thousands of
      # them. Four chains of the same steps take about 1,000 and give the same draws ("chains"); up to 100 species the
      # separate runs take seconds and stay ("exact"). "normal" is a normal distribution around the fit, with the widths of its
      # weak directions taken from the target (.fit_normal()): 100 to 250 points. The target is curved, so its draws vary too
      # little (SDs of the variances and correlations 0.65 of the true ones). In 16 tables each of 150, 400 and 1,000 species
      # with 11 traits, 7 of them yes/no, its pooled standard errors were 7%, 5% and 2% too small, and a pooled slope was
      # typically 0.2 SE away from that of the chains (two runs of the chains: 0.1). It runs with
      # profile_precision = "fast", and where the chains do not move.
      if (!is.null(top_prior)) attr(at_v, "rough") <- function(v) at_v(v, FALSE)
      way <- getOption("pigauto.class_draws", if (n <= 100L) "exact" else "chains")
      plain <- if (!is.null(top_prior) && !is.null(curve_v) && way == "normal")
        tryCatch(.fit_normal(at_v, v0, curve_v, draws = m, bar = function(k) .progress_bar(k, "Covariances", verbose, wait = 5)), error = function(e) NULL)
      stock <- NULL
      if (way == "chains" && !is.null(top_prior) && !is.null(curve_v)) {
        # (points that will be asked for one by one: their EP first, each on a core of its own)
        attr(at_v, "ahead") <- function(v) en$ep$ahead(lapply(v, from_v), near_ep)
        walk <- tryCatch(.fit_sampler(at_v, v0, pairs = 30L, most = 3L, curve = curve_v), error = function(e) NULL)
        near_ep <- 0.01       # (for the chains: a quarter less time, and the same draws)
        turns <- shown <- 0L; bar_n <- as.integer(8L + ceiling(m / 4)); tick <- .progress_bar(bar_n, "Covariances", verbose, wait = 5)
        # (more turns can be needed than thought at first: the bar shows the share done)
        step <- function(left) { turns <<- turns + 1L; s <- floor(bar_n * turns / (turns + left)); if (s > shown) tick(shown <<- s) }
        stock <- if (!is.null(walk)) tryCatch(walk$chained(m, step), error = function(e) NULL)
        if (!is.null(stock)) direct <- list(exact = function(n) walk$chained(n), info = list(way = "fitted", from = "chains", moved = walk$moved()))
        else { near_ep <- 1e-3; message(.no_chains); plain <- tryCatch(.fit_normal(at_v, v0, curve_v, draws = m, bar = NULL), error = function(e) NULL) }
      }
      if (is.null(stock) && !is.null(plain)) stock <- tryCatch(plain$checked(m), error = function(e) NULL)
      if (!is.null(stock) && is.null(direct)) direct <- list(exact = function(n) plain$checked(n), info = list(way = "fitted", from = "normal", points = plain$points(), redone = plain$redone()))
      if (is.null(direct)) direct <- tryCatch(.fit_sampler(at_v, v0, curve = curve_v), error = function(e) NULL)
      if (is.null(direct$info) && !is.null(direct) && !is.null(top_prior) && !is.null(attr(at_v, "leap")) && is.null(hold(direct$m)$plan)) direct <- NULL
      # What matters is that the exact steps are taken, not that the normal distribution had settled: where it had not
      # (1 in 24 tables of 60 species with a trait of three classes), each draw takes more.
      # Draws that hardly move are not used. (All draws at once, which can use the threads.)
      if (!is.null(direct) && is.null(direct$info)) {
        go <- function(...) tryCatch(direct$exact(m, ...), error = function(e) NULL)
        stock <- if (direct$ok) go()
        if (!direct$ok || (!is.null(stock) && direct$moved() < 0.35)) stock <- go(turns = 20L)
        if (is.null(stock) || !isTRUE(direct$moved() > 0.15)) direct <- NULL else {
          stock <- .settled_draws(stock, function(v) at_v(v)$lp, function(v) if (direct$moved() >= 0.35) go(turns = 20L, start = v))
          if (is.null(stock)) direct <- NULL
        }
      }
    }
    # (with classes and five or more latent columns the weighted draws nearly always fail their check, and
    # chains on the EP evidence take minutes: the way out is a normal distribution around the fit)
    weigh <- is.null(direct) && (is.null(top_prior) || K <= 4L || length(control))
    way_out <- control$fallback %||% "warm"; control$fallback <- NULL
    # Classes say less than measurements, so the target is wider and further from
    # normal: more points and more rounds (dev/reml_profile/classes.md).
    if (!is.null(top_prior)) control <- utils::modifyList(
      list(size = if (length(free) > 10L) 1000L else 500L, rounds = 14L, patience = 6L, flat = 5), control)
    # With many species every point costs EP sweeps over the whole tree (about a second for 100,000), and the target is
    # close to normal: start from its highest point alone, with fewer points at a time. The check stays.
    if (!is.null(top_prior) && n > 2000L) control <- utils::modifyList(control,
      list(design = "laplace", size = max(150L, 15L * length(free)), need = min(max(3 * m, 60), 1000)))
    # (with many species each point takes longer, and the correlations are known better)
    if (n <= 2000L && is.null(control$aim)) control$aim <- min(max(4 * m, 800), 2000)
    if (weigh) prof <- tryCatch(do.call(.profile_sampler, c(list(at_v, list(v = v0, V = diag(0.1, length(v0))), match(iE, free), m), control)),
                     error = function(e) NULL)
    warm <- NULL
    if (weigh && (is.null(prof) || !(prof$ok || isFALSE(way_out)))) {
      if (!is.null(prof) && way_out == "warm") {
        warm <- tryCatch(.warm_chains(at_v, prof, m + 20L, function(v) monitor(from_v(v))), error = function(e) NULL)
      }
      message("The weighted draws of the covariances are not good enough",
              if (!is.null(prof)) sprintf(" (Pareto k %.2f, worth %.0f independent draws)", prof$khat, prof$ess),
              if (is.null(warm) && any(en$thr)) "; a normal distribution around the fit is used in their place." else
                "; short Markov chains are used in their place.")
    }
    pool <- if (!is.null(warm)) warm$v else if (!is.null(prof) && (prof$ok || isFALSE(way_out))) prof$v
    if (!is.null(direct)) {
      # (one more at a time when a draw has to be made again)
      taken <- 0L
      again <- function() { v <- tryCatch(direct$exact(1L), error = function(e) NULL); if (is.null(v)) v0 else v[1L, ] }
      # (the pseudo-values of the next eight draws, as latent_at() will ask for them)
      soon <- if (is.null(attr(at_v, "ahead"))) function(i) NULL else
        function(i) en$ep$ahead(lapply(i:min(i + 7L, m), function(i) from_v(stock[i, ])), if (is.null(direct$info)) 1e-4 else 1e-3)
      draw_par <- function() { taken <<- taken + 1L; if (taken <= m && taken %% 8L == 1L) soon(taken); from_v(if (taken <= m) stock[taken, ] else again()) }
    } else if (!is.null(pool)) {
      pick <- if (!is.null(warm)) seq_len(nrow(pool)) else sample.int(nrow(pool), m + 20L, replace = TRUE, prob = prof$w)
      turn_p <- 0L
      draw_par <- function() { turn_p <<- turn_p + 1L; from_v(pool[pick[(turn_p - 1L) %% length(pick) + 1L], ]) }
    }
  }
  # A normal distribution around the fit. The scale of a threshold trait with one row
  # per species is not in the model: only its prior holds it, log variance ~ N(0, 1).
  # That direction (all elements of its row of both factors times a constant) is taken out.
  near <- NULL
  normals <- function() {
    one <- which(en$thr & en$unit)
    D <- vapply(one, function(k) {
      e <- which(at_row == k); d <- c(en$par[e], en$par[np + e]); d[c(e, np + e) %in% c(dg, np + dg)] <- 1
      replace(numeric(length(en$par)), c(e, np + e), d / 2)
    }, numeric(length(en$par)))
    lapply(if (is.null(en$mix)) list(list(par = en$par, V = en$V_par)) else en$mix(), function(s) {
      s$R <- prop_of(if (length(one)) s$V - tcrossprod(D) else s$V); s
    })
  }
  sd_edge <- sqrt(top$edge_length)
  pars <- matrix(en$par, m, length(en$par), byrow = TRUE)
  if (is.null(one_pass)) one_pass <- is.null(en$noise_off) && all(en$within == 0) && !any(en$noise[, !en$thr] > 0)
  Y0 <- en$Y; noise0 <- en$noise
  # A simulated data set at covariances mm: the latent values, and as they would be measured.
  simulate <- function(mm) {
    A <- mm$A
    z <- matrix(0, N, K)
    step <- matrix(stats::rnorm((N - 1L) * K), N - 1L, K) * sd_edge
    for (e in seq_len(N - 1L)) z[top$child[e], ] <- z[top$parent[e], ] + step[e, ]
    full <- (z[seq_len(n), , drop = FALSE] %*% t(A)) / top$sqrt_depth +
      matrix(stats::rnorm(n * K), n, K) %*% t(mm$C)   # the factor itself: Sr may be singular to rounding
    if (!is.null(en$Xd)) {                            # covariate effects from their prior
      full <- full + en$Xd[, -1L, drop = FALSE] %*% matrix(stats::rnorm((ncol(en$Xd) - 1L) * K, 0, 2.5), ncol = K)
    }
    seen <- full
    if (is.null(en$noise_off)) {
      seen[site] <- seen[site] + sqrt(en$noise[site]) * stats::rnorm(sum(site))
    } else {
      # errors of one species that go together
      for (b in which(rowSums(site) > 0)) {
        o <- which(site[b, ]); Nb <- matrix(en$noise_off[b, ], K, K)[o, o, drop = FALSE]
        diag(Nb) <- en$noise[b, o]
        seen[b, o] <- seen[b, o] + drop(stats::rnorm(length(o)) %*% chol(.mvn_ensure_pd(Nb, 1e-10)))
      }
    }
    seen[mis] <- NA_real_
    list(full = full, seen = seen)
  }
  # The latent values at covariances q; NULL when there is no fill at q.
  latent_at <- function(q) {
    mm <- en$mats(q)
    # (the classes say something else about the latent values at other covariances)
    if (!(is.null(pool) && is.null(direct)) && !is.null(en$ep)) {
      # (draws from the normal distribution at the fit were settled to 1e-3 when they were checked: no more sweeps)
      st <- en$ep$sites(q, if (is.null(direct$info)) 1e-4 else 1e-3); if (is.null(st)) return(NULL)
      en$Y <<- st$Y; en$noise <<- st$noise
    }
    conditional(mm)
  }
  conditional <- function(mm) {
    lat <- en$Y
    if (one_pass) {
      s <- simulate(mm)
      b <- en$score_pass(mm$A, mm$Sr, y = lat - s$seen, nz = en$noise)$mu
      if (!all(is.finite(b))) return(NULL)
      lat[mis] <- s$full[mis] + b[mis]
    } else {
      b <- en$pass(mm$A, mm$Sr, TRUE, y = lat, nz = en$noise)$mu
      if (!all(is.finite(b))) return(NULL)
      s <- simulate(mm)
      lat[mis] <- b[mis] + (s$full - en$pass(mm$A, mm$Sr, TRUE, y = s$seen, nz = en$noise)$mu)[mis]
    }
    lat
  }
  at_fit <- 0L                                        # (draws that had to use the fitted covariances)
  out <- lapply(seq_len(m), function(i) {
    lat <- NULL
    for (try in if (par_draw) 1:20) {
      q <- if (!is.null(en$nll) || !is.null(pool) || !is.null(direct)) draw_par() else {
        if (is.null(near)) near <<- normals()
        s <- near[[sample.int(length(near), 1L)]]
        s$par + drop(s$R %*% stats::rnorm(length(s$par)))
      }
      # (a failed try leaves the random numbers where the draw of the covariances left them)
      rng <- get(".Random.seed", envir = globalenv())
      lat <- tryCatch(latent_at(q), error = function(e) NULL)
      if (!is.null(lat)) { pars[i, ] <<- q; break }
      assign(".Random.seed", rng, envir = globalenv())
    }
    if (is.null(lat)) {                               # the fit itself, with its own pseudo-values
      at_fit <<- at_fit + 1L
      en$Y <<- Y0; en$noise <<- noise0
      lat <- conditional(en$mats(en$par))
      if (is.null(lat)) stop("no fill at the fitted covariances", call. = FALSE)
    }
    lat <- sweep(sweep(lat, 2L, en$scale, `*`), 2L, en$centre, `+`)[back, , drop = FALSE]
    d <- lat
    for (j in which(en$thr)) d[, j] <- findInterval(lat[, j], en$cuts[[j]]) + 1L
    d[!is.na(en$L)] <- en$L[!is.na(en$L)]
    dimnames(d) <- dimnames(lat) <- dimnames(fit$mu)
    attr(d, "latent") <- lat
    each(d)
  })
  if (isTRUE(getOption("pigauto.trace"))) for (ch in Filter(Negate(is.null), chains)) {
    message(sprintf("  chain: step size %.3f, accepted %.0f of %.0f", ch$b, ch$n[2], ch$n[1]))
  }
  attr(out, "sampling") <- if (!is.null(direct$info)) c(list(chains = 0L, ok = TRUE), direct$info) else if (!is.null(direct)) list(chains = 0L, ok = TRUE, way = "fitted", taken = round(direct$moved(), 2)) else if (!is.null(warm)) warm$agreement else
    # (without a pool: chains ran, or, with classes, a normal distribution that has nothing to check)
    if (!is.null(pool)) prof[c("khat", "ess", "ok")] else agreement()
  if (par_draw && at_fit > m / 50 && !is.null(attr(out, "sampling"))) {
    attr(out, "sampling")$ok <- FALSE; attr(out, "sampling")$at_fit <- at_fit
  }
  attr(out, "par") <- pars
  if (!is.null(prof)) {
    attr(out, "profile") <- c(prof[c("khat", "ess", "ok", "evals", "setup", "rounds", "first")],
                              list(warm = warm[c("agreement", "evals", "turns", "eps")]))
  }
  out
}

# Do the chains behind the draws agree, and how many independent draws are they
# worth? x: per chain a matrix, one column per quantity. Split R-hat and effective
# sample size of ranks, and of the distances from the median (chains with the
# same centre but another spread), as in the posterior route (Vehtari et al. 2021).
# The worst quantity counts. A chain that never moves is worth nothing.
.chain_agreement <- function(x) {
  n <- min(vapply(x, function(m) NROW(m), 1L), Inf)
  if (!length(x) || n < 12L) return(NULL)     # (fewer have no effective sample size)
  x <- lapply(x, function(m) m[nrow(m) - n + seq_len(n), , drop = FALSE])
  one <- function(j) {
    sims <- vapply(x, function(m) m[, j], numeric(n))
    if (any(!is.finite(sims))) return(c(NA, NA))
    if (any(apply(sims, 2L, function(v) max(v) == min(v)))) return(c(Inf, 0))
    away <- .mip_ess_bulk(abs(sims - stats::median(sims)))
    c(.mip_rhat(sims), .worst(c(.mip_ess_bulk(sims), away), min))
  }
  v <- vapply(seq_len(ncol(x[[1L]])), one, numeric(2L))
  list(chains = length(x), rhat = max(v[1L, ]), ess = min(v[2L, ]))
}

# Good enough to draw `m` datasets from: the usual limit for short chains, and
# at least as many independent draws as datasets.
.chains_ok <- function(a, m) !is.null(a) && isTRUE(a$rhat < 1.1) && is.finite(a$ess) && a$ess >= min(m, 400)

# Centre and spread of the prior of a set of Fisher-z values (centre: a
# fixed centre instead of an estimated one),
# from the fitted z of all pairs and their sampling variances v. Each fitted
# z is the true z plus N(0, v); the true z are m + tau * t_df. The t is
# written as a normal with a random precision (40 equal-probability values
# of a gamma), so the marginal density of a fitted z is an average of
# normals. m and tau maximise the product over the pairs. The spread stays
# between 0.05 and 1 (1 is the wide prior of the first fit).
.z_prior_fit <- function(z, v, df, centre = NULL) {
  ok <- is.finite(z) & is.finite(v) & v > 0
  z <- z[ok]; v <- v[ok]
  if (length(z) < 3L) return(structure(c(m = 0, tau = 1), nll = Inf))
  lam <- if (is.infinite(df)) 1 else stats::qgamma((seq_len(40) - 0.5) / 40, df / 2, df / 2)
  nll <- function(q) {
    m <- if (is.null(centre)) q[1L] else centre; t2 <- exp(2 * q[2L])
    d <- vapply(lam, function(l) stats::dnorm(z, m, sqrt(t2 / l + v)), numeric(length(z)))
    -sum(log(pmax(rowMeans(matrix(d, nrow = length(z))), 1e-300)))
  }
  w <- 1 / (v + stats::var(z))
  start <- c(sum(w * z) / sum(w), log(min(max(stats::mad(z), 0.05), 1)))
  o <- tryCatch(stats::nlminb(start, nll, lower = c(-2, log(0.05)), upper = c(2, 0)),
                error = function(e) NULL)
  if (is.null(o) || !all(is.finite(o$par))) return(structure(c(m = 0, tau = 1), nll = Inf))
  structure(c(m = if (is.null(centre)) o$par[[1L]] else centre, tau = exp(o$par[[2L]])),
            nll = o$objective)
}

# Prior of the correlations of all pairs of columns, from the fitted Fisher z
# of the pairs and their sampling variances v (upper triangle, by column).
# Each true z is taken as normal around the centre of its pair, with the spread
# of its pair. Centres, whichever of these describes the pairs best:
#   zero;
#   one common value, after the columns are turned the same way (`way`);
#   one to four groups of traits: inside a group atanh(l_i * l_j) with one
#   loading l per column, as if one factor linked the group; zero between groups.
# Each choice pays its price: log 2 for each way a column can point, 0.75 for
# a loading (loadings are pulled together, so each is less than one free
# parameter), log G per trait for being put into one of G groups.
# Spreads: the distances from the centres are a mixture of normals around zero
# (.z_mix()), as in adaptive shrinkage (Stephens 2017). A pair that is well
# known and far from its centre so keeps its own value, although most pairs are
# pulled close to theirs. Pairs with a class of an unordered trait have a
# mixture of their own: a class against the rest is related more weakly than
# two measurements.
# use: pairs to use; trait: the trait of each column; one_class: columns that
# are one class of an unordered trait.
.z_prior_pairs <- function(z, v, use, K, way, trait = seq_len(K), one_class = rep(FALSE, K)) {
  up <- upper.tri(diag(K)); ij <- which(up, arr.ind = TRUE)
  ok <- use & is.finite(z) & is.finite(v) & v > 0
  part <- as.integer(one_class[ij[, 1L]] | one_class[ij[, 2L]])
  if (sum(part[use] == 0L) < 3L || sum(part[use] == 1L) < 3L) part[] <- 0L
  fit <- function(centre, price) {
    m <- lapply(unique(part), function(h) .z_mix((z - centre)[part == h], v[part == h], ok[part == h]))
    spread <- numeric(length(z)); weight <- prior_weight <- matrix(0, length(z), length(.z_spreads))
    for (h in seq_along(m)) {
      w <- part == unique(part)[h]; spread[w] <- m[[h]]$spread; weight[w, ] <- m[[h]]$weight
      prior_weight[w, ] <- rep(m[[h]]$prior, each = sum(w))
    }
    list(centre = centre, spread = spread, weight = weight, prior_weight = prior_weight,
         nll = sum(vapply(m, `[[`, 0, "nll")) + price)
  }
  # (the centres count as far as the data say which way each column points)
  sure <- function(f, price) fit(f$centre * .z_way(z, v, ok, K, f$centre, f$spread), price)
  best <- fit(numeric(length(z)), 0)
  m <- stats::optimize(function(m) fit(way * m, 0)$nll, c(0, 2), tol = 1e-3)$minimum
  one <- sure(fit(way * m, 0), (K - 1) * log(2))
  if (one$nll < best$nll) best <- one
  traits <- unique(trait); n_trait <- length(traits)
  if (sum(ok) >= 2L * K) {
    # how strongly two traits are linked: the strongest of their pairs of columns
    link <- matrix(0, n_trait, n_trait)
    a <- match(trait[ij[, 1L]], traits); b <- match(trait[ij[, 2L]], traits)
    for (p in which(ok)) link[a[p], b[p]] <- link[b[p], a[p]] <- max(link[a[p], b[p]], z[p]^2 - v[p])
    link <- sqrt(link)
    tree <- stats::hclust(stats::as.dist(max(link) - link), "average")
    for (G in seq_len(min(4L, n_trait - 1L))) {
      g <- stats::cutree(tree, G)[match(trait, traits)]
      ld <- .z_loadings(z, v, ok, K, g)
      if (is.null(ld)) next
      f <- sure(fit(ld$centre, 0), ld$price + n_trait * log(G))
      if (f$nll < best$nll) best <- c(f, list(load = ld$load, group = g))
    }
  }
  best
}

# How far the centre of each pair can be trusted, 0 to 1. A column with few
# measured values has pairs that all point one way by chance, and with the
# size of the other loadings such a column would get a strong link of unknown
# sign. For each column three cases are weighed, equally likely beforehand: it
# points as in `centre`, the other way, or it has no link. Its weight is
# P(as in centre) - P(other way), the average over the cases; a pair has the
# product of its two columns. The pairs of one column share its values, so
# their errors are correlated like the other columns are.
# Two groups of columns can each be tied inside and still not say how they point
# to each other. So the columns are also joined step by step, by their best
# known links, and at every step the same question is asked for all pairs
# between the two groups at once. A pair gets the smaller of the two weights.
.z_way <- function(z, v, ok, K, centre, spread) {
  up <- upper.tri(diag(K)); full <- function(x) { M <- matrix(0, K, K); M[up] <- x; M + t(M) }
  Z <- full(ifelse(ok, z, 0)); V <- full(ifelse(ok, v, 0)); S <- full(spread^2); C <- full(centre); Ok <- full(ok) > 0
  R <- tanh(C); diag(R) <- 1
  known <- ifelse(Ok, C^2 / (V + S), 0)
  weight <- function(A, B) {
    p <- as.matrix(expand.grid(A, B)); p <- p[Ok[p] & C[p] != 0, , drop = FALSE]
    if (!nrow(p)) return(0)                        # nothing says which way they point
    if (nrow(p) > 300L) p <- p[order(-known[p])[1:300], ]
    i <- p[, 1L]; j <- p[, 2L]
    W <- solve(R[i, i, drop = FALSE] * R[j, j, drop = FALSE] * sqrt(tcrossprod(V[p])) +
                 diag(S[p], length(i)), C[p])
    a <- sum(W * Z[p]); none <- sum(W * C[p]) / 2
    top <- max(abs(a), none)
    max((exp(a - top) - exp(-a - top)) / (exp(a - top) + exp(-a - top) + exp(none - top)), 0)
  }
  w <- tcrossprod(vapply(seq_len(K), function(k) weight(k, seq_len(K)[-k]), 0))
  if (K > 3L) {
    steps <- stats::hclust(stats::as.dist(max(known) - known), "single")$merge
    set <- list()
    for (h in seq_len(K - 1L)) {
      g <- lapply(steps[h, ], function(x) if (x < 0) -x else set[[x]])
      both <- weight(g[[1L]], g[[2L]])
      w[g[[1L]], g[[2L]]] <- pmin(w[g[[1L]], g[[2L]]], both)
      w[g[[2L]], g[[1L]]] <- t(w[g[[1L]], g[[2L]]])
      set[[h]] <- unlist(g)
    }
  }
  w[up]
}

# Distances e of fitted z from their centres (sampling variances v): a mixture
# of normals around zero with the spreads .z_spreads, its weights by the EM
# algorithm. weight: for every pair the probability of each spread given its
# e. spread: the one normal spread per pair that pulls e by as much as the mixture
# does on average (posterior mean). Pairs not in `ok` get the average over all
# pairs. One extra pair is counted for the smallest spread, so that unrelated
# traits are not linked by chance.
.z_spreads <- c(0.05, 0.1, 0.2, 0.4, 0.8)
.z_mix <- function(e, v, ok) {
  s2 <- .z_spreads^2; add <- c(1, 0, 0, 0, 0); w <- rep(0.2, 5L)
  d <- matrix(1, length(e), 5L)
  d[ok, ] <- vapply(s2, function(s) stats::dnorm(e[ok], 0, sqrt(s + v[ok])), numeric(sum(ok)))
  post <- function() { r <- sweep(d, 2L, w, `*`); r / pmax(rowSums(r), 1e-300) }
  for (i in seq_len(200L)) {
    w0 <- w; w <- colSums(post()[ok, , drop = FALSE]) + add; w <- w / sum(w)
    if (max(abs(w - w0)) < 1e-5) break
  }
  r <- post()
  own <- drop(r %*% s2)                                        # (pairs without a value)
  kept <- rowSums(r[ok, , drop = FALSE] * outer(v[ok], s2, function(v, s) s / (s + v)))
  own[ok] <- v[ok] * kept / (1 - kept)
  list(spread = sqrt(own), weight = r, prior = w, nll = -sum(log(pmax(drop(d[ok, , drop = FALSE] %*% w), 1e-300))))
}

# One loading per column, l in (-1, 1), for groups of columns g:
# z_ij ~ N(atanh(l_i * l_j), v_ij + tau^2) inside a group, centre 0 between groups.
# The sizes of the loadings (atanh scale) are themselves taken as alike, normal
# around their mean with SD 0.3, so that a few poorly known pairs cannot send
# one away. price: that normal term, the ways and 0.75 for each loading.
# NULL when the search fails.
.z_loadings <- function(z, v, use, K, g = rep(1L, K)) {
  up <- upper.tri(diag(K)); ij <- which(up, arr.ind = TRUE)
  ok <- use & is.finite(z) & is.finite(v) & v > 0
  same <- g[ij[, 1L]] == g[ij[, 2L]]
  # (a column without a usable pair in its group has no loading)
  on <- seq_len(K) %in% ij[ok & same, ]
  if (!any(on)) return(NULL)
  centre_of <- function(a) { l <- tanh(a); same * atanh(l[ij[, 1L]] * l[ij[, 2L]]) }
  alike <- function(a) { a <- abs(a[on]); sum((a - mean(a))^2) / (2 * 0.3^2) }
  R <- diag(K); R[up][ok & same] <- tanh(z[ok & same]); R[lower.tri(R)] <- t(R)[lower.tri(R)]
  l0 <- numeric(K)
  for (h in unique(g[on])) {
    i <- g == h; eg <- eigen(R[i, i], symmetric = TRUE)
    l0[i] <- eg$vectors[, 1L] * sqrt(max(eg$values[1L] - 1, 0.1))
  }
  o <- tryCatch(stats::nlminb(
    c(atanh(pmin(pmax(l0, -0.9), 0.9)), log(0.15)),
    function(q) {
      a <- q[seq_len(K)] * on
      alike(a) - sum(stats::dnorm(z[ok], centre_of(a)[ok], sqrt(exp(2 * q[K + 1L]) + v[ok]), log = TRUE))
    },
    lower = c(rep(-2.5, K), log(0.02)), upper = c(rep(2.5, K), 0)), error = function(e) NULL)
  if (is.null(o) || !all(is.finite(o$par))) return(NULL)
  a <- o$par[seq_len(K)] * on
  list(load = tanh(a), centre = centre_of(a),
       price = alike(a) + (sum(on) - length(unique(g[on]))) * log(2) + 0.75 * sum(on))
}

# Minus log marginal likelihood of fitted z (variances v) under centre m and
# spread tau (see .z_prior_fit).
.z_prior_nll <- function(z, v, df, m, tau) {
  ok <- is.finite(z) & is.finite(v) & v > 0
  z <- z[ok]; v <- v[ok]
  if (!length(z)) return(0)
  lam <- if (is.infinite(df)) 1 else stats::qgamma((seq_len(40) - 0.5) / 40, df / 2, df / 2)
  d <- vapply(lam, function(l) stats::dnorm(z, m, sqrt(tau^2 / l + v)), numeric(length(z)))
  -sum(log(pmax(rowMeans(matrix(d, nrow = length(z))), 1e-300)))
}
