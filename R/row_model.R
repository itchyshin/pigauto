# Repeated rows in one latent normal, with species slopes and a group effect.
#
#   trait k in row j of species i = fixed effects + level a_ik + slope b_ik z_j
#                                   + group effect + rest of the row
#
# Levels and slopes of all traits are columns of one table of species values,
# with a tree part and a non-tree part that may be correlated. A species slope
# is one more column of that table. The rest of the row has one covariance
# matrix W for all traits. Design and evidence: dev/random_slopes/DESIGN.md.
# The likelihood and its scores are exact (src/row_model.cpp).

# Rows of the table in the form the compiled pass takes. Y: rows x traits; X:
# fixed effects, the first column 1; z: loading of the slopes (NULL: none);
# sp: species of a row (tip of the tree); grp: group of a row, or NULL.
.rm_data <- function(Y, X, sp, tree, z = NULL, grp = NULL) {
  Y <- as.matrix(Y); X <- as.matrix(X); top <- .tree2_topology(tree)
  use <- rowSums(!is.na(Y)) > 0
  sdy <- apply(Y, 2L, stats::sd, na.rm = TRUE); sdy[!is.finite(sdy) | sdy == 0] <- 1
  G <- if (is.null(grp)) 0L else max(grp)
  # (weak prior on the effects, as in the engine for one row per species)
  prior <- c(0, 1 / (2.5 * 1)^2 * pmax(colMeans(X[, -1L, drop = FALSE]^2), 1e-12))
  list(Y = Y, X = X, z = if (is.null(z)) numeric(nrow(Y)) else z, slopes = !is.null(z),
       sp = as.integer(sp), grp = if (G) as.integer(grp) else integer(0), G = G, S = top$n_tip,
       K = ncol(Y), top = top, use = use, prior = prior, sdy = sdy,
       sdz = if (is.null(z)) 1 else max(stats::sd(z), 1e-8))
}

.rm_pass <- function(d, m, what = 0L) {
  u <- d$use; t <- d$top
  row_model_cpp(d$Y[u, , drop = FALSE], d$X[u, , drop = FALSE], d$z[u], d$sp[u] - 1L,
                if (d$G) d$grp[u] - 1L else integer(0), d$S, d$G, d$slopes,
                t$parent, t$child, t$edge_length, t$sqrt_depth, d$prior, m$SP, m$SS, m$W, m$SG, what)
}

# Parameters: for each covariance matrix its SDs and partial correlations on the
# Fisher scale. An SD may be negative: that is the same matrix as with the sign
# in the correlations, so the likelihood is smooth where a variance is zero.
.rm_par <- function(d) {
  K <- d$K; D <- if (d$slopes) 2L * K else K
  dims <- c(SP = D, SS = D, W = K, SG = if (d$G) K else 0L)
  nz <- dims * (dims - 1L) / 2L; end <- cumsum(dims + nz); from <- end - dims - nz
  is_sd <- unlist(lapply(1:4, function(i) rep(c(TRUE, FALSE), c(dims[i], nz[i]))))
  sc <- c(d$sdy, if (d$slopes) d$sdy / d$sdz)
  scale <- rep(1, length(is_sd))
  for (i in 1:4) scale[from[i] + seq_len(dims[i])] <- sc[seq_len(dims[i])]
  parts <- function(th) lapply(1:4, function(i) {
    n <- dims[i]; s <- th[from[i] + seq_len(n)]; r <- tanh(th[from[i] + n + seq_len(nz[i])])
    L <- diag(1, n); at <- 0L
    for (a in seq_len(n)[-1L]) {
      left <- 1
      for (b in seq_len(a - 1L)) { at <- at + 1L; L[a, b] <- r[at] * sqrt(left); left <- left * (1 - r[at]^2) }
      L[a, a] <- sqrt(left)
    }
    list(s = s, r = r, L = L, R = tcrossprod(L))
  })
  mats <- function(th) {
    x <- parts(th)
    stats::setNames(lapply(x, function(p) p$R * tcrossprod(p$s)), names(dims))
  }
  # scores of the matrices to scores of the parameters
  back <- function(th, g) {
    x <- parts(th)
    unlist(lapply(1:4, function(i) {
      p <- x[[i]]; n <- dims[i]; if (!n) return(NULL)
      gs <- 2 * drop((g[[i]] * p$R) %*% p$s)
      gL <- 2 * (g[[i]] * tcrossprod(p$s)) %*% p$L; gz <- numeric(nz[i]); at <- 0L
      for (a in seq_len(n)[-1L]) {
        left <- 1
        for (b in seq_len(a - 1L)) { at <- at + 1L; later <- (b + 1L):a
          gz[at] <- gL[a, b] * sqrt(left) * (1 - p$r[at]^2) - p$r[at] * sum(gL[a, later] * p$L[a, later])
          left <- left * (1 - p$r[at]^2) }
      }
      c(gs, gz)
    }))
  }
  start <- ifelse(is_sd, 0.5 * scale, 0)
  w_sd <- from[3L] + seq_len(K)
  list(mats = mats, back = back, start = start, scale = scale, is_sd = is_sd, w_sd = w_sd, dims = dims)
}

# log-likelihood and its scores at a parameter vector
.rm_score <- function(d, pr, th) {
  f <- tryCatch(.rm_pass(d, pr$mats(th), 1L), error = function(e) list(ll = -Inf))
  if (!is.finite(f$ll)) return(list(ll = -Inf, g = rep(0, length(th))))
  f$g <- pr$back(th, f[c("gP", "gS", "gW", "gG")])
  f
}

.rm_fit <- function(d) {
  pr <- .rm_par(d); last <- NULL
  at <- function(th) {
    if (is.null(last) || !identical(last$th, th)) last <<- c(list(th = th), .rm_score(d, pr, th))
    last
  }
  low <- ifelse(pr$is_sd, -Inf, -4); low[pr$w_sd] <- 1e-3 * pr$scale[pr$w_sd]
  run <- function(th) stats::nlminb(th, function(x) { v <- -at(x)$ll; if (is.finite(v)) v else 1e10 },
                                    function(x) -at(x)$g, lower = low, upper = ifelse(pr$is_sd, Inf, 4),
                                    scale = 1 / pr$scale, control = list(iter.max = 400L, eval.max = 800L, rel.tol = 1e-10))
  o <- run(pr$start)
  # (a second start, away from variances of zero)
  o2 <- run(ifelse(pr$is_sd, pmax(abs(o$par), 0.15 * pr$scale), o$par / 2))
  if (o2$objective < o$objective) o <- o2
  m <- pr$mats(o$par)
  g <- at(o$par)$g * pr$scale
  inside <- o$par > low + 1e-8 & abs(o$par) < ifelse(pr$is_sd, Inf, 4 - 1e-8)
  c(list(par = o$par, mats = m, pr = pr, converged = o$convergence == 0L || max(abs(g[inside]), 0) < 0.05), .rm_pass(d, m, 1L))
}

# Fixed part of every row and trait, and species values given the effects b.
.rm_effects <- function(d, b) {
  K <- d$K; p <- ncol(d$X); fix <- d$X %*% matrix(b[seq_len(K * p)], p)
  if (d$G) fix <- fix + matrix(b[K * p + seq_len(K * d$G)], d$G)[d$grp, , drop = FALSE]
  fix
}
.rm_rows <- function(d, u) {
  K <- d$K; out <- u[d$sp, seq_len(K), drop = FALSE]
  if (d$slopes) out <- out + d$z * u[d$sp, K + seq_len(K), drop = FALSE]
  out
}
.rm_patterns <- function(Y) {
  key <- drop((!is.na(Y)) %*% 2^(seq_len(ncol(Y)) - 1L))
  split(seq_len(nrow(Y)), key)
}

# Every cell of the table from the fitted model, given what is measured in the
# rows (its own value is not used), with the variance of a new measurement.
.rm_predict <- function(d, f) {
  K <- d$K; p <- ncol(d$X); m <- length(f$b); q <- m + 1L; D <- nrow(f$u); n <- nrow(d$Y); W <- f$mats$W
  A <- array(f$u, c(D, q, d$S)); u <- matrix(A[, q, ], D) - vapply(seq_len(d$S), function(i) drop(matrix(A[, -q, i], D) %*% f$b), numeric(D))
  u <- t(matrix(u, D)); fit <- .rm_effects(d, f$b) + .rm_rows(d, u)
  mu <- va <- matrix(NA_real_, n, K)
  # rows of one species, pattern and trait differ only in their loadings
  for (r in .rm_patterns(d$Y)) {
    o0 <- which(!is.na(d$Y[r[1L], ]))
    for (h in seq_len(K)) {
      o <- setdiff(o0, h); co <- numeric(K); co[h] <- 1
      B <- if (length(o)) solve(W[o, o, drop = FALSE], W[o, h]) else numeric(0); co[o] <- -B
      mu[r, h] <- fit[r, h] + if (length(o)) drop((d$Y[r, o, drop = FALSE] - fit[r, o, drop = FALSE]) %*% B) else 0
      cu <- if (d$slopes) cbind(matrix(co, length(r), K, byrow = TRUE), outer(d$z[r], co)) else matrix(co, length(r), K, byrow = TRUE)
      # derivative with respect to the fixed and group effects
      g <- matrix(0, length(r), m)
      for (k in which(co != 0)) {
        g[, (k - 1L) * p + seq_len(p)] <- co[k] * d$X[r, , drop = FALSE]
        if (d$G) g[cbind(seq_along(r), K * p + (k - 1L) * d$G + d$grp[r])] <- co[k]
      }
      sp <- d$sp[r]; v <- numeric(length(r))
      for (a in seq_len(D)) {
        g <- g - cu[, a] * t(matrix(A[a, seq_len(m), sp], m))
        for (b in seq_len(D)) v <- v + cu[, a] * cu[, b] * f$uv[a + D * (b - 1L), sp]
      }
      va[r, h] <- W[h, h] - (if (length(o)) sum(B * W[o, h]) else 0) + v + rowSums((g %*% f$Vb) * g)
    }
  }
  list(mu = mu, var = va, u = u, fit = fit)
}

# Draws of the covariances: Hamiltonian Monte Carlo, four chains. Prior: SDs
# half-normal with SD 2.5 times that of the trait (slopes: per SD of the
# covariate), so zero is allowed; partial correlations N(0, 1) on the Fisher
# scale. The chains run until they agree and are worth `need` independent draws
# for the slope variances and common slopes (levels: for the species variances).
.rm_chains <- function(d, f, need = 200L, rhat = 1.05, max_rounds = 8L) {
  pr <- f$pr; n <- length(f$par); K <- d$K; p <- ncol(d$X); s0 <- ifelse(pr$is_sd, 2.5 * pr$scale, 1)
  at <- function(th) { r <- .rm_score(d, pr, th); list(th = th, lp = r$ll - 0.5 * sum((th / s0)^2), g = r$g - th / s0^2) }
  watch <- function(th) {
    m <- pr$mats(th); i <- if (d$slopes) K + seq_len(K) else seq_len(K)
    fx <- .rm_pass(d, m, 1L); out <- log(diag(m$SP)[i] + diag(m$SS)[i] + 1e-12)
    if (!is.null(d$slope_col)) {
      j <- (seq_len(K) - 1L) * p + d$slope_col
      out <- c(out, fx$b[j] + sqrt(diag(fx$Vb)[j]) * stats::rnorm(K))
    }
    c(out, if (d$G) log(diag(m$SG) + 1e-12))
  }
  step <- function(ch, C, tune) {              # C: root of the covariance of the parameters
    L <- sample.int(8L, 1L); mom <- stats::rnorm(n); x <- ch$x
    h0 <- x$lp - 0.5 * sum(mom^2); eps <- ch$eps * stats::runif(1L, 0.8, 1.2)
    mom <- mom + eps / 2 * drop(x$g %*% C)
    for (l in seq_len(L)) {
      x <- at(x$th + eps * drop(C %*% mom)); if (!is.finite(x$lp)) break
      mom <- mom + (if (l < L) eps else eps / 2) * drop(x$g %*% C)
    }
    a <- if (is.finite(x$lp)) min(1, exp(x$lp - 0.5 * sum(mom^2) - h0)) else 0
    if (is.nan(a)) a <- 0
    if (stats::runif(1L) < a) ch$x <- x
    if (tune) { ch$i <- ch$i + 1; ch$eps <- min(max(ch$eps * exp((a - 0.75) / ch$i^0.6), 1e-3), 2) }
    ch$acc <- c(ch$acc, a); ch
  }
  start <- ifelse(pr$is_sd, pmax(abs(f$par), 0.1 * pr$scale), f$par)
  sd0 <- ifelse(pr$is_sd, 0.1 * pr$scale, 0.3)
  chains <- lapply(1:4, function(i) {
    for (k in 1:20) { x <- at(start + sd0 * stats::rnorm(n)); if (is.finite(x$lp)) break }
    list(x = if (is.finite(x$lp)) x else at(start), eps = 0.3, i = 0, acc = NULL, path = NULL, seen = NULL)
  })
  C <- diag(sd0, n)
  for (len in c(40L, 60L, 100L)) {
    chains <- lapply(chains, function(ch) { ch$path <- NULL; ch$i <- 0
      for (i in seq_len(len)) { ch <- step(ch, C, TRUE); ch$path <- rbind(ch$path, ch$x$th) }; ch })
    Z <- do.call(rbind, lapply(chains, function(ch) ch$path[-seq_len(len %/% 3L), , drop = FALSE]))
    # (the spread within chains, so that signs that differ between chains do not count)
    V <- Reduce(`+`, lapply(chains, function(ch) stats::cov(ch$path[-seq_len(len %/% 3L), , drop = FALSE]))) / 4
    w <- nrow(Z) / (nrow(Z) + 5 * n)
    C <- tryCatch(t(chol(w * V + (1 - w) * diag(sd0^2, n) * 0.1)), error = function(e) C)
  }
  chains <- lapply(chains, function(ch) { ch$i <- 0; for (i in 1:40) ch <- step(ch, C, TRUE); ch$path <- NULL; ch$acc <- NULL; ch })
  ok <- FALSE; agree <- NULL
  for (round in seq_len(max_rounds)) {
    chains <- lapply(chains, function(ch) {
      for (i in seq_len(100L)) { ch <- step(ch, C, FALSE); ch$path <- rbind(ch$path, ch$x$th); ch$seen <- rbind(ch$seen, watch(ch$x$th)) }
      ch
    })
    agree <- .chain_agreement(lapply(chains, `[[`, "seen"))
    ok <- !is.null(agree) && isTRUE(agree$rhat < rhat) && isTRUE(agree$ess >= need)
    if (ok) break
  }
  c(list(par = lapply(chains, `[[`, "path"), ok = ok, accept = mean(unlist(lapply(chains, `[[`, "acc")))), agree)
}

# `m` parameter vectors, spread evenly over the chains
.rm_pick <- function(ch, m) {
  P <- do.call(rbind, ch$par); P[round(seq(1, nrow(P), length.out = m + 2L))[1L + seq_len(m)], , drop = FALSE]
}

# One completed table: effects and species values in one draw, then the gaps of
# every row given what is measured in it.
.rm_complete <- function(d, th, pr) {
  m <- pr$mats(th); g <- .rm_pass(d, m, 2L); K <- d$K; Y <- d$Y
  fit <- .rm_effects(d, g$b) + .rm_rows(d, g$u)
  e <- matrix(stats::rnorm(length(Y)), ncol = K) %*% chol(m$W)
  for (r in .rm_patterns(Y)) {
    o <- which(!is.na(Y[r[1L], ])); h <- setdiff(seq_len(K), o); if (!length(h)) next
    # (a simulated row, corrected by what its measured traits differ from the real ones)
    Y[r, h] <- fit[r, h, drop = FALSE] + e[r, h, drop = FALSE] + if (length(o)) {
      (Y[r, o, drop = FALSE] - fit[r, o, drop = FALSE] - e[r, o, drop = FALSE]) %*%
        solve(m$W[o, o, drop = FALSE], m$W[o, h, drop = FALSE])
    } else 0
  }
  Y
}
