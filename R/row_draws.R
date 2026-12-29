# Draws of the covariances of the model for rows (R/row_model.R), guided by its
# REML fit. The target is that of .rm_chains(): the exact restricted likelihood
# with half-normal SDs and partial correlations N(0, 1) on the Fisher scale. Only
# the way of drawing differs. Maths and evidence: dev/random_slopes/reml_draws.md.

# Coordinates v in which that prior is exactly N(0, I), so that the log target is
# the log likelihood - sum(v^2) / 2:
#   the tree and the non-tree SD of one effect (in units of the prior): root of the
#     sum of squares, a Rayleigh variable, and their angle, which is uniform, both
#     through the normal distribution function (one row per species: the tree SD
#     and that of the rest of the row);
#   other SDs through the half-normal distribution function; correlations as they are.
# `share`: the angles, the coordinates that say how much of a variance is tree.
# `apart`: effects whose row SD is fixed (classes), so that without a non-tree part their
# tree SD stands on its own.
.rm_coord <- function(d, pr, apart = integer(0)) {
  D <- if (d$slopes) 2L * d$K else d$K; len <- pr$dims + pr$dims * (pr$dims - 1L) / 2L; from <- cumsum(len) - len
  s0 <- ifelse(pr$is_sd, 2.5 * pr$scale, 1)
  A <- from[1L] + seq_len(D); B <- (if (pr$dims[2L]) from[2L] else from[3L]) + seq_len(D)
  if (!pr$dims[2L] && length(apart)) { A <- A[-apart]; B <- B[-apart] }
  one <- setdiff(which(pr$is_sd), c(A, B))
  up <- function(v) stats::pnorm(-v, log.p = TRUE)
  half <- function(v) -stats::qnorm(up(v) - log(2), log.p = TRUE)
  th <- function(v) {
    x <- v; r <- sqrt(-2 * up(v[A]))
    x[A] <- s0[A] * r * sin(pi / 2 * stats::pnorm(v[B])); x[B] <- s0[B] * r * sin(pi / 2 * stats::pnorm(-v[B]))
    x[one] <- s0[one] * half(v[one])
    x
  }
  # score of the log target in v from that of the likelihood in the parameters
  back <- function(v, g) {
    h <- g; r <- sqrt(-2 * up(v[A])); s <- sin(pi / 2 * stats::pnorm(v[B])); co <- sin(pi / 2 * stats::pnorm(-v[B]))
    gA <- g[A] * s0[A]; gB <- g[B] * s0[B]
    h[A] <- (gA * s + gB * co) * exp(stats::dnorm(v[A], log = TRUE) - up(v[A])) / r
    h[B] <- r * (gA * co - gB * s) * pi / 2 * stats::dnorm(v[B])
    h[one] <- g[one] * s0[one] * exp(stats::dnorm(v[one], log = TRUE) - stats::dnorm(half(v[one]), log = TRUE) - log(2))
    h - v
  }
  # a start from the fit, whose SDs may be negative or zero, kept away from the edges
  start <- function(x) {
    v <- x
    for (i in 1:4) if ((k <- pr$dims[i]) > 1L) {
      sg <- ifelse(x[from[i] + seq_len(k)] < 0, -1, 1); at <- from[i] + k
      for (a in 2:k) for (b in seq_len(a - 1L)) { at <- at + 1L; v[at] <- x[at] * sg[a] * sg[b] }
    }
    near <- function(z) pmin(pmax(z, -1.5), 1.5)
    a <- abs(x[A]) / s0[A]; b <- abs(x[B]) / s0[B]
    v[A] <- -stats::qnorm(-pmax(a^2 + b^2, 1e-8) / 2, log.p = TRUE)
    v[B] <- near(stats::qnorm(2 / pi * atan2(a, pmax(b, 1e-12))))
    v[one] <- -stats::qnorm(pmin(log(2) + stats::pnorm(-pmax(abs(x[one]) / s0[one], 1e-3), log.p = TRUE), -1e-12), log.p = TRUE)
    v[!pr$is_sd] <- near(v[!pr$is_sd])
    v
  }
  list(th = th, back = back, start = start, share = B, n = length(pr$is_sd), s0 = s0, A = A, B = B, one = one)
}
# Where the rest of the row of a trait, given the other traits, has an SD below 1/10,000
# of the trait, the likelihood loses its digits and can come out far too high. Such
# points hold next to no probability and are left out.
.rm_target <- function(d, pr, co) {
  plan <- .rm_plan(d)
  if (!is.null(plan)) {
    dims <- as.integer(pr$dims); s0 <- as.numeric(co$s0); A <- as.integer(co$A); B <- as.integer(co$B); one <- as.integer(co$one); sdy <- as.numeric(d$sdy)
    hold <- as.integer(pr$hold); held <- as.numeric(pr$held)
    n <- .thread_state$budget %||% 1L; u <- d$use; none <- matrix(0, 0L, 0L)
    # With covariates the exact steps draw their slopes along with the covariances, on a table with the
    # intercepts only: the same target, at a cost for each point that hardly grows with the covariates.
    # With few rows for the slopes these steps are mostly refused; .fit_sampler() then leaves the slopes out.
    c <- ncol(d$X) - 1L; d1 <- d; d1$X <- d$X[, 1L, drop = FALSE]; d1$prior <- d$prior[1L]
    plan1 <- if (c > 0L && !d$G) .rm_plan(d1)
    extra <- if (!is.null(plan1)) c * d$K else 0L
    walk <- function(m, C, Z, Q, e, L, w) {
      if (nrow(Z) == length(m)) return(row_walk_cpp(plan, dims, s0, A, B, one, sdy, hold, held, m, C, Z, Q, e, L, w, n, none, none, numeric(0), numeric(0), none))
      th <- co$th(m); th[pr$hold] <- pr$held; x <- pr$mats(th); f <- row_fast_cpp(plan, x$SP, x$SS, x$W, x$SG, 1L)
      i <- setdiff(seq_len(ncol(d$X) * d$K), (seq_len(d$K) - 1L) * ncol(d$X) + 1L)
      row_walk_cpp(plan1, dims, s0, A, B, one, sdy, hold, held, m, C, Z, Q, e, L, w, n, d$Y[u, , drop = FALSE], d$X[u, -1L, drop = FALSE],
                   d$prior[-1L], f$b[i], t(chol(f$Vb[i, i, drop = FALSE])))
    }
    # (with it: the target at many points, and the exact steps of .fit_sampler(), in compiled code)
    return(structure(function(v, score = TRUE) row_target_cpp(plan, v, dims, s0, A, B, one, sdy, hold, held, score),
                     slopes = function(V) row_targets_cpp(plan, V, dims, s0, A, B, one, sdy, hold, held, n), walk = walk, extra = extra))
  }
  .rm_target_r(d, pr, co)
}

# Minus the second derivatives of that target, the part of the data by its average information.
# NULL where it cannot be had (random effects of a group).
.rm_curve <- function(d, pr, co) {
  plan <- if (!d$G) .rm_plan(d)
  if (is.null(plan)) return(NULL)
  dims <- as.integer(pr$dims); s0 <- as.numeric(co$s0); A <- as.integer(co$A); B <- as.integer(co$B); one <- as.integer(co$one); sdy <- as.numeric(d$sdy)
  hold <- as.integer(pr$hold); held <- as.numeric(pr$held)
  function(v) row_curve_cpp(plan, v, dims, s0, A, B, one, sdy, hold, held)$H
}
.rm_target_r <- function(d, pr, co) function(v, score = TRUE) {
  none <- list(lp = -Inf, g = numeric(length(v)))
  if (any(!is.finite(v)) || any(abs(v) > 30)) return(none)
  own <- tryCatch(1 / diag(solve(pr$mats(co$th(v))$W / tcrossprod(d$sdy), tol = 1e-30)), error = function(e) 0)
  if (!all(own > 1e-8)) return(none)
  if (!score) {
    ll <- tryCatch(.rm_pass(d, pr$mats(co$th(v)), 0L)$ll, error = function(e) -Inf)
    return(list(lp = if (is.finite(ll)) ll - sum(v^2) / 2 else -Inf))
  }
  f <- .rm_score(d, pr, co$th(v))
  if (!is.finite(f$ll)) none else list(lp = f$ll - sum(v^2) / 2, g = co$back(v, f$g))
}

# What chains must agree on, as in .rm_chains(): variances of levels and slopes in
# total, variances and correlations of rows and levels, variances among groups.
.rm_watch <- function(d, pr, co) function(v) {
  K <- d$K; i <- seq_len(K); m <- pr$mats(co$th(v)); T <- m$SP + m$SS; thin <- if (isTRUE(d$single)) rep(TRUE, K) else d$thin %||% rep(FALSE, K)
  off <- function(M) { M <- stats::cov2cor(M + diag(1e-12, K)); M[lower.tri(M)] }
  lev <- T[i, i, drop = FALSE] + outer(thin, thin, `|`) * m$W    # (level and row together where rows hardly repeat)
  c(log(diag(lev) + 1e-12), if (d$slopes) log(diag(T)[K + i] + 1e-12), log(diag(m$W))[!thin], off(lev),
    off(m$W)[!outer(thin, thin, `|`)[lower.tri(diag(K))]], if (d$G) log(diag(m$SG) + 1e-6))
}

# Hamiltonian chains that start from the REML fit: at its highest point in the
# coordinates above, with steps in units of the curvature there. Four chains, until
# they agree and are worth `need` independent draws.
.rm_guided <- function(d, f, co, need = 200L, rhat = 1.05, most = 4000L) {
  pr <- f$pr; n <- co$n; at <- .rm_target(d, pr, co); see <- .rm_watch(d, pr, co)
  o <- stats::nlminb(co$start(f$par), function(v) { r <- -at(v)$lp; if (is.finite(r)) r else 1e10 },
                     function(v) -at(v)$g, control = list(iter.max = 300L))
  v0 <- o$par; g0 <- at(v0)$g
  H <- vapply(seq_len(n), function(j) (g0 - at(replace(v0, j, v0[j] + 1e-4))$g) / 1e-4, numeric(n))
  if (any(!is.finite(H))) H <- diag(n)
  C <- t(chol(.inv_curv(matrix(H, n), 0.8)))                       # v = v0 + C z
  az <- function(z) { r <- at(v0 + drop(C %*% z)); list(z = z, lp = r$lp, g = drop(crossprod(C, r$g))) }
  walk <- function(ch, turns, tune = FALSE) {
    Z <- matrix(0, turns, n)
    for (t in seq_len(turns)) {
      p <- p0 <- stats::rnorm(n); x <- ch$x; e <- ch$eps * stats::runif(1L, 0.8, 1.1)
      for (l in seq_len(max(1L, min(ceiling(stats::runif(1L, 1, 2.2) / e), 20L)))) {
        p <- p + e / 2 * x$g; x <- az(x$z + e * p)
        if (!is.finite(x$lp)) break
        p <- p + e / 2 * x$g
      }
      gain <- if (is.finite(x$lp)) x$lp - ch$x$lp + (sum(p0^2) - sum(p^2)) / 2 else -Inf
      if (is.nan(gain)) gain <- -Inf
      if (log(stats::runif(1L)) < gain) ch$x <- x
      if (tune) ch$eps <- min(max(ch$eps * exp((min(1, exp(gain)) - 0.8) / t^0.5), 0.02), 1.6)
      Z[t, ] <- ch$x$z
    }
    if (tune) { ch$tried <- Z; return(ch) }
    V <- t(v0 + C %*% t(Z)); ch$path <- rbind(ch$path, V); ch$seen <- rbind(ch$seen, t(apply(V, 1L, see)))
    ch
  }
  ch <- lapply(1:4, function(i) {
    for (k in 1:20) { x <- az(stats::rnorm(n)); if (is.finite(x$lp)) break }
    list(x = if (is.finite(x$lp)) x else az(numeric(n)), eps = 1 / n^0.25)
  })
  ch <- lapply(ch, walk, turns = 80L, tune = TRUE)
  # the spread again, from the later part of these turns, near that of the curvature
  Z <- do.call(rbind, lapply(ch, function(x) x$tried[31:80, , drop = FALSE])); h <- nrow(Z) / (nrow(Z) + 5 * n)
  A <- t(chol(h * stats::cov(Z) + diag(1 - h, n))); old <- lapply(ch, function(x) x$x$z); C <- C %*% A
  for (i in 1:4) ch[[i]]$x <- az(forwardsolve(A, old[[i]]))
  ch <- lapply(ch, walk, turns = 30L, tune = TRUE)
  repeat {
    ch <- lapply(ch, walk, turns = 50L)
    a <- .chain_agreement(lapply(ch, `[[`, "seen")); ok <- isTRUE(a$rhat < rhat) && isTRUE(a$ess >= need)
    if (ok || nrow(ch[[1L]]$path) >= most) break
  }
  list(v = lapply(ch, `[[`, "path"), ok = ok, rhat = a$rhat, ess = a$ess)
}

# The draws, in the form of .rm_chains(). With up to `few` parameters weighted draws around
# the fit (as for one row per species), which are fastest there. They must be worth 1,000
# independent ones: with 200 the upper tail of the variances came out 0.1 to 0.3 SD short.
# With more parameters, or when their check fails, draws from the normal distribution fitted to
# the same target, each moved a few exact steps (.fit_sampler()); then the guided chains; last,
# .rm_chains(). keep: draws that will be used, for data sets or standard errors; the intervals of
# common slopes take more.
.rm_draws <- function(d, f, need = 200L, few = 12L, keep = need) {
  pr <- f$pr; co <- .rm_coord(d, pr); out <- p <- NULL
  if (co$n <= few) {
    worth <- max(need, 1000L)
    p <- tryCatch(.profile_sampler(.rm_target(d, pr, co), list(v = co$start(f$par), V = diag(0.05, co$n)), co$share,
                                   m = need, need = worth, aim = worth), error = function(e) NULL)
    if (isTRUE(p$ok)) {
      v <- p$v[sample.int(nrow(p$v), 2L * worth, TRUE, p$w), , drop = FALSE]
      out <- list(par = list(v), ok = TRUE, chains = 0L, rhat = NA_real_, ess = p$ess, khat = p$khat, way = "weighted")
    }
  }
  if (is.null(out)) {
    g <- tryCatch(.fit_sampler(.rm_target(d, pr, co), co$start(f$par), curve = .rm_curve(d, pr, co)), error = function(e) NULL)
    if (isTRUE(g$ok)) {
      n <- if (!is.null(d$slope_col)) max(400L, keep + 2L) else max(40L, keep + 2L)
      v <- tryCatch(g$exact(n), error = function(e) NULL)
      if (!is.null(v) && g$moved() > 0.3) {
        at <- .rm_target(d, pr, co)
        v <- .settled_draws(v, function(x) at(x, FALSE)$lp, function(x) tryCatch(g$exact(n, turns = 20L, start = x), error = function(e) NULL))
      }
      if (!is.null(v) && g$moved() > 0.3) out <- list(par = list(v), ok = TRUE, chains = 0L, rhat = NA_real_, ess = n, way = "fitted")
    }
  }
  if (is.null(out)) {
    g <- tryCatch(.rm_guided(d, f, co, need), error = function(e) NULL)
    if (isTRUE(g$ok)) out <- list(par = g$v, ok = TRUE, chains = 4L, rhat = g$rhat, ess = g$ess, way = "guided")
  }
  if (is.null(out)) return(c(.rm_chains(d, f, need = need), way = "chains"))
  out$par <- lapply(out$par, function(v) t(apply(v, 1L, co$th)))
  if (!is.null(d$slope_col)) {
    # the common slopes: one draw given each draw of the covariances
    P <- do.call(rbind, out$par); if (nrow(P) > 1000L) P <- P[round(seq(1, nrow(P), length.out = 1000L)), , drop = FALSE]
    at <- (seq_len(d$K) - 1L) * ncol(d$X) + d$slope_col
    b <- vapply(seq_len(nrow(P)), function(i) .rm_pass(d, pr$mats(P[i, ]), 2L)$b[at], numeric(d$K))
    out$slope <- t(matrix(b, d$K))
  }
  out
}
