# Independent draws of the covariance parameters behind the joint draws of
# .joint_pmm_tree_draws(), without a Markov chain. The maths is in
# dev/reml_profile/design.md. In short: the same target as the chains; good
# coordinates; a mixture of t distributions as the proposal, laid along the
# profile over the tree share of each trait; importance weights that correct
# to the exact target; a check of these weights.

# Coordinates. y: per row of the two factors the log of its length and asinh of
# its other elements over the diagonal (see .joint_pmm_tree_draws()). v is y with
# the two log lengths of a trait, iP (tree) and iE (non-tree), put as
#   v[iP] = log total variance,   v[iE] = q, share = sin(pi / 2 * pnorm(q))^2.
# The prior of a share alone is Beta(1/2, 1/2), and q is then standard normal: no
# long arm towards a share of 0 or 1.
.share_v_to_y <- function(v, iP, iE) {
  t <- v[iP]; q <- v[iE]
  ls <- log(sin(pi / 2 * stats::pnorm(q))); lc <- log(sin(pi / 2 * stats::pnorm(-q)))
  y <- v; y[iP] <- t / 2 + ls; y[iE] <- t / 2 + lc
  list(y = y, jac = sum(stats::dnorm(q, log = TRUE) - ls - lc))
}
.share_y_to_v <- function(y, iP, iE) {
  p <- y[iP]; e <- y[iE]; hi <- pmax(p, e)
  q <- ifelse(p < e, stats::qnorm(2 / pi * atan(exp(p - e))), -stats::qnorm(2 / pi * atan(exp(e - p))))
  v <- y; v[iP] <- 2 * hi + log1p(exp(-2 * abs(p - e))); v[iE] <- q
  v
}
# Slope of log target in v from that in y (the Jacobian included).
.share_score <- function(v, g, iP, iE) {
  q <- v[iE]; d <- pi / 2 * stats::dnorm(q)
  s <- sin(pi / 2 * stats::pnorm(q)); c <- sin(pi / 2 * stats::pnorm(-q))
  gP <- g[iP]; gE <- g[iE]
  g[iP] <- (gP + gE) / 2
  g[iE] <- d * (gP * c / s - gE * s / c) - q - d * (c / s - s / c)
  g
}

# Pareto-smoothed importance weights (Vehtari, Simpson, Gelman, Yao & Gabry
# 2024): the largest weights are replaced by the quantiles of a generalised
# Pareto distribution fitted to them (Zhang & Stephens 2009). khat, its shape,
# says how far the weights can be trusted; ess = 1 / sum(w^2).
.psis_weights <- function(lw) {
  S <- length(lw); lw[is.na(lw)] <- -Inf
  if (!any(is.finite(lw))) return(list(w = rep(1 / S, S), khat = Inf, ess = 0))
  lw <- lw - max(lw); khat <- Inf
  M <- min(floor(0.2 * S), ceiling(3 * sqrt(S)))
  o <- order(lw, decreasing = TRUE); tail <- rev(o[seq_len(M)])      # (increasing)
  cut <- exp(lw[o[M + 1L]]); x <- exp(lw[tail]) - cut
  if (M >= 5L && x[1L] >= 0 && x[M] > 0 && x[M] > x[1L]) {
    x <- pmax(x, x[M] * 1e-12)
    G <- 30L + floor(sqrt(M))
    b <- 1 / x[M] + (1 - sqrt(G / (seq_len(G) - 0.5))) / (3 * x[floor(M / 4 + 0.5)])
    k_of <- function(b) mean(log1p(-b * x))
    k <- vapply(b, k_of, 0); l <- M * (log(-b / k) - k - 1)
    l[is.nan(l)] <- -Inf
    p <- exp(l - max(l)); b <- sum(b * p) / sum(p)
    k <- k_of(b); sigma <- -k / b
    khat <- (k * M + 5) / (M + 10)                                    # (a weak prior at 1/2)
    if (is.finite(khat) && is.finite(sigma)) {
      u <- (seq_len(M) - 0.5) / M
      z <- if (abs(khat) < 1e-10) -log1p(-u) else expm1(-khat * log1p(-u)) / khat
      lw[tail] <- pmin(log(cut + sigma * z), 0)
    } else khat <- Inf
  } else if (M >= 5L && x[M] == x[1L] && is.finite(lw[o[M]])) khat <- 0  # (all the same)
  w <- exp(lw); w <- w / sum(w)
  list(w = w, khat = khat, ess = 1 / sum(w^2))
}

# Inverse of a curvature matrix with its small and negative eigenvalues raised
# to `least`: in these coordinates no direction is wider than a few units.
.inv_curv <- function(H, least = 0.2) {
  e <- eigen((H + t(H)) / 2, symmetric = TRUE)
  e$vectors %*% (t(e$vectors) / pmax(e$values, least))
}

# A mixture. comp: list of list(m, V, w). Each component is 80% a t with 30
# degrees of freedom and 20% a wide one with 4.
.mix_parts <- c(0.8, 0.2); .mix_df <- c(30, 4)
.mix_density <- function(X, comp) {
  p <- ncol(X)
  l <- vapply(comp, function(k) {
    R <- chol(k$V); q <- colSums(backsolve(R, t(X) - k$m, transpose = TRUE)^2)
    a <- vapply(1:2, function(h) {
      nu <- .mix_df[h]
      log(.mix_parts[h]) + lgamma((nu + p) / 2) - lgamma(nu / 2) - p / 2 * log(nu * pi) - (nu + p) / 2 * log1p(q / nu)
    }, numeric(nrow(X)))
    a <- matrix(a, ncol = 2L); top <- pmax(a[, 1L], a[, 2L])
    log(k$w) - sum(log(diag(R))) + top + log(rowSums(exp(a - top)))
  }, numeric(nrow(X)))
  l <- matrix(l, nrow = nrow(X)); top <- apply(l, 1L, max)
  list(log = top + log(rowSums(exp(l - top))), part = exp(l - top) / rowSums(exp(l - top)))
}
.mix_sample <- function(n, comp) {
  p <- length(comp[[1L]]$m); cum <- cumsum(vapply(comp, `[[`, 0, "w")); cum <- cum / cum[length(cum)]
  id <- pmin(findInterval((seq_len(n) - stats::runif(1)) / n, cum) + 1L, length(comp))
  X <- matrix(stats::rnorm(n * p), n)
  nu <- .mix_df[1L + (stats::runif(n) < .mix_parts[2L])]
  X <- X * sqrt(nu / stats::rchisq(n, nu))
  for (k in unique(id)) {
    i <- which(id == k)
    X[i, ] <- sweep(X[i, , drop = FALSE] %*% chol(comp[[k]]$V), 2L, comp[[k]]$m, `+`)
  }
  X
}

# The sampler. at(v): list(lp, g), the log target and its slope; at(v, FALSE) only lp. Its attribute "many", if
# any: a function that gives lp at every row of a matrix. start: where to
# begin. shares: the coordinates to profile over. m: draws wanted.
# design "profile": components along the profile of every share. "laplace": one
# component at the highest point. Both are then refined on the weighted points
# until the check is passed (with confirm: twice running), at most `rounds` times.
# need: independent draws the points must be worth to pass. aim: go on until they are worth this many. With 200 the
# 2.5% point of a skewed correlation was off by up to 2 SD by chance.
# The verdict is on all points: a pass is taken back when later points show heavy weights.
.profile_sampler <- function(at, start, shares, m, design = c("profile", "laplace"), rounds = 6L,
                             size = NULL, need = min(max(2 * m, 200), 1000), aim = need, confirm = FALSE, flat = 2, patience = 2L) {
  design <- match.arg(design); p <- length(start$v); evals <- 0L
  f <- function(v, ...) { evals <<- evals + 1L; at(v, ...) }
  many <- attr(at, "many")
  size <- size %||% max(500L, 25L * p)
  curv <- function(v, g) {
    H <- vapply(seq_len(p), function(j) { q <- v; q[j] <- q[j] + 1e-4; r <- f(q); if (is.finite(r$lp)) (g - r$g) / 1e-4 else rep(NA_real_, p) }, numeric(p))
    H <- matrix(H, p); H[!is.finite(H)] <- 0
    (H + t(H)) / 2
  }
  # Climb with the coordinates `free`, from v, with V as the first inverse
  # curvature (BFGS updates), until less than `near` is left to gain.
  climb <- function(v, V, free = seq_len(p), near = 0.01, steps = 60L) {
    a <- f(v); if (!is.finite(a$lp)) return(NULL)
    B <- V
    for (i in seq_len(steps)) {
      g <- a$g[free]; d <- drop(B %*% g); gain <- sum(d * g)
      if (gain <= 0) { B <- V; d <- drop(B %*% g); gain <- sum(d * g) }
      if (gain < 2 * near) break
      d <- d / max(1, max(abs(d)) / 2)
      ok <- FALSE
      for (h in 0:12) {
        q <- v; q[free] <- q[free] + d / 2^h; b <- f(q)
        if (is.finite(b$lp) && b$lp > a$lp + 1e-4 * sum(d * g) / 2^h) { ok <- TRUE; break }
      }
      if (!ok) break
      s <- q[free] - v[free]; u <- g - b$g[free]; su <- sum(s * u)
      if (su > 1e-10) {
        Bu <- drop(B %*% u)
        B <- B + (su + sum(u * Bu)) / su^2 * tcrossprod(s) - (tcrossprod(Bu, s) + tcrossprod(s, Bu)) / su
      }
      v <- q; a <- b
    }
    list(v = v, lp = a$lp, g = a$g)
  }
  top <- climb(start$v, start$V)
  if (is.null(top)) return(NULL)
  H <- curv(top$v, top$g)
  again <- climb(top$v, .inv_curv(H), near = 1e-3)
  if (max(abs(again$v - top$v)) > 0.2) H <- curv(again$v, again$g)
  top <- again; V <- .inv_curv(H)
  comp <- list(list(m = top$v, V = V, w = 1))
  if (design == "profile") {
    comp <- list()
    for (k in shares) {
      # One node: the rest at its best given q_k, with its spread, and how it
      # moves with q_k.
      node <- function(pt, H) {
        Vr <- .inv_curv(H[-k, -k, drop = FALSE]); b <- -drop(Vr %*% H[-k, k])
        list(v = pt$v, Vr = Vr, b = b, l = pt$lp + sum(log(diag(chol(Vr)))))
      }
      mid <- node(top, H); step <- min(max(1.2 * sqrt(V[k, k]), 0.15), 0.9)
      line <- list(mid)
      for (way in c(-1, 1)) {
        a <- mid
        for (i in 1:5) {
          v <- a$v; v[k] <- v[k] + way * step
          if (abs(v[k]) > 5) break
          v[-k] <- v[-k] + pmin(pmax(a$b * way * step, -1), 1)
          pt <- climb(v, a$Vr, free = seq_len(p)[-k], near = 0.05, steps = 15L)
          if (is.null(pt)) break
          a <- node(pt, curv(pt$v, pt$g)); line <- c(line, list(a))
          if (a$l < mid$l - 5) break
        }
      }
      l <- vapply(line, `[[`, 0, "l"); w <- exp(l - max(l)); w <- pmax(w / sum(w), 0.02)
      w <- w / sum(w) / length(shares)
      comp <- c(comp, Map(function(a, w) {
        W <- matrix(0, p, p); u <- numeric(p); u[k] <- 1; u[-k] <- a$b
        W[-k, -k] <- a$Vr
        list(m = a$v, V = W + step^2 * 0.8 * tcrossprod(u) + diag(1e-10, p), w = w)
      }, line, w))
    }
  }
  setup <- evals
  # Rounds: all points so far are weighted against the mixture of all the proposals
  # they came from (Cornuet et al. 2012), so none is wasted. D: the log density of each point (row) under
  # each proposal (column). It is kept, so a round adds rows for its new points and one column.
  dens <- function(X, k) { u <- .bend(X, k$bend); .mix_density(u$U, k$comp)$log + u$jac }
  D <- matrix(0, 0L, 0L); X <- NULL; lp <- numeric(0); used <- list(); first <- NULL; good <- NULL; comp <- list(comp = comp); before <- FALSE
  for (r in 0:rounds) {
    Z <- .unbend(.mix_sample(size, comp$comp), comp$bend)
    l <- if (is.null(many)) vapply(seq_len(size), function(i) { a <- f(Z[i, ], FALSE); if (is.finite(a$lp)) a$lp else -Inf }, 0) else {
      evals <- evals + size; many(Z)
    }
    X <- rbind(X, Z); lp <- c(lp, l)
    D <- cbind(rbind(D, matrix(vapply(used, function(k) dens(Z, k), numeric(size)), size)), dens(X, comp), deparse.level = 0)
    used <- c(used, list(comp)); mx <- apply(D, 1L, max)
    lw <- lp - (mx + log(rowMeans(exp(D - mx))))
    ws <- .psis_weights(lw)
    ok <- ws$khat < min(0.7, 1 - 1 / log10(nrow(X))) && ws$ess >= need
    if (is.null(first)) first <- c(khat = ws$khat, ess = ws$ess)
    good <- if (ok && (!confirm || before)) list(v = X, w = ws$w, lw = lw, khat = ws$khat, ess = ws$ess, ok = TRUE)
    if ((!is.null(good) && good$ess >= aim) || r == rounds) break
    before <- ok
    if (getOption("pigauto.trace", FALSE)) message(sprintf("  round %d: k %.2f, worth %.0f of %d", r, ws$khat, ws$ess, nrow(X)))
    if (r >= patience && ws$ess < 10) break                     # (hopeless: more rounds cost more than the chains)
    comp <- .mix_refit(X, lw, shares, min(flat * p, 0.2 * nrow(X)))
  }
  c(good %||% list(v = X, w = ws$w, lw = lw, khat = ws$khat, ess = ws$ess, ok = ok), list(evals = evals, setup = setup, rounds = r, first = first))
}

# A new proposal from the weighted points. With few good points the weights are
# first flattened (w^b, the largest b that leaves enough effective points). Each
# coordinate is then unbent (.bend_fit()), and a mixture fitted to the points there:
# clusters along the shares, two steps of the EM algorithm, each spread held near the
# common one as far as few points speak for it.
.mix_refit <- function(X, lw, shares, least) {
  p <- ncol(X); lw <- lw - max(lw)
  flat <- function(b) { w <- exp(b * lw); w <- w / sum(w); list(w = w, ess = 1 / sum(w^2)) }
  b <- if (flat(1)$ess >= least) 1 else if (flat(1e-3)$ess < least) 1e-3 else
    stats::uniroot(function(b) flat(b)$ess - least, c(1e-3, 1), tol = 1e-3)$root
  f <- flat(b); w <- f$w
  bend <- .bend_fit(X, w); U <- .bend(X, bend)$U
  part <- function(u, V0 = NULL) {
    n <- sum(u)^2 / sum(u^2); a <- sum(u); u <- u / a; m <- colSums(U * u)
    S <- crossprod(sweep(U, 2L, m) * sqrt(u)); h <- n / (n + p)
    list(m = m, V = (if (is.null(V0)) S else h * S + (1 - h) * V0) + diag(1e-8, p), w = a)
  }
  all <- part(w)
  if (f$ess < 10 * p) all$V <- all$V + diag(diag(all$V) * p / (10 * f$ess), p)
  J <- min(max(floor(f$ess / (2 * p)), 1), 8)
  comp <- list(all)
  if (J > 1) {
    q <- U[sample.int(nrow(U), 1000L, TRUE, w), shares, drop = FALSE]
    q <- unique(q); J <- min(J, nrow(q) - 1L)
    ctr <- suppressWarnings(stats::kmeans(q, J, iter.max = 30L, nstart = 3L))$centers
    id <- max.col(-vapply(seq_len(J), function(k) rowSums(sweep(U[, shares, drop = FALSE], 2L, ctr[k, ])^2), numeric(nrow(U))), "first")
    comp <- lapply(split(seq_along(id), id), function(i) part(replace(numeric(length(w)), i, w[i]), all$V))
    for (h in 1:2) {
      P <- .mix_density(U, comp)$part * w
      comp <- lapply(which(colSums(P) > 0.01), function(k) part(P[, k], all$V))
    }
    a <- sum(vapply(comp, `[[`, 0, "w")); comp <- lapply(comp, function(k) { k$w <- 0.9 * k$w / a; k })
    all$w <- 0.1; comp <- c(comp, list(all))
  }
  list(comp = comp, bend = bend)
}

# A coordinate x = mid + size * (sinh(asinh(u) + e) - sinh(e)): u is symmetric when e
# is set by how far the 5% and 95% points of x are from its median (Jones & Pewsey 2009).
.bend_fit <- function(X, w) {
  a <- asinh(stats::qnorm(0.95))
  apply(X, 2L, function(x) {
    o <- order(x); cw <- cumsum(w[o]); q <- x[o][pmin(findInterval(c(0.05, 0.5, 0.95), cw) + 1L, length(x))]
    r <- (q[3L] - q[2L]) / max(q[2L] - q[1L], 1e-12)
    e <- atanh(min(max((r - 1) / (r + 1) / tanh(a / 2), -0.8), 0.8))
    c(mid = q[2L], size = max((q[3L] - q[1L]) / (sinh(a + e) - sinh(e - a)), 1e-8), e = e)
  })
}
# x to u with the log Jacobian, and back.
.bend <- function(X, bend) {
  if (is.null(bend)) return(list(U = X, jac = 0))
  Z <- sweep(sweep(sweep(X, 2L, bend["mid", ]), 2L, bend["size", ], `/`), 2L, sinh(bend["e", ]), `+`)
  D <- sweep(asinh(Z), 2L, bend["e", ])
  list(U = sinh(D), jac = rowSums(log(cosh(D)) - log1p(Z^2) / 2) - sum(log(bend["size", ])))
}
.unbend <- function(U, bend) {
  if (is.null(bend)) return(U)
  Z <- sweep(sinh(sweep(asinh(U), 2L, bend["e", ], `+`)), 2L, sinh(bend["e", ]))
  sweep(sweep(Z, 2L, bend["size", ], `*`), 2L, bend["mid", ], `+`)
}

# The way out when the weights are not good enough: short Hamiltonian Markov
# chains in the same coordinates, started at weighted points and with the spread
# that these points show. Here the target has no long arms and is close to normal, so
# successive states are nearly independent. watch(v): what the check looks at.
# Four chains, until .chains_ok(), at most `most` turns each. thin draws are read off evenly.
.warm_chains <- function(at, pr, m, watch, most = 1500L) {
  p <- ncol(pr$v); lw <- pr$lw - max(pr$lw)
  flat <- function(b) { w <- exp(b * lw); w / sum(w) }
  least <- min(5 * p, 0.2 * nrow(pr$v)); b <- 1
  while (1 / sum(flat(b)^2) < least && b > 1e-3) b <- 0.8 * b
  w <- flat(b)
  V <- crossprod(sweep(pr$v, 2L, colSums(pr$v * w)) * sqrt(w)); R <- chol(V + diag(1e-8, p)); evals <- 0L
  ch <- lapply(sample.int(nrow(pr$v), 4L, prob = w), function(i) {
    a <- at(pr$v[i, ]); list(v = pr$v[i, ], lp = a$lp, g = a$g, eps = 0.8 / p^0.25, S = NULL, M = NULL, yes = 0)
  })
  walk <- function(c, turns, tune = FALSE) {
    keep <- matrix(0, turns, p)
    for (i in seq_len(turns)) {
      z <- z0 <- stats::rnorm(p); v <- c$v; a <- c; e <- c$eps * stats::runif(1, 0.7, 1.1)
      for (l in seq_len(max(1L, min(ceiling(stats::runif(1, 0.8, 1.8) / e), 30L)))) {
        z <- z + e / 2 * drop(R %*% a$g); v <- v + e * drop(z %*% R)
        a <- at(v); evals <<- evals + 1L
        if (!is.finite(a$lp)) break
        z <- z + e / 2 * drop(R %*% a$g)
      }
      gain <- if (is.finite(a$lp)) a$lp - c$lp + (sum(z0^2) - sum(z^2)) / 2 else -Inf
      if (is.nan(gain)) gain <- -Inf
      if (log(stats::runif(1)) < gain) { c$v <- v; c$lp <- a$lp; c$g <- a$g; c$yes <- c$yes + 1 }
      if (tune) c$eps <- min(max(c$eps * exp((min(1, exp(gain)) - 0.8) / i^0.5), 0.02), 1.5)
      keep[i, ] <- c$v
    }
    if (tune) c$seen <- keep else { c$S <- rbind(c$S, keep); c$M <- rbind(c$M, t(apply(keep, 1L, watch))) }
    c
  }
  ch <- lapply(ch, walk, turns = 60L, tune = TRUE)
  # The spread again from the second half of these, near the old one.
  Y <- do.call(rbind, lapply(ch, function(c) c$seen[31:60, ])); h <- nrow(Y) / (nrow(Y) + 2 * p)
  R <- chol(h * stats::cov(Y) + (1 - h) * V + diag(1e-8, p))
  ch <- lapply(ch, walk, turns = 30L, tune = TRUE)
  repeat {
    ch <- lapply(ch, walk, turns = max(50L, ceiling(m / 4)))
    a <- .chain_agreement(lapply(ch, `[[`, "M")); n <- nrow(ch[[1L]]$S)
    if (.chains_ok(a, m) || n >= most) break
  }
  at_turn <- round(seq(1, n, length.out = ceiling(m / 4)))
  v <- do.call(rbind, lapply(ch, function(c) c$S[at_turn, , drop = FALSE]))[sample.int(4L * length(at_turn)), , drop = FALSE]
  list(v = v, agreement = a, evals = evals, turns = n, eps = mean(vapply(ch, `[[`, 0, "eps")))
}

# Draws straight from the fit, without chains. `at(v, score)` gives the log target lp and its score g,
# in coordinates where the prior is N(0, I).
#   1. The highest point and the curvature there.
#   2. A normal distribution moved from there until the score averaged over it is zero and its precision
#      is the average curvature: the normal distribution closest to the target (in Kullback-Leibler terms).
#      The highest point alone is not good enough: a variance is skewed, and its draws came out 0.3 SD low.
#      The averages come from pairs of points on both sides of the centre, the same directions in every
#      round, so `fit` (the mean log target plus log volume) can be compared between rounds: a step
#      that lowers it is halved.
# After that a draw costs next to nothing. The distribution is an approximation in those coordinates;
# against very long chains its means were within 0.05 SD and its SDs within 2 % on average. Bending
# every coordinate to its own profile was tried and was worse.
.fit_sampler <- function(at, v, pairs = NULL, most = 12L, curve = NULL) {
  soon <- attr(at, "ahead") %||% function(v) NULL
  p <- length(v); ai <- !is.null(curve); pairs <- pairs %||% if (ai) max(30L, p) else max(60L, 3L * p)
  # (the search asks for the value and the slope at the same point)
  last <- NULL; now <- function(v) { if (is.null(last) || !identical(last$v, v)) last <<- c(list(v = v), at(v)); last }
  bend <- if (ai) function(v) { H <- curve(v); if (is.null(H) || any(!is.finite(H))) diag(p) else H }
  o <- stats::nlminb(v, function(v) { r <- -now(v)$lp; if (is.finite(r)) r else 1e10 }, function(v) -now(v)$g, bend,
                     control = list(iter.max = 300L))
  m <- o$par; g0 <- at(m)$g
  H <- if (ai) curve(m) else if (!is.null(attr(at, "slopes"))) (g0 - attr(at, "slopes")(m + diag(1e-4, p))$g) / 1e-4 else vapply(seq_len(p), function(j) (g0 - at(replace(m, j, m[j] + 1e-4))$g) / 1e-4, numeric(p))
  if (is.null(H) || any(!is.finite(H))) return(NULL)
  solid <- function(H) { e <- eigen((H + t(H)) / 2, symmetric = TRUE); e$vectors %*% (t(e$vectors) * pmax(e$values, 0.5)) }
  H <- solid(matrix(H, p))
  # (directions at right angles to each other, with the lengths of normal vectors)
  Z <- do.call(cbind, lapply(seq_len(ceiling(pairs / p)), function(i) {
    sweep(qr.Q(qr(matrix(stats::rnorm(p * p), p))), 2L, sqrt(stats::rchisq(p, p)), "*")
  }))[, seq_len(pairs), drop = FALSE]
  part <- ai || !is.null(attr(at, "slopes")); short_step <- 1        # (many points at once: shorter steps after one that went too far)
  best <- NULL; far <- size <- Inf; keep <- !is.null(attr(at, "value")); seen <- list()
  for (r in seq_len(most)) {
    C <- backsolve(chol(H), diag(p)); up <- numeric(p); R <- matrix(0, p, p); lp <- 0      # C C' = H^-1
    if (!is.null(attr(at, "slopes"))) {
      U <- C %*% Z; a <- attr(at, "slopes")(cbind(m + U, m - U)); lp <- sum(a$lp) / 2; i <- seq_len(pairs)
      up <- rowSums(a$g) / 2; R <- tcrossprod((a$g[, i, drop = FALSE] - a$g[, -i, drop = FALSE]) / 2 + H %*% U, Z)
    } else for (j in seq_len(pairs)) {
      # (points that cost EP over the whole tree: eight at a time, on several cores)
      if (j %% 4L == 1L) soon(unlist(lapply(j:min(j + 3L, pairs), function(i) { u <- drop(C %*% Z[, i]); list(m + u, m - u) }), FALSE))
      u <- drop(C %*% Z[, j]); a <- at(m + u); b <- at(m - u); lp <- lp + (a$lp + b$lp) / 2
      if (!is.finite(lp)) break
      if (keep) seen[[length(seen) + 1L]] <- cbind(c(m + u, a$g), c(m - u, b$g))
      up <- up + (a$g + b$g) / 2; R <- R + tcrossprod((a$g - b$g) / 2 + drop(H %*% u), Z[, j])
    }
    fit <- lp / pairs + sum(log(diag(C)))
    if (!is.finite(fit) || (!is.null(best) && fit < best$fit - 0.02)) {
      if (is.null(best)) { if (r > 5L) return(NULL); H <- 2 * H; next }
      if (part && !ai) short_step <- max(0.25, 0.6 * short_step)
      m <- (m + best$m) / 2; H <- (H + best$H) / 2; next
    }
    gain <- if (part && !ai && !is.null(best)) fit - best$fit else 0     # (smaller steps: has the fit stopped rising?)
    if (!is.null(best)) short_step <- min(1, 1.25 * short_step)
    best <- list(m = m, H = H, C = C, fit = fit)
    # (few points: only part of what they say about the curvature is taken, the rest stays as it was)
    H <- solid(H - short_step * (if (part) pairs / (pairs + p) else 1) * (R / pairs) %*% solve(C))
    step <- solve(H, up / pairs)
    e <- eigen(crossprod(C, H %*% C), symmetric = TRUE, only.values = TRUE)$values
    far <- sqrt(sum(step * (H %*% step))); size <- max(e, 1 / e)
    m <- m + short_step * step * min(1, 2 / max(abs(step)))
    if (far < (if (ai) 0.3 else 0.15) * sqrt(p) && size < (if (ai) 3 else 2) && r > 1L && gain < 1) break
  }
  C <- backsolve(chol(H), diag(p)); far <- far / sqrt(p)
  draw <- function(n) t(m + C %*% matrix(stats::rnorm(n * p), p))
  # Each draw then takes `turns` Hamiltonian steps on the target itself, in the coordinates of the normal
  # distribution. The steps leave the target unchanged, so they only take away what the normal
  # distribution misses. The draws stay independent of each other. Few long steps do better than many
  # short ones: with 5 to 8 traits the mean of the tree share of a trait near 0 or 1 was up to 0.7 SD
  # off after 8 turns of length 1 to 2, and up to 0.2 SD after 6 turns of length 3 to 6.
  # With 2 traits (24 tables, 60 species) the worst was 0.3 SD after 4 turns of 2 to 4, 0.1 SD after 6 of 3 to 6.
  # The same for all draws at once, one turn after the other. leap() makes the steps in compiled code. With value(),
  # they follow a target that is only close to the true one and quicker, and value() is the true one at
  # the end of a turn, which says whether the turn is taken. Steps by any function of the place alone can be
  # walked back, so the draws still follow the true target.
  # The slope of the quicker target is off by an amount that is close to a straight line in the place. It is known at the
  # points of the last rounds, so that line is fitted and added to the quicker target (without it, 1 turn
  # in 7 was taken with a trait of three classes and 60 species).
  off <- list(d = numeric(0), B = matrix(0, 0L, 0L))
  if (keep && !is.null(attr(at, "leap"))) {
    S <- do.call(cbind, utils::tail(seen, 4L * pairs)); i <- seq_len(p)
    X <- backsolve(C, S[i, , drop = FALSE] - m); n <- ncol(X); none <- matrix(0, p, 0L)
    G <- t(C) %*% S[p + i, , drop = FALSE] - attr(at, "leap")(m, C, X, 0 * X, numeric(n), integer(n), none, off$d, off$B)$g
    ok <- colSums(!is.finite(G)) == 0 & colSums(X^2) < 4 * p
    if (sum(ok) > 2 * p) {
      A <- rbind(1, X[, ok, drop = FALSE]); b <- t(solve(tcrossprod(A) + diag(c(1e-8, rep(1, p))), tcrossprod(A, G[, ok, drop = FALSE])))
      off <- list(d = b[, 1L], B = (b[, -1L] + t(b[, -1L])) / 2)
    }
  }
  # The line does not take away all of it. With five classes and 150 species 1 turn in 14 was taken; and where turns were
  # refused the draws stayed near the normal distribution (means up to 0.5 SD off). So the rest of the slope is added
  # too, in `kicks` + 1 places of a turn: half of it before and half of it after each run of quick steps (a splitting
  # with two time steps: Tuckerman, Berne & Martyna 1992). It keeps volume and can be walked back, as the usual steps do, so
  # the draws follow the true target. It needs `kicks` true slopes for a turn, not one for every step.
  turns_by <- function(leap, value, Z, Q, e, L, u) {
    n <- ncol(Z); go <- function(Z, Q, e, L, G = matrix(0, p, 0L)) leap(m, C, Z, Q, e, as.integer(L), G, off$d, off$B)
    # job(j, v) for the places v of the columns i of z, eight at a time
    visit <- function(z, i, job) for (k in split(i, (seq_along(i) - 1L) %/% 8L)) {
      v <- lapply(k, function(j) m + drop(C %*% z[, j])); soon(v); for (h in seq_along(k)) job(k[h], v[[h]])
    }
    lp_of <- function(x) if (is.null(value)) x$lp else {
      l <- rep(-Inf, n); visit(x$z, which(is.finite(x$lp)), function(j, v) l[j] <<- value(v)); l
    }
    # the true log target and what its slope has more than the quicker one
    true <- function(x) {
      x$more <- matrix(0, p, n)
      visit(x$z, which(is.finite(x$lp)), function(j, v) {
        a <- at(v); x$lp[j] <<- if (all(is.finite(a$g))) a$lp else -Inf
        if (is.finite(x$lp[j])) x$more[, j] <<- drop(crossprod(C, a$g)) - x$g[, j]
      })
      x
    }
    full <- if (kicks) true else function(x) { x$lp <- lp_of(x); x }
    for (k in 1:20) {
      x <- full(go(Z, 0 * Z, numeric(n), integer(n))); bad <- !is.finite(x$lp); if (!any(bad)) break
      Z[, bad] <- if (k == 19L) 0 else 0.7 * Z[, bad]
    }
    for (t in seq_len(nrow(e))) {
      q <- Q[, t + nrow(e) * (seq_len(n) - 1L), drop = FALSE]
      if (kicks) {
        y <- x; y$q <- q; l <- pmax(1, round(L[t, ] / kicks)); half <- rep(e[t, ] * l / 2, each = p); dead <- logical(n)
        for (k in seq_len(kicks)) {
          y <- true(go(y$z, y$q + half * y$more, e[t, ], l, y$g)); y$q <- y$q + half * y$more; dead <- dead | !is.finite(y$lp)
          if (any(dead)) { y$z[, dead] <- x$z[, dead]; y$g[, dead] <- x$g[, dead]; y$q[, dead] <- 0; y$more[, dead] <- 0 }
        }
        y$lp[dead] <- -Inf
      } else y <- full(go(x$z, q, e[t, ], L[t, ], x$g))
      gain <- y$lp - x$lp + (colSums(q^2) - colSums(y$q^2)) / 2; ok <- which(is.finite(y$lp) & !is.nan(gain) & u[t, ] < gain); x$taken <- (x$taken %||% 0) + length(ok)
      x$z[, ok] <- y$z[, ok]; x$g[, ok] <- y$g[, ok]; x$lp[ok] <- y$lp[ok]; if (kicks) x$more[, ok] <- y$more[, ok]
    }
    taken <<- taken + x$taken; x$z
  }
  # extra: slopes of covariates that are drawn along. The size of the steps in them is set at the centre. With few
  # rows for the slopes it does not fit elsewhere, most turns are refused, and the draws stay where the normal
  # distribution put them (36 rows, 3 traits: SDs up to half too small). So when fewer than 8 of 10 turns are
  # taken, all draws are made again with the slopes averaged out, which is slower.
  # Steps can also be too long for the target. With a trait of three classes or more, the columns of the classes nearly
  # repeat each other, the target is steep in places, and 1 turn in 7 was taken. So with classes the length is found
  # first, with 12 trial draws for each length; and all draws are made again with shorter steps when fewer than half
  # of the turns are taken. What is found is kept for later calls.
  # When two lengths fail, the rest of the true slope is added (`kicks`, see turns_by()), and the length is found again.
  kicks <- as.integer(getOption("pigauto.kicks", 0L))
  extra <- attr(at, "extra") %||% 0L; taken <- made <- 0; short <- 1; tuned <- is.null(attr(at, "value"))
  # start: where the draws begin (n x p), in place of new draws from the normal distribution.
  exact <- function(n, turns = attr(at, "turns") %||% 6L, long = c(3, 6), start = NULL) {
    begin <- if (!is.null(start)) solve(C, t(start) - m)
    while (!tuned) {
      taken <<- 0; block(12L, 3L, long)
      if (taken >= 0.6 * 36 || short < 0.08) tuned <<- TRUE
      else if (short < 0.7 && !kicks && !is.null(attr(at, "leap"))) { kicks <<- 9L; short <<- 1 }
      else short <<- 0.6 * short
    }
    repeat {
      taken <<- made <<- 0; v <- list(); want <- if (extra) 0.8 else if (short > 0.08) 0.5 else 0
      for (i in split(seq_len(n), (seq_len(n) - 1L) %/% 40L)) {
        v[[length(v) + 1L]] <- block(length(i), turns, long, begin[, i, drop = FALSE]); made <<- made + length(i) * turns
        if (taken < want * made && (made >= 60 || length(i) == n)) break
      }
      if (taken >= want * made) return(t(matrix(unlist(v), p)))
      if (extra) extra <<- 0L else short <<- 0.6 * short
    }
  }
  block <- function(n, turns, long, begin = NULL) {
      a <- p + extra; Z <- matrix(stats::rnorm(n * a), a); if (!is.null(begin)) Z[seq_len(p), ] <- begin; Q <- matrix(stats::rnorm(n * a * turns), a)
      e <- matrix(short * (if (p > 20L) 1.5 else 1.1) / a^0.25 * stats::runif(n * turns, 0.7, 1.1), turns); u <- matrix(log(stats::runif(n * turns)), turns)
      L <- matrix(as.integer(pmax(1, round(stats::runif(n * turns, long[1L], long[2L]) / e))), turns)
      if (!is.null(attr(at, "walk"))) { w <- attr(at, "walk")(m, C, Z, Q, e, L, u); taken <<- taken + sum(w$yes); return(w$v) }
      if (!is.null(attr(at, "leap"))) return(m + C %*% turns_by(attr(at, "leap"), attr(at, "value"), Z, Q, e, L, u))
      az <- function(z) { r <- at(m + drop(C %*% z)); list(z = z, lp = r$lp, g = drop(crossprod(C, r$g))) }
      vapply(seq_len(n), function(i) {
        x <- az(Z[, i]); for (k in 1:20) { if (is.finite(x$lp)) break; x <- az(if (k == 20L) numeric(p) else 0.7 * x$z) }
        for (t in seq_len(turns)) {
          j <- t + turns * (i - 1L); q <- Q[, j]; y <- x
          for (l in seq_len(L[j])) {
            q <- q + e[j] / 2 * y$g; y <- az(y$z + e[j] * q)
            if (!is.finite(y$lp)) break
            q <- q + e[j] / 2 * y$g
          }
          gain <- if (is.finite(y$lp)) y$lp - x$lp + (sum(Q[, j]^2) - sum(q^2)) / 2 else -Inf
          if (!is.nan(gain) && u[j] < gain) { x <- y; taken <<- taken + 1 }
        }
        m + drop(C %*% x$z)
      }, numeric(p))
  }
  # Four chains of such turns in place of a run of turns for every draw. From the normal distribution they reach the
  # target in 8 turns, and one or two turns then lead to the next draw. How long a turn can be is found in those first
  # turns, which are not kept, and stays the same after them: with many species the target is steeper, and turns of the full
  # length were often refused (5,000 species: 1 in 2). When few of the last three rounds are taken, up to 16 more turns are made for this.
  # NULL when that does not help.
  # (150 to 1,000 species, 11 traits with 7 yes/no ones: SDs of the variances and correlations 0.98 to 1.00 times those of
  # independent runs of 20 turns; the normal distribution alone 0.65)
  chain <- NULL
  # each(left): called after every turn with the number of turns left, as far as known.
  chained <- function(n, each = NULL) {
    turn <- function(left) { v <- block(4L, 1L, c(3, 6) * chain$long, chain$z); made <<- made + 4; if (!is.null(each)) each(left); chain$z <<- solve(C, v - m); v }
    if (is.null(chain)) {
      kicks <<- 9L; tuned <<- TRUE; chain <<- list(long = 1)
      for (more in 1:3) {
        late <- 0
        for (i in 1:8) {
          short <<- 0.7 * max(chain$long, 0.5); taken <<- made <<- 0; turn(8L - i + ceiling(n / 4))
          if (i < 6L) chain$long <<- min(1, max(0.25, chain$long * c(0.6, 0.75, 0.9, 1, 1.1)[taken + 1])) else late <- late + taken
        }
        if (late >= 6) break
      }
      if (late < 4) { chain <<- NULL; return(NULL) }
      chain$gap <<- if (late < 8 || chain$long < 0.6) 2L else 1L; taken <<- made <<- 0
    }
    sets <- as.integer(ceiling(n / 4))
    v <- lapply(seq_len(sets), function(i) { for (k in seq_len(chain$gap)) v <- turn((sets - i + 1L) * chain$gap - k); v })
    t(matrix(unlist(v), p))[seq_len(n), , drop = FALSE]
  }
  # moved(): the share of the turns that were taken in the last exact().
  list(draw = draw, exact = exact, chained = chained, moved = function() taken / made,
       m = m, C = C, far = far, size = size, rounds = r, ok = far < (if (ai) 0.3 else 0.15) && size < (if (ai) 3 else 2))
}

# Draws from a normal distribution at the highest point of the target, for targets where every point is costly (with
# classes: EP over the whole tree). `curve(v)`: minus the second derivatives of the log target at v.
# Where the data say much, a normal distribution with that curvature is right. In the few directions where they say little
# (the tree share of a trait of three classes, say) it is too wide or too narrow by up to a factor of 2. So in every
# direction with less than `weak` times the information of the prior, the width on each side is taken from the target
# itself, `span` SDs from the centre: two points for a direction. These directions become fewer as the tree grows
# (51 coordinates, 5 mixed traits: about 22 with 400 species, 14 with 1,000, 11 with 2,500).
# Pooled slopes and their standard errors against exact steps: dev/release-0.14.0/fast-draws.md. The width from the target is a
# small profile likelihood, which Meyer & Houle (2013) advise where a normal distribution at the REML estimate does not do.
# bar(total): makes a function to call with the number of points done; `draws`: how many will be asked for.
.fit_normal <- function(at, v, curve, weak = 32, span = 1.5, draws = 0L, bar = NULL) {
  p <- length(v); points <- 0L; tick <- NULL; at_bar <- 0L
  last <- NULL; now <- function(v) { if (is.null(last) || !identical(last$v, v)) { points <<- points + 1L; last <<- c(list(v = v), at(v)) }; last }
  o <- stats::nlminb(v, function(v) { r <- -now(v)$lp; if (is.finite(r)) r else 1e10 }, function(v) -now(v)$g,
                     function(v) { H <- curve(v); if (is.null(H) || any(!is.finite(H))) diag(p) else H }, control = list(iter.max = 50L, rel.tol = 1e-8))
  m <- o$par; top <- now(m); H <- curve(m)
  if (!is.finite(top$lp) || is.null(H) || any(!is.finite(H))) return(NULL)
  e <- eigen((H + t(H)) / 2, symmetric = TRUE); info <- pmax(e$values, 0.5); A <- e$vectors %*% diag(1 / sqrt(info), p)
  # (is this the highest point? the step left to take, in SDs)
  if (sqrt(sum(crossprod(A, top$g)^2) / p) > 0.3) return(NULL)
  all_points <- 2L * sum(info < weak) + draws; if (!is.null(bar) && all_points) tick <- bar(all_points)
  # (the widths need the height of the target to about 0.01 only: `rough`, where there is a quicker way to that)
  rough <- attr(at, "rough") %||% at
  lp_at <- function(v, at) {
    points <<- points + 1L; l <- at(v)$lp
    if (!is.null(tick) && at_bar < all_points) tick(at_bar <<- at_bar + 1L)      # (a few draws may be made again)
    if (is.finite(l)) l else -Inf
  }
  up <- down <- rep(1, p)
  side <- function(k, s) min(2, max(0.3, span / sqrt(2 * max(top$lp - lp_at(m + s * span * A[, k], rough), 1e-3))))
  for (k in which(info < weak)) { up[k] <- side(k, 1); down[k] <- side(k, -1) }
  draw <- function(n) {
    z <- matrix(abs(stats::rnorm(n * p)), p); right <- matrix(stats::runif(n * p), p) < up / (up + down)
    t(m + A %*% ifelse(right, z * up, -z * down))
  }
  # Draws checked against the target: half the squared distance of a normal vector is p / 2 on average. A draw much lower
  # than that is in a place the data rule out, and is made again. NULL when that is common: the target is not of this kind.
  low <- top$lp - (p / 2 + 6 * sqrt(p / 2) + 10)
  checked <- function(n) {
    v <- draw(n); bad <- seq_len(n); again <- 0L
    for (i in 1:20) {
      bad <- bad[apply(v[bad, , drop = FALSE], 1L, lp_at, at) < low]
      if (!length(bad)) { redone <<- redone + again; return(v) }
      again <- again + length(bad); if (again > max(3, n / 2)) return(NULL)
      v[bad, ] <- draw(length(bad))
    }
    NULL
  }
  redone <- 0L
  list(draw = draw, checked = checked, m = m, A = A, info = info, up = up, down = down, points = function() points, redone = function() redone)
}

# Have all draws arrived? The log target of draws that follow it lies in a band: for a normal distribution, half a
# chi-squared value with one degree of freedom for each coordinate. A draw far below the band is still where it
# started, in a place that the data rule out. (With a trait that is an exact function of others the target is a narrow ridge, the
# normal distribution does not fit it, and total SDs of 100 and more were drawn where 1 was right.) Such draws start again from
# those in the band; NULL when some never get there, or when most are outside. `again(v)`: exact steps from the rows of v, or NULL.
.settled_draws <- function(v, lp, again, tries = 3L) {
  p <- ncol(v); band <- 2 * (p / 2 + 5 * sqrt(p / 2)) + 10
  for (i in 0:tries) {
    l <- apply(v, 1L, lp); l[!is.finite(l)] <- -Inf; low <- l == -Inf | l < max(l) - band
    if (!any(low)) return(v)
    if (i == tries || mean(low) > 0.5) return(NULL)
    good <- which(!low); v[low, ] <- v[good[sample.int(length(good), sum(low), TRUE)], ]
    v <- again(v); if (is.null(v)) return(NULL)
  }
}
