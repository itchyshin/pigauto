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
# spare: how many columns of X repeat what the others say (the levels of a factor add up to one).
.rm_data <- function(Y, X, sp, tree, z = NULL, grp = NULL, spare = 0L) {
  Y <- as.matrix(Y); X <- as.matrix(X)
  # (the compiled pass holds at most 24 columns of species values: a level of every trait, and a slope)
  if (ncol(Y) * (if (is.null(z)) 1L else 2L) > 24L) {
    stop("The model for several rows per species takes at most 24 trait columns, or 12 with `species_slopes`, ",
         "and this table has ", ncol(Y), ". Use fewer traits",
         if (!is.null(z) && ncol(Y) <= 24L) " or leave out `species_slopes`", ".", call. = FALSE)
  }
  top <- .tree2_topology(tree)
  use <- rowSums(!is.na(Y)) > 0
  sdy <- apply(Y, 2L, stats::sd, na.rm = TRUE); sdy[!is.finite(sdy) | sdy == 0] <- 1
  G <- if (is.null(grp)) 0L else max(grp)
  # (weak prior on the effects, as in the engine for one row per species)
  # (their unit is that of the measured rows: one extreme value elsewhere must not shrink an effect)
  size <- colMeans(X[use, -1L, drop = FALSE]^2); all <- colMeans(X[, -1L, drop = FALSE]^2)
  # (with more than four columns each effect is expected to be smaller, so that all together stay as
  # weak a guess as a few: otherwise the draws ran far out of range with nearly as many columns as rows)
  prior <- c(0, max(1, sum(size > 1e-12 * all) - spare - 3) / (2.5 * 1)^2 * pmax(ifelse(size > 1e-12 * all, size, all), 1e-12))
  list(Y = Y, X = X, z = if (is.null(z)) numeric(nrow(Y)) else z, slopes = !is.null(z),
       sp = as.integer(sp), grp = if (G) as.integer(grp) else integer(0), G = G, S = top$n_tip,
       K = ncol(Y), top = top, use = use, prior = prior, sdy = sdy,
       sdz = if (is.null(z)) 1 else max(stats::sd(z), 1e-8))
}

# noise: variance added to single cells of Y (classes, R/row_classes.R)
.rm_pass <- function(d, m, what = 0L, noise = NULL) {
  u <- d$use; t <- d$top
  row_model_cpp(d$Y[u, , drop = FALSE], d$X[u, , drop = FALSE], d$z[u], d$sp[u] - 1L,
                if (d$G) d$grp[u] - 1L else integer(0), d$S, d$G, d$slopes,
                t$parent, t$child, t$edge_length, t$sqrt_depth, d$prior, m$SP, m$SS, m$W, m$SG, what,
                if (!is.null(noise)) noise[u, , drop = FALSE])
}

# Parameters: for each covariance matrix its SDs and partial correlations on the
# Fisher scale. An SD may be negative: that is the same matrix as with the sign
# in the correlations, so the likelihood is smooth where a variance is zero.
.rm_par <- function(d) {
  K <- d$K; D <- if (d$slopes) 2L * K else K
  dims <- c(SP = D, SS = if (isTRUE(d$single)) 0L else D, W = K, SG = if (d$G) K else 0L)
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
  # A trait with one value per species (`d$flat`) has no scatter of rows: its row SD is held near
  # zero and apart from the other traits, so that it says something about the species only.
  hold <- held <- NULL
  if (length(d$flat)) {
    pair <- do.call(rbind, lapply(seq_len(K)[-1L], function(a) cbind(a, seq_len(a - 1L))))
    hold <- from[3L] + c(d$flat, if (K > 1L) K + which(pair[, 1L] %in% d$flat | pair[, 2L] %in% d$flat))
    held <- c(0.01 * d$sdy[d$flat], numeric(length(hold) - length(d$flat)))
  }
  mats <- function(th) {
    th[hold] <- held; x <- parts(th)
    x <- stats::setNames(lapply(x, function(p) p$R * tcrossprod(p$s)), names(dims))
    if (!dims[2L]) x$SS <- matrix(0, D, D)
    x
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
  start[hold] <- held
  list(parts = parts, mats = mats, back = back, start = start, hold = hold, held = held, scale = scale, is_sd = is_sd, w_sd = w_sd, dims = dims)
}

# What the pass needs of the table and the tree that does not change with the
# covariances, made once (src/row_fast.cpp). NULL: the pass of row_model_cpp() is used.
# A table whose sizes do not fit (src/row_size.h) fits in neither, and stops here.
.rm_plan <- function(d) {
  u <- d$use; t <- d$top
  tryCatch(row_plan_cpp(d$Y[u, , drop = FALSE], d$X[u, , drop = FALSE], d$z[u], d$sp[u] - 1L,
                        if (d$G) d$grp[u] - 1L else integer(0), d$S, d$G, d$slopes,
                        t$parent, t$child, t$edge_length, t$sqrt_depth, d$prior), error = function(e) {
                          if (grepl("too large for this model", conditionMessage(e), fixed = TRUE)) stop(conditionMessage(e), call. = FALSE)
                        })
}

# log-likelihood and its scores at a parameter vector (with `plan`: of the table the plan was made from)
.rm_score <- function(d, pr, th, plan = NULL) {
  th[pr$hold] <- pr$held
  if (!is.null(plan)) {
    .still_running()
    f <- tryCatch(row_theta_cpp(plan, th, as.integer(pr$dims), TRUE), error = function(e) list(ll = -Inf, g = rep(0, length(th))))
    f$g[pr$hold] <- 0
    return(f)
  }
  f <- tryCatch(.rm_pass(d, pr$mats(th), 1L), error = function(e) list(ll = -Inf))
  if (!is.finite(f$ll)) return(list(ll = -Inf, g = rep(0, length(th))))
  f$g <- pr$back(th, f[c("gP", "gS", "gW", "gG")]); f$g[pr$hold] <- 0
  f
}

# With fewer than 10 repeated measurements of a trait (`d$few`) the data cannot tell the scatter
# of rows from differences between species. The prior of the draws (half-normal, SD 2.5 times that
# of the trait) then goes on the row SD in the fit too: a small pull towards zero, so that a gap
# goes near the measured value of its own species. The draws carry that the split is not known
# (1,000 tables with 0 to 9 repeats: a stronger prior gave the same error and too narrow intervals).
.rm_fit <- function(d) {
  pr <- .rm_par(d); last <- NULL; plan <- .rm_plan(d)
  at <- function(th) {
    if (is.null(last) || !identical(last$th, th)) last <<- c(list(th = th), .rm_score(d, pr, th, plan))
    last
  }
  wide <- 4; low <- ifelse(pr$is_sd, -Inf, -wide); low[pr$w_sd] <- 1e-3 * pr$scale[pr$w_sd]
  few <- which(d$few %||% FALSE); at_few <- pr$w_sd[few]; s_few <- 2.5 * pr$scale[at_few]
  # (minus the second derivatives, the part of the data by its average information)
  bend <- if (!is.null(plan) && !d$G) function(x) {
    x[pr$hold] <- pr$held; H <- row_info_cpp(plan, x, as.integer(pr$dims))$H
    if (is.null(H) || any(!is.finite(H))) return(diag(1 / pr$scale^2, length(x)))
    H[cbind(at_few, at_few)] <- H[cbind(at_few, at_few)] + 1 / s_few^2
    H[pr$hold, ] <- H[, pr$hold] <- 0; H[cbind(pr$hold, pr$hold)] <- 1 / pr$scale[pr$hold]^2
    H
  }
  polish <- function(th) stats::nlminb(th, function(x) { v <- -at(x)$ll + sum((x[at_few] / s_few)^2) / 2; if (is.finite(v)) v else 1e10 },
                                    function(x) { g <- -at(x)$g; g[at_few] <- g[at_few] + x[at_few] / s_few^2; g }, bend, lower = low, upper = ifelse(pr$is_sd, Inf, wide),
                                    scale = 1 / pr$scale, control = list(iter.max = 400L, eval.max = 800L, rel.tol = 1e-10))
  # With 10 or more columns of species values the curvature costs much (12 traits with species
  # slopes: minutes), so there each start climbs a while on the factors of the matrices
  # (.rm_climb()), and only the best goes on to its highest point. Not with few repeats: there the
  # best fit lies at the bounds of the SDs and correlations, and polish() finds it better. Nor on
  # average below two rows a species, or five species a column: there the starts are still far
  # apart after a while, and the wrong one could go on.
  climb <- if (!is.null(plan) && !length(few) && pr$dims[1L] >= 10L && sum(d$use) >= 2L * d$S && d$S >= 5L * pr$dims[1L]) {
    .rm_climb(d, pr, plan, low)
  }
  run <- if (is.null(climb)) polish else climb$some
  o <- run(pr$start)
  # More starts: one away from variances of zero; and with few repeats or random slopes, where there
  # can be several peaks, other splits of the variance (tree, species, rows).
  more <- list(ifelse(pr$is_sd, pmax(abs(o$par), 0.15 * pr$scale), o$par / 2))
  split <- function(tree, species, row) {
    x <- numeric(length(pr$start)); D <- pr$dims[1L]; i <- seq_len(D); x[pr$is_sd] <- pr$scale[pr$is_sd] / 2
    x[i] <- tree * pr$scale[i]; if (pr$dims[2L]) { i <- i + D * (D + 1L) / 2L; x[i] <- species * pr$scale[i] }
    x[pr$w_sd] <- row * pr$scale[pr$w_sd]; x[pr$hold] <- pr$held; x
  }
  if (length(few) || d$slopes) more <- c(more, list(split(0.4, 0.4, 0.9)))
  if (length(few)) more <- c(more, list(split(0.2, 0.8, 0.4), split(0.6, 0.6, 0.1)))
  # (without the curvature a second peak is met less often by chance: one start more)
  if (!is.null(climb) && d$slopes) more <- c(more, list(split(0.1, 0.1, 0.9)))
  for (th in more) { o2 <- run(th); if (o2$objective < o$objective) o <- o2 }
  # The curvature finishes it only when the step back from the factors costs height (a bound on a
  # correlation or an SD).
  if (!is.null(climb)) { o <- climb$end(o); if (o$lost > 0.005) o <- polish(o$par) }
  m <- pr$mats(o$par); f <- .rm_pass(d, m, 1L)
  # With very few repeats the best fit can have row correlations of 1, where the matrices cannot be
  # inverted. A second search then keeps the correlations within 0.96 and the row SDs above 5% of the trait's.
  if (!is.finite(f$ll)) {
    wide <- 2; low[!pr$is_sd] <- -wide; low[pr$w_sd] <- 0.05 * pr$scale[pr$w_sd]; low[pr$hold] <- -Inf
    o <- polish(pr$start); m <- pr$mats(o$par); f <- .rm_pass(d, m, 1L)
  }
  if (!is.finite(f$ll)) {
    stop("The model for several rows per species could not be fitted to these data. Try fewer traits or covariates.", call. = FALSE)
  }
  done <- function(o) {
    g <- at(o$par)$g; g[at_few] <- g[at_few] - o$par[at_few] / s_few^2; g <- g * pr$scale
    inside <- o$par > low + 1e-8 & abs(o$par) < ifelse(pr$is_sd, Inf, wide - 1e-8)
    o$convergence == 0L || max(abs(g[inside]), 0) < 0.05
  }
  # Close to a variance of zero or a correlation of 1 the scores can be large at the highest point.
  # Then a second search from nearby decides: the first had arrived if this one gains nothing.
  ok <- done(o)
  for (i in 1:2) if (!ok) {
    o2 <- polish(ifelse(pr$is_sd, o$par * 1.02, o$par * 0.98)); gain <- o$objective - o2$objective
    if (gain > 0 && is.finite((f2 <- .rm_pass(d, m2 <- pr$mats(o2$par), 1L))$ll)) { o <- o2; m <- m2; f <- f2 }
    ok <- gain < 0.01 || done(o)
  }
  c(list(par = o$par, mats = m, pr = pr, n_group = d$G, converged = ok), f)
}

# Climbs to the highest point in other coordinates: every covariance matrix as L L'
# of a lower triangle L (in units of the traits). There the likelihood is far less bent than in SDs
# and partial correlations, above all where a matrix loses rank (12 traits with species slopes: 222 s
# with the curvature at every step, about a tenth of that here, the same height). some(): from
# parameters of .rm_par(), up to 200 steps, which is enough to tell the starts apart. end(): on from
# there to the top, given back as parameters within their bounds `low`; `lost`: what that costs in height.
.rm_climb <- function(d, pr, plan, low) {
  dims <- pr$dims; use <- which(dims > 0L); len <- dims * (dims + 1L) / 2L; from <- cumsum(len) - len
  at_par <- cumsum(dims * (dims + 1L) / 2L) - len
  sc <- lapply(seq_along(dims), function(i) pr$scale[at_par[i] + seq_len(dims[i])])
  lt <- lapply(dims, function(n) lower.tri(diag(1, n), TRUE))
  # (the factor of W keeps its diagonal above zero; a trait with one value per species has a held
  # row SD and no correlations with the rows of other traits)
  diagonal <- lapply(dims, function(n) diag(1, n) == 1)
  lo <- unlist(lapply(use, function(i) ifelse(diagonal[[i]][lt[[i]]] & i == 3L, 1e-4, -Inf))); hi <- rep(Inf, length(lo))
  if (length(d$flat)) {
    fix <- matrix(FALSE, dims[3L], dims[3L]); fix[d$flat, ] <- fix[, d$flat] <- TRUE; fix <- fix[lt[[3L]]]
    i <- sum(len[use[use < 3L]]) + which(fix); lo[i] <- hi[i] <- (0.01 * diag(1, dims[3L]))[lt[[3L]]][fix]
  }
  factors <- function(x) { at <- 0L; lapply(seq_along(dims), function(i) {
    L <- matrix(0, dims[i], dims[i]); if (dims[i]) { L[lt[[i]]] <- x[at + seq_len(len[i])]; at <<- at + len[i] }; L }) }
  last <- NULL
  at <- function(x) {
    if (!is.null(last) && identical(last$x, x)) return(last)
    L <- factors(x); S <- lapply(seq_along(dims), function(i) tcrossprod(sc[[i]] * L[[i]]))
    if (!dims[2L]) S[[2L]] <- matrix(0, dims[1L], dims[1L])
    f <- tryCatch(row_fast_cpp(plan, S[[1L]], S[[2L]], S[[3L]], S[[4L]], 3L), error = function(e) list(ll = -Inf))
    if (!is.finite(f$ll)) return(last <<- list(x = x, v = 1e10, g = numeric(length(x))))
    G <- f[c("gP", "gS", "gW", "gG")]
    g <- unlist(lapply(use, function(i) (2 * sc[[i]] * (G[[i]] %*% (sc[[i]] * L[[i]])))[lt[[i]]]))
    last <<- list(x = x, v = -f$ll, g = -g)
  }
  # parameters -> factors (columns turned so that the diagonal is not negative) and back
  to_factors <- function(th) {
    th[pr$hold] <- pr$held; p <- pr$parts(th)
    unlist(lapply(use, function(i) { L <- p[[i]]$s / sc[[i]] * p[[i]]$L
      sg <- ifelse(diag(as.matrix(L)) < 0, -1, 1); (L * rep(sg, each = dims[i]))[lt[[i]]] }))
  }
  to_par <- function(x) {
    L <- factors(x); most <- tanh(4)
    th <- unlist(lapply(use, function(i) {
      n <- dims[i]; M <- L[[i]]; M <- M * rep(ifelse(diag(as.matrix(M)) < 0, -1, 1), each = n)
      s <- sqrt(rowSums(M^2)); M <- M / ifelse(s > 0, s, 1); z <- numeric(n * (n - 1L) / 2); k <- 0L
      for (a in seq_len(n)[-1L]) {
        left <- 1
        for (b in seq_len(a - 1L)) { k <- k + 1L; r <- min(max(M[a, b] / sqrt(left), -most), most); z[k] <- atanh(r); left <- left * (1 - r^2) }
      }
      c(s * sc[[i]], z)
    }))
    th[pr$hold] <- pr$held
    pmax(th, low)
  }
  up <- function(x, most) stats::optim(x, function(x) at(x)$v, function(x) at(x)$g, method = "L-BFGS-B",
                                       lower = lo, upper = hi, control = list(maxit = most, lmm = 100L, factr = 1e3))
  list(some = function(th) {
    o <- up(pmin(pmax(to_factors(th), lo), hi), 200L)
    list(par = to_par(o$par), objective = o$value, x = o$par)
  }, end = function(best) {
    o <- up(best$x, 3000L); par <- to_par(o$par); f <- .rm_score(d, pr, par, plan)
    v <- if (is.finite(f$ll)) -f$ll else 1e10
    list(par = par, objective = v, convergence = o$convergence, lost = v - o$value)
  })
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
# (row_predict_cpp(): the same numbers as .rm_predict_r() below, which is kept as its definition and for the tests.)
.rm_predict <- function(d, f) {
  row_predict_cpp(d$Y, d$X, if (d$slopes) as.numeric(d$z) else numeric(0), as.integer(d$sp) - 1L,
                  if (d$G) as.integer(d$grp) - 1L else integer(0), as.integer(d$G), isTRUE(d$slopes), as.integer(d$S),
                  f$u, f$b, f$uv, f$Vb, f$mats$W)
}
.rm_predict_r <- function(d, f) {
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
# for the slope variances and common slopes (levels: for the species variances),
# and half as many for the variances and correlations of levels and rows. How a
# variance divides into tree and non-tree part is not part of the rule, nor is the
# split between level and row of a trait that hardly any species repeats (`d$thin`).
# With groups, their effects are drawn too, so that a step needs the pass
# without group columns; their covariance is updated given the effects and given
# the standardised effects in turn, which also works near zero.
.rm_chains <- function(d, f, need = 200L, rhat = 1.05, max_rounds = 30L) {
  pr <- f$pr; K <- d$K; p <- ncol(d$X); ng <- if (d$G) K * (K + 1L) / 2L else 0L
  own <- seq_len(length(f$par) - ng); gr <- length(own) + seq_len(ng); n <- length(own)
  s0 <- ifelse(pr$is_sd, 2.5 * pr$scale, 1)
  d0 <- d; d0$G <- 0L; pr0 <- if (d$G) .rm_par(d0) else pr
  plan0 <- if (!d$G) .rm_plan(d0)                # (with groups the table changes at every step)
  at <- function(th, Y) {
    d0$Y <- Y; r <- .rm_score(d0, pr0, th, plan0)
    list(th = th, lp = r$ll - 0.5 * sum((th / s0[own])^2), g = r$g - th / s0[own]^2)
  }
  less <- function(ce) if (d$G) d$Y - ce[d$grp, , drop = FALSE] else d$Y
  slope_at <- if (!is.null(d$slope_col)) (seq_len(K) - 1L) * p + d$slope_col
  step <- function(ch, C, tune) {              # C: root of the covariance of the parameters
    L <- sample.int(8L, 1L); mom <- stats::rnorm(n); x <- ch$x
    h0 <- x$lp - 0.5 * sum(mom^2); eps <- ch$eps * stats::runif(1L, 0.8, 1.2)
    mom <- mom + eps / 2 * drop(x$g %*% C)
    for (l in seq_len(L)) {
      x <- at(x$th + eps * drop(C %*% mom), ch$Y); if (!is.finite(x$lp)) break
      mom <- mom + (if (l < L) eps else eps / 2) * drop(x$g %*% C)
    }
    a <- if (is.finite(x$lp)) min(1, exp(x$lp - 0.5 * sum(mom^2) - h0)) else 0
    if (is.nan(a)) a <- 0
    if (stats::runif(1L) < a) ch$x <- x
    if (tune) { ch$i <- ch$i + 1; ch$eps <- min(max(ch$eps * exp((a - 0.75) / ch$i^0.6), 1e-3), 2) }
    ch$acc <- c(ch$acc, a)
    if (d$G) ch <- group_step(ch)
    ch
  }
  pats <- if (d$G) .rm_patterns(d$Y)
  group_step <- function(ch) {
    m <- pr0$mats(ch$x$th); dy <- d0; dy$Y <- ch$Y; g <- .rm_pass(dy, m, 2L); ch$b <- g$b
    E <- d$Y - .rm_effects(d0, g$b) - .rm_rows(d0, g$u)
    # what the rows of a group say about its effect: precision and right-hand side
    prec <- array(0, c(K, K, d$G)); h <- matrix(0, d$G, K)
    for (r in pats) {
      o <- which(!is.na(d$Y[r[1L], ])); if (!length(o)) next
      Wi <- solve(m$W[o, o, drop = FALSE]); s <- rowsum(E[r, o, drop = FALSE], d$grp[r]); k <- as.integer(rownames(s))
      h[k, o] <- h[k, o] + s %*% Wi; prec[o, o, ] <- prec[o, o, ] + outer(Wi, tabulate(d$grp[r], d$G))
    }
    root <- function(tg) { q <- pr$parts(c(numeric(n), tg))[[4L]]; q$s * q$L }
    prior <- function(tg) -0.5 * sum((tg / s0[gr])^2)
    # effects given their covariance, through standardised effects
    A <- root(ch$tg); eta <- matrix(0, d$G, K)
    for (k in seq_len(d$G)) {
      U <- chol(crossprod(A, prec[, , k] %*% A) + diag(1, K))
      eta[k, ] <- backsolve(U, backsolve(U, crossprod(A, h[k, ]), transpose = TRUE) + stats::rnorm(K))
    }
    fits <- function(tg) { ce <- eta %*% t(root(tg)); v <- sum(h * ce)
      for (k in seq_len(d$G)) v <- v - 0.5 * sum(ce[k, ] * (prec[, , k] %*% ce[k, ])); v + prior(tg) }
    ch$tg <- .rm_slice(ch$tg, fits, s0[gr] / 10)
    ce <- eta %*% t(root(ch$tg))
    dens <- function(tg) { A <- root(tg); v <- abs(diag(A)); if (any(v < 1e-10)) return(-Inf)
      -d$G * sum(log(v)) - 0.5 * sum(forwardsolve(A, t(ce))^2) + prior(tg) }
    ch$tg <- .rm_slice(ch$tg, dens, s0[gr] / 10)
    ch$Y <- less(ce); ch$x <- at(ch$x$th, ch$Y)
    ch
  }
  thin <- if (is.null(d$thin)) rep(FALSE, K) else d$thin
  watch <- function(ch) {
    m <- pr0$mats(ch$x$th); i <- if (d$slopes) K + seq_len(K) else seq_len(K)
    out <- log(diag(m$SP)[i] + diag(m$SS)[i] + (if (d$slopes) 0 else thin * diag(m$W)) + 1e-12); b <- NULL
    if (!is.null(slope_at)) {
      b <- if (d$G) ch$b[slope_at] else { fx <- .rm_pass(d, m, 2L); fx$b[slope_at] }
    }
    # after these: the variances and correlations of levels and rows that fill the gaps
    lev <- m$SP[seq_len(K), seq_len(K), drop = FALSE] + m$SS[seq_len(K), seq_len(K), drop = FALSE]
    off <- function(M, on) { M <- stats::cov2cor(M + diag(1e-12, K)); M[lower.tri(M)][on] }
    # (a trait that hardly any species repeats: level and row together)
    pair <- outer(thin, thin, `|`)[lower.tri(lev)]; all <- lev + m$W
    list(main = c(b, out, if (d$G) log(abs(ch$tg[seq_len(K)]) + 1e-6)),
         rest = c(log(diag(m$W))[!thin], log(diag(lev) + 1e-12)[!thin], off(m$W, !pair), off(lev, !pair),
                  log(diag(all))[thin], off(all, pair)))
  }
  start <- ifelse(pr$is_sd & abs(f$par) < 0.02 * pr$scale, ifelse(f$par < 0, -0.02, 0.02) * pr$scale, f$par)
  sd0 <- ifelse(pr$is_sd, 0.1 * pr$scale, 0.3)
  ce0 <- if (d$G) matrix(f$b[K * p + seq_len(K * d$G)], d$G)
  # Starts and first steps follow the curvature at the best fit: with many rows
  # the likelihood is narrow, and a chain that starts far away may never move.
  C0 <- local({
    Y <- less(ce0); h <- 1e-3 * s0[own]
    J <- vapply(seq_len(n), function(j) {
      e <- replace(numeric(n), j, h[j]); (at(start[own] - e, Y)$g - at(start[own] + e, Y)$g) / (2 * h[j])
    }, numeric(n))
    if (any(!is.finite(J))) return(diag(sd0[own], n))
    J <- matrix(J, n); e <- eigen((J + t(J)) / 2, symmetric = TRUE)
    e$vectors %*% diag(1 / sqrt(pmax(abs(e$values), 1 / max(s0)^2)), n)
  })
  chains <- lapply(1:4, function(i) {
    Y <- less(ce0)
    for (k in 1:20) { x <- at(start[own] + 1.5 * drop(C0 %*% stats::rnorm(n)), Y); if (is.finite(x$lp)) break }
    list(x = if (is.finite(x$lp)) x else at(start[own], Y), Y = Y, tg = start[gr] + sd0[gr] * stats::rnorm(ng),
         eps = 0.3, i = 0)
  })
  C <- C0
  for (len in c(40L, 60L, 100L)) {
    chains <- lapply(chains, function(ch) { ch$path <- NULL; ch$i <- 0
      for (i in seq_len(len)) { ch <- step(ch, C, TRUE); ch$path <- rbind(ch$path, ch$x$th) }; ch })
    # (the spread within chains, so that signs that differ between chains do not count)
    late <- lapply(chains, function(ch) ch$path[-seq_len(len %/% 3L), , drop = FALSE])
    N <- sum(vapply(late, nrow, 1L)); w <- N / (N + 5 * n)
    V <- Reduce(`+`, lapply(late, stats::cov)) / 4
    C <- tryCatch(t(chol(w * V + (1 - w) * tcrossprod(C0))), error = function(e) C)
  }
  chains <- lapply(chains, function(ch) { ch$i <- 0; for (i in 1:40) ch <- step(ch, C, TRUE); ch$path <- NULL; ch$acc <- NULL; ch })
  ok <- FALSE; agree <- rest <- NULL
  for (round in seq_len(max_rounds)) {
    chains <- lapply(chains, function(ch) {
      for (i in seq_len(100L)) { ch <- step(ch, C, FALSE); ch$path <- rbind(ch$path, c(ch$x$th, ch$tg)); w <- watch(ch); ch$seen <- rbind(ch$seen, w$main); ch$rest <- rbind(ch$rest, w$rest) }
      ch
    })
    agree <- .chain_agreement(lapply(chains, `[[`, "seen"))
    rest <- .chain_agreement(lapply(chains, `[[`, "rest"))
    ok <- !is.null(agree) && isTRUE(agree$rhat < rhat) && isTRUE(agree$ess >= need) &&
      isTRUE(rest$rhat < 1.1) && isTRUE(rest$ess >= need / 2)
    # (more rounds help only chains that are close)
    if (ok || (round >= 10L && !(isTRUE(agree$rhat < 1.3) && isTRUE(rest$rhat < 1.3)))) break
  }
  c(list(par = lapply(chains, `[[`, "path"), slope = if (!is.null(slope_at)) do.call(rbind, lapply(chains, function(ch) ch$seen[, seq_len(K), drop = FALSE])),
         ok = ok, rest = rest, accept = mean(unlist(lapply(chains, `[[`, "acc")))), agree)
}

# One update of every coordinate by slice sampling (Neal 2003), step width w.
.rm_slice <- function(x, lp, w) {
  for (j in seq_along(x)) {
    f <- function(v) lp(replace(x, j, v))
    y <- f(x[j]) - stats::rexp(1L); lo <- x[j] - w[j] * stats::runif(1L); hi <- lo + w[j]
    # (one budget of steps, divided at random: needed for the right distribution)
    left <- floor(100 * stats::runif(1L)); right <- 99 - left
    while (left > 0 && f(lo) > y) { lo <- lo - w[j]; left <- left - 1 }
    while (right > 0 && f(hi) > y) { hi <- hi + w[j]; right <- right - 1 }
    repeat {
      v <- stats::runif(1L, lo, hi)
      if (f(v) >= y || hi - lo < 1e-12) break
      if (v < x[j]) lo <- v else hi <- v
    }
    if (f(v) >= y) x[j] <- v
  }
  x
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
