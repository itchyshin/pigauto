# Yes/no, ordered, unordered-class and zero-heavy count traits in several rows per
# species (with or without covariates): the model of R/row_model.R for latent values
# behind the classes.
#
#   yes/no        yes when its latent value is above 0
#   ordered       the class between two cut points; the first cut is 0, the others are free
#   unordered     K classes take K - 1 yes/no columns, in steps: the commonest class or
#                 not; if not, the second or not; and so on (.class_steps()), as for one
#                 row per species
#   zero-heavy    a yes/no column for "not zero" and the log count, not measured at zero
#
# The SD of the rest of the row of a class column is 1; its variances among species
# are free. The evidence for the covariances comes from expectation propagation (EP):
# every class cell stands for a measurement with noise. Draws of the covariances come
# from the normal distribution fitted to that (.fit_sampler()), and the latent values
# given them from Gibbs sampling. impute() and multi_impute() both use .cl_fit(),
# .cl_draws() and .cl_walk(), so they cannot drift apart.
# Design and checks: dev/random_slopes/row_classes.md.

.cl_types <- c("binary", "ordinal", "categorical", "zi_count")
.cl_has <- function(data) any(vapply(data$trait_map, `[[`, "", "type") %in% .cl_types)

# The model data. Class columns hold class numbers 1..C over the classes that were
# measured; a column with one class only (a class that nobody has, a trait with one
# class) is left out and filled with that value.
.cl_data <- function(data, tree, splits = NULL, tell = FALSE) {
  X <- data$X_scaled; attr(X, "row_labels") <- NULL
  if (!is.null(splits)) { X[splits$val_idx] <- NA; X[splits$test_idx] <- NA }
  p <- ncol(X); code <- X; level <- vector("list", p)
  class <- logical(p); use <- rep(TRUE, p); group <- steps <- list()
  for (tm in data$trait_map) {
    lc <- tm$latent_cols
    at <- if (tm$type %in% c("binary", "categorical")) lc else if (tm$type == "zi_count") lc[1L]
    if (length(at)) { code[, at] <- X[, at] + 1; class[at] <- TRUE }
    if (tm$type == "ordinal") { code[, lc] <- ordinal_class(X[, lc], tm)$lower; class[lc] <- TRUE }
    if (tm$type == "categorical") {
      st <- .class_steps(X[, lc, drop = FALSE], tm$levels); steps[[tm$name]] <- st; code[, lc] <- NA
      code[, lc[st$order[seq_len(ncol(st$step))]]] <- st$step + 1
    }
  }
  unordered <- unlist(lapply(data$trait_map, function(tm) if (tm$type == "categorical") tm$latent_cols))
  for (k in seq_len(p)) {
    if (!class[k]) {
      # (one value per species: a value stands for all rows of its species, so one is enough, as without classes)
      use[k] <- sum(!is.na(code[, k])) >= if (k %in% data$row_fixed) 1L else 3L
      next
    }
    u <- sort(unique(code[!is.na(code[, k]), k])); use[k] <- length(u) > 1L
    # The model gets the same numbers whatever the order of the levels, so that the
    # draws are the same: the first row that is not in the middle class has a low one.
    # level[[k]]: the data's class behind each code.
    if (!k %in% unordered && use[k]) {
      seen <- match(code[, k], u); mid <- (length(u) + 1) / 2
      if (seen[which(!is.na(seen) & seen != mid)[1L]] > mid) u <- rev(u)
    }
    level[[k]] <- u; code[, k] <- match(code[, k], u)
  }
  m <- which(use)
  for (tm in data$trait_map) if (tm$type == "categorical") {
    st <- steps[[tm$name]]; on <- tm$latent_cols[st$order[seq_along(st$share)]]          # (in the order of the steps)
    m[m %in% on] <- on; if (length(on)) group[[tm$name]] <- on
  }
  if (!length(m)) stop("Every trait has one value only, so there is nothing to model.", call. = FALSE)
  if (length(m) > 24L) {
    n <- vapply(data$trait_map, function(tm) sum(tm$latent_cols %in% m), 1L); big <- data$trait_map[[which.max(n)]]
    stop("The model for several rows per species takes at most 24 columns, and these traits need ", length(m), ". '",
         big$name, "' alone needs ", max(n), ": merge its rare classes, or leave out traits.", call. = FALSE)
  }
  part <- data; part$X_scaled <- code[, m, drop = FALSE]; part$row_fixed <- which(m %in% data$row_fixed)
  d <- .rt_data(part, tree, tell = tell)
  d$obs <- code[, m, drop = FALSE]; d$cls <- which(class[m])
  d$ncls <- lengths(level[m]); d$ncut <- ifelse(class[m], pmax(d$ncls - 2L, 0L), 0L)
  d$sdy[d$cls] <- 1                  # a class level has prior SD 2.5 (dev/random_slopes/row_classes.md)
  d$group <- lapply(group, match, table = m)
  # (the two columns of each zero-heavy count, and the code that means "not zero" in the first)
  d$gate <- Filter(Negate(anyNA), lapply(Filter(function(tm) tm$type == "zi_count", data$trait_map),
                                         function(tm) c(match(tm$latent_cols, m), match(2, level[[tm$latent_cols[1L]]]))))
  d$cells <- which(!is.na(d$obs) & col(d$obs) %in% d$cls); d$ck <- col(d$obs)[d$cells]; d$cy <- d$obs[d$cells]
  d$m <- m; d$level <- level; d$steps <- steps
  d
}

# Coordinates with prior N(0, I): those of .rm_coord() for the parameters that are
# free, then the logs of the gaps between the cut points.
.cl_model <- function(d, alone = FALSE) {
  pr <- .rm_par(d); co <- .rm_coord(d, pr, d$cls); fix <- pr$w_sd[d$cls]
  # alone: the columns of one unordered trait get no row correlation with each other
  # (the second attempt of .cl_run())
  from <- sum((pr$dims + pr$dims * (pr$dims - 1L) / 2L)[1:2]) + d$K
  same <- if (alone) unlist(lapply(d$group, function(g) if (length(g) > 1L) utils::combn(sort(g), 2L, function(x) from + (x[2L] - 1L) * (x[2L] - 2L) / 2L + x[1L])))
  free <- setdiff(seq_len(co$n), c(fix, same, pr$hold)); nf <- length(free); ng <- sum(d$ncut)
  full <- function(v) { a <- numeric(co$n); a[free] <- v[seq_len(nf)]; a }
  th <- function(v) { x <- co$th(full(v)); x[fix] <- 1; x[pr$hold] <- pr$held; x }   # (held: a trait with one value per species, .rm_par())
  gaps <- function(v) exp(v[nf + seq_len(ng)])
  list(pr = pr, co = co, free = free, hold = c(fix, pr$hold), held = c(rep(1, length(fix)), pr$held), n = nf + ng, nf = nf, shares = which(free %in% co$share),
       mats = function(v) pr$mats(th(v)),
       cuts = function(v) {
         gap <- gaps(v); at <- 0L
         lapply(seq_along(d$ncut), function(k) { g <- gap[at + seq_len(d$ncut[k])]; at <<- at + d$ncut[k]; c(0, cumsum(g)) })
       },
       back = function(v, e) {
         g <- co$back(full(v), pr$back(th(v), e$g))[free]
         # (a gap moves its cut and all later ones of the trait)
         gc <- numeric(ng); at <- 0L
         for (n in d$ncut) { if (n) gc[at + seq_len(n)] <- rev(cumsum(rev(e$gcut[at + seq_len(n)]))); at <- at + n }
         c(g, gc * gaps(v) - v[nf + seq_len(ng)])
       },
       start = c(numeric(nf), rep(-0.3, ng)))
}

.cl_bounds <- function(d, cuts) {
  lo <- hi <- numeric(length(d$cells))
  for (k in d$cls) { i <- d$ck == k; b <- c(-Inf, cuts[[k]], Inf); lo[i] <- b[d$cy[i]]; hi[i] <- b[d$cy[i] + 1L] }
  list(lo = lo, hi = hi)
}

# EP: each class cell stands for a value nu / tau measured with variance 1 / tau,
# updated until they stop moving (with Anderson's (1965) acceleration). Returns the
# log evidence, its scores, the distribution of every class cell without its own
# value (mc, vc) and tau and nu. `start`: those of a nearby point.
.cl_ep <- function(d, m, cuts, start = NULL, near = 1e-4, most = 300L) {
  b <- .cl_bounds(d, cuts); n <- length(d$cells)
  if (is.null(start)) {
    a <- .tn_moments(numeric(n), sqrt(3), b$lo, b$hi); start <- list(tau = 1 / a$var - 1 / 3, nu = a$mean / a$var)
  }
  tau <- pmax(start$tau, 1e-8); nu <- start$nu
  noise <- matrix(0, nrow(d$obs), ncol(d$obs)); damp <- 1; best <- Inf; Z <- Fr <- NULL; passes <- 0L
  repeat {
    d$Y[d$cells] <- nu / tau; noise[d$cells] <- 1 / tau
    f <- .rm_pass(d, m, 1L, noise); passes <- passes + 1L
    if (!is.finite(f$ll)) return(NULL)
    for (v in c("zm", "zv")) { A <- noise; A[d$use, ] <- f[[v]]; f[[v]] <- A[d$cells] }
    prec <- 1 / f$zv - tau
    vc <- ifelse(prec > 1e-8, 1 / prec, 1e8); mc <- vc * (f$zm / f$zv - nu)
    a <- .tn_moments(mc, sqrt(vc), b$lo, b$hi)
    ft <- pmax(1 / a$var - 1 / vc, 1e-8) - tau; fn <- a$mean / a$var - mc / vc - nu
    size <- max(abs(ft * vc), abs(fn * sqrt(vc)), 0)
    if (!is.finite(size)) return(NULL)
    if (size < near || passes >= most) break
    if (size > 2 * best) { damp <- max(damp / 2, 0.1); Z <- Fr <- NULL; best <- size } else best <- min(best, size)
    r <- c(ft, fn); w <- c(vc, sqrt(vc)); Z <- cbind(Z, c(tau, nu)); Fr <- cbind(Fr, r)
    if (ncol(Z) > 5L) { Z <- Z[, -1L]; Fr <- Fr[, -1L] }
    step <- damp * r
    if (ncol(Z) > 1L) {
      dF <- Fr[, -1L, drop = FALSE] - Fr[, -ncol(Fr), drop = FALSE]; dZ <- Z[, -1L, drop = FALSE] - Z[, -ncol(Z), drop = FALSE]
      co <- qr.coef(qr(dF * w), r * w); co[!is.finite(co)] <- 0
      step <- step - drop((dZ + damp * dF) %*% co)
    }
    tau <- pmax(tau + step[seq_len(n)], tau / 10, 1e-8); nu <- nu + step[n + seq_len(n)]
  }
  lZ <- f$ll + sum(a$logZ + 0.5 * log(vc + 1 / tau) + 0.5 * (nu / tau - mc)^2 / (vc + 1 / tau))
  # score of the free cut points
  lam <- function(x) ifelse(is.finite(x), exp(stats::dnorm((x - mc) / sqrt(vc), log = TRUE) - a$logZ) / sqrt(vc), 0)
  up <- lam(b$hi); down <- lam(b$lo)
  gcut <- unlist(lapply(which(d$ncut > 0), function(k) vapply(seq_len(d$ncut[k]), function(c) {
    sum(up[d$ck == k & d$cy == c + 1L]) - sum(down[d$ck == k & d$cy == c + 2L]) }, 0)))
  list(lZ = lZ, g = f[c("gP", "gS", "gW", "gG")], gcut = gcut %||% numeric(0), tau = tau, nu = nu, mc = mc, vc = vc,
       uv = f$uv, b = f$b, passes = passes, converged = size < near)
}

# The log target in v and its score, as for .fit_sampler(), by EP in compiled code (src/row_ep.cpp). `slopes`: at many
# points at once, in the threads of the user. EP starts from what the last points say about the sites at the new one: a
# straight line fitted to them, or the nearest one. That changes the time, not the answer. It is taken further for a point
# next to one of these, where a curvature is read off from the difference of two scores.
.cl_target <- function(d, mo) {
  plan <- .rm_plan(d); if (is.null(plan)) stop("The model for several rows per species could not be set up.", call. = FALSE)
  co <- mo$co; dims <- as.integer(mo$pr$dims); int <- function(x) as.integer(x)
  row <- cumsum(d$use)[row(d$obs)[d$cells]] - 1L
  run <- function(V, start, near, threads) {
    .still_running()
    row_ep_cpp(plan, V, start, dims, as.numeric(co$s0), int(co$A), int(co$B), int(co$one), int(mo$hold), as.numeric(mo$held),
               int(mo$free), int(row), int(d$ck - 1L), int(d$cy), int(d$ncut), near, 100L, int(threads))
  }
  one <- list(V = NULL, S = NULL); batch <- NULL            # points seen one by one (the last 30), and the last batch
  close <- function(V) vapply(seq_len(ncol(V)), function(j) if (is.null(one$V)) 0L else which.min(colSums((one$V - V[, j])^2)), 1L)
  near_of <- function(V, at) vapply(seq_len(ncol(V)), function(j) if (at[j] > 0L && max(abs(V[, j] - one$V[, at[j]])) < 0.02) 1e-6 else 1e-3, 0)
  at <- function(v, score = TRUE) {
    if (any(!is.finite(v)) || any(abs(v) > 12)) return(list(lp = -Inf, g = numeric(mo$n)))
    V <- matrix(v); k <- close(V); r <- run(V, if (k) one$S[, k, drop = FALSE] else matrix(NA_real_, 2L * length(d$cells), 1L), near_of(V, k), 1L)
    if (is.finite(r$lp)) {
      keep <- utils::tail(seq_len(NCOL(one$V) * !is.null(one$V)), 30L)
      one <<- list(V = cbind(one$V[, keep, drop = FALSE], v), S = cbind(one$S[, keep, drop = FALSE], r$sites))
    }
    list(lp = r$lp, g = r$g[, 1L])
  }
  slopes <- function(V) {
    k <- close(V); start <- if (is.null(one$V)) matrix(NA_real_, 2L * length(d$cells), ncol(V)) else one$S[, k, drop = FALSE]
    if (!is.null(batch) && ncol(batch$V) > mo$n) {
      m <- rowMeans(batch$V); X <- batch$V - m; s <- rowMeans(batch$S); A <- tcrossprod(X)
      line <- tryCatch(s + tcrossprod(batch$S - s, X) %*% solve(A + diag(1e-4 * mean(diag(A)), nrow(A)), V - m), error = function(e) NULL)
      if (!is.null(line)) start <- line
    }
    r <- run(V, start, near_of(V, k), .thread_state$budget %||% 1L); ok <- is.finite(r$lp)
    n <- NCOL(one$V)
    batch <<- list(V = cbind(if (!is.null(one$V)) one$V[, n, drop = FALSE], V[, ok, drop = FALSE]), S = cbind(if (!is.null(one$S)) one$S[, n, drop = FALSE], r$sites[, ok, drop = FALSE]))
    passes <<- passes + sum(r$passes)
    r[c("lp", "g")]
  }
  passes <- 0
  structure(at, cells = length(d$cells), slopes = slopes, passes = function() passes)
}

# The highest point of the EP target, with what .rt_params() needs of a fit.
.cl_fit <- function(d, alone = FALSE) {
  mo <- .cl_model(d, alone); at <- .cl_target(d, mo); last <- NULL
  f <- function(v) { if (is.null(last) || !identical(last$v, v)) last <<- c(list(v = v), at(v)); last }
  o <- stats::nlminb(mo$start, function(v) { r <- -f(v)$lp; if (is.finite(r)) r else 1e10 }, function(v) -f(v)$g,
                     control = list(iter.max = 300L, eval.max = 500L, rel.tol = 1e-8))
  e <- .cl_ep(d, mo$mats(o$par), mo$cuts(o$par))
  if (is.null(e)) {
    stop("The model for several rows per species could not be fitted to these data. Try fewer traits or covariates.", call. = FALSE)
  }
  list(v = o$par, mo = mo, at = at, ep = e, mats = mo$mats(o$par), b = e$b, uv = e$uv, n_group = 0L,
       converged = o$convergence == 0L || max(abs(f(o$par)$g)) < 0.05)
}

# `m` draws of the coordinates: four chains that start from the normal distribution fitted to the target (.fit_sampler()). With
# profile_precision = "fast", and where the chains do not move, from that distribution itself.
.cl_draws <- function(f, m) {
  # (how long this will take: from the time of a few points)
  slopes <- attr(f$at, "slopes"); k <- 8L; near <- f$v + matrix(stats::rnorm(f$mo$n * k, 0, 0.1), f$mo$n)
  slopes(near); each <- system.time(slopes(near + 0.01))[[3L]] / k
  long <- each * (2 * max(40, 1.5 * f$mo$n) * 10 + (if (identical(getOption("pigauto.class_draws"), "normal")) 0 else 13 * (32 + m)))
  if (long > 60) message("Yes/no, ordered, unordered or zero-heavy traits with several rows per species: the fit takes roughly ",
                         ceiling(long / 60), " minute", if (long > 60) "s", " here.")
  out <- function(v, ok, way, ess, ...) list(v = v, ok = ok, way = way, ess = ess, ..., chains = 0L, rhat = NA_real_)
  # (fewer pairs of points than for numbers, as a point costs more: with 100 parameters
  # this halved the time, and the means moved by 0.06 SD on average)
  g <- tryCatch(.fit_sampler(f$at, f$v, pairs = max(40L, ceiling(1.5 * f$mo$n)), most = 16L), error = function(e) NULL)
  if (isTRUE(g$ok) && !identical(getOption("pigauto.class_draws"), "normal")) {
    v <- tryCatch(g$chained(m), error = function(e) NULL)
    if (!is.null(v)) return(out(v, TRUE, "fitted", m, from = "chains", moved = g$moved()))
    message(.no_chains)
  }
  if (isTRUE(g$ok)) {
    # (a draw that the data rule out, or where the model has no value, is drawn again)
    v <- g$draw(m); low <- rep(TRUE, m); l <- numeric(m); band <- 2 * (f$mo$n / 2 + 5 * sqrt(f$mo$n / 2)) + 10
    # (each set of coordinates needs two numbers per class cell: with many cells, some sets at a time)
    some <- max(1L, as.integer(2.5e7 / max(attr(f$at, "cells"), 1)))
    lp_of <- function(k) unlist(lapply(split(k, (seq_along(k) - 1L) %/% some), function(j) attr(f$at, "slopes")(t(v[j, , drop = FALSE]))$lp))
    for (i in 1:20) {
      l[low] <- lp_of(which(low)); l[!is.finite(l)] <- -Inf; low <- l == -Inf | l < max(l) - band
      if (!any(low)) return(out(v, TRUE, "fitted", m, from = "normal"))
      v[low, ] <- g$draw(sum(low))
    }
  }
  # (no weighted draws as for numbers: in 2,000 tables of the study they never passed where this failed)
  out(matrix(f$v, m, f$mo$n, byrow = TRUE), FALSE, "none", 0)
}

# Normal values between lo and hi.
# The fit and its draws. When the draws with unordered classes do not settle, a second
# attempt leaves out the row correlations within each of these traits. It is not the
# first choice: there it lowered the share of right classes by 0.01.
.cl_run <- function(d, m) {
  f <- .cl_fit(d); ch <- .cl_draws(f, m)
  if (!ch$ok && any(lengths(d$group) > 1L)) {
    g <- .cl_fit(d, alone = TRUE); again <- .cl_draws(g, m)
    if (again$ok) return(list(f = g, ch = again))
  }
  list(f = f, ch = ch)
}
.cl_tn <- function(m, s, lo, hi) {
  a <- (lo - m) / s; b <- (hi - m) / s; flip <- (a + b) > 0
  a2 <- ifelse(flip, -b, a); b2 <- ifelse(flip, -a, b)
  la <- stats::pnorm(a2, log.p = TRUE); lb <- stats::pnorm(b2, log.p = TRUE); u <- stats::runif(length(m))
  # (on the log scale, so that an interval far in the tail does not collapse)
  x <- stats::qnorm(lb + log(u + (1 - u) * exp(la - lb)), log.p = TRUE)
  m + ifelse(flip, -1, 1) * s * pmin(pmax(x, a2), b2)
}

# Mean and variance of column k of the latent rows, given the species values and
# effects (`fit`) and the other values of the row that are there.
.cl_cond <- function(Z, fit, W, k, rows) {
  mu <- fit[rows, k]; va <- rep(W[k, k], length(rows))
  seen <- !is.na(Z[rows, , drop = FALSE]); seen[, k] <- FALSE
  key <- drop(seen %*% 2^(seq_len(ncol(Z)) - 1L))
  for (at in unique(key[key > 0])) {
    r <- which(key == at); o <- which(seen[r[1L], ]); B <- solve(W[o, o, drop = FALSE], W[o, k])
    mu[r] <- mu[r] + drop((Z[rows[r], o, drop = FALSE] - fit[rows[r], o, drop = FALSE]) %*% B)
    va[r] <- va[r] - sum(B * W[o, k])
  }
  list(mean = mu, var = va)
}

# Latent values behind the classes, given the covariances: Gibbs sampling. One draw
# of effects and species values (all rows), then every class cell given those and
# the other cells of its row. Missing cells are left out. `use(i, m, cuts, Z, fit)`
# is called with a state for every row of V; the chain runs on between them.
.cl_walk <- function(d, f, V, use, burn = 20L, sweeps = 8L) {
  mo <- f$mo; Z <- d$obs
  b <- .cl_bounds(d, mo$cuts(f$v)); Z[d$cells] <- .cl_tn(f$ep$mc, sqrt(f$ep$vc), b$lo, b$hi)
  t <- d$top; r <- row(Z)[d$cells] - 1L; use_row <- d$use; use_row <- if (is.logical(use_row)) use_row else seq_len(nrow(Z)) %in% use_row
  for (i in seq_len(nrow(V))) {
    # (where the rows of two traits are the same to rounding there is no draw: a little closer to the best fit there is)
    for (k in 1:30) {
      m <- mo$mats(V[i, ]); cuts <- mo$cuts(V[i, ]); b <- .cl_bounds(d, cuts)
      g <- row_gibbs_cpp(Z, d$X, use_row, d$sp - 1L, d$S, t$parent, t$child, t$edge_length, t$sqrt_depth, d$prior, m$SP, m$SS, m$W,
                         r, d$ck - 1L, b$lo, b$hi, if (i == 1L) burn + sweeps else sweeps)
      if (g$ok) break
      V[i, ] <- f$v + 0.8 * (V[i, ] - f$v)
    }
    if (!g$ok) stop("The variances of these traits could not be drawn. Try fewer traits, or merge rare classes.", call. = FALSE)
    Z <- g$Z; use(i, m, cuts, Z, g$fit)
  }
  invisible()
}

# Rows with gaps, by pattern: the columns to fill, their mean given the rest of the
# row (rows x gaps) and the covariance that all these rows share.
.cl_gaps <- function(d, Z, fit, W) {
  lapply(Filter(function(r) anyNA(d$obs[r[1L], ]), .rm_patterns(d$obs)), function(r) {
    o <- which(!is.na(d$obs[r[1L], ])); h <- which(is.na(d$obs[r[1L], ]))
    mean <- fit[r, h, drop = FALSE]; cov <- W[h, h, drop = FALSE]
    if (length(o)) {
      B <- solve(W[o, o, drop = FALSE], W[o, h, drop = FALSE])
      mean <- mean + (Z[r, o, drop = FALSE] - fit[r, o, drop = FALSE]) %*% B; cov <- cov - W[h, o, drop = FALSE] %*% B
    }
    list(rows = r, h = h, mean = mean, cov = (cov + t(cov)) / 2)
  })
}
.cl_root <- function(S) { e <- eigen(S, symmetric = TRUE); e$vectors %*% (t(e$vectors) * sqrt(pmax(e$values, 0))) }

# Distributions of every cell at one state: mean and variance of the latent value
# given the rest of its row, and the probabilities of the classes. The "yes" of a step
# of an unordered trait gets the probability of its class: all steps before it "no". For
# gaps with two steps or more it comes from `S` draws of the row.
.cl_cells <- function(d, m, cuts, Z, fit, S = 400L) {
  n <- nrow(Z); K <- ncol(Z); mu <- va <- matrix(0, n, K); prob <- vector("list", K)
  for (k in seq_len(K)) {
    cd <- .cl_cond(Z, fit, m$W, k, seq_len(n)); mu[, k] <- cd$mean; va[, k] <- cd$var
    if (k %in% d$cls) {
      P <- stats::pnorm((rep(c(cuts[[k]], Inf), each = n) - cd$mean) / sqrt(cd$var)); dim(P) <- c(n, d$ncls[k])
      prob[[k]] <- P - cbind(0, P[, -ncol(P), drop = FALSE])
    }
  }
  for (gr in d$group) {
    left <- rep(1, n)
    for (k in gr) { q <- prob[[k]][, 2L]; prob[[k]] <- cbind(1 - left * q, left * q); left <- left * (1 - q) }
  }
  for (g in .cl_gaps(d, Z, fit, m$W)) {
    r <- g$rows; h <- g$h
    for (z in d$gate) {
      # (a size without its zero part, or a zero part whose size counts as measured: nothing to condition on)
      a <- match(z[1:2], h); if (anyNA(a)) next
      s <- sqrt(g$cov[a[1L], a[1L]]) * if (z[3L] == 2L) 1 else -1    # (not zero: the latent value above or below 0)
      x <- g$mean[, a[1L]] / s; c_s <- g$cov[a[2L], a[1L]] / s
      lam <- exp(stats::dnorm(x, log = TRUE) - stats::pnorm(x, log.p = TRUE))
      mu[r, z[2L]] <- g$mean[, a[2L]] + c_s * lam
      va[r, z[2L]] <- g$cov[a[2L], a[2L]] - c_s^2 * lam * (lam + x)
    }
    # (the first step is missing only where the class is)
    todo <- Filter(function(gr) length(gr) > 1L && gr[1L] %in% h, d$group)
    if (!length(todo)) next
    E <- matrix(stats::rnorm(S * length(h)), S) %*% .cl_root(g$cov)
    for (gr in todo) {
      left <- matrix(TRUE, length(r), S)                                            # rows x draws
      for (k in gr) {
        yes <- outer(g$mean[, match(k, h)], E[, match(k, h)], `+`) > 0
        q <- rowMeans(left & yes); prob[[k]][r, ] <- cbind(1 - q, q); left <- left & !yes
      }
    }
  }
  list(mean = mu, var = va, prob = prob)
}

# One completed table: the gaps of every row drawn together. Class columns come back as
# class numbers.
.cl_complete <- function(d, m, cuts, Z, fit) {
  out <- d$obs
  for (g in .cl_gaps(d, Z, fit, m$W)) {
    r <- g$rows; h <- g$h
    x <- g$mean + matrix(stats::rnorm(length(r) * length(h)), length(r)) %*% .cl_root(g$cov)
    for (j in seq_along(h)) {
      k <- h[j]
      out[r, k] <- if (k %in% d$cls) findInterval(x[, j], cuts[[k]], left.open = TRUE) + 1L else x[, j]
    }
  }
  out
}

# Mean, variance and class probabilities of every cell, averaged over the draws V.
# The size of a zero-heavy count is averaged over the cases where it is not zero.
.cl_average <- function(d, f, V) {
  acc <- NULL
  .cl_walk(d, f, V, use = function(i, m, cuts, Z, fit) {
    q <- .cl_cells(d, m, cuts, Z, fit, S = 200L)
    w <- matrix(1, nrow(Z), ncol(Z))
    for (z in d$gate) w[, z[2L]] <- ifelse(is.na(d$obs[, z[1L]]), q$prob[[z[1L]]][, z[3L]], 1)
    new <- list(w = w, m1 = w * q$mean, m2 = w * (q$mean^2 + q$var), prob = q$prob)
    acc <<- if (is.null(acc)) new else {
      list(w = acc$w + w, m1 = acc$m1 + new$m1, m2 = acc$m2 + new$m2,
           prob = Map(function(a, b) if (!is.null(a)) a + b, acc$prob, new$prob))
    }
  })
  w <- pmax(acc$w, 1e-12); mean <- acc$m1 / w
  list(mean = mean, var = pmax(acc$m2 / w - mean^2, 0),
       prob = lapply(acc$prob, function(P) if (!is.null(P)) P / nrow(V)))
}

# Parameters in the columns of the data.
.cl_wide <- function(d, f, nm) {
  p <- length(nm); m <- d$m; i <- seq_along(m)
  s <- ifelse(vapply(d$level[m], function(u) length(u) > 1L && u[1L] > u[2L], NA), -1, 1)   # turned classes
  wide <- function(M) { A <- matrix(0, p, p, dimnames = list(nm, nm)); A[m, m] <- M * tcrossprod(s); A }
  SP <- wide(f$mats$SP[i, i, drop = FALSE]); SS <- wide(f$mats$SS[i, i, drop = FALSE]); W <- wide(f$mats$W)
  B <- if (all(SS == 0)) W else SS
  mean <- stats::setNames(numeric(p), nm); mean[m] <- s * f$b[(i - 1L) * ncol(d$X) + 1L]
  list(Sigma_phy = SP, Sigma_res = B, lambda = stats::setNames(if (isTRUE(d$star)) rep(NA_real_, p) else diag(SP) / pmax(diag(SP) + diag(B), 1e-12), nm),
       mean = mean, prior = NULL, converged = f$converged,
       engine = list(L = matrix(0, 1L, p, dimnames = list(NULL, nm))))
}

# Without the columns that are not in the fit (`m`: those that are).
.cl_fitted <- function(par, m) {
  for (nm in c("Sigma_phy", "Sigma_res")) par[[nm]] <- par[[nm]][m, m, drop = FALSE]
  for (nm in c("lambda", "mean")) par[[nm]] <- par[[nm]][m]
  par
}

# The fit in the form of .fit_baseline_latent(), for impute(). `draws`: average over
# draws of the covariances (the fit that fills the table), else the best fit only.
.cl_baseline <- function(data, tree, splits = NULL, draws = FALSE) {
  seen <- data$X_scaled; if (!is.null(splits)) { seen[splits$val_idx] <- NA; seen[splits$test_idx] <- NA }
  if (is.null(splits)) .rt_enough(seen, data)
  data$X_scaled <- seen; fx <- .rt_fixed(seen, data)
  if (!is.null(fx)) { data$X_scaled <- fx$X; data$row_fixed <- fx$k }
  # (random numbers of their own, so that the result is the same in every call)
  withr::local_seed(as.integer(data$row_spec$seed %||% 1L))
  # (a fill and its interval are means over 500 draws. The quick draws do for that: in 12 tables of 60 and 200 species the
  # chains took three times as long, moved a fill by 0.03 SE, and left the errors and the widths of the intervals as they were)
  if (is.null(getOption("pigauto.class_draws"))) .local_precision("fast")
  d <- .cl_data(data, tree, tell = draws)
  ch <- NULL
  if (!length(d$cells)) {                       # (every class trait has one value only: numbers alone are left)
    r <- .rt_fill(data, d, draws); f <- r$f; ch <- r$ch; q <- list(mean = r$q$mu, var = r$q$var)
  } else if (draws) {
    # (500 sets: with 200 the probabilities still moved by 0.02 on average from seed to seed)
    run <- .cl_run(d, 500L); f <- run$f; ch <- run$ch; V <- ch$v
    if (!ch$ok) {
      warning("The draws of the variances did not settle, so probabilities, standard errors and intervals are less ",
              "sure. These data say too little about some variance; try fewer traits or covariates.", call. = FALSE)
    }
  } else {                                      # (the check fit: best values only)
    f <- .cl_fit(d); V <- matrix(f$v, 50L, f$mo$n, byrow = TRUE)
  }
  if (length(d$cells)) q <- .cl_average(d, f, V)

  p <- ncol(data$X_scaled); n <- nrow(d$obs); nm <- colnames(data$X_scaled)
  S <- length(data$species_names); sp <- d$sp_row; at <- match(seq_len(p), d$m)
  clip <- function(x) pmin(pmax(x, 1e-4), 1 - 1e-4)
  # P(yes) of a class column, also of one that is left out of the model
  yes <- function(k) {
    if (!is.na(at[k])) return(q$prob[[at[k]]][, match(2, d$level[[k]])])
    rep(if (length(d$level[[k]])) d$level[[k]][1L] - 1 else 0, n)
  }
  mu <- va <- matrix(0, n, p); row_se <- matrix(NA_real_, n, p); shift <- NULL
  for (tm in data$trait_map) {
    lc <- tm$latent_cols
    if (tm$type == "binary") mu[, lc] <- stats::qlogis(clip(yes(lc)))
    if (tm$type == "categorical") {
      st <- d$steps[[tm$name]]; P <- matrix(0, n, length(lc)); last <- st$order[length(st$order)]
      for (i in seq_along(st$share)) P[, st$order[i]] <- yes(lc[st$order[i]])
      P[, if (length(last)) last else 1L] <- 1 - rowSums(P); P <- pmax(P, 1e-4)
      mu[, lc] <- log(P / rowSums(P))
    }
    if (tm$type == "ordinal") {
      u <- d$level[[lc]]; K <- length(tm$levels); P <- matrix(0, n, K)
      if (!is.na(at[lc])) P[, u] <- q$prob[[at[lc]]] else P[, if (length(u)) u else 1L] <- 1
      # (the latent fill is the expected class number; the filled class is the median one,
      # as for one row per species)
      cls <- 1 + Reduce(`+`, lapply(seq_len(K - 1L), function(c) as.numeric(rowSums(P[, seq_len(c), drop = FALSE]) < 0.5 - 1e-9)))
      ev <- drop(P %*% seq_len(K))
      mu[, lc] <- (ev - 1 - tm$mean) / tm$sd
      va[, lc] <- pmax(drop(P %*% seq_len(K)^2) - ev^2, 0) / tm$sd^2
      row_se[, lc] <- sqrt(va[, lc])
      if (is.null(shift)) shift <- matrix(0, n, p)
      shift[, lc] <- (cls - ev) / tm$sd
    }
    if (tm$type == "zi_count") mu[, lc[1L]] <- stats::qlogis(clip(yes(lc[1L])))
    for (j in if (tm$type == "zi_count") lc[2L] else if (!tm$type %in% .cl_types) lc) {
      if (is.na(at[j])) { va[, j] <- 1; if (any(!is.na(seen[, j]))) mu[, j] <- mean(seen[, j], na.rm = TRUE); next }
      mu[, j] <- q$mean[, at[j]]; va[, j] <- q$var[, at[j]]; row_se[, j] <- sqrt(q$var[, at[j]])
    }
  }
  if (!is.null(fx)) {
    mu <- fx$spread(mu); va <- fx$spread(va); row_se <- fx$spread(row_se)
    if (!is.null(shift)) shift <- fx$spread(shift)
    # a gap in a species with a measured value gets that value, as in multi_impute() and .rt_baseline()
    # (a yes/no or unordered class is certain there already)
    known <- fx$spread(data$X_scaled)
    number <- unlist(lapply(data$trait_map, function(tm)
      if (tm$type %in% c("binary", "categorical")) NULL else if (tm$type == "zi_count") tm$latent_cols[2L] else tm$latent_cols))
    for (k in intersect(fx$k, number)) {
      r <- which(is.na(seen[, k]) & !is.na(known[, k]))
      mu[r, k] <- known[r, k]; va[r, k] <- 1e-8; row_se[r, k] <- 1e-4
      if (!is.null(shift)) shift[r, k] <- 0
    }
  }
  mean_sp <- function(M) matrix(rowsum(M, factor(sp, seq_len(S))) / pmax(tabulate(sp, S), 1), S)
  mu_sp <- mean_sp(mu); se <- sqrt(mean_sp(va))
  # (measured columns: the SE of the species value, as without classes)
  measured <- which(!is.na(at) & !seq_len(p) %in% d$m[d$cls]); D <- nrow(f$mats$W)
  for (j in measured) se[, j] <- if (j %in% fx$k) sqrt(va[match(seq_len(S), sp), j]) else
    sqrt(f$uv[at[j] + D * (at[j] - 1L), d$tip])
  W <- matrix(0, p, p); W[d$m, d$m] <- f$mats$W
  par <- .cl_wide(d, f, nm)
  if (isTRUE(data$composition)) par$species_cov <- matrix(0, S, p * p)            # (only .composition_latent() needs it)
  if (isTRUE(data$composition)) par$species_cov[, as.vector(outer(d$m, p * (d$m - 1L), `+`))] <- t(f$uv[, d$tip, drop = FALSE])
  dimnames(mu_sp) <- dimnames(se) <- list(data$species_names, nm); colnames(row_se) <- nm
  out <- list(mu = mu_sp, se = se, se_model = se, cols = seq_len(p), lambda = par$lambda, fit = if (isTRUE(data$composition)) par else .cl_fitted(par, d$m),
              kind = rep("measured", p), meas = measured, within = diag(W), row_W = W[measured, measured, drop = FALSE],
              latent_cols = seq_len(p), row_shift = unname(mu - mu_sp[sp, , drop = FALSE]),
              row_se = row_se, row_se_model = row_se, covariates = !is.null(data$covariates),
              row_model = if (draws) list(sampling = .rt_sampling(ch), species_slopes = FALSE, transformed = character(0)))
  out$row_class_shift <- shift
  out
}

# Filled latent tables for multi_impute(): `add()` gets each in the columns of the
# data, in the form that decode_from_latent() turns into values.
.cl_tables <- function(data, d, f, V, add) {
  back <- .cl_back(data, d)
  .cl_walk(d, f, V, function(i, m, cuts, Z, fit) add(back(.cl_complete(d, m, cuts, Z, fit))))
}

# From a completed table in the columns of the model to one in the columns of the data.
.cl_back <- function(data, d) {
  sure <- 1e3; base <- data$X_scaled; attr(base, "row_labels") <- NULL
  at <- match(seq_len(ncol(base)), d$m)
  function(C) {
    Y <- base
    # (class of column k as the data code it: 0/1 for yes/no, 1..K for ordered)
    value <- function(k) {
      if (!is.na(at[k])) return(if (at[k] %in% d$cls) d$level[[k]][C[, at[k]]] - 1 else C[, at[k]])
      rep(if (length(d$level[[k]])) d$level[[k]][1L] - 1 else 0, nrow(Y))
    }
    for (tm in data$trait_map) {
      if (tm$type == "categorical") {
        st <- d$steps[[tm$name]]; lc <- tm$latent_cols
        yes <- vapply(lc[st$order[seq_along(st$share)]], function(k) value(k) > 0.5, logical(nrow(Y)))
        Y[, lc] <- -sure; Y[cbind(seq_len(nrow(Y)), lc[.step_class(matrix(yes, nrow(Y)), st$order)])] <- sure
        next
      }
      for (j in seq_along(tm$latent_cols)) {
        k <- tm$latent_cols[j]
        Y[, k] <- if (tm$type == "binary" || (tm$type == "zi_count" && j == 1L)) {
          ifelse(value(k) > 0.5, sure, -sure)
        } else if (tm$type == "ordinal") {
          # (value() counts classes from 0 here)
          (value(k) - tm$mean) / tm$sd
        } else if (!is.na(at[k])) C[, at[k]] else 0
      }
    }
    Y
  }
}
