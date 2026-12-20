# Two traits with X complete and Y partially observed. At fixed lambda,
# restricted likelihood factors into X and Y|X, with one intercept each.
# The score at identity equals df I minus the centred GLS cross-product.
# Tree passes supply the scatter and log determinants without a tip matrix.
.sparse_profile_at <- function(lambda, x, pairs, top) {
  evaluate <- function(z) {
    tree_reml_cpp(z, diag(ncol(z)), top$parent, top$child, top$edge_length,
                  top$sqrt_depth, lambda, FALSE)
  }
  dx <- nrow(x) - 1L
  dy <- sum(is.finite(pairs[, 2])) - 1L
  marginal <- evaluate(x)
  joint <- evaluate(pairs)
  sx <- dx - marginal$grad[1, 1]
  G <- dy * diag(2) - (joint$grad + t(joint$grad)) / 2
  .joint_profile_stats(dx, dy, sx, G, marginal$nll, joint$nll)
}

# Both backends supply identity-covariance likelihoods and GLS scatter.
.joint_profile_stats <- function(dx, dy, sx, G, marginal_nll, joint_nll) {
  if (!is.finite(sx) || sx <= 0 || any(!is.finite(G)) ||
      G[1, 1] <= 0 || rcond(G) < 1e-10) {
    stop("REML profile needs identifiable covariance and predictor variation among observed pairs.")
  }
  slope <- G[1, 2] / G[1, 1]
  vx <- sx / dx
  ve <- (G[2, 2] - slope * G[1, 2]) / dy
  if (!is.finite(ve) || ve <= 0) stop("REML profile has singular residual variance.")

  # At identity each observed-pair trait has the same determinant term.
  nll <- marginal_nll + .5 * (dx * (log(vx) + 1) - sx) +
    .5 * (joint_nll - .5 * sum(diag(G)) + dy * (log(ve) + 1))
  # The conditional information is diagonal at the fitted slope.
  c(nll = nll, log_x = .5 * log(vx), slope = slope, log_error = .5 * log(ve),
    info_x = 2 * dx, info_slope = G[1, 1] / ve, info_error = 2 * dy)
}

# Gauss-Legendre integration against d-lambda on each nonempty interval.
.sparse_profile_nodes <- function(a, b, n) {
  if (a == b) return(NULL)
  if (n > 32L) {
    mid <- (a + b) / 2
    return(rbind(.sparse_profile_nodes(a, mid, n / 2),
                 .sparse_profile_nodes(mid, b, n / 2)))
  }
  j <- seq_len(n - 1L)
  M <- matrix(0, n, n)
  M[cbind(j, j + 1L)] <- j / sqrt(4 * j^2 - 1)
  e <- eigen(M + t(M), symmetric = TRUE)
  cbind(lambda = a + (b - a) * (e$values + 1) / 2,
        weight = (b - a) * e$vectors[1, ]^2)
}

.sparse_profile_fit <- function(y, top, dense = NULL) {
  # Internal order Y, X. Only the predictor is copied to the full X fit.
  x <- y[, 2, drop = FALSE]
  pairs <- y[, 2:1, drop = FALSE]
  pairs[is.na(y[, 1]), 1] <- NA_real_
  at <- if (is.null(dense)) {
    function(l) .sparse_profile_at(l, x, pairs, top)
  } else {
    function(l) .profile_dense_at(l, x, pairs, dense)
  }
  objective <- function(l) unname(at(l)[1])
  grid <- c(.0001, seq(.1, .9, .1), .95, .98, .99, .995, .999, .9999)
  v <- vapply(grid, objective, numeric(1))
  if (any(!is.finite(v)) || diff(range(v)) < 1e-8) {
    stop("REML profile cannot identify lambda on this tree.")
  }
  # Separate basins at sampled maxima of the negative log likelihood.
  # In each basin resolve a possibly narrow mode, including boundary modes.
  peaks <- which(diff(sign(diff(v))) < 0) + 1L
  cuts <- c(1L, peaks, length(grid))
  regions <- lapply(seq_len(length(cuts) - 1L), function(i) {
    lo <- cuts[i]
    hi <- cuts[i + 1L]
    j <- lo - 1L + which.min(v[lo:hi])
    peak <- stats::optimize(objective, c(grid[max(lo, j - 1L)],
                                        grid[min(hi, j + 1L)]), tol = 1e-7)
    mode <- if (v[j] < peak$objective) grid[j] else peak$minimum
    best <- min(v[j], peak$objective)
    # Split at a 28 log-likelihood drop, retaining both tails.
    split_at <- function(bound) {
      if (objective(bound) <= best + 28) return(bound)
      stats::uniroot(function(l) objective(l) - best - 28,
                     sort(c(mode, bound)), tol = 1e-7)$root
    }
    list(best = best, mode = mode, lo = grid[lo], hi = grid[hi],
         left = split_at(grid[lo]), right = split_at(grid[hi]))
  })
  region <- regions[[which.min(vapply(regions, function(r) r$best, numeric(1)))]]
  best <- region$best
  mode <- region$mode
  integrate_grid <- function(n) {
    nodes <- do.call(rbind, lapply(regions, function(r) {
      rbind(.sparse_profile_nodes(r$lo, r$left, n / 4),
            .sparse_profile_nodes(r$left, r$mode, n / 2),
            .sparse_profile_nodes(r$mode, r$right, n / 2),
            .sparse_profile_nodes(r$right, r$hi, n / 4))
    }))
    lambda <- nodes[, 1]
    V <- vapply(lambda, at, numeric(7))
    if (any(!is.finite(V)) || any(V[5:7, ] <= 0) || min(V[1, ]) < best - 1e-5) {
      stop("REML profile mode or conditional curvature was unreliable.")
    }
    w <- exp(min(V[1, ]) - V[1, ]) * nodes[, 2]
    w <- w / sum(w)
    if (any(!is.finite(w))) stop("REML profile grid failed to resolve lambda.")
    moments <- colSums(cbind(lambda, lambda^2, V[2, ], V[3, ], V[4, ],
                              V[3, ]^2 + 1 / V[6, ]) * w)
    list(lambda = lambda, weight = w, params = V, moments = moments)
  }
  coarse <- integrate_grid(32L)
  # Refine narrow endpoint peaks before rejecting an unresolved grid.
  for (n in c(64L, 128L, 256L, 512L, 1024L)) {
    fine <- integrate_grid(n)
    error <- max(abs(coarse$moments - fine$moments))
    resolved <- is.finite(error) && error <= 1e-6 && 1 / sum(fine$weight^2) >= 3
    if (resolved) break
    coarse <- fine
  }
  if (!resolved) stop("REML profile grid did not stabilize.")
  fine$diagnostics <- list(lambda_mode = mode, lambda_mean = unname(fine$moments[1]),
                           at_bound = mode %in% c(.0001, .9999),
                           grid_error = error, nodes = length(fine$lambda),
                           regions = length(regions))
  fine
}

.sparse_profile_draws <- function(y, binary, top, m, ix, classic = FALSE) {
  incomplete <- which(colSums(is.na(y)) > 0)
  if (classic && (ncol(y) != 2L || any(binary) || length(incomplete) != 1L)) {
    stop("Classic profile requires two continuous traits, one incomplete response ",
         "and a predictor observed on every tree tip.")
  }
  if (ncol(y) %in% 3:5 && !any(binary) && length(incomplete) == ncol(y)) {
    return(.sparse_profile_continuous(y, top, m, ix))
  }
  if (ncol(y) != 2L || length(incomplete) != 1L || binary[incomplete]) {
    stop("reml_profile requires 3-5 partially observed continuous traits or exactly two traits: one incomplete continuous response ",
         "and one predictor observed on every tree tip.")
  }
  order <- c(incomplete, 3L - incomplete)
  z <- y[, order, drop = FALSE]
  if (binary[order[2]]) z[, 2] <- scale(z[, 2])
  dense <- if (classic) .profile_dense_R(top)
  fit <- .sparse_profile_fit(z, top, dense)
  idx <- sample.int(length(fit$lambda), m, replace = TRUE, prob = fit$weight)
  params <- fit$params[2:4, idx, drop = FALSE] +
    matrix(stats::rnorm(3L * m), 3L) / sqrt(fit$params[5:7, idx, drop = FALSE])
  draws <- vector("list", m)
  for (i in seq_len(m)) {
    vx <- exp(2 * params[1, i])
    b <- params[2, i]
    ve <- exp(2 * params[3, i])
    S <- matrix(c(ve + b^2 * vx, b * vx, b * vx, vx), 2L)
    if (any(!is.finite(S)) || rcond(S) < 1e-10) {
      stop("Ill-conditioned REML profile covariance at draw ", i, ".")
    }
    lambda <- fit$lambda[idx[i]]
    sim <- .sparse_simulate(top, S, lambda)
    d <- if (classic) .profile_dense_adjust(z, dense, lambda, b, sim) else
      .sparse_adjust(z, top, S, lambda, sim)
    if (any(!is.finite(d))) stop("Non-finite REML profile draw ", i, ".")
    draws[[i]] <- d[ix, order, drop = FALSE]
  }
  list(draws = draws, diagnostics = fit$diagnostics)
}
