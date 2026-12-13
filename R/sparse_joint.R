# Takahashi recursion on the filled lower factor, in elimination order.
.ec_selected_diag <- function(chol_uu, n_unk, pos, block = 256L) {
  factor <- Matrix::expand(chol_uu)
  L <- factor$L
  rows <- L@i + 1L
  ptr <- L@p
  values <- L@x
  inverse <- numeric(length(rows))
  for (j in rev(seq_len(n_unk))) {
    first <- ptr[j] + 1L
    last <- ptr[j + 1L]
    stopifnot(rows[first] == j, values[first] > 0)
    diagonal <- 1 / values[first]^2
    if (last > first) {
      off <- (first + 1L):last
      neighbours <- rows[off]
      weights <- values[off] / values[first]
      # Later neighbours form a clique in the filled Cholesky graph.
      update <- numeric(length(off))
      for (k in seq_along(off)) {
        col <- neighbours[k]
        indices <- (ptr[col] + 1L):ptr[col + 1L]
        sub <- k:length(off)
        entries <- inverse[indices[match(neighbours[sub], rows[indices])]]
        update[k] <- update[k] + sum(entries * weights[sub])
        if (length(sub) > 1L) {
          update[sub[-1L]] <- update[sub[-1L]] + entries[-1L] * weights[k]
        }
      }
      inverse[off] <- -update
      diagonal <- diagonal + sum(weights * update)
    }
    inverse[first] <- diagonal
  }
  diag_values <- inverse[ptr[seq_len(n_unk)] + 1L]
  stopifnot(all(is.finite(diag_values)), all(diag_values > 0))
  as.numeric(Matrix::crossprod(factor$P, diag_values))[pos]
}

# Estimated-parameter joint conditional on the existing latent scale.
# Restrict the pilot to the single-pass, estimated-lambda, exact route.
.sparse_matrix_normal <- function(L, tree, lambda_cols, eps = 1e-8) {
  top <- .sparse_tree_topology(tree)
  stopifnot(identical(rownames(L), tree$tip.label), ncol(L) >= 2,
            length(lambda_cols) > 0, all(colSums(!is.na(L)) >= 10))
  # Adding eps*I rescales the covariance by 1+eps. The profiled
  # variance absorbs this constant, leaving the same REML optimum.
  profile <- function(j) {
    y <- L[, j]
    evaluate <- function(lambda) {
      .sparse_tree_gaussian_at(top, y, integer(), lambda / (1 + eps))
    }
    list(nll = function(lambda) -evaluate(lambda)$loglik,
         mu_at = function(lambda) evaluate(lambda)$mean)
  }
  caches <- lapply(seq_len(ncol(L)), profile)
  objective <- function(lambda) {
    sum(vapply(caches[lambda_cols], function(x) x$nll(lambda), 0))
  }
  common <- stats::optimize(objective, c(.01, .99))$minimum
  lambda <- rep(common, ncol(L))
  for (j in lambda_cols) {
    lambda[j] <- .pagel_lambda_from_cache(caches[[j]])$lambda_hat
  }
  means <- vapply(caches, function(x) x$mu_at(common), 0)
  H <- build_henderson_S_inv(transform_tree_pagel(top$tree, common),
                             tip_depths = top$sqrt_depth[seq_len(nrow(L))]^2)
  filled <- L
  variance <- matrix(0, nrow(L), ncol(L))
  # The production solver reuses the first precision at each rounded key.
  keys <- c(common, lambda)
  init_lambda <- keys[match(round(lambda, 3), round(keys, 3))]
  for (j in seq_len(ncol(L))) {
    missing <- which(is.na(L[, j]))
    if (!length(missing)) next
    prediction <- .sparse_tree_gaussian_at(top, L[, j], missing,
        init_lambda[j], total_var = stats::var(L[, j], na.rm = TRUE),
        mu = caches[[j]]$mu_at(lambda[j]))
    filled[missing, j] <- prediction$predicted
    variance[missing, j] <- prediction$variance
  }
  Sigma <- .mvn_ensure_pd(.mvn_sigma_kron_M(filled, variance, H), eps)
  centered <- sweep(L, 2, means, "-")
  result <- exact_conditional_mvn(centered, Sigma, H, eps = eps,
                                   max_cells = 2 * length(L), selected_inverse = TRUE)
  stopifnot(!is.null(result))
  list(anc_recon = sweep(result$mu, 2, means, "+"), anc_var = result$var,
       lambda_block = common, lambda_per_trait = lambda, pars = list(phylocov = Sigma))
}

.sparse_joint_fit <- function(traits, topology, rows, types) {
  if (length(types) < 2L || !any(types == "continuous")) {
    stop("Joint prediction needs at least two traits including a continuous trait.")
  }
  L <- as.matrix(traits[rows, names(types), drop = FALSE])
  rownames(L) <- topology$tree$tip.label
  binary <- which(types == "binary")
  if (any(!is.na(L) & !is.finite(L)) ||
      any(!stats::na.omit(as.vector(L[, binary, drop = FALSE])) %in% 0:1)) {
    stop("Use finite measurements and binary states coded as 0 or 1.")
  }
  if (any(colSums(!is.na(L)) < 10L) ||
      any(!is.finite(scale_sd <- apply(L, 2, stats::sd, na.rm = TRUE))) ||
      any(scale_sd <= 0)) {
    stop("Joint prediction needs at least 10 observations and variation per trait.")
  }
  center <- colMeans(L, na.rm = TRUE)
  L <- scale(L, center, scale_sd)
  model <- .tree_reml(L, topology)
  if (model$boundary) warning("Trait covariance reached a numerical bound. Check redundant traits.")
  prediction <- sweep(sweep(model$mu, 2, scale_sd, "*"), 2, center, "+")
  variance <- sweep(model$var, 2, scale_sd^2, "*")
  for (j in binary) {
    p <- .tree_binary_probability(model$mu[,j], model$var[,j], model$beta[j],
                                  model$Sigma[j,j], center[j])
    prediction[, j] <- p
    variance[, j] <- p * (1 - p)
  }
  list(predicted = prediction, variance = variance,
       parameters = list(lambda = model$lambda, Sigma = model$Sigma,
                         beta = model$beta, nll = model$nll, boundary = model$boundary,
                         evaluations = model$evaluations, method = "tree_REML"))
}
