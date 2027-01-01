# Compositions (`multi_proportion`) in the joint model for all traits.
#
# preprocess_traits() gives a composition of K parts K columns: centred
# log-ratios (CLR), each z-scored. Their values add to zero in every row, so
# only K - 1 of them are free. In the joint model a composition is therefore
# K - 1 measured columns: the CLR values (not z-scored) on orthonormal axes,
# so an isometric log-ratio. The axes are the principal axes of the measured
# rows. They depend on the data only, so the order of the parts changes
# nothing, and the columns are uncorrelated over all rows, so no pair of them
# needs a prior of its own. Everything else is linear: K z-scored values =
# A x (K - 1 columns), with A = axes / SD of each part.
# With several rows per species each column is also divided by its SD (`s`), because the prior on the
# effects of covariates in that model is for columns with SD 1.

# The prepared data with each composition replaced by its columns, or NULL when
# no composition can enter (fewer than 3 measured rows, or rows all equal; the
# older one-column route then fills it). `splits`: cells to hide, before
# the axes are worked out, so that hidden rows have no say in them.
.composition_in <- function(data, splits = NULL) {
  X <- data$X_scaled
  if (!is.null(splits)) { X[splits$val_idx] <- NA; X[splits$test_idx] <- NA }
  map <- list()
  for (tm in data$trait_map) {
    if (!identical(tm$type, "multi_proportion")) next
    lc <- tm$latent_cols
    dev <- sweep(X[, lc, drop = FALSE], 2L, tm$sd, "*")     # CLR minus its mean
    all_rows <- dev[stats::complete.cases(dev), , drop = FALSE]
    if (nrow(all_rows) < 3L) next
    mid <- if (is.null(splits)) 0 * tm$sd else colMeans(all_rows)      # (zero when no row is hidden)
    if (!is.null(splits)) all_rows <- sweep(all_rows, 2L, mid)
    e <- eigen(crossprod(all_rows) / nrow(all_rows), symmetric = TRUE)
    # (the floor: parts that never differ leave rounding, not variation)
    r <- min(sum(e$values > max(1e-10 * sum(e$values), 1e-12)), length(lc) - 1L)
    if (r < 1L) next
    V <- e$vectors[, seq_len(r), drop = FALSE]
    # (a sign for each axis that does not depend on the order of the parts)
    V <- sweep(V, 2L, ifelse(colSums((all_rows %*% V)^3) < 0, -1, 1), "*")
    s <- if (isTRUE(data$multi_obs)) sqrt(e$values[seq_len(r)]) else rep(1, r)
    map[[as.character(lc[1L])]] <- list(name = tm$name, cols = lc, V = V, s = s, A = sweep(V / tm$sd, 2L, s, "*"),
                                        off = drop(mid - V %*% crossprod(V, mid)) / tm$sd,   # (mean in the directions left out)
                                        sd = tm$sd, parts = tm$input_cols %||% tm$levels)
  }
  if (!length(map)) return(NULL)
  values <- list(); trait_map <- list(); names_new <- character(0); at <- 0L
  for (tm in data$trait_map) {
    lc <- tm$latent_cols
    m <- map[[as.character(lc[1L])]]
    if (is.null(m)) {
      values[[length(values) + 1L]] <- X[, lc, drop = FALSE]
      names_new <- c(names_new, colnames(X)[lc])
      tm$latent_cols <- at + seq_along(lc)
      trait_map[[length(trait_map) + 1L]] <- tm
      map[[paste0("keep", lc[1L])]] <- list(cols = lc, new = tm$latent_cols)
      at <- at + length(lc)
    } else {
      r <- ncol(m$V)
      values[[length(values) + 1L]] <- sweep(sweep(X[, lc, drop = FALSE], 2L, m$sd, "*") %*% m$V, 2L, m$s, "/")
      names_new <- c(names_new, paste0(m$name, ":", seq_len(r)))
      for (a in seq_len(r)) {
        trait_map[[length(trait_map) + 1L]] <- list(
          name = m$name, type = "continuous", latent_cols = at + a, mean = 0, sd = 1,
          log_transform = FALSE, composition = lc[1L])
      }
      map[[as.character(lc[1L])]]$new <- at + seq_len(r)
      at <- at + r
    }
  }
  Z <- do.call(cbind, values)
  dimnames(Z) <- list(rownames(X), make.unique(names_new))
  attr(Z, "row_labels") <- attr(data$X_scaled, "row_labels")
  new <- data
  new$X_scaled <- Z; new$trait_map <- trait_map; new$composition <- TRUE
  list(data = new, map = map, p = ncol(X), names = colnames(X))
}

# Values in the joint model's columns (rows x columns) back to the columns of
# the data. Linear, so it serves fills, shifts and draws alike.
.composition_back <- function(M, cm) {
  if (is.null(M)) return(NULL)
  out <- matrix(NA_real_, nrow(M), cm$p, dimnames = list(rownames(M), cm$names))
  for (m in cm$map) {
    out[, m$cols] <- if (is.null(m$V)) M[, m$new, drop = FALSE] else M[, m$new, drop = FALSE] %*% t(m$A)
  }
  out
}

# SEs in the columns of the data. For a part of a composition the SE comes from
# the SEs of its K - 1 columns (`se`, with every term of the variance) and
# their correlations, taken from `C`: per row of `se` the covariance of the
# columns of each composition (a list in the order of `cm$map`, each
# rows x r^2).
.composition_se <- function(se, cm, C) {
  if (is.null(se)) return(NULL)
  out <- matrix(NA_real_, nrow(se), cm$p, dimnames = list(rownames(se), cm$names))
  for (k in names(cm$map)) {
    m <- cm$map[[k]]
    if (is.null(m$V)) { out[, m$cols] <- se[, m$new]; next }
    r <- length(m$new); s <- se[, m$new, drop = FALSE]
    d <- sqrt(pmax(C[[k]][, (seq_len(r) - 1L) * r + seq_len(r), drop = FALSE], 0))
    R <- C[[k]] / (d[, rep(seq_len(r), r), drop = FALSE] * d[, rep(seq_len(r), each = r), drop = FALSE])
    R[!is.finite(R)] <- 0
    R[, (seq_len(r) - 1L) * r + seq_len(r)] <- 1
    for (j in seq_along(m$cols)) {
      g <- sweep(s, 2L, m$A[j, ], "*")
      v <- rowSums(g[, rep(seq_len(r), r), drop = FALSE] * g[, rep(seq_len(r), each = r), drop = FALSE] * R)
      out[, m$cols[j]] <- sqrt(pmax(v, 0))
    }
  }
  out
}

# Tree share of each part: of the variance of its value on the z scale.
.composition_lambda <- function(lambda, fit, cm) {
  out <- stats::setNames(rep(NA_real_, cm$p), cm$names)
  # (`lambda` and the covariances are named by the columns of the joint model)
  new_names <- colnames(cm$data$X_scaled)
  for (m in cm$map) {
    nm <- new_names[m$new]
    if (is.null(m$V)) { out[m$cols] <- lambda[nm]; next }
    if (!all(nm %in% rownames(fit$Sigma_phy))) next
    a <- rowSums((m$A %*% fit$Sigma_phy[nm, nm, drop = FALSE]) * m$A)
    b <- rowSums((m$A %*% fit$Sigma_res[nm, nm, drop = FALSE]) * m$A)
    out[m$cols] <- a / pmax(a + b, 1e-300)
  }
  out
}

# For print() and `$posterior$params`: one tree share per part in place of one
# per column of the joint model.
.composition_params <- function(params, fit, cm) {
  if (is.null(cm)) return(params)
  lam <- .composition_lambda(params$lambda, fit, cm)
  for (m in cm$map) if (!is.null(m$V)) names(lam)[m$cols] <- m$parts
  params$lambda <- lam[!is.na(lam)]
  params
}

# .fit_baseline_latent() for data with compositions: the fit on the columns of
# the joint model, with every per-column result taken back to the columns of
# the data. `fit` stays in the columns of the joint model.
.composition_latent <- function(cm, tree, fits, covariances, for_draws) {
  data <- cm$data
  lat <- .fit_baseline_latent(data, tree, NULL, fits, covariances, for_draws)
  if (is.null(lat)) return(NULL)
  comps <- Filter(function(k) !is.null(cm$map[[k]]$V), names(cm$map))
  n_sp <- nrow(lat$mu); q <- ncol(lat$fit$Sigma_phy)
  # Position of each column in the fit; NA: the fit does not have it.
  at <- function(m) match(m$new, lat$latent_cols)
  inside <- vapply(comps, function(k) !anyNA(at(cm$map[[k]])) && all(cm$map[[k]]$new %in% lat$cols), NA)
  # (without the covariances between the columns there are no SEs for the parts)
  if (is.null(lat$fit$species_cov)) inside[] <- FALSE
  multi <- isTRUE(data$multi_obs)
  sp <- if (multi) as.integer(data$obs_to_species)
  C_species <- C_row <- list()
  for (k in comps) {
    i <- at(cm$map[[k]]); r <- length(cm$map[[k]]$new)
    if (!inside[[k]]) {
      C_species[[k]] <- matrix(0, n_sp, r * r)
      if (multi) C_row[[k]] <- matrix(0, length(sp), r * r)
      next
    }
    C <- lat$fit$species_cov[, rep(i, r) + q * (rep(i, each = r) - 1L), drop = FALSE]
    if (!multi) { C_species[[k]] <- C; next }
    # Several rows per species: a row is the species value plus its own part,
    # whose covariance within a row is W.
    w <- match(i, lat$meas)
    W <- if (is.null(lat$row_W)) diag(lat$within[i], r) else lat$row_W[w, w, drop = FALSE]
    C_species[[k]] <- sweep(C, 2L, as.vector(W), "+")
    # In a row where the composition is missing, the other measured traits of
    # that row say something about its own part.
    Cr <- C_species[[k]][sp, , drop = FALSE]
    if (!is.null(lat$row_W)) {
      cols <- lat$latent_cols[lat$meas]
      seen <- !is.na(data$X_scaled[, cols, drop = FALSE])
      gone <- which(rowSums(seen[, w, drop = FALSE]) == 0L & rowSums(seen) > 0L)
      for (rw in gone) {
        o <- which(seen[rw, ])
        less <- lat$row_W[w, o, drop = FALSE] %*% solve(lat$row_W[o, o, drop = FALSE], lat$row_W[o, w, drop = FALSE])
        Cr[rw, ] <- Cr[rw, ] - as.vector(less)
      }
    }
    C_row[[k]] <- Cr
  }
  back <- function(M) .composition_back(M, cm)
  out <- lat
  out$mu <- back(lat$mu)
  for (m in cm$map) if (!is.null(m$V) && any(m$off != 0)) out$mu[, m$cols] <- sweep(out$mu[, m$cols, drop = FALSE], 2L, m$off, "+")
  out$se <- .composition_se(lat$se, cm, C_species)
  out$se_model <- .composition_se(lat$se_model, cm, C_species)
  dimnames(out$mu) <- dimnames(out$se) <- dimnames(out$se_model) <- list(rownames(lat$mu), cm$names)
  if (multi) {
    out$row_se <- .composition_se(lat$row_se, cm, C_row)
    out$row_se_model <- .composition_se(lat$row_se_model, cm, C_row)
  }
  if (!is.null(lat$row_shift)) out$row_shift <- unname(back(lat$row_shift))
  for (part in c("class_shift", "row_class_shift")) if (!is.null(lat[[part]])) {
    out[[part]] <- back(lat[[part]])
    out[[part]][is.na(out[[part]])] <- 0
  }
  cols <- known <- integer(0); kind <- character(0)
  for (k in names(cm$map)) {
    m <- cm$map[[k]]
    if (is.null(m$V)) {
      cols <- c(cols, m$cols[m$new %in% lat$cols])
      i <- match(m$new, lat$latent_cols)
      known <- c(known, m$cols[!is.na(i)]); kind <- c(kind, lat$kind[i[!is.na(i)]])
    } else if (inside[[k]]) {
      cols <- c(cols, m$cols); known <- c(known, m$cols); kind <- c(kind, rep("measured", length(m$cols)))
    }
  }
  o <- order(known)
  out$cols <- sort(cols); out$latent_cols <- known[o]; out$kind <- kind[o]
  # (the older route fills the columns that are not covered)
  lambda <- stats::setNames(rep(NA_real_, ncol(data$X_scaled)), colnames(data$X_scaled))
  lambda[lat$latent_cols] <- lat$lambda[lat$latent_cols]
  out$lambda <- .composition_lambda(lambda, lat$fit, cm)
  out$within <- out$meas <- out$row_W <- NULL
  out
}
