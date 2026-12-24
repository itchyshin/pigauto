# Baseline from ONE latent multivariate normal for all trait types, with a
# tree part and a non-tree part (.joint_pmm_tree()). Each trait has its own
# tree signal. How each type enters:
#
#   continuous, count, proportion   latent value = the (transformed, z-scored)
#                                   measurement
#   yes/no                          threshold column, cut point 0, free mean
#   ordered classes                 threshold column, cut points from the class
#                                   frequencies (ordinal_thresholds()), free mean
#   3+ unordered classes            one threshold column per class (that class
#                                   against the rest); the columns are
#                                   correlated with each other and with every
#                                   other trait; probabilities are renormalised
#   zero-heavy count                yes/no column for "not zero" and a measured
#                                   column for the size (hidden when zero)
#   composition                     not in the model yet (keeps its own route)
#
# The latent scale of a threshold column is fixed by total variance 1.
# Returns NULL when nothing can be fitted; otherwise mu and se for the latent
# columns it covers (`cols`), in the conventions of fit_baseline().
.fit_baseline_latent <- function(data, tree, splits = NULL, start = NULL) {
  multi <- isTRUE(data$multi_obs)
  if (multi) {
    # Several rows per species: the model is for the species value; a row is
    # the species value plus within-species noise (see .latent_rows()).
    X <- data$X_scaled
    if (!is.null(splits)) { X[splits$val_idx] <- NA; X[splits$test_idx] <- NA }
    sp <- as.integer(data$obs_to_species)
    spp <- data$species_names
  } else {
    agg <- aggregate_to_species(data, splits = splits)
    X <- agg$X_species
    spp <- data$species_names %||% rownames(X)
    sp <- seq_len(nrow(X))
  }
  if (is.null(spp) || !all(spp %in% tree$tip.label)) return(NULL)
  if (length(tree$tip.label) > length(spp)) tree <- ape::keep.tip(tree, spp)
  n <- length(spp)
  if (!multi) rownames(X) <- spp

  col <- integer(0); kind <- character(0); cuts <- list(); owner <- list()
  counts <- list(); within <- numeric(0)
  L <- noise <- matrix(NA_real_, n, 0L)
  add <- function(j, values, kd, ct, tm, cnt = NULL, vw = 0, nz = NULL) {
    col <<- c(col, j); kind <<- c(kind, kd); cuts[length(cuts) + 1L] <<- list(ct)
    owner[[length(owner) + 1L]] <<- tm
    counts[length(counts) + 1L] <<- list(cnt); within <<- c(within, vw)
    L <<- cbind(L, values); noise <<- cbind(noise, if (is.null(nz)) rep(0, n) else nz)
  }
  measured <- function(j, tm) {
    r <- .latent_rows(X[, j], sp, n)
    v <- r$mean
    if (sum(!is.na(v)) >= 3L && isTRUE(stats::sd(v, na.rm = TRUE) > 0)) {
      add(j, v, "measured", NULL, tm, vw = r$within, nz = r$noise)
    }
  }
  # Threshold column from the class (1..C) of every row.
  classes <- function(j, cls, C, kd, ct, tm) {
    ok <- !is.na(cls)
    cnt <- matrix(0, n, C)
    tab <- table(factor(sp[ok], seq_len(n)), factor(cls[ok], seq_len(C)))
    cnt[] <- tab
    if (sum(rowSums(cnt) > 0) < 3L || sum(colSums(cnt) > 0) < 2L) return(invisible())
    has <- ifelse(rowSums(cnt) > 0, max.col(cnt, ties.method = "first"), NA_integer_)
    if (!multi) return(add(j, has, kd, ct, tm))
    # Rows of one species can differ, so a row is the species value plus
    # noise of variance 1 and the variance of the species value is fitted.
    add(j, has, kd, ct, tm, cnt = cnt, vw = 1)
  }
  for (tm in data$trait_map) {
    lc <- tm$latent_cols
    if (tm$type %in% c("continuous", "count", "proportion")) {
      measured(lc, tm)
    } else if (tm$type == "binary") {
      if (all(X[, lc] %in% c(0, 1, NA))) classes(lc, X[, lc] + 1L, 2L, "binary", 0, tm)
    } else if (tm$type == "ordinal") {
      k <- ordinal_class(X[, lc], tm)
      if (any(k$lower != k$upper, na.rm = TRUE)) next
      ct <- ordinal_thresholds(X[, lc], tm)
      if (is.null(ct)) next
      ct <- pmin(pmax(ct, -8), 8)
      ct <- cummax(ct) + 1e-6 * seq_along(ct)       # strictly increasing
      classes(lc, k$lower, length(tm$levels), "ordinal", ct, tm)
    } else if (tm$type == "categorical") {
      for (j in lc) {
        if (all(X[, j] %in% c(0, 1, NA))) classes(j, X[, j] + 1L, 2L, "class", 0, tm)
      }
    } else if (tm$type == "zi_count") {
      if (all(X[, lc[1]] %in% c(0, 1, NA))) {
        classes(lc[1], X[, lc[1]] + 1L, 2L, "binary", 0, tm)
      }
      measured(lc[2], tm)
    }
  }
  if (!length(col)) return(NULL)
  dimnames(L) <- list(spp, colnames(X)[col])
  # Covariances of an earlier fit of the same columns (the fit with held-out
  # cells hidden) as start values.
  if (!is.null(start) && !identical(colnames(start$Sigma_phy), colnames(L))) start <- NULL
  fit <- tryCatch(
    if (multi) {
      .joint_pmm_tree(L, tree, cuts = cuts, start = start, obs_noise = noise,
                      counts = counts, within = within)
    } else .joint_pmm_tree(L, tree, cuts = cuts, start = start),
    error = function(e) NULL)
  if (is.null(fit)) return(NULL)

  p <- ncol(X)
  mu <- se <- matrix(NA_real_, n, p, dimnames = list(spp, colnames(X)))
  done <- logical(p)
  clip <- function(q) pmin(pmax(q, 0.01), 0.99)
  for (i in seq_along(col)) {
    j <- col[i]; nm <- colnames(L)[i]
    if (kind[i] == "measured") {
      # With several rows per species: the species value, and the spread
      # of a further row around it.
      mu[, j] <- fit$mu[, i]; se[, j] <- sqrt(fit$var[, i] + within[i])
    } else if (kind[i] == "binary") {
      mu[, j] <- stats::qlogis(clip(fit$prob[[nm]][, 2L])); se[, j] <- 0
    } else if (kind[i] == "ordinal") {
      tm <- owner[[i]]
      cls <- findInterval(fit$mu[, i], fit$cuts[[i]]) + 1L
      if (!multi) { seen <- !is.na(L[, i]); cls[seen] <- L[seen, i] }
      mu[, j] <- (cls - 1 - tm$mean) / tm$sd; se[, j] <- 0
    }
    done[j] <- kind[i] != "class"
  }
  # Unordered classes: probability of each class against the rest, renormalised.
  for (tm in data$trait_map) {
    if (tm$type != "categorical") next
    lc <- tm$latent_cols
    here <- match(lc, col); here[kind[here] != "class"] <- NA
    if (all(is.na(here))) next
    probs <- vapply(here, function(i) {
      if (is.na(i)) rep(NA_real_, n) else fit$prob[[colnames(L)[i]]][, 2L]
    }, numeric(n))
    mu[, lc] <- decode_ovr_categorical(probs); se[, lc] <- 0
    done[lc] <- TRUE
  }
  lambda <- stats::setNames(rep(NA_real_, p), colnames(X))
  lambda[col] <- fit$lambda
  list(mu = mu, se = se, cols = which(done), lambda = lambda, fit = fit,
       latent_cols = col, kind = kind, within = within)
}

# Rows of one measured column to species: mean of the rows, the pooled
# within-species variance (rows around their species mean, over all species
# with two or more rows), and the variance of each mean.
.latent_rows <- function(v, sp, n) {
  ok <- !is.na(v)
  ni <- tabulate(sp[ok], n)
  m <- rep(NA_real_, n)
  if (any(ok)) {
    rs <- rowsum(v[ok], sp[ok])
    at <- as.integer(rownames(rs))
    m[at] <- rs[, 1L] / ni[at]
  }
  df <- sum(ok) - sum(ni > 0)
  vw <- if (df >= 1L) sum((v[ok] - m[sp[ok]])^2) / df else 0
  list(mean = m, within = vw, noise = ifelse(ni > 0, vw / pmax(ni, 1L), 0))
}

# Is the one-model route (version B) asked for and able to take this call?
# For now: no covariates, estimated tree signal.
.pigauto_two_part_ok <- function(data, lambda_mode, lambda_fixed, em_iterations) {
  identical(.pigauto_shift_opt("model"), "two_part") &&
    identical(lambda_mode[1L], "estimate") && is.null(lambda_fixed) &&
    !isTRUE(data$aggregated_rows) &&
    is.null(data$covariates) && isTRUE(as.integer(em_iterations) == 0L)
}

# Baseline under version B: the latent fit gives every column it covers.
# Columns it does not cover (a composition; a trait with too few measured
# values or one class only) get their one-trait route; only then is the
# older code run. Returns NULL when the latent fit cannot be made.
.fit_baseline_two_part <- function(data, tree, splits, core_args, auto = FALSE,
                                   start = NULL) {
  lat <- .fit_baseline_latent(data, tree, splits, start = start)
  if (is.null(lat) || !length(lat$cols)) return(NULL)
  p <- ncol(data$X_scaled)
  trait_names <- vapply(data$trait_map, function(tm) tm$name, character(1))
  covered <- vapply(data$trait_map, function(tm) all(tm$latent_cols %in% lat$cols), TRUE)
  if (length(lat$cols) < p) {
    out <- do.call(.fit_baseline_core, core_args)
    out$mu[, lat$cols] <- lat$mu[, lat$cols]
    out$se[, lat$cols] <- lat$se[, lat$cols]
    out$path[covered] <- "two_part"
    out$predict_method_by_trait[covered] <- "exact"
    attributes(out$lambda_per_trait)[c("lambda_block", "lambda_by_route")] <- NULL
  } else {
    out <- list(mu = lat$mu, se = lat$se,
                path = stats::setNames(rep("two_part", length(trait_names)), trait_names),
                lambda_per_trait = stats::setNames(rep(1, p), colnames(data$X_scaled)),
                lambda_block = NA_real_, lambda_mode = "estimate",
                discrete_lambda = core_args$discrete_lambda[1L],
                predict_method_by_trait = stats::setNames(rep("exact", length(trait_names)),
                                                          trait_names))
  }
  known <- lat$latent_cols
  out$lambda_per_trait[known] <- lat$lambda[known]
  out$lambda_block <- NA_real_
  out$predict_method_used <- if (auto) "auto" else "exact"
  if (auto) {
    # No route is chosen, so every held-out cell is free for calibration.
    out$score_val_idx <- if (is.null(splits)) integer(0) else splits$val_idx
    out$route_val_n <- stats::setNames(integer(length(trait_names)), trait_names)
    out$score_val_n <- stats::setNames(integer(length(trait_names)), trait_names)
  }
  attr(out$predict_method_by_trait, "two_part_start") <-
    lat$fit[c("Sigma_phy", "Sigma_res")]
  out$joint_model <- "two_part"
  out$joint_latent <- lat$fit[c("Sigma_phy", "Sigma_res", "lambda", "mean", "cov_keep",
                                "converged", "n_outer")]
  out
}
