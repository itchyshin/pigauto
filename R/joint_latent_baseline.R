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
# Covariates (always fully measured): a numeric covariate is a further
# measured column of the same normal, with its own tree and non-tree
# covariance with every trait; the columns of a factor go into the mean of
# every trait, and so do all covariates when there are many for the number
# of species (see .latent_covariates()). With several rows per species a covariate is split in its
# species mean (handled as above) and the deviation of a row from that mean;
# the slope on the deviation is the pooled within-species slope of each
# measured trait, and it moves the fill of a row (`row_shift`).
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
  cv <- .latent_covariates(data, sp, n)
  row_shift <- NULL
  measured <- function(j, tm) {
    r <- .latent_rows(X[, j], sp, n, dev = cv$dev)
    v <- r$mean
    if (sum(!is.na(v)) >= 3L && isTRUE(stats::sd(v, na.rm = TRUE) > 0)) {
      add(j, v, "measured", NULL, tm, vw = r$within, nz = r$noise)
      if (!is.null(r$slope)) {
        if (is.null(row_shift)) row_shift <<- matrix(0, nrow(X), ncol(X))
        row_shift[, j] <<- drop(cv$dev %*% r$slope)
      }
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
  cv <- .latent_covariates(data, sp, n, K = length(col))
  nm_l <- colnames(X)[col]
  for (h in seq_len(NCOL(cv$columns))) {
    add(NA_integer_, cv$columns[, h], "cov", NULL, NULL)
    nm_l <- c(nm_l, paste0("cov:", colnames(cv$columns)[h]))
  }
  design <- cv$design
  if (!is.null(design)) rownames(design) <- spp
  dimnames(L) <- list(spp, nm_l)
  # Covariances of an earlier fit of the same columns (the fit with held-out
  # cells hidden) as start values.
  if (!is.null(start) && !identical(colnames(start$Sigma_phy), colnames(L))) start <- NULL
  # `start$keep` (out-of-fold means): with threshold traits a new search takes
  # most of the time of a call, so the covariances are used as they are.
  # They were fitted with the fold, which makes its errors a little small
  # (coverage 0 to 1 point lower). Measured traits alone are fitted anew.
  keep <- isTRUE(start$keep) && !all(vapply(cuts, is.null, TRUE))
  iter_max <- if (keep) 0L else 500L
  # The class columns of one unordered trait are tied to each other by
  # construction, so their pairs stay out of the prior of the correlations.
  grp <- rep(NA_integer_, length(kind))
  for (i in which(kind == "class")) grp[i] <- owner[[i]]$latent_cols[1L]
  fit <- tryCatch(
    if (multi) {
      .joint_pmm_tree(L, tree, cuts = cuts, start = start, iter_max = iter_max, obs_noise = noise,
                      counts = counts, within = within, design = design,
                      prior_group = grp)
    } else .joint_pmm_tree(L, tree, cuts = cuts, start = start, iter_max = iter_max, design = design,
                           prior_group = grp),
    error = function(e) NULL)
  if (is.null(fit)) return(NULL)

  p <- ncol(X)
  mu <- se <- matrix(NA_real_, n, p, dimnames = list(spp, colnames(X)))
  done <- logical(p)
  # Probabilities stay inside (0, 1) for the logit and log scales, without
  # the 1% floor of the older routes, which gave rare classes too much.
  clip <- function(q) pmin(pmax(q, 1e-4), 1 - 1e-4)
  for (i in which(kind != "cov")) {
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
    probs[is.na(probs)] <- 0
    probs <- pmax(probs, 1e-4)
    mu[, lc] <- log(probs / rowSums(probs)); se[, lc] <- 0
    done[lc] <- TRUE
  }
  lambda <- stats::setNames(rep(NA_real_, p), colnames(X))
  lambda[col[kind != "cov"]] <- fit$lambda[kind != "cov"]
  list(mu = mu, se = se, cols = which(done), lambda = lambda, fit = fit,
       latent_cols = col[kind != "cov"], kind = kind, within = within,
       row_shift = row_shift, covariates = !is.null(data$covariates))
}

# Rows of one measured column to species: mean of the rows, the pooled
# within-species variance (rows around their species mean, over all species
# with two or more rows), and the variance of each mean.
# dev: deviations of the covariates of each row from their species mean.
# Then the pooled within-species slope on them is taken out: the species
# mean is the value at the species' mean covariates, and the within-species
# variance is what the slope leaves.
.latent_rows <- function(v, sp, n, dev = NULL) {
  ok <- !is.na(v)
  ni <- tabulate(sp[ok], n)
  m <- rep(NA_real_, n)
  if (any(ok)) {
    rs <- rowsum(v[ok], sp[ok])
    at <- as.integer(rownames(rs))
    m[at] <- rs[, 1L] / ni[at]
  }
  df <- sum(ok) - sum(ni > 0)
  res <- v[ok] - m[sp[ok]]
  slope <- NULL
  if (!is.null(dev) && df > ncol(dev)) {
    Z <- dev[ok, , drop = FALSE]
    zbar <- matrix(0, n, ncol(Z))
    zs <- rowsum(Z, sp[ok]); at <- as.integer(rownames(zs))
    zbar[at, ] <- zs / ni[at]
    Zc <- Z - zbar[sp[ok], , drop = FALSE]
    use <- which(colSums(Zc^2) > 1e-10)
    b <- if (length(use)) tryCatch(
      solve(crossprod(Zc[, use, drop = FALSE]), crossprod(Zc[, use, drop = FALSE], res)),
      error = function(e) NULL)
    if (!is.null(b) && all(is.finite(b))) {
      slope <- numeric(ncol(Z)); slope[use] <- b
      res <- res - drop(Zc %*% slope)
      m <- m - drop(zbar %*% slope)
      df <- df - length(use)
    }
  }
  vw <- if (df >= 1L) sum(res^2) / df else 0
  list(mean = m, within = vw, noise = ifelse(ni > 0, vw / pmax(ni, 1L), 0),
       slope = slope)
}

# Covariates for the latent fit: species means of the numeric covariates as
# further columns, the columns of factors as a design for the means (made
# full rank with the column of ones), and, with several rows per species,
# the deviations of each row from its species mean.
.latent_covariates <- function(data, sp, n, K = 0L) {
  C <- data$covariates
  if (is.null(C)) return(list(columns = NULL, design = NULL, dev = NULL))
  C <- as.matrix(C)
  mean_sp <- rowsum(C, sp) / tabulate(sp, n)
  mean_sp <- mean_sp[order(as.integer(rownames(mean_sp))), , drop = FALSE]
  dev <- C - mean_sp[sp, , drop = FALSE]
  dev <- dev[, colSums(dev^2) > 1e-10, drop = FALSE]
  is_factor <- is.na(data$cov_means %||% rep(0, ncol(C)))
  # Many covariates for the number of species: as columns they would add
  # more covariance parameters than the data can carry, so all go into the
  # mean. (pigauto.joint_cov_route = "a" or "b" forces one route; for study.)
  route <- getOption("pigauto.joint_cov_route", "auto")
  q <- K + sum(!is_factor)
  if (identical(route, "a") || (identical(route, "auto") && q * (q + 1) > n / 2)) {
    is_factor[] <- TRUE
  }
  varies <- apply(mean_sp, 2L, stats::sd) > 1e-8
  columns <- mean_sp[, !is_factor & varies, drop = FALSE]
  design <- mean_sp[, is_factor & varies, drop = FALSE]
  if (ncol(design)) {
    q <- qr(cbind(1, design))
    keep <- q$pivot[seq_len(q$rank)]
    design <- design[, setdiff(keep, 1L) - 1L, drop = FALSE]
  }
  list(columns = if (ncol(columns)) columns, design = if (ncol(design)) design,
       dev = if (ncol(dev)) dev)
}

# Is the one-model route (version B) asked for and able to take this call?
# For now: estimated tree signal.
.pigauto_two_part_ok <- function(data, lambda_mode, lambda_fixed, em_iterations) {
  identical(.pigauto_shift_opt("model"), "two_part") &&
    identical(lambda_mode[1L], "estimate") && is.null(lambda_fixed) &&
    !isTRUE(data$aggregated_rows) && isTRUE(as.integer(em_iterations) == 0L)
}

# Baseline under version B: the latent fit gives every column it covers.
# Columns it does not cover (a composition; a trait with too few measured
# values or one class only) get their one-trait route; only then is the
# older code run. Returns NULL when the latent fit cannot be made.
.fit_baseline_two_part <- function(data, tree, splits, core_args, auto = FALSE,
                                   start = NULL) {
  lat <- .fit_baseline_latent(data, tree, splits, start = start)
  if (is.null(lat) || !length(lat$cols)) return(NULL)
  # Said once per table: the fit on all measured cells follows the one with
  # the check cells held out and starts from it (`start`).
  first <- is.null(start)
  if (!isTRUE(lat$fit$converged) && (first || isTRUE(start$converged))) {
    warning("The joint model for all traits did not fully converge. The filled ",
            "values come from its last step; check them, or try fewer traits.",
            call. = FALSE)
  }
  p <- ncol(data$X_scaled)
  trait_names <- vapply(data$trait_map, function(tm) tm$name, character(1))
  covered <- vapply(data$trait_map, function(tm) all(tm$latent_cols %in% lat$cols), TRUE)
  if (first && !all(covered)) {
    warning("Not in the joint model for all traits (a composition, one class only, ",
            "or too few measured values), so filled one trait at a time: ",
            paste0("'", trait_names[!covered], "'", collapse = ", "), ".", call. = FALSE)
  }
  if (length(lat$cols) < p) {
    out <- do.call(.fit_baseline_core, core_args)
    out$mu[, lat$cols] <- lat$mu[, lat$cols]
    out$se[, lat$cols] <- lat$se[, lat$cols]
    out$path[covered] <- "two_part"
    if (lat$covariates) out$covariates_used[lat$cols] <- TRUE
    out$predict_method_by_trait[covered] <- "exact"
    attributes(out$lambda_per_trait)[c("lambda_block", "lambda_by_route")] <- NULL
  } else {
    out <- list(mu = lat$mu, se = lat$se,
                path = stats::setNames(rep("two_part", length(trait_names)), trait_names),
                lambda_per_trait = stats::setNames(rep(1, p), colnames(data$X_scaled)),
                lambda_block = NA_real_, lambda_mode = "estimate",
                discrete_lambda = core_args$discrete_lambda[1L],
                predict_method_by_trait = stats::setNames(rep("exact", length(trait_names)),
                                                          trait_names),
                covariates_used = if (lat$covariates) rep(TRUE, p))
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
    lat$fit[c("Sigma_phy", "Sigma_res", "converged")]
  out$row_shift <- lat$row_shift
  out$joint_model <- "two_part"
  out$joint_latent <- lat$fit[c("Sigma_phy", "Sigma_res", "lambda", "mean", "prior",
                                "converged", "n_outer", "n_iter", "score")]
  out$joint_latent$traits_not_in_model <- unname(trait_names[!covered])
  out
}
