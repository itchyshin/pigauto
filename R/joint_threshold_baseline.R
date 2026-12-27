#' Share of 1s to expect in further rows of each species
#'
#' `y` holds 0/1 values, `sp` the species of each row. The rows of a species are
#' taken as draws from its own share, and the shares as draws from a beta
#' distribution around the overall share. How alike rows of one species are
#' (`rho`, 0 to 1) is learned from species with several rows, by averaging over
#' a grid of values with equal prior weight. A species with one row therefore
#' does not get a share of 0 or 1 unless rows of the same species always agree.
#' @noRd
.pigauto_species_share <- function(y, sp, n_species) {
  ok <- !is.na(y)
  n <- tabulate(sp[ok], n_species)
  k <- tabulate(sp[ok & y > 0.5], n_species)
  out <- rep(NA_real_, n_species)
  seen <- n > 0L
  if (!any(seen)) return(out)
  n <- n[seen]; k <- k[seen]
  overall <- mean(k / n)
  if (overall <= 0 || overall >= 1) {
    out[seen] <- overall
    return(out)
  }
  rho <- seq(0.01, 0.99, by = 0.02)
  size <- 1 / rho - 1
  ll <- vapply(size, function(s) {
    sum(lbeta(k + s * overall, n - k + s * (1 - overall)) -
          lbeta(s * overall, s * (1 - overall)))
  }, numeric(1))
  w <- exp(ll - max(ll)); w <- w / sum(w)
  out[seen] <- vapply(seq_along(n), function(i) {
    sum(w * (k[i] + size * overall) / (n[i] + size))
  }, numeric(1))
  out
}

#' TRUE unless options(pigauto.binary_decode = "probit") asks for the rule used
#' before version 0.13.0
#' @noRd
.pigauto_indicator_decode <- function() {
  identical(getOption("pigauto.binary_decode", "indicator"), "indicator")
}

#' Aggregate a multi-obs X_scaled matrix to species-level with per-type semantics
#'
#' For multi-obs pigauto_data, the Level-C helpers need species-level input.
#' Collapses obs rows per species using the appropriate aggregator per trait
#' type: mean for continuous-family, share of the rows for binary/ZI-gate and
#' categorical. Under the rule used before 0.13.0 these become the most frequent
#' class; a species whose rows tie then keeps equal shares for the tied classes
#' (0.5, or 1/m for m classes), so the order of the levels does not decide. Single-obs data passes through unchanged.
#'
#' Splits are masked in obs space first, then re-derived in species space:
#' a species cell is held-out iff any of its obs cells was held-out.
#'
#' @param data pigauto_data (single- or multi-obs).
#' @param splits optional output of make_missing_splits (obs-level).
#' @return list(X_species, splits_species, species_names, is_proportion_col,
#'   own_share).
#' @keywords internal
#' @noRd
aggregate_to_species <- function(data, splits = NULL, soft_aggregate = FALSE) {
  if (!isTRUE(data$multi_obs)) {
    # Single-obs: still need to apply split masking to match prior behaviour
    # of build_liability_matrix(), which masked val/test cells up front.
    X_single <- data$X_scaled
    if (!is.null(splits)) {
      X_single[splits$val_idx]  <- NA
      X_single[splits$test_idx] <- NA
    }
    return(list(X_species        = X_single,
                splits_species   = splits,
                species_names    = data$species_names %||% rownames(data$X_scaled),
                is_proportion_col = rep(FALSE, ncol(X_single))))
  }

  trait_map <- data$trait_map
  X         <- data$X_scaled
  n_obs     <- data$n_obs
  n_species <- data$n_species
  spp       <- data$species_names
  obs_to_sp <- data$obs_to_species

  # Apply split mask first (in obs space) so aggregation propagates NA correctly
  obs_original <- !is.na(X)
  if (!is.null(splits)) {
    X[splits$val_idx]  <- NA
    X[splits$test_idx] <- NA
  }

  # Per-column trait-type map (zi_count expands: gate=binary, mag=continuous)
  type_by_col <- rep(NA_character_, ncol(X))
  for (tm in trait_map) {
    if (tm$type == "zi_count") {
      type_by_col[tm$latent_cols[1]] <- "binary"
      type_by_col[tm$latent_cols[2]] <- "continuous"
    } else {
      type_by_col[tm$latent_cols] <- tm$type
    }
  }

  X_species <- matrix(NA_real_, nrow = n_species, ncol = ncol(X),
                      dimnames = list(spp, colnames(X)))

  is_proportion_col <- rep(FALSE, ncol(X))

  if (length(obs_to_sp) != nrow(X)) {
    if (!is.null(data$obs_species) && length(data$obs_species) == nrow(X)) {
      obs_to_sp <- match(data$obs_species, spp)
    } else {
      obs_to_sp <- match(rownames(X), spp)
    }
  }
  obs_to_sp <- as.integer(obs_to_sp)
  if (length(obs_to_sp) != nrow(X)) {
    stop("Observation-to-species index length (", length(obs_to_sp),
         ") does not match latent rows (", nrow(X), ").", call. = FALSE)
  }

  for (j in seq_len(ncol(X))) {
    tp <- type_by_col[j]
    # Mean by species without tapply(): NA groups and length mismatches
    # previously died with "arguments must have same length" (#205).
    sp_vals <- rep(NA_real_, n_species)
    for (s in seq_len(n_species)) {
      v <- X[which(obs_to_sp == s), j]
      v <- v[!is.na(v)]
      if (length(v)) sp_vals[s] <- mean(v)
    }
    if (tp == "binary") {
      if (soft_aggregate) {
        X_species[, j] <- unname(sp_vals)  # keep proportion
        is_proportion_col[j] <- TRUE
      } else {
        X_species[, j] <- ifelse(is.na(sp_vals), NA_real_,
                                  ifelse(abs(sp_vals - 0.5) < 1e-9, 0.5,
                                         as.numeric(sp_vals > 0.5)))
      }
    } else {
      X_species[, j] <- unname(sp_vals)
    }
  }

  # Several rows per species (#379): the raw shares predict other species, and
  # `own_share` replaces the prediction for the species' own missing rows, see
  # decode_binary_liability(). Soft mode and the earlier rule skip this.
  use_share <- !soft_aggregate && .pigauto_indicator_decode()
  own_share <- NULL
  if (use_share) {
    own_share <- matrix(NA_real_, n_species, ncol(X), dimnames = dimnames(X_species))
    for (j in which(type_by_col %in% c("binary", "categorical"))) {
      own_share[, j] <- .pigauto_species_share(X[, j], obs_to_sp, n_species)
      for (s in seq_len(n_species)) {
        v <- X[which(obs_to_sp == s), j]
        v <- v[!is.na(v)]
        if (length(v)) X_species[s, j] <- sum(v) / length(v)
      }
    }
    for (tm in trait_map) {
      if (tm$type != "categorical") next
      k_cols <- tm$latent_cols
      own_share[, k_cols] <- own_share[, k_cols, drop = FALSE] /
        rowSums(own_share[, k_cols, drop = FALSE], na.rm = TRUE)
    }
  }

  # Re-enforce one-hot for categorical via argmax (or preserve proportions in soft mode)
  for (tm in trait_map) {
    if (tm$type != "categorical") next
    k_cols <- tm$latent_cols
    if (soft_aggregate) {
      for (kc in k_cols) is_proportion_col[kc] <- TRUE
      next  # preserve proportions
    }
    if (use_share) next
    for (s in seq_len(n_species)) {
      props <- X_species[s, k_cols]
      if (all(is.na(props))) next
      # Tied classes have equal counts, but their means can differ in the last
      # digit, depending on the order of the rows.
      top <- !is.na(props) & props > max(props, na.rm = TRUE) - 1e-9
      X_species[s, k_cols] <- top / sum(top)
    }
  }

  # Re-derive splits in species space
  splits_species <- NULL
  if (!is.null(splits)) {
    sp_originally_observed <- matrix(FALSE, nrow = n_species, ncol = ncol(X))
    for (s in seq_len(n_species)) {
      rows <- which(obs_to_sp == s)
      sp_originally_observed[s, ] <- apply(obs_original[rows, , drop = FALSE], 2, any)
    }
    sp_held  <- sp_originally_observed & is.na(X_species)
    held_lin <- which(sp_held)
    n_val  <- length(splits$val_idx)
    n_test <- length(splits$test_idx)
    if (length(held_lin) > 0L && (n_val + n_test) > 0L) {
      n_val_sp <- round(length(held_lin) * n_val / (n_val + n_test))
      val_sp  <- held_lin[seq_len(n_val_sp)]
      test_sp <- held_lin[setdiff(seq_along(held_lin), seq_len(n_val_sp))]
    } else {
      val_sp  <- integer(0)
      test_sp <- integer(0)
    }
    mask_species <- !is.na(X_species)
    splits_species <- list(val_idx  = val_sp,
                           test_idx = test_sp,
                           mask     = mask_species)
  }

  list(X_species        = X_species,
       splits_species   = splits_species,
       species_names    = spp,
       is_proportion_col = is_proportion_col,
       own_share         = own_share)
}

#' Assemble liability-scale input matrix for the threshold-model joint baseline
#'
#' For each trait type:
#'   - continuous/count/ordinal/proportion: pass through the z-scored latent value
#'     directly (it IS the liability on the preprocessed scale).
#'   - binary: apply truncated-Gaussian E-step with a vague N(0,1) prior so
#'     observed y=1 cells get a positive posterior mean and y=0 cells a
#'     negative one.
#'   - zi_count gate: handled as binary (col 1 of the zi_count latent pair).
#'
#' Cells that are missing (NA in X_scaled) or held out by `splits` are set to
#' NA so Rphylopars marginalises over them.
#'
#' Categorical traits handled separately by fit_ovr_categorical_fits().
#' Skipped here — not included in the joint liability matrix.
#'
#' multi_proportion columns are also skipped — they have the same
#' rank-(K-1) phylopars instability as categorical K-col groups.
#'
#' Multi-obs datasets are aggregated to species-level via
#' `aggregate_to_species()` at the entry point; downstream logic is
#' single-obs from there on.
#'
#' @param data pigauto_data from preprocess_traits.
#' @param splits output of make_missing_splits() or NULL.
#' @return list(X_liab, liab_cols, liab_types, class_map) where X_liab is
#'   n_species x length(liab_cols), liab_cols is the integer index into the
#'   full p_latent space, and liab_types is a character vector aligned with
#'   liab_cols.
#' @keywords internal
#' @noRd
build_liability_matrix <- function(data, splits = NULL, soft_aggregate = FALSE,
                                   sd_prior_vec = NULL,
                                   mu_prior_mat = NULL,
                                   sd_prior_mat = NULL) {
  trait_map <- data$trait_map
  # Prior lookup precedence (highest first):
  #   1. mu_prior_mat / sd_prior_mat (Phase 7, per-cell, n x K_liab)
  #   2. sd_prior_vec (Phase 6, per-column, length K_liab)
  #   3. NULL default — plug-in N(0, 1) byte-identical to v0.9.1.
  use_mat <- !is.null(mu_prior_mat) || !is.null(sd_prior_mat)
  mu_i_j_lookup <- function(i, j) {
    if (!is.null(mu_prior_mat)) mu_prior_mat[i, j] else 0
  }
  sd_i_j_lookup <- function(i, j) {
    if (!is.null(sd_prior_mat)) return(sd_prior_mat[i, j])
    if (!is.null(sd_prior_vec)) return(sd_prior_vec[j])
    1
  }
  # Collapse multi-obs to species level (no-op for single-obs). Splits are
  # masked internally in obs space before aggregation, so no separate
  # masking step is needed below.
  agg    <- aggregate_to_species(data, splits = splits, soft_aggregate = soft_aggregate)
  X      <- agg$X_species
  splits <- agg$splits_species
  n      <- nrow(X)

  # is_proportion_col: TRUE for cols where the aggregated value is a proportion
  # (soft binary or soft categorical), not a hard 0/1 or one-hot.
  is_prop <- agg$is_proportion_col
  own_share <- agg$own_share %||% data$own_share
  if (!is.null(own_share)) own_share <- unname(own_share)
  # Overlay explicit proportion_cols if present on data (used by OVR path)
  if (!is.null(data$proportion_cols)) {
    is_prop[data$proportion_cols] <- TRUE
  }

  liab_cols  <- integer(0)
  liab_types <- character(0)
  liab_tms   <- list()
  for (tm in trait_map) {
    if (tm$type %in% c("continuous", "count", "ordinal", "proportion")) {
      liab_cols  <- c(liab_cols, tm$latent_cols)
      liab_types <- c(liab_types, tm$type)
      liab_tms   <- c(liab_tms, list(tm))
    } else if (tm$type == "binary") {
      liab_cols  <- c(liab_cols, tm$latent_cols)
      liab_types <- c(liab_types, "binary")
      liab_tms   <- c(liab_tms, list(tm))
    } else if (tm$type == "zi_count") {
      # Phase 5: ZI gate col joins the joint as a binary-like liability.
      # The magnitude col (col 2) is already in bm_cols at the caller side.
      liab_cols  <- c(liab_cols, tm$latent_cols[1])
      liab_types <- c(liab_types, "binary")         # treat as binary for E-step
      liab_tms   <- c(liab_tms, list(list(type = "binary")))
    }
    # Categorical traits handled separately by fit_ovr_categorical_fits().
    # Skip here — do not include categorical cols in the joint liability
    # matrix.
    # multi_proportion: also skipped (same phylopars rank-(K-1) instability
    # as categorical K-col groups).
  }

  X_liab <- matrix(NA_real_, nrow = n, ncol = length(liab_cols))
  colnames(X_liab) <- colnames(X)[liab_cols]
  rownames(X_liab) <- rownames(X)

  liab_thresholds <- vector("list", length(liab_cols))
  # Liability given to an observed 0 and to an observed 1, per binary column:
  # what decode_binary_liability() needs to undo the encoding. NA when every
  # cell has its own prior (Phase 7), and with several rows per species unless
  # `own_share` is there for the species' own rows (#379).
  class_map <- matrix(NA_real_, 2L, length(liab_cols),
                      dimnames = list(c("m0", "m1"), colnames(X_liab)))

  for (j in seq_along(liab_cols)) {
    col_idx <- liab_cols[j]
    tp      <- liab_types[j]
    tm_j    <- liab_tms[[j]]
    src_col <- X[, col_idx]

    if (tp == "binary") {
      many_rows <- isTRUE(data$multi_obs) || isTRUE(data$aggregated_rows)
      if (!use_mat && (!many_rows || !is.null(own_share))) {
        sd_j <- sd_i_j_lookup(1L, j)
        class_map[, j] <- c(estep_liability_binary(0L, 0, sd_j)$mean,
                            estep_liability_binary(1L, 0, sd_j)$mean)
      }
      # Observed value is either hard 0/1 (hard aggregation or single-obs) or
      # a species-level proportion in [0,1] (soft aggregation for multi-obs, or
      # a tie under hard aggregation). Dispatch to soft E-step for proportions.
      for (i in seq_len(n)) {
        v <- src_col[i]
        if (is.na(v)) next
        mu_i <- mu_i_j_lookup(i, j); sd_i <- sd_i_j_lookup(i, j)
        if (is_prop[col_idx] || (v > 0 && v < 1)) {
          post <- estep_liability_binary_soft(p = as.numeric(v),
                                               mu_prior = mu_i, sd_prior = sd_i)
        } else {
          post <- estep_liability(tm_j, observed = v,
                                   mu_prior = mu_i, sd_prior = sd_i)
        }
        X_liab[i, j] <- post$mean
      }

    } else if (tp == "ordinal") {
      # Ordinal: interval-truncated Gaussian E-step via the dispatcher.
      # estep_liability() handles z-score roundtrip internally.
      tm_j$thresholds <- ordinal_thresholds(src_col, tm_j)
      liab_thresholds[j] <- list(tm_j$thresholds)
      for (i in seq_len(n)) {
        v <- src_col[i]
        if (is.na(v)) next
        mu_i <- mu_i_j_lookup(i, j); sd_i <- sd_i_j_lookup(i, j)
        post <- estep_liability(tm_j, observed = v,
                                  mu_prior = mu_i, sd_prior = sd_i)
        X_liab[i, j] <- post$mean
      }

    } else {
      # Continuous-family (continuous/count/proportion): pass through
      X_liab[, j] <- src_col
    }
  }

  list(X_liab = X_liab, liab_cols = liab_cols, liab_types = liab_types,
       liab_thresholds = liab_thresholds,
       class_map = class_map,
       own_share = own_share)
}

# Cut-points of an ordinal trait on the N(0, 1) liability scale: the normal
# quantiles of the cumulative class frequencies in `z`, the z-scored classes
# left after masking held-out cells. Fixed cut-points (0.5, 1.5, ...) gave the
# classes unequal prior probabilities, so reversing the levels changed the
# filled classes. A class with no observations gets an interval of width zero
# and is never filled in.
# @noRd
ordinal_thresholds <- function(z, tm) {
  K <- length(tm$levels)
  z <- z[!is.na(z)]
  if (!length(z)) return(NULL)
  k <- ordinal_class(z, tm)
  n_k <- tabulate(k$lower, K) + tabulate(k$upper, K)
  # Each cut-point uses the smaller tail, so reversed levels give exactly
  # mirrored values.
  below <- cumsum(n_k)[-K] / sum(n_k)
  above <- rev(cumsum(rev(n_k)))[-1L] / sum(n_k)
  ifelse(below <= above, stats::qnorm(below), -stats::qnorm(above))
}

#' Fit a joint MVN BM on liability-scale columns (Phase 3)
#'
#' Runs `build_liability_matrix()` then fits the joint Sigma via
#' `fit_joint_solver()` (R/joint_mvn_solver.R; in-house by default, or
#' Rphylopars when `joint_solver = "rphylopars"`).
#' Returns raw liability-scale posterior. Decoding to per-type output scale
#' happens upstream in the caller / in `fit_baseline()` glue.
#'
#' @inheritParams fit_joint_mvn_baseline
#' @param joint_solver character, `"inhouse"` (default) or `"rphylopars"`.
#'   See `fit_joint_solver()` in R/joint_mvn_solver.R.
#' @param joint_refine_iter integer, default `0L`. See `fit_joint_solver()`
#'   in R/joint_mvn_solver.R.
#' @param lambda_mode character, `"fixed_1"` (default) or `"estimate"`.
#'   S4: continuous-family columns of `liab_types` (continuous, count,
#'   proportion -- NOT ordinal, which enters this matrix as a liability
#'   posterior via `estep_liability_ordinal()`, not the z-scored numeric,
#'   and NOT binary) get their own Pagel's lambda under `"estimate"` via
#'   `fit_joint_solver()`'s `lambda_cols`. Binary and ordinal liability
#'   columns always stay at lambda = 1 (section 7 B iii cut). `"cv"` /
#'   `"bayes"` have no joint analogue; callers must translate those to
#'   `"fixed_1"` before calling this function (see `fit_baseline.R`).
#' @param lambda_fixed optional named numeric vector (names = latent column
#'   names) giving a fixed lambda per continuous-family column, overriding
#'   `lambda_mode` entirely (spec 4.5 predict-time rebuild).
#' @return list(mu_liab, se_liab, liab_cols, liab_types, lambda_per_trait_fit,
#'   lambda_block); `lambda_per_trait_fit` is named by `colnames(X_fit)`
#'   (i.e. `colnames(X_liab)[fit_cols]`), NULL when no fit ran.
#' @keywords internal
#' @noRd
fit_joint_threshold_baseline <- function(data, tree, splits, graph = NULL,
                                        soft_aggregate = FALSE,
                                        sd_prior_vec = NULL,
                                        mu_prior_mat = NULL,
                                        sd_prior_mat = NULL,
                                        joint_solver = "inhouse",
                       predict_method = "exact",
                                        joint_refine_iter = 0L,
                                        lambda_mode = "fixed_1",
                                        lambda_fixed = NULL,
                                        predict_method_explicit = NULL,
                                        discrete_lambda = "estimate") {
  if (is.null(predict_method_explicit)) {
    predict_method_explicit <- !missing(predict_method)
  }
  discrete_lambda <- match.arg(discrete_lambda, c("estimate", "fixed_1"))
  stopifnot(joint_mvn_available())

  built <- build_liability_matrix(data, splits = splits,
                                  soft_aggregate = soft_aggregate,
                                  sd_prior_vec = sd_prior_vec,
                                  mu_prior_mat = mu_prior_mat,
                                  sd_prior_mat = sd_prior_mat)
  X_liab     <- built$X_liab
  liab_cols  <- built$liab_cols
  liab_types <- built$liab_types

  spp <- if (!is.null(data$species_names)) data$species_names else rownames(data$X_scaled)

  # Phylopars needs >= 2 non-NA observations per column; treat anything fewer
  # the same as all-NA: excluded from the fit, left as NA in the output.
  has_obs <- apply(X_liab, 2, function(col) sum(!is.na(col)) >= 2L)
  fit_cols <- which(has_obs)

  n_species  <- nrow(X_liab)
  n_all_cols <- ncol(X_liab)
  mu_liab    <- matrix(NA_real_, nrow = n_species, ncol = n_all_cols,
                        dimnames = list(spp, colnames(X_liab)))
  se_liab    <- matrix(NA_real_, nrow = n_species, ncol = n_all_cols,
                        dimnames = list(spp, colnames(X_liab)))

  phylopars_fit <- NULL
  lambda_per_trait_fit <- NULL
  lambda_block <- NA_real_
  if (length(fit_cols) >= 1L) {
    X_fit <- X_liab[, fit_cols, drop = FALSE]
    rownames(X_fit) <- spp

    # S4: which of X_fit's OWN columns (not the full liab_cols space) are
    # continuous-family and therefore eligible for their own lambda_k.
    # liab_types[fit_cols] is aligned with X_fit's columns 1:length(fit_cols).
    lambda_family_idx <- which(liab_types[fit_cols] %in%
                                  c("continuous", "count", "proportion"))
    # discrete_lambda = "estimate" (default) also estimates Pagel's lambda on
    # the binary / ordinal liability columns (and the synthetic one-vs-rest
    # binary column of each categorical trait). Under the threshold model the
    # liability evolves under lambda, so a weak-signal trait shrinks toward
    # its overall prevalence rather than copying close relatives.
    # "fixed_1" holds them at lambda = 1 (the section 7 B iii cut of D-278,
    # the behaviour before this argument existed).
    discrete_idx <- if (identical(discrete_lambda, "estimate")) {
      which(liab_types[fit_cols] %in% c("binary", "ordinal"))
    } else {
      integer(0)
    }
    if (!is.null(lambda_fixed)) {
      # Columns missing from `lambda_fixed` default to lambda = 1, per the
      # documented contract on `fit_baseline()`'s `lambda_fixed` argument
      # (Rose review, 2026-09-23: this used to leave those entries NA and
      # error downstream instead of defaulting to 1). S4 fix (root cause
      # A, docs/dev-log/exact-default/S4-fixes-report.md): look up EVERY
      # X_fit column by name (not just the continuous-family
      # `lambda_family_idx` subset) -- under predict_method = "exact",
      # discrete liability columns can legitimately carry lambda_block
      # (not 1) in a previous fit's own $lambda_per_trait (see
      # .mvn_resolve_lambda()'s exact-route exception), and forcing them
      # back to 1 here would desynchronise a lambda_fixed rebuild from the
      # fit it was replaying. A discrete column absent from `lambda_fixed`
      # follows `discrete_lambda`.
      # (an ordinal trait that got its per-column fill reports lambda = 1)
      joint_lambda <- attr(lambda_fixed, "joint_lambda")
      lam_vals <- unname(lambda_fixed[colnames(X_fit)])
      back <- which(lam_vals == 1 & is.finite(joint_lambda[colnames(X_fit)]))
      lam_vals[back] <- joint_lambda[colnames(X_fit)[back]]
      free <- intersect(discrete_idx, which(is.na(lam_vals)))
      if (length(free)) {
        lam_vals[free] <- .mvn_resolve_lambda(
          "estimate", X_fit[, free, drop = FALSE], phylo_cor_matrix(tree)[spp, spp],
          seq_along(free))$lambda_vec
      }
      lam_vals[is.na(lam_vals)] <- 1.0
      lam_arg <- lam_vals
      # Carry the original fit's lambda_block through the name-subset,
      # which drops custom attributes -- see R/joint_mvn_solver.R's
      # .mvn_resolve_lambda() numeric-vector branch.
      lb_fixed <- attr(lambda_fixed, "lambda_block")
      if (!is.null(lb_fixed) && is.finite(lb_fixed)) {
        attr(lam_arg, "lambda_block") <- lb_fixed
      }
      lam_cols_arg <- NULL   # full vector supplied; lambda_cols unused
    } else if (identical(lambda_mode, "estimate") || length(discrete_idx)) {
      lam_arg <- "estimate"
      lam_cols_arg <- sort(unique(c(
        if (identical(lambda_mode, "estimate")) lambda_family_idx,
        discrete_idx)))
    } else {
      lam_arg <- "fixed_1"
      lam_cols_arg <- NULL
    }

    # Dispatch to the in-house solver (default; no external dependency) or
    # to Rphylopars when joint_solver = "rphylopars" (with fallback to
    # in-house on failure). Output contract matches phylopars'
    # $anc_recon / $anc_var / $pars$phylocov on the fields pigauto
    # consumes -- the in-house solver was built to match it.
    fit <- fit_joint_solver(L = X_fit, tree = tree, joint_solver = joint_solver,
                            predict_method = predict_method,
                            joint_refine_iter = joint_refine_iter,
                            lambda = lam_arg, lambda_cols = lam_cols_arg,
                            hold_one = is.null(lambda_fixed) && !identical(lambda_mode, "estimate") && length(lambda_family_idx) > 0L,
                            predict_method_explicit = predict_method_explicit)

    tip_rows <- match(spp, rownames(fit$anc_recon))
    mu_fit   <- fit$anc_recon[tip_rows, , drop = FALSE]
    se_fit   <- sqrt(fit$anc_var[tip_rows, , drop = FALSE])

    # Validate shape
    if (ncol(mu_fit) != length(fit_cols)) {
      stop("fit_joint_threshold_baseline: in-house solver returned ",
           ncol(mu_fit), " columns but ", length(fit_cols),
           " were passed. Column alignment would be ambiguous.",
           call. = FALSE)
    }

    mu_liab[, fit_cols] <- mu_fit
    se_liab[, fit_cols] <- se_fit
    phylopars_fit <- fit
    if (!is.null(fit$lambda_per_trait)) {
      # fit$lambda_per_trait is a scalar NA_real_ on the rphylopars path
      # (fit_joint_solver() does not read phylopars' own lambda back in
      # this slice); broadcast to length(fit_cols) so every X_fit column
      # gets one entry, honestly reporting "not tracked" as NA.
      lambda_per_trait_fit <- fit$lambda_per_trait
      if (length(lambda_per_trait_fit) != ncol(X_fit)) {
        lambda_per_trait_fit <- rep(lambda_per_trait_fit[1], ncol(X_fit))
      }
      names(lambda_per_trait_fit) <- colnames(X_fit)
    }
    if (!is.null(fit$lambda_block)) lambda_block <- fit$lambda_block
  }

  # phylopars_fit and fit_cols_idx are additive fields used by Phase 6 EM to
  # extract the per-column BM rate for the next iteration's prior. Existing
  # callers that don't look for them are unaffected.
  list(mu_liab      = mu_liab,
       se_liab      = se_liab,
       liab_cols    = liab_cols,
       liab_types   = liab_types,
       liab_thresholds = built$liab_thresholds,
       class_map    = built$class_map,
       own_share    = built$own_share,
       phylopars_fit = phylopars_fit,
       fit_cols_idx = fit_cols,
       lambda_per_trait_fit = lambda_per_trait_fit,
       lambda_block = lambda_block,
       predict_method_used = if (!is.null(phylopars_fit)) {
         phylopars_fit$predict_method_used %||% NA_character_
       } else {
         NA_character_
       })
}

#' Decode liability-scale posterior to logit(P(y=1)) for binary traits
#'
#' Given posterior N(mu_liab, se_liab^2) for a latent liability L and the
#' threshold model y = 1 iff L > 0, the marginal probability is
#'   P(y=1) = pnorm(mu_liab / sqrt(1 + se_liab^2)).
#' We return the logit of this clipped between 0.01 and 0.99 so downstream code
#' (GNN blending, BCE loss) stays numerically stable. Matches the clip used
#' by the label-propagation path in `fit_baseline()`.
#'
#' That rule cannot leave about 0.21 to 0.79, and is centred at 0.5 whatever
#' the class frequency is (issue 379). An observed 0 enters the fit as m0 =
#' -0.80 and an observed 1 as m1 = 0.80, both taken as exact, so mu_liab lies
#' between them (roughly) and se_liab only pulls the result further to 0.5.
#' The encoded column is a linear copy of the 0/1 data, so
#' (mu_liab - m0) / (m1 - m0) is the fit's best linear prediction of the 0/1
#' value itself. That is what `"indicator"`, the default, returns when
#' `class_map` is known. `options(pigauto.binary_decode = "probit")` gives the
#' earlier rule. `"indicator"` gains nothing from `calibrate_probabilities = TRUE`, which made it a
#' little worse in the issue 379 comparison.
#'
#' @param mu_liab numeric (possibly vectorised) posterior mean on liability scale.
#' @param se_liab numeric (same length) posterior SD on liability scale.
#' @param class_map named vector (m0, m1) from `build_liability_matrix()`.
#' @param own_share optional numeric, one value per species: the share to use for
#'   the missing rows of species that have measured rows, `NA` for the others.
#'   Without it such rows would get the measured share as if it were certain.
#' @param method `"indicator"` (default) or `"probit"`.
#' @return list(p, mu_logit) each the same length as the inputs.
#' @keywords internal
#' @noRd
decode_binary_liability <- function(mu_liab, se_liab, class_map = NULL,
                                    method = getOption("pigauto.binary_decode",
                                                       "indicator"),
                                    own_share = NULL) {
  method <- match.arg(method, c("probit", "indicator"))
  if (method == "indicator" && !is.null(class_map) && !anyNA(class_map)) {
    p <- (mu_liab - class_map[["m0"]]) / (class_map[["m1"]] - class_map[["m0"]])
  } else {
    p <- stats::pnorm(mu_liab / sqrt(1 + se_liab^2))
  }
  if (method == "indicator" && !is.null(own_share)) {
    # A missing `p` means the fit failed; leave it to the caller's fallback.
    seen <- !is.na(own_share) & !is.na(p)
    p[seen] <- own_share[seen]
  }
  p <- pmin(pmax(p, 0.01), 0.99)
  list(p = p, mu_logit = stats::qlogis(p))
}

#' Decode ordinal liability posterior to z-scored integer class
#'
#' Given liability posterior N(mu_liab, se_liab^2) and ordinal thresholds,
#' find the most likely class and return its z-scored integer representation.
#' Matches the existing z-scored integer convention in X_scaled so the GNN's
#' MSE loss target is preserved.
#'
#' @param mu_liab numeric vector, posterior mean on liability scale.
#' @param se_liab numeric vector (same length), posterior SD.
#' @param tm trait_map entry for this ordinal trait.
#' @return list(mu_z, se_z) z-scored integer values.
#' @keywords internal
#' @noRd
decode_ordinal_liability <- function(mu_liab, se_liab, tm) {
  info <- liability_info(tm)
  thresholds <- info$thresholds
  K <- length(thresholds) + 1L
  # Most likely class: which interval does the posterior mean fall in?
  class_idx <- findInterval(mu_liab, thresholds) + 1L
  class_idx <- pmax(1L, pmin(K, class_idx))
  # Convert to z-scored integer: (class_0indexed - mean) / sd
  mu_z <- (class_idx - 1 - tm$mean) / tm$sd
  # SD of the class number when the liability is N(mu_liab, se_liab^2)
  above <- vapply(thresholds, function(cut) {
    stats::pnorm(cut, mu_liab, se_liab, lower.tail = FALSE)
  }, numeric(length(mu_liab)))
  above <- matrix(above, length(mu_liab))      # column k: P(class number > k - 1)
  ev <- rowSums(above)
  ev2 <- drop(above %*% (2 * seq_len(K - 1L) - 1))
  list(mu_z = mu_z, se_z = sqrt(pmax(ev2 - ev^2, 0)) / tm$sd)
}

# Extract per-column BM rate variance from an Rphylopars fit.
# Rphylopars stores the BM rate matrix in `$pars$phylocov`; some older
# builds used `$pars$sigma2`. Both are K x K matrices (or 1x1 for a single
# column). For a K-col joint fit we return the K diagonal elements
# (off-diagonals are the phylogenetic covariances, which Phase 6 does NOT
# use). For scalar sigma2 back-compat, handle that too.
# Used to report the class variances of the one-vs-rest refinement.
#' @keywords internal
#' @noRd
extract_liability_variances <- function(phylopars_fit) {
  Sigma <- phylopars_fit$pars$phylocov
  if (is.null(Sigma)) Sigma <- phylopars_fit$pars$sigma2  # older Rphylopars
  if (is.matrix(Sigma)) {
    as.numeric(diag(Sigma))
  } else {
    as.numeric(Sigma)
  }
}

# Build per-cell conditional-MVN prior for Phase 7 EM.
#
# Given K x K Σ and n x K posterior-mean liability matrix L_hat from the
# previous iteration, return (n x K) matrices mu_prior and sd_prior where
# for each cell (i, j):
#   mu[i, j] = Σ[j, -j] %*% solve(Σ[-j, -j]) %*% L_hat[i, -j observed]
#   sd[i, j] = sqrt(Σ[j, j] - Σ[j, -j] %*% solve(Σ[-j, -j]) %*% Σ[-j, j])
# Missing-pattern handling: if L_hat[i, -j] has NAs, restrict the condition
# to the observed subset with a smaller solve(); if ALL are NA, fall back
# to the unconditional prior (mu = 0, sd = sqrt(Σ[j, j])) for that cell.
#
# K is typically small (2–10) so per-cell matrix inversion with restricted
# subsets is cheap relative to the phylopars fit that produced Σ.
#' @keywords internal
#' @noRd
build_conditional_prior <- function(Sigma, L_hat, eps = 1e-8) {
  if (!is.matrix(Sigma) || nrow(Sigma) != ncol(Sigma)) {
    stop("build_conditional_prior: Sigma must be a square matrix.",
         call. = FALSE)
  }
  K <- ncol(Sigma)
  if (K != ncol(L_hat)) {
    stop("build_conditional_prior: ncol(L_hat) = ", ncol(L_hat),
         " != ncol(Sigma) = ", K, ".", call. = FALSE)
  }
  n <- nrow(L_hat)

  mu_mat <- matrix(0,  nrow = n, ncol = K)
  sd_mat <- matrix(1,  nrow = n, ncol = K)

  sd_plain <- sqrt(pmax(diag(Sigma), eps))  # fallback prior when all-NA

  for (j in seq_len(K)) {
    sigma_jj  <- Sigma[j, j]
    sigma_jnj <- Sigma[j, -j, drop = FALSE]         # 1 x (K-1)
    sigma_njn <- Sigma[-j, -j, drop = FALSE]        # (K-1) x (K-1)

    # All-observed cells share one precomputed inverse. Cells with NAs use
    # a per-cell inverse on the observed subset.
    inv_full  <- NULL

    for (i in seq_len(n)) {
      li <- L_hat[i, -j, drop = TRUE]
      na <- is.na(li)

      if (all(na)) {
        # No conditioning info — fall back to unconditional prior.
        mu_mat[i, j] <- 0
        sd_mat[i, j] <- sd_plain[j]
        next
      }

      if (!any(na)) {
        if (is.null(inv_full)) {
          inv_full <- solve(sigma_njn + diag(eps, K - 1))
        }
        mu_mat[i, j] <- as.numeric(sigma_jnj %*% inv_full %*% li)
        var_ij <- sigma_jj - as.numeric(sigma_jnj %*% inv_full %*% t(sigma_jnj))
        sd_mat[i, j] <- sqrt(max(var_ij, eps))
      } else {
        # Restricted conditional on observed subset of -j
        obs <- which(!na)
        s_jnj_obs <- sigma_jnj[, obs, drop = FALSE]
        s_njn_obs <- sigma_njn[obs, obs, drop = FALSE]
        inv_obs <- solve(s_njn_obs + diag(eps, length(obs)))
        mu_mat[i, j] <- as.numeric(s_jnj_obs %*% inv_obs %*% li[obs])
        var_ij <- sigma_jj -
          as.numeric(s_jnj_obs %*% inv_obs %*% t(s_jnj_obs))
        sd_mat[i, j] <- sqrt(max(var_ij, eps))
      }
    }
  }

  list(mu_prior = mu_mat, sd_prior = sd_mat)
}

# TRUE when a covariance matrix is singular, up to the ridge of 1e-8 that keeps the
# estimated ones positive definite. Judged on the correlations, so units do not matter.
#' @keywords internal
#' @noRd
.is_singular_cov <- function(S) {
  v <- diag(S)
  !all(is.finite(S)) || any(v <= 0) || rcond(S / tcrossprod(sqrt(v))) < 1e-7
}

# Relative Frobenius distance between two variance vectors (or matrices).
# Used as the Phase 6 EM early-stop criterion:
#   delta = ||v_new - v_old||_F / ||v_old||_F
# Returns +Inf if `v_old` has zero norm (first real iter).
#' @keywords internal
#' @noRd
rel_frobenius <- function(v_new, v_old) {
  den <- sqrt(sum(v_old^2))
  if (!is.finite(den) || den == 0) return(Inf)
  num <- sqrt(sum((v_new - v_old)^2))
  num / den
}

# Phase 6 EM wrapper around fit_joint_threshold_baseline().
# Iterates:
#   1. Run fit_joint_threshold_baseline() with prior variance 1 (or, with
#      em_offdiag, the conditional prior given the other traits).
#   2. Extract new Sigma from the fit's phylopars_fit slot.
#   3. Check relative Frobenius convergence; break if delta < em_tol.
# Returns the final fit (shape identical to fit_joint_threshold_baseline's
# return) augmented with $em_state. $phylopars_fit and $fit_cols_idx are
# returned unchanged — Phase 6 doesn't hide them.
#' @keywords internal
#' @noRd
fit_joint_threshold_baseline_em <- function(data, tree, splits,
                                             graph = NULL,
                                             soft_aggregate = FALSE,
                                             em_iterations = 5L,
                                             em_tol = 1e-3,
                                             em_offdiag = FALSE,
                                             joint_solver = "inhouse",
                                          predict_method = "exact",
                                             joint_refine_iter = 0L,
                                             lambda_mode = "fixed_1",
                                             lambda_fixed = NULL,
                                             predict_method_explicit = NULL,
                                             discrete_lambda = "estimate") {
  if (is.null(predict_method_explicit)) {
    predict_method_explicit <- !missing(predict_method)
  }
  stopifnot(joint_mvn_available(), em_iterations >= 1L)

  # Phase 6 state (diagonal):
  sd_prior_vec <- NULL   # iter 1 = plug-in N(0, 1)
  # Phase 7 state (off-diagonal):
  #   Sigma_prev:   K x K BM rate matrix from previous phylopars fit
  #   L_hat_prev:   n x K liability posterior means (mu_liab) from previous fit
  mu_prior_mat <- NULL
  sd_prior_mat <- NULL
  Sigma_prev   <- NULL
  prev_conv    <- NULL   # convergence quantity for early-stop
  delta        <- Inf
  base         <- NULL
  iter_run     <- 0L
  n_liab_cols  <- NULL

  for (iter in seq_len(em_iterations)) {
    new_base <- tryCatch(
      fit_joint_threshold_baseline(data, tree, splits = splits, graph = graph,
                                    soft_aggregate = soft_aggregate,
                                    sd_prior_vec = sd_prior_vec,
                                    mu_prior_mat = mu_prior_mat,
                                    sd_prior_mat = sd_prior_mat,
                                    joint_solver = joint_solver,
                                    predict_method = predict_method,
                                    joint_refine_iter = joint_refine_iter,
                                    lambda_mode = lambda_mode,
                                    lambda_fixed = lambda_fixed,
                                    predict_method_explicit = predict_method_explicit,
                                    discrete_lambda = discrete_lambda),
      error = function(e) NULL
    )

    if (is.null(new_base)) {
      if (is.null(base)) {
        stop("fit_joint_threshold_baseline_em: phylopars failed on iter 1; ",
             "no fallback available. Try em_iterations = 0L.", call. = FALSE)
      }
      warning("fit_joint_threshold_baseline_em: phylopars failed at iter ",
              iter, ". Returning previous iteration's baseline.",
              call. = FALSE)
      break
    }

    iter_run <- iter
    base     <- new_base
    if (is.null(n_liab_cols)) n_liab_cols <- length(new_base$liab_cols)

    if (is.null(new_base$phylopars_fit)) {
      # All cols < 2 obs; no fit possible. Degenerate case — bail.
      break
    }

    # Pull Σ and convergence quantity per em_offdiag branch.
    Sigma_new <- new_base$phylopars_fit$pars$phylocov
    if (is.null(Sigma_new)) Sigma_new <- new_base$phylopars_fit$pars$sigma2
    if (!is.matrix(Sigma_new)) Sigma_new <- as.matrix(Sigma_new)
    new_vars <- as.numeric(diag(Sigma_new))

    if (em_offdiag) {
      conv_now <- as.numeric(Sigma_new)  # full flattened Σ
    } else {
      conv_now <- new_vars               # Phase 6: diagonal only
    }

    if (!is.null(prev_conv)) {
      delta <- rel_frobenius(conv_now, prev_conv)
      if (delta < em_tol) break
    }
    prev_conv  <- conv_now
    Sigma_prev <- Sigma_new

    if (iter == em_iterations) break

    # Prepare priors for the NEXT iteration.
    if (em_offdiag) {
      # Phase 7: per-cell conditional-MVN prior. Need the previous iter's
      # posterior liability means, aligned to the same K columns as Σ.
      # new_base$mu_liab is n x n_liab_cols; Σ is K x K where K = length(fit_cols_idx).
      # The liabilities of classes are put on unit variance first, see below.
      L_hat_k <- new_base$mu_liab[, new_base$fit_cols_idx, drop = FALSE]
      s <- ifelse(new_base$liab_types[new_base$fit_cols_idx] %in% c("binary", "ordinal"),
                  1 / sqrt(pmax(new_vars, 1e-8)), 1)
      # (checked here: the small ridge of build_conditional_prior() hides it)
      cp <- if (!.is_singular_cov(Sigma_new)) {
        tryCatch(build_conditional_prior(Sigma_new * tcrossprod(s),
                                         sweep(L_hat_k, 2L, s, "*")),
                 error = function(e) NULL)
      }
      if (is.null(cp)) {
        warning("The refinement of class traits (em_offdiag = TRUE) stopped after pass ", iter,
                " because its covariance matrix became singular. The result of that pass is used.",
                call. = FALSE)
        break
      }
      # Broadcast cp (n x K_fit) to the full liab_cols width; unfitted cols
      # stay at plug-in (mu = 0, sd = 1).
      mu_full <- matrix(0, nrow = nrow(new_base$mu_liab), ncol = n_liab_cols)
      sd_full <- matrix(1, nrow = nrow(new_base$mu_liab), ncol = n_liab_cols)
      mu_full[, new_base$fit_cols_idx] <- cp$mu_prior
      sd_full[, new_base$fit_cols_idx] <- cp$sd_prior
      mu_prior_mat <- mu_full
      sd_prior_mat <- sd_full
      sd_prior_vec <- NULL
    } else {
      # Phase 6. Classes say nothing about the variance of their liability: it
      # only sets the unit, and the cut-points are those of variance 1. The
      # estimated variance as the next prior made each pass multiply the unit
      # again, so the variances ran away to 0 or infinity. The prior variance
      # therefore stays 1, and the second pass repeats the first.
      sd_prior_vec <- rep(1, n_liab_cols)
      mu_prior_mat <- NULL
      sd_prior_mat <- NULL
    }
  }

  base$em_state <- list(
    iterations_run = iter_run,
    converged      = is.finite(delta) && delta < em_tol,
    final_delta    = delta,
    em_offdiag     = isTRUE(em_offdiag)
  )
  base
}
