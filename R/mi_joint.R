# Issue 379, version B: joint multiple-imputation draws from the one latent
# model (tree part + non-tree part, fitted by REML; R/tree_reml2.R).
#
# All hidden cells of all traits and species are drawn together from their
# joint conditional distribution (.joint_pmm_tree_draws()); the covariance
# parameters of every draw come from their approximate sampling
# distribution, so the draws carry that uncertainty too (a short Markov chain
# for these parameters only).
#
# Scope: every trait type of the joint model (all but compositions), one row
# per species, no covariates. All traits of a table come from one draw on the
# latent scale, which .joint_draw_latent() and decode_from_latent() turn into
# values, so the relations between traits are kept. When the latent model
# does not cover every trait of an all-continuous table, the result is NULL and
# the caller uses the older route; other tables have no such route and stop.
.multi_impute_joint <- function(traits, tree, m, species_col, trait_types,
                                multi_proportion_groups, log_transform,
                                seed = NULL, ignored_args = character(0)) {
  if (!is.null(seed)) { withr::local_preserve_seed(); set.seed(seed) }
  data <- suppressMessages(preprocess_traits(
    traits, tree, species_col = species_col, trait_types = trait_types,
    multi_proportion_groups = multi_proportion_groups,
    log_transform = log_transform))
  .mip_check_branches(tree)
  if (isTRUE(data$multi_obs)) return(NULL)
  trait_map <- data$trait_map
  types <- vapply(trait_map, `[[`, character(1), "type")
  names(types) <- vapply(trait_map, `[[`, character(1), "name")
  numeric_only <- all(types == "continuous")
  X <- data$X_scaled
  rownames(X) <- data$species_names
  in_traits <- !is.na(data$input_row_order)
  if (!anyNA(X[in_traits, , drop = FALSE])) {
    stop("multi_impute(): no missing cells to impute; every trait cell in ",
         "`traits` is observed.", call. = FALSE)
  }
  t0 <- proc.time()[[3L]]
  lat <- .fit_baseline_latent(data, tree)
  if (is.null(lat) || length(lat$cols) < ncol(X) || is.null(lat$fit$engine)) {
    if (numeric_only) return(NULL)
    .stop_joint_types(lat, X, trait_map)
  }
  if (isTRUE(log_transform)) {
    for (note in .log_blocked_notes(traits, data, species_col, trait_types)) message(note$text)
  }
  if (!isTRUE(lat$fit$converged)) {
    warning("The joint model for all traits did not fully converge. The draws ",
            "come from its last step; check them, or try fewer traits.",
            call. = FALSE)
  }
  if (length(ignored_args)) {
    message("The datasets are drawn from the joint model for all traits, which ",
            "estimates the tree signal of each trait and does not use: ",
            paste(ignored_args, collapse = ", "), ".")
  }
  draws <- .joint_pmm_tree_draws(lat$fit, m, par_draw = TRUE)
  # (about the chains of the draws; `converged` is about the fit)
  sampling <- attr(draws, "sampling")
  if (any(lat$fit$engine$thr) && is.null(sampling)) {
    # Classes: no chains, the covariances are drawn from a normal distribution
    # around the fit, so there is nothing that could fail to settle.
    sampling <- list(chains = 0L, ok = NA)
    if (is.null(lat$fit$engine$V_par)) {
      warning("The uncertainty of the covariances could not be worked out, so the draws ",
              "leave it out and standard errors of pooled results can be too small.", call. = FALSE)
    }
  } else sampling$ok <- .chains_ok(sampling, m)
  if (isFALSE(sampling$ok)) {
    warning("The Markov chains behind the draws did not settle",
            if (!is.null(sampling$ess)) sprintf(" (R-hat %.3f, must be below 1.1; worth %.0f independent draws for %d datasets)",
                                                sampling$rhat, sampling$ess, m),
            ": these data say little about the tree signal or the variance of some ",
            "trait. Pooled results may be off; try `draws_method = \"posterior\"` ",
            "or fewer traits.", call. = FALSE)
  }
  miss <- is.na(X)
  lat_draw <- lapply(draws, function(d) {
    Xk <- X
    Xk[miss] <- .joint_draw_latent(d, lat, X, trait_map)[miss]
    Xk
  })
  .joint_mi_object(lat_draw, X, data, traits, tree, species_col, t0 = t0, posterior = list(
    converged     = isTRUE(lat$fit$converged),
    sampling      = sampling,
    params        = .latent_params(lat$fit, colnames(X), c("lambda", "mean", "prior")),
    pair_counts   = .mip_pair_counts(X)))
}

# One draw of the joint model as a latent matrix in the columns of `X`, in the
# form that decode_from_latent() turns into values. A class needs no further
# random number, because the latent draw has decided it:
#   yes/no, zero part   latent value above or below 0, as a certain logit
#   ordered             number of the class whose interval holds the latent value
#   3+ classes          the class with the highest latent value (each class has
#                       a column "this class against the rest")
.joint_draw_latent <- function(d, lat, X, trait_map) {
  sure <- 1e3
  Z <- matrix(-sure, nrow(X), ncol(X), dimnames = dimnames(X))   # (a class that nobody has is never drawn)
  own <- seq_along(lat$latent_cols)
  Z[, lat$latent_cols] <- d[rownames(X), own]
  latent <- attr(d, "latent")[rownames(X), , drop = FALSE]
  for (tm in trait_map) {
    lc <- tm$latent_cols
    if (tm$type %in% c("binary", "zi_count")) {
      Z[, lc[1L]] <- ifelse(Z[, lc[1L]] == 2, sure, -sure)
    } else if (tm$type == "ordinal") {
      Z[, lc] <- (Z[, lc] - 1 - tm$mean) / tm$sd
    } else if (tm$type == "categorical") {
      at <- own[lat$latent_cols %in% lc]
      Z[, lat$latent_cols[at]] <- latent[, at]
    }
  }
  Z
}

# Stop for a table with classes, counts or proportions that the joint model does
# not cover: there is no other route for it.
.stop_joint_types <- function(lat, X, trait_map) {
  name <- vapply(trait_map, function(tm) as.character(tm$name), character(1))
  out <- vapply(trait_map, function(tm) !all(tm$latent_cols %in% lat$cols), NA)
  if (is.null(lat) || !any(out)) {
    stop("The joint model for all traits could not be fitted to these data, so no tables were made. ",
         "Try fewer traits, or leave out traits with few measured values.", call. = FALSE)
  }
  why <- vapply(trait_map[out], function(tm) {
    x <- X[, tm$latent_cols[1L]]
    if (tm$type == "categorical") x <- X[, tm$latent_cols, drop = FALSE] %*% seq_along(tm$latent_cols)
    if (sum(!is.na(x)) < 3L) "fewer than 3 measured values"
    else if (length(unique(x[!is.na(x)])) == 1L) {
      switch(tm$type, zi_count = if (x[!is.na(x)][1L] == 0) "every measured count is 0" else
               "no measured count is 0, so use the type \"count\"",
             binary = , ordinal = , categorical = "only one class was measured",
             "every measured value is the same")
    } else if (tm$type == "zi_count") "fewer than 3 different counts above 0" else "not usable in the model"
  }, character(1))
  stop("draws_method = \"joint\" cannot draw ", paste0("'", name[out], "' (", why, ")", collapse = ", "),
       ". Leave ", if (sum(out) > 1L) "these traits" else "this trait", " out, or change the type.", call. = FALSE)
}

# The result object from the draws of the whole table on the latent scale.
.joint_mi_object <- function(lat_draw, X, data, traits, tree, species_col, posterior, t0) {
  trait_map <- data$trait_map
  types <- vapply(trait_map, `[[`, character(1), "type")
  names(types) <- vapply(trait_map, `[[`, character(1), "name")
  in_row <- data$input_row_order
  sp <- rownames(X) %||% as.character(seq_len(nrow(X)))
  decode <- function(Xk) decode_from_latent(Xk, trait_map, sp)$imputed
  complete <- function(imputed) {
    build_completed(traits, imputed, species_col = species_col,
                    input_row_order = in_row, trait_map = trait_map)
  }
  drawn <- lapply(lat_draw, decode)
  datasets <- lapply(drawn, function(q) complete(q)$completed)

  # One filled table: the mean on the latent scale for measurements, counts and
  # proportions; the most frequent class; the median of an ordered class and of
  # a zero-inflated count.
  # With it the spread of every gap, a 95% interval for numbers and the share
  # of the draws in each class.
  middle <- decode(Reduce(`+`, lat_draw) / length(lat_draw))
  # 0 for a measured cell, NA for a gap without draws (species not in the tree).
  se <- ifelse(is.na(traits[setdiff(names(traits), species_col)]), NA_real_, 0)
  cell_interval <- cell_probability <- list()
  for (tm in trait_map) {
    nm <- tm$name
    hid <- which(is.na(X[, tm$latent_cols[1L]]) & !is.na(in_row))
    if (!length(hid)) next
    v <- vapply(drawn, function(q) as.numeric(q[[nm]][hid]), numeric(length(hid)))
    v <- matrix(v, nrow = length(hid))
    at <- cbind(in_row[hid], match(nm, colnames(se)))
    if (tm$type %in% c("binary", "categorical", "ordinal")) {
      share <- vapply(seq_along(tm$levels), function(k) rowMeans(v == k), numeric(length(hid)))
      share <- matrix(share, nrow = length(hid))
      best <- if (tm$type == "ordinal") .low_median(v) else max.col(share, ties.method = "first")
      middle[[nm]][hid] <- tm$levels[best]
      se[at] <- if (tm$type == "ordinal") apply(v, 1L, .column_sd) else 1 - apply(share, 1L, max)
      cell_probability[[nm]] <- data.frame(
        row = rep(as.integer(in_row[hid]), each = length(tm$levels)), trait = nm,
        class = rep(as.character(tm$levels), length(hid)), probability = as.vector(t(share)),
        stringsAsFactors = FALSE)
    } else {
      if (tm$type == "zi_count") middle[[nm]][hid] <- .count_storage(.low_median(v))
      se[at] <- apply(v, 1L, .column_sd)
      q <- t(apply(v, 1L, stats::quantile, probs = c(0.025, 0.5, 0.975), names = FALSE, na.rm = TRUE))
      cell_interval[[nm]] <- data.frame(row = as.integer(in_row[hid]), trait = nm,
                                        lower = q[, 1L], upper = q[, 3L], median = q[, 2L],
                                        stringsAsFactors = FALSE)
    }
  }
  pooled <- complete(middle)
  imputed_mask <- pooled$imputed_mask
  dimnames(se) <- dimnames(imputed_mask)
  bind <- function(x) { x <- do.call(rbind, unname(x)); rownames(x) <- NULL; x }
  cells <- list(cell_interval = if (length(cell_interval)) bind(cell_interval) else
    data.frame(row = integer(0), trait = character(0), lower = numeric(0), upper = numeric(0), median = numeric(0)))
  if (length(cell_probability)) cells$cell_probability <- bind(cell_probability)

  structure(
    list(
      datasets     = datasets,
      m            = length(datasets),
      draws_method = "joint",
      pooled_point = pooled$completed,
      se           = se,
      imputed_mask = imputed_mask,
      fit          = NULL,
      data         = data,
      tree         = tree,
      species_col  = species_col,
      mi_workflow  = "pigauto_posterior_mi_v1",
      posterior    = c(cells, posterior,
                       list(wall_s = proc.time()[[3L]] - t0))
    ),
    class = c("pigauto_posterior_mi", "pigauto_mi", "list"))
}

# What the simulations found about slopes on a filled trait that is not a number
# (see "Draws from one joint model" in ?multi_impute). NULL when no such trait has gaps.
.joint_flat_slopes <- function(mi) {
  tm <- mi$data$trait_map
  name <- vapply(tm, function(t) as.character(t$name), character(1))
  type <- vapply(tm, `[[`, character(1), "type")
  gaps <- vapply(name, function(v) v %in% colnames(mi$imputed_mask) && any(mi$imputed_mask[, v]), NA)
  always <- name[gaps & type %in% c("categorical", "zi_count")]
  tree <- name[gaps & type %in% c("binary", "ordinal")]
  if (!length(c(always, tree))) return(NULL)
  paste0(
    "In our simulations, slopes on such a filled trait came out too close to zero",
    if (length(always)) paste0(": ", paste(always, collapse = ", ")),
    if (length(tree)) paste0(if (length(always)) "; and" else "", " when it followed the tree closely: ",
                             paste(tree, collapse = ", ")),
    ". See \"Draws from one joint model\" in ?multi_impute.")
}

# Middle of each row; of two middle values the lower one, so that it is one of the values.
.low_median <- function(v) apply(v, 1L, function(x) sort(x)[(sum(!is.na(x)) + 1L) %/% 2L])

# print() body for draws_method = "joint".
.print_joint_mi <- function(x, n_sp, traits, p, n_imp_cells, total_cells, pct) {
  post <- x$posterior
  cat("pigauto multiple imputation (one joint model for all traits, REML)\n")
  cat(sprintf("  M        : %d completed datasets (all gaps drawn together)\n", x$m))
  cat(sprintf("  Species  : %d\n", n_sp))
  cat(sprintf("  Traits   : %d -- %s\n", p, paste(traits, collapse = ", ")))
  cat(sprintf("  Cells    : %d targeted / %d total (%s)\n",
              n_imp_cells, total_cells, .fmt_pct(pct)))
  lam <- post$params$lambda      # (a class trait has one for each class, a zero-heavy count one for each part)
  cat(sprintf("  Tree share of each trait: %s\n",
              paste(sprintf("%s = %.2f", names(lam), lam), collapse = ", ")))
  converged <- .joint_usable(post)
  cat(sprintf("  Converged: %s\n", if (isTRUE(post$converged)) "yes" else if (converged) "the draws yes, the best fit not fully" else
    if (isFALSE(post$converged)) "NO" else "not recorded"))
  if (!is.null(post$sampling$rhat)) {
    cat(sprintf("  Chains   : R-hat %.2f, worth %.0f independent draws (%s)\n",
                post$sampling$rhat, post$sampling$ess,
                if (isTRUE(post$sampling$ok)) "good enough" else "POOR: read pooled results with care"))
  }
  cat(.rt_lines(post$row_model), sep = "")
  cat("\n  Access datasets:          mi$datasets[[i]]\n")
  if (NROW(post$cell_interval)) cat("  Per-cell 95% intervals:   mi$posterior$cell_interval\n")
  if (NROW(post$cell_probability)) cat("  Class probabilities:      mi$posterior$cell_probability\n")
  if (converged && isFALSE(post$sampling$ok)) {
    cat("  Downstream inference:     not recommended: the chains did not settle.\n")
    cat("                            Try fewer traits, or draws_method = \"posterior\"\n")
  } else if (converged) {
    cat("  Downstream inference:     with_imputations(mi, f) then pool_mi()\n")
    note <- .joint_flat_slopes(x)
    if (length(note)) cat(strwrap(note, width = 78L, indent = 28L, exdent = 28L), sep = "\n")
  } else {
    cat("  Downstream inference:     not recommended: the fit ",
        if (isFALSE(post$converged)) "did not converge.\n" else "does not say that it converged.\n", sep = "")
    cat("                            Try fewer traits, or draws_method = \"posterior\"\n")
  }
  invisible(x)
}

# (rows: the tables come from chains that settled, whatever happened to the best fit they started from)
.joint_usable <- function(post) isTRUE(post$converged) || (!is.null(post$row_model) && isTRUE(post$sampling$ok))
