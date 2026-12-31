# Issue 379, version B: joint multiple-imputation draws from the one latent
# model (tree part + non-tree part, fitted by REML; R/tree_reml2.R).
#
# All hidden cells of all traits and species are drawn together from their
# joint conditional distribution (.joint_pmm_tree_draws()); the covariance
# parameters of every draw come from their approximate sampling
# distribution, so the draws carry that uncertainty too: independent draws
# along the REML profile (R/joint_profile_draws.R), or for classes from a normal
# distribution around the fit.
#
# Scope: every trait type of the joint model, one row per species, with or
# without covariates. All traits of a table come from one draw on the
# latent scale, which .joint_draw_latent() and decode_from_latent() turn into
# values, so the relations between traits are kept. When the latent model
# does not cover every trait, the call stops: the Markov chain runs on request only.
.multi_impute_joint <- function(traits, tree, m, species_col, trait_types,
                                multi_proportion_groups, log_transform, covariates = NULL,
                                seed = NULL, ignored_args = character(0), verbose = FALSE) {
  if (!is.null(seed)) { withr::local_preserve_seed(); set.seed(seed) }
  data <- suppressMessages(preprocess_traits(
    traits, tree, species_col = species_col, trait_types = trait_types,
    multi_proportion_groups = multi_proportion_groups,
    log_transform = log_transform, covariates = covariates))
  .mip_check_branches(tree)
  trait_map <- data$trait_map
  types <- vapply(trait_map, `[[`, character(1), "type")
  names(types) <- vapply(trait_map, `[[`, character(1), "name")
  numeric_only <- all(types == "continuous")
  X <- data$X_scaled
  rownames(X) <- data$species_names
  in_traits <- !is.na(data$input_row_order)
  if (!.any_gap(data)) {
    .stop_no_gaps()
  }
  t0 <- proc.time()[[3L]]
  # A composition enters the model as K - 1 columns (R/composition.R): the
  # fit and the draws are on `fit_data`, and each draw is taken back.
  cm <- .composition_in(data)
  fit_data <- if (is.null(cm)) data else cm$data
  Xf <- fit_data$X_scaled
  rownames(Xf) <- data$species_names
  if (.has_covariates(data$covariates)) .tell_many_covariates(ncol(.own_covariates(data)$C), X[in_traits, , drop = FALSE])
  .local_steps(verbose)
  .say_step(paste0("Step 1 of 3: fitting the joint model (", format(nrow(X), big.mark = ","), " species)."), verbose)
  quiet <- if (verbose) identity else .muffle_model_notes
  lat <- quiet(.fit_baseline_latent(fit_data, tree, for_draws = TRUE))
  one <- .one_value(Xf, fit_data$trait_map, lat$cols)
  if (is.null(lat) || !all(seq_len(ncol(Xf)) %in% c(lat$cols, one$cols)) || is.null(lat$fit$engine)) {
    .stop_joint_types(lat, Xf, fit_data$trait_map, chain = numeric_only)
  }
  if (isTRUE(log_transform)) {
    for (note in .log_blocked_notes(traits, data, species_col, trait_types)) message(note$text)
  }
  for (note in .zero_one_notes(traits, trait_map, trait_types)) message(note)
  if (length(one$note)) message(one$note)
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
  sampler <- getOption("pigauto.draw_sampler", "profile")                          # (option for study)
  # (one table is finished before the next is drawn, so only one is held on the latent scale)
  miss <- is.na(X)
  kept <- .joint_keep(X, data, traits, species_col, m)
  .say_step("Step 2 of 3: drawing the variances and covariances (often the longest step).", verbose)
  tick <- NULL
  draws <- .joint_pmm_tree_draws(lat$fit, m, par_draw = TRUE, sampler = sampler, verbose = verbose, each = function(d) {
    if (is.null(tick)) {
      .say_step(paste0("Step 3 of 3: filling ", m, " completed data sets."), verbose)
      tick <<- .progress_bar(m, "Data sets", verbose, wait = 5)
    }
    Xk <- X
    Z <- .joint_draw_latent(d, lat, Xf, fit_data$trait_map, one)
    Xk[miss] <- (if (is.null(cm)) Z else .composition_back(Z, cm))[miss]
    kept$add(Xk); tick(kept$done)
  })
  .table_notes(traits, data, kept$datasets)
  .warn_curved(fit_data, tree, lat$fit$lambda, regression = TRUE)
  # (about the draws of the covariances; `converged` is about the fit)
  sampling <- attr(draws, "sampling")
  if (any(lat$fit$engine$thr) && is.null(sampling)) {
    # Classes, and the exact draws could not be made: the covariances are drawn from a normal
    # distribution around the fit.
    sampling <- list(chains = 0L, ok = NA, way = "normal")
    if (!is.null(lat$fit$engine$V_par)) {
      warning("The covariances were drawn from a normal distribution around the fit, because better draws could not be made for ",
              "this table. The filled values can then vary too much between the completed data sets (by 30% to 60% in our tests). Fewer traits or ",
              "classes may help.", call. = FALSE)
    } else {
      warning("The uncertainty of the covariances could not be worked out, so the draws ",
              "leave it out and standard errors of pooled results can be too small.", call. = FALSE)
    }
  } else if (is.null(sampling$khat) && !identical(sampling$way, "fitted")) sampling$ok <- .chains_ok(sampling, m)
  if (isFALSE(sampling$ok)) {
    warning("The draws of the covariances are not reliable (see `mi$posterior$sampling`): these data say ",
            "little about the tree signal or the variance of some trait. Pooled results may be off; try ",
            if (numeric_only) "`draws_method = \"posterior\"` or ", "fewer traits",
            if (!is.null(cm)) " (a composition of K parts counts as K - 1; merge rare parts)", ".", call. = FALSE)
  }
  # (an unordered trait: the species that each fitted step has)
  unordered <- unlist(lapply(fit_data$trait_map, function(tm) if (tm$type == "categorical") tm$latent_cols))
  own <- setdiff(seq_len(ncol(Xf)), setdiff(unordered, match(names(lat$fit$lambda), colnames(Xf))))
  .joint_mi_object(kept, X, data, traits, tree, species_col, t0 = t0, posterior = list(
    converged     = isTRUE(lat$fit$converged),
    sampling      = sampling,
    params        = .composition_params(.latent_params(lat$fit, colnames(Xf), c("lambda", "mean", "prior")), lat$fit, cm),
    pair_counts   = .mip_pair_counts(.step_columns(Xf, fit_data$trait_map)[, own, drop = FALSE])))
}

# One draw of the joint model as a latent matrix in the columns of `X`, in the
# form that decode_from_latent() turns into values. A class needs no further
# random number, because the latent draw has decided it:
#   yes/no, zero part   latent value above or below 0, as a certain logit
#   ordered             number of the class whose interval holds the latent value
#   unordered classes   the class of the first step with a latent value above 0,
#                       the last class when there is none (.class_steps())
.joint_draw_latent <- function(d, lat, X, trait_map, one = NULL) {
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
      st <- lat$steps[[tm$name]]; if (is.null(st) || !length(st$share)) next
      at <- match(lc[st$order], lat$latent_cols)       # (a step with too few species for the model: its share)
      yes <- vapply(seq_along(st$share), function(i) {
        if (is.na(at[i])) stats::runif(nrow(X)) < st$share[i] else latent[, at[i]] > 0
      }, logical(nrow(X)))
      cls <- .step_class(matrix(yes, nrow(X)), st$order)
      Z[, lc] <- -sure; Z[cbind(seq_len(nrow(X)), lc[cls])] <- sure
    }
  }
  for (i in seq_along(one$cols)) Z[, one$cols[i]] <- one$value[i]
  Z
}

# Columns outside the joint model (`have`: those in it) of traits with one value only among three or
# more measured cells: one class, one number, or the zero part of a count that is never (or always) zero.
# There is nothing to model, so every gap gets that value, as in impute().
.one_value <- function(X, trait_map, have) {
  cols <- integer(0); value <- numeric(0); who <- what <- character(0)
  for (tm in trait_map) {
    lc <- setdiff(tm$latent_cols, have); x <- X[!is.na(X[, tm$latent_cols[1L]]), tm$latent_cols, drop = FALSE]
    if (!length(lc) || nrow(x) < 3L) next
    zi <- tm$type == "zi_count"
    if (zi) { lc <- intersect(lc, tm$latent_cols[1L]); x <- x[, 1L, drop = FALSE] }
    if (!length(lc) || nrow(unique(x)) > 1L) next
    v <- if (zi || tm$type %in% c("binary", "categorical")) ifelse(x[1L, ] > 0.5, 1e3, -1e3) else x[1L, ]
    # (always zero: there is no size to draw)
    if (zi && v < 0) { lc <- tm$latent_cols; v <- c(v, 0) } else if (zi && !tm$latent_cols[2L] %in% have) next
    cols <- c(cols, lc); value <- c(value, v)
    who <- c(who, tm$name); what <- c(what, if (zi && v[1L] > 0) "never zero" else "one value")
  }
  list(cols = cols, value = unname(value), note = c(
    if (any(what == "one value")) paste0("Only one value was measured of ", paste0("'", who[what == "one value"], "'", collapse = ", "),
      ", so every gap gets it, in all datasets. The spread between the datasets says nothing about that choice."),
    if (any(what == "never zero")) paste0("No measured count of ", paste0("'", who[what == "never zero"], "'", collapse = ", "),
      " is zero, so none is drawn.")))
}

# Stop for a table that the joint model does not cover. `chain`: the Markov chain
# takes such a table.
.stop_joint_types <- function(lat, X, trait_map, chain = FALSE) {
  other <- if (chain) " The Markov chain runs on request: draws_method = \"posterior\"."
  name <- vapply(trait_map, function(tm) as.character(tm$name), character(1))
  out <- vapply(trait_map, function(tm) !all(tm$latent_cols %in% lat$cols), NA)
  flat <- vapply(trait_map, function(tm) nrow(unique(X[!is.na(X[, tm$latent_cols[1L]]), tm$latent_cols, drop = FALSE])) < 2L, NA)
  if (is.null(lat) && all(flat)) {
    stop("Every trait has only one measured value, so there is nothing to draw and no spread to estimate. ",
         "Fill the gaps with that value, or use impute().", call. = FALSE)
  }
  if (is.null(lat) || !any(out)) {
    stop("The joint model for all traits could not be fitted to these data, so no completed data sets were made. ",
         "Try fewer traits, or leave out traits with few measured values.", other, call. = FALSE)
  }
  why <- vapply(trait_map[out], function(tm) {
    x <- X[, tm$latent_cols[1L]]
    if (tm$type == "categorical") x <- X[, tm$latent_cols, drop = FALSE] %*% seq_along(tm$latent_cols)
    if (tm$type == "multi_proportion") "a composition with fewer than 3 complete rows, or the same in every row"
    else if (sum(!is.na(x)) < 3L) "fewer than 3 measured values"
    else if (length(unique(x[!is.na(x)])) == 1L) {
      switch(tm$type, zi_count = if (x[!is.na(x)][1L] == 0) "every measured count is 0" else
               "no measured count is 0, so use the type \"count\"",
             binary = , ordinal = , categorical = "only one class was measured",
             "every measured value is the same")
    } else if (tm$type == "zi_count") "fewer than 3 different counts above 0" else "not usable in the model"
  }, character(1))
  # (the chain needs two different values too)
  if (any(vapply(trait_map[out], function(tm) length(unique(stats::na.omit(X[, tm$latent_cols[1L]]))) < 2L, NA))) other <- NULL
  stop("The joint model cannot draw ", paste0("'", name[out], "' (", why, ")", collapse = ", "),
       ". Leave ", if (sum(out) > 1L) "these traits" else "this trait", " out, or change the type.", other, call. = FALSE)
}

# Is any cell of the user's table a gap? The size of a zero-heavy count is NA at a measured
# zero, which is no gap: the first latent column of a trait tells.
.any_gap <- function(data) {
  anyNA(data$X_scaled[!is.na(data$input_row_order), vapply(data$trait_map, function(tm) tm$latent_cols[1L], 1L)])
}

# Takes `m` draws of the whole table on the latent scale, one after another: add(Xk) makes
# the filled table (`datasets`) and keeps, besides, only the gaps: per draw their latent values
# (`latent`) and, per trait, their values with classes as numbers (`value`).
.joint_keep <- function(X, data, traits, species_col, m) {
  trait_map <- data$trait_map; in_row <- data$input_row_order
  sp <- rownames(X) %||% as.character(seq_len(nrow(X)))
  decode <- function(Xk) decode_from_latent(Xk, trait_map, sp)$imputed
  complete <- function(imputed) {
    build_completed(traits, imputed, species_col = species_col,
                    input_row_order = in_row, trait_map = trait_map)
  }
  gap <- which(is.na(X))
  hid <- lapply(trait_map, function(tm) which(is.na(X[, tm$latent_cols[1L]]) & !is.na(in_row)))
  datasets <- latent <- value <- vector("list", m); done <- 0L
  add <- function(Xk) {
    q <- decode(Xk); i <- done <<- done + 1L
    datasets[[i]] <<- complete(q)$completed
    latent[[i]] <<- Xk[gap]
    value[[i]] <<- lapply(seq_along(hid), function(k) {
      tm <- trait_map[[k]]
      if (tm$type == "multi_proportion") {     # (one column per part)
        return(as.matrix(q[hid[[k]], tm$input_cols %||% tm$levels, drop = FALSE]))
      }
      as.numeric(q[[tm$name]][hid[[k]]])
    })
    invisible()
  }
  environment()
}

# The result object from the draws taken by .joint_keep().
.joint_mi_object <- function(kept, X, data, traits, tree, species_col, posterior, t0) {
  trait_map <- data$trait_map; in_row <- data$input_row_order
  decode <- kept$decode; complete <- kept$complete; m <- kept$done

  # One filled table: the mean on the latent scale for measurements, counts and
  # proportions; the most frequent class; the median of an ordered class and of
  # a zero-inflated count.
  # With it the spread of every gap, a 95% interval for numbers and the share
  # of the draws in each class.
  at_gaps <- function(z) { X[kept$gap] <- z; X }
  centre <- Reduce(`+`, kept$latent) / m
  middle <- decode(at_gaps(centre))
  # The 2.5% and 97.5% points of a few draws lie too close together (with 20 they held 86% to 88%), so
  # the interval is that of one more draw from a normal distribution, on the latent scale.
  if (m > 1L) {
    half <- 0
    for (z in kept$latent) half <- half + (z - centre)^2
    half <- stats::qt(0.975, m - 1) * sqrt(1 + 1 / m) * sqrt(half / (m - 1))
    low <- decode(at_gaps(centre - half)); high <- decode(at_gaps(centre + half))
  }
  # 0 for a measured cell, NA for a gap without draws (species not in the tree).
  se <- ifelse(is.na(traits[setdiff(names(traits), species_col)]), NA_real_, 0)
  cell_interval <- cell_probability <- parts <- list()
  for (k in seq_along(trait_map)) {
    tm <- trait_map[[k]]; nm <- tm$name
    hid <- kept$hid[[k]]
    if (!length(hid)) next
    if (tm$type == "multi_proportion") {
      # Pooled: the mean of the drawn compositions, as elsewhere in pigauto.
      # Spread and interval per part from the filled tables, so that a row
      # with some measured parts is taken as it is filled; the interval is
      # that of one more draw from a normal distribution of the logit share.
      cc <- tm$input_cols %||% tm$levels
      mean_share <- Reduce(`+`, lapply(kept$value, `[[`, k)) / m
      # What the measured parts of a row leave for its gaps (1 without any).
      have <- as.matrix(traits[in_row[hid], cc, drop = FALSE])
      left <- pmax(1 - rowSums(have, na.rm = TRUE), 0)
      for (j in seq_along(cc)) {
        middle[[cc[j]]][hid] <- mean_share[, j]
        open <- is.na(have[, j]); gap <- in_row[hid][open]; rest <- left[open]
        if (!length(gap)) next
        v <- matrix(vapply(kept$datasets, function(d) as.numeric(d[[cc[j]]][gap]), numeric(length(gap))),
                    nrow = length(gap))
        se[cbind(gap, match(cc[j], colnames(se)))] <- apply(v, 1L, .column_sd)
        # (the logit of the share of what is left)
        z <- stats::qlogis(pmin(pmax(v / ifelse(rest > 0, rest, 1), 1e-12), 1 - 1e-12))
        half <- stats::qt(0.975, m - 1) * sqrt(1 + 1 / m) * apply(z, 1L, stats::sd)
        # A row with measured parts is pooled as it is filled. One gap in it is known: no width.
        known <- rowSums(is.na(have[open, , drop = FALSE])) == 1L | rest == 0
        shared <- rowSums(is.na(have[open, , drop = FALSE])) < length(cc)
        parts[[cc[j]]] <- list(row = gap[shared], value = rowMeans(v)[shared])
        cell_interval[[cc[j]]] <- data.frame(
          row = as.integer(gap), trait = cc[j], lower = ifelse(known, v[, 1L], rest * stats::plogis(rowMeans(z) - half)),
          upper = ifelse(known, v[, 1L], rest * stats::plogis(rowMeans(z) + half)), median = apply(v, 1L, stats::median),
          stringsAsFactors = FALSE)
      }
      next
    }
    v <- matrix(vapply(kept$value, `[[`, numeric(length(hid)), k), nrow = length(hid))
    at <- cbind(in_row[hid], match(nm, colnames(se)))
    if (tm$type %in% c("binary", "categorical", "ordinal")) {
      share <- vapply(seq_along(tm$levels), function(k) rowMeans(v == k), numeric(length(hid)))
      share <- matrix(share, nrow = length(hid))
      best <- if (tm$type == "ordinal") .low_median(v) else .top_class(share, tm$levels)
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
      if (m > 1L && tm$type != "zi_count") {
        q[, 1L] <- as.numeric(low[[nm]][hid]); q[, 3L] <- as.numeric(high[[nm]][hid])
      }
      cell_interval[[nm]] <- data.frame(row = as.integer(in_row[hid]), trait = nm,
                                        lower = q[, 1L], upper = q[, 3L], median = q[, 2L],
                                        stringsAsFactors = FALSE)
    }
  }
  pooled <- complete(middle)
  for (nm in names(parts)) pooled$completed[[nm]][parts[[nm]]$row] <- parts[[nm]]$value
  imputed_mask <- pooled$imputed_mask
  dimnames(se) <- dimnames(imputed_mask)
  bind <- function(x) { x <- do.call(rbind, unname(x)); rownames(x) <- NULL; x }
  cells <- list(cell_interval = if (length(cell_interval)) bind(cell_interval) else
    data.frame(row = integer(0), trait = character(0), lower = numeric(0), upper = numeric(0), median = numeric(0)))
  if (length(cell_probability)) cells$cell_probability <- bind(cell_probability)

  structure(
    list(
      datasets     = kept$datasets,
      m            = m,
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
  gaps <- vapply(name, function(v) v %in% colnames(mi$imputed_mask) && any(mi$imputed_mask[, v]) &&
                   length(unique(stats::na.omit(mi$pooled_point[[v]]))) > 1L, NA)
  always <- name[gaps & type %in% c("categorical", "zi_count")]
  tree <- name[gaps & type %in% c("binary", "ordinal")]
  if (!length(c(always, tree))) return(NULL)
  part <- c(
    if (length(always)) paste(always, collapse = ", "),
    if (length(tree)) paste0(paste(tree, collapse = ", "), if (length(tree) > 1L) " (if they follow" else " (if it follows", " the tree closely)"))
  paste0(
    "A regression with one of these filled traits as a predictor can give a slope too close to zero: ",
    paste(part, collapse = "; "),
    ". See \"Draws from one joint model\" in ?multi_impute.")
}

# Middle of each row; of two middle values the lower one, so that it is one of the values.
.low_median <- function(v) apply(v, 1L, function(x) sort(x)[(sum(!is.na(x)) + 1L) %/% 2L])

# print() body for draws_method = "joint".
.print_joint_mi <- function(x, n_sp, traits, p, n_imp_cells, total_cells, pct) {
  post <- x$posterior
  cat("pigauto multiple imputation (one joint model for all traits, REML)\n")
  cat(sprintf("  M        : %d completed data sets (all gaps drawn together)\n", x$m))
  cat(sprintf("  Species  : %d\n", n_sp))
  cat(sprintf("  Traits   : %d -- %s\n", p, paste(traits, collapse = ", ")))
  cat(sprintf("  Cells    : %d targeted / %d total (%s)\n",
              n_imp_cells, total_cells, .fmt_pct(pct)))
  lam <- post$params$lambda      # (an unordered trait has one for each step, a zero-heavy count one for each part)
  cat(sprintf("  Tree share of each trait: %s\n",
              paste(sprintf("%s = %.2f", names(lam), lam), collapse = ", ")))
  converged <- .joint_usable(post)
  other <- if (is.null(post$row_model) && all(vapply(x$data$trait_map, `[[`, "", "type") == "continuous")) {
    ", or draws_method = \"posterior\""
  }
  cat(sprintf("  Converged: %s\n", if (isTRUE(post$converged)) "yes" else if (converged) "the draws yes, the best fit not fully" else
    if (isFALSE(post$converged)) "NO" else "not recorded"))
  if (!is.null(post$sampling$khat)) {
    cat(sprintf("  Covariances: weighted draws around the REML fit, worth %.0f independent draws\n", post$sampling$ess))
  } else if (identical(post$sampling$way, "fitted")) {
    cat("  Covariances:", switch(post$sampling$from %||% "", chains = "short chains of exact steps from the REML fit",
                                 normal = "quick draws from a normal distribution around the REML fit", "independent draws from the REML fit"), "\n")
  } else if (!is.null(post$sampling$rhat)) {
    cat(sprintf("  Chains   : R-hat %.2f, worth %.0f independent draws (%s)\n",
                post$sampling$rhat, post$sampling$ess,
                if (isTRUE(post$sampling$ok)) "good enough" else "POOR: read pooled results with care"))
  }
  cat(.rt_lines(post$row_model), sep = "")
  cat("\n  Access datasets:          mi$datasets[[i]]\n")
  if (NROW(post$cell_interval)) cat("  Per-cell 95% intervals:   mi$posterior$cell_interval\n")
  if (NROW(post$cell_probability)) cat("  Class probabilities:      mi$posterior$cell_probability\n")
  if (converged && isFALSE(post$sampling$ok)) {
    cat("  Downstream inference:     not recommended: the draws of the covariances are not reliable.\n")
    cat("                            Try fewer traits", other, "\n", sep = "")
  } else if (converged) {
    cat("  Downstream inference:     with_imputations(mi, f) then pool_mi()\n")
    note <- .joint_flat_slopes(x)
    if (length(note)) cat(strwrap(note, width = 78L, indent = 28L, exdent = 28L), sep = "\n")
  } else {
    cat("  Downstream inference:     not recommended: the fit ",
        if (isFALSE(post$converged)) "did not converge.\n" else "does not say that it converged.\n", sep = "")
    cat("                            Try fewer traits", other, "\n", sep = "")
  }
  invisible(x)
}

# (rows: the tables come from chains that settled, whatever happened to the best fit they started from)
.joint_usable <- function(post) isTRUE(post$converged) || (!is.null(post$row_model) && isTRUE(post$sampling$ok))
# (an error of its own class: multi_impute_trees() goes on when only some trees lack the species with gaps)
.stop_no_gaps <- function() {
  stop(structure(class = c("pigauto_no_gaps", "error", "condition"), list(call = NULL,
    message = "multi_impute(): no missing cells to impute; every trait cell of the species on the tree is observed. A species that is not on the tree cannot be filled.")))
}

.no_chains <- "The accurate draws of the covariances could not be made for this table. The quick ones of profile_precision = \"fast\" are used."
# profile_precision = "fast": see .joint_pmm_tree_draws() and .cl_draws().
.local_precision <- function(how, frame = parent.frame()) {
  if (how == "fast") withr::local_options(pigauto.class_draws = "normal", .local_envir = frame)
}
