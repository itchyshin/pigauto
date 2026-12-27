# Issue 379, version B: joint multiple-imputation draws from the one latent
# model (tree part + non-tree part, fitted by REML; R/tree_reml2.R).
#
# All hidden cells of all traits and species are drawn together from their
# joint conditional distribution (.joint_pmm_tree_draws()); the covariance
# parameters of every draw come from their approximate sampling
# distribution, so the draws carry that uncertainty too (a short Markov chain
# for these parameters only).
#
# Scope of this first version: the tables the "posterior" route takes
# (continuous traits, one row per species, no covariates). Returns NULL when
# the latent model does not cover every trait, and the caller then uses the
# older route.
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
  if (any(types != "continuous")) return(NULL)
  X <- data$X_scaled
  rownames(X) <- data$species_names
  in_traits <- !is.na(data$input_row_order)
  if (!anyNA(X[in_traits, , drop = FALSE])) {
    stop("multi_impute(): no missing cells to impute; every trait cell in ",
         "`traits` is observed.", call. = FALSE)
  }
  t0 <- proc.time()[[3L]]
  lat <- .fit_baseline_latent(data, tree)
  if (is.null(lat) || length(lat$cols) < ncol(X) || is.null(lat$fit$engine)) return(NULL)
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
  sampling$ok <- .chains_ok(sampling, m)
  if (!sampling$ok) {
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
    Xk[miss] <- d[rownames(X), colnames(X), drop = FALSE][miss]
    Xk
  })
  .joint_mi_object(lat_draw, X, data, traits, tree, species_col, t0 = t0, posterior = list(
    converged     = isTRUE(lat$fit$converged),
    sampling      = sampling,
    params        = .latent_params(lat$fit, colnames(X), c("lambda", "mean", "prior")),
    pair_counts   = .mip_pair_counts(X)))
}

# The result object from the draws of the whole table on the latent scale.
.joint_mi_object <- function(lat_draw, X, data, traits, tree, species_col, posterior, t0) {
  trait_map <- data$trait_map
  types <- vapply(trait_map, `[[`, character(1), "type")
  names(types) <- vapply(trait_map, `[[`, character(1), "name")
  miss <- is.na(X)
  complete <- function(Xk) {
    build_completed(traits, .dcb_decode_latent(Xk, trait_map),
                    species_col = species_col,
                    input_row_order = data$input_row_order,
                    trait_map = trait_map)
  }
  datasets <- lapply(lat_draw, function(Xk) complete(Xk)$completed)
  pooled <- complete(Reduce(`+`, lat_draw) / length(lat_draw))
  imputed_mask <- pooled$imputed_mask

  # Spread and 95% interval of every hidden cell, on the scale of the data.
  cells <- which(miss, arr.ind = TRUE)
  cell_trait <- match(cells[, 2L], vapply(trait_map, function(tm) tm$latent_cols[1L],
                                          integer(1)))
  dec <- vapply(lat_draw, function(Xk) {
    v <- Xk[miss]
    for (k in unique(cell_trait)) {
      tm <- trait_map[[k]]; sel <- cell_trait == k
      v[sel] <- v[sel] * tm$sd + tm$mean
      if (isTRUE(tm$log_transform)) v[sel] <- .exp_fill(v[sel], tm$name)
    }
    v
  }, numeric(sum(miss)))
  if (!is.matrix(dec)) dec <- matrix(dec, nrow = 1L)
  in_row <- data$input_row_order[cells[, 1L]]
  ok <- !is.na(in_row)
  # 0 for a measured cell, NA for a gap without draws (species not in the tree).
  se <- ifelse(is.na(traits[colnames(imputed_mask)]), NA_real_, 0)
  dimnames(se) <- dimnames(imputed_mask)
  se[cbind(in_row[ok], match(names(types)[cell_trait[ok]], colnames(se)))] <-
    apply(dec, 1L, .column_sd)[ok]
  q <- t(apply(dec, 1L, stats::quantile, probs = c(0.025, 0.5, 0.975), names = FALSE))
  cell_interval <- data.frame(row = as.integer(in_row), trait = names(types)[cell_trait],
                              lower = q[, 1L], upper = q[, 3L], median = q[, 2L],
                              stringsAsFactors = FALSE)[ok, , drop = FALSE]
  rownames(cell_interval) <- NULL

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
      posterior    = c(list(cell_interval = cell_interval), posterior,
                       list(wall_s = proc.time()[[3L]] - t0))
    ),
    class = c("pigauto_posterior_mi", "pigauto_mi", "list"))
}

# print() body for draws_method = "joint".
.print_joint_mi <- function(x, n_sp, traits, p, n_imp_cells, total_cells, pct) {
  post <- x$posterior
  cat("pigauto multiple imputation (one joint model for all traits, REML)\n")
  cat(sprintf("  M        : %d completed datasets (all gaps drawn together)\n", x$m))
  cat(sprintf("  Species  : %d\n", n_sp))
  cat(sprintf("  Traits   : %d -- %s\n", p, paste(traits, collapse = ", ")))
  cat(sprintf("  Cells    : %d targeted / %d total (%s)\n",
              n_imp_cells, total_cells, .fmt_pct(pct)))
  lam <- post$params$lambda[traits]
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
  cat("  Per-cell 95% intervals:   mi$posterior$cell_interval\n")
  if (converged && isFALSE(post$sampling$ok)) {
    cat("  Downstream inference:     not recommended: the chains did not settle.\n")
    cat("                            Try fewer traits, or draws_method = \"posterior\"\n")
  } else if (converged) {
    cat("  Downstream inference:     with_imputations(mi, f) then pool_mi()\n")
  } else {
    cat("  Downstream inference:     not recommended: the fit ",
        if (isFALSE(post$converged)) "did not converge.\n" else "does not say that it converged.\n", sep = "")
    cat("                            Try fewer traits, or draws_method = \"posterior\"\n")
  }
  invisible(x)
}

# (rows: the tables come from chains that settled, whatever happened to the best fit they started from)
.joint_usable <- function(post) isTRUE(post$converged) || (!is.null(post$row_model) && isTRUE(post$sampling$ok))
