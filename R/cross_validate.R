#' k-fold cross-validation for pigauto trait imputation
#'
#' Evaluates trait-imputation performance by rotating held-out values through
#' k test folds. Hold out trait cells, whole species, or rooted clades.
#' Returns per-fold and aggregated metrics. By default each fold fits the joint model for all
#' traits without the neural network, as \code{\link{impute}} does. Give \code{gnn = TRUE} to test
#' the network.
#'
#' @param data pigauto_data object (output of \code{\link{preprocess_traits}}).
#' @param tree phylo object.
#' @param k integer.  Number of folds, at least 3 (default 5). Each replicate
#'   uses one fold for testing, the next for validation and the rest for
#'   training.
#' @param seeds optional integer vector. Seeds for replicate runs, each used once. The default
#'   \code{NULL} performs one run using the current RNG stream. Cells are
#'   assigned to folds by position, so the folds of a seed also depend on the
#'   order of the tree tips.
#' @param epochs integer.  Training epochs per fold (default 500). They train
#'   the network only, so they have no effect unless \code{gnn = TRUE} is
#'   given.
#' @param verbose logical.  Print progress (default TRUE).
#' @param holdout One of \code{"cell"} (default), \code{"species"},
#'   or \code{"clade"}. Species and clade modes mask every trait and
#'   every observation of each held-out species. They retain the full tree,
#'   including held-out tips.
#' @param threads The most threads the call asks for, or `NULL` (default).
#'   See [impute()] for what it limits and how the default is chosen.
#' @param row_group optional vector with one label for each row of the table that you gave to
#'   \code{preprocess_traits()}, in the same order, for example the research group that measured the row.
#'   Every measured value of a group is then hidden together. Rows with the label \code{NA} are never hidden.
#'   It replaces \code{holdout}, so give one of the two.
#' @details
#' With \code{row_group}, whole groups are put into k folds with similar numbers of rows, partly at random. A group with
#' many rows can still make its fold larger than the others. A species that only one group measured has no values left when
#' that group is hidden, so for that species it is also a test of a new species. The scores of each group are in \code{by_group}.
#' Every trait needs values from at least two species outside the hidden groups. A trait that only one group measured stops the call, so leave it out first.
#' If the group is also one of the covariates, nothing measured shows the effect of a hidden group, so its intervals can become very wide.
#'
#' Where the fits need parts of a phylogenetic graph, \code{cross_validate()} makes
#' them once, shares them across folds and uses
#' \code{k_eigen = 8L} when \code{k_eigen} is omitted. An
#' explicit \code{k_eigen} is used for the shared parts and forwarded to
#' \code{fit_pigauto()}. Cell folds divide observed cells within each trait.
#' Species folds assign entire species at random. Clade folds first cut the
#' rooted tree into many complete clades, each with at most half as many species
#' as a fold (\eqn{n / 2k}, or two if that is less than two; clades of one when the tree has fewer
#' than 2k species). The clades are then put into k folds of similar size, partly
#' at random, so other seeds give other folds. Each clade is always hidden as a
#' whole. Neighbouring clades can fall into the same fold, or into the validation
#' fold, which is hidden too, and then form a larger gap. They can also fall into
#' training folds, so a hidden clade can have measured close relatives. If your
#' own gaps are larger clades than these, a smaller \code{k} usually hides larger ones.
#' The smallest \code{k} is 3, so no clade above one sixth of the species is
#' cut out as one piece. Hide such a clade yourself: set its values to
#' \code{NA}, run \code{impute()}, and compare the fills with the true values.
#' A species that branches off alone, and the species of a large polytomy, count
#' as clades of one. When more than half of the species are clades of one, a message
#' says that the test is close to \code{holdout = "species"}.
#' A rooted \code{ape::phylo} representation is
#' required, as determined by \code{ape::is.rooted()}; a root polytomy may
#' require a root edge. None of the modes are
#' stratified by outcome class. The next fold is used for validation, and the
#' rest for training. Grouped folds require at least two training observations
#' and two training species for each trait.
#'
#' In species, clade and group modes, trait centering, scaling, observed ranges, and
#' other trait-map statistics are recalculated using the training rows only.
#' The trait types, factor levels and log-transform choices from the supplied
#' preprocessed data remain fixed across folds. Specify these in advance when
#' they would otherwise be inferred from held-out values. The phylogeny and
#' any supplied covariates remain available for held-out species. Grouped
#' modes require data freshly constructed by the current preprocess_traits().
#' Cell-mode
#' preprocessing retains its existing whole-data behaviour: the centre and SD of a
#' trait include the hidden values. This matters little with many values. A
#' numeric trait with fewer than two values left for training in a fold is not
#' scored there, and a warning names it.
#' Interpret each metric on its documented scale in
#' \code{\link{evaluate_imputation}}; continuous and count RMSE use latent
#' scales. The coverage of the 95\% intervals is calculated after predictions are
#' decoded, and returned as \code{interval_coverage} whichever rule made the intervals. Clade-structured holdouts need not be exchangeable with the
#' validation cells, so nominal interval coverage is not guaranteed.
#' @return A list of class \code{"pigauto_cv"} with:
#'   \describe{
#'     \item{results}{Data.frame with columns: fold, rep, trait, type,
#'       metric, value.}
#'     \item{summary}{Data.frame with mean and sd across folds/reps for
#'       each trait + metric.}
#'     \item{interval_coverage}{Data.frame of coverage per trait across
#'       folds (if available). \code{n} counts the test cells with a finite
#'       interval whose lower bound does not exceed its upper bound; only
#'       these enter \code{coverage}. \code{interval_method} is the rule that
#'       made the bounds in that fold: \code{"conformal"}, \code{"se"} for
#'       value +/- 1.96 SE (on the log scale for a logged trait), or \code{"conformal_se"}
#'       for a trait that the neural network helps to fill (see \code{\link{fit_pigauto}}).}
#'     \item{conformal_coverage}{An old copy of \code{interval_coverage} that goes in the next version.}
#'     \item{coverage_summary}{Data.frame with one row per trait and interval
#'       method. With \code{interval_method = "se"} a trait can have both,
#'       because each fold decides for itself whether the SE rule applies. In
#'       \code{mean} and \code{sd} every fold with such intervals for the trait
#'       counts equally, and \code{n_folds} is their number over all
#'       replicates. In \code{weighted} every test value counts equally, and
#'       \code{n} is their number, counted again in each replicate.}
#'     \item{k}{Number of folds.}
#'     \item{n_reps}{Number of replicates.}
#'     \item{holdout}{The chosen holdout mode, or \code{"group"} with \code{row_group}.}
#'     \item{by_group}{With \code{row_group}, a data frame like \code{results} with the scores of each hidden group
#'       (column \code{group}). \code{interval_coverage} is the share of its values inside their intervals, and \code{n_values} is the
#'       number of values scored. NULL otherwise.}
#'     \item{fold_assignments}{For grouped modes, a data frame identifying the
#'       held-out species for each fold and replicate; NULL for cell mode.
#'       With \code{row_group}, it names the groups of each fold and their numbers of rows.
#'       In clade mode, species with the same number in \code{clade} (within
#'       one replicate) were hidden as one clade.}
#'   }
#' @seealso [evaluate()] for one fit; [far_from_relatives()]; [impute()].
#' @examples
#' \donttest{
#' data(avonet300, tree300, package = "pigauto")
#' tree <- ape::keep.tip(tree300, tree300$tip.label[seq_len(12L)])
#' traits <- avonet300[match(tree$tip.label, avonet300$Species_Key),
#'                      c("Mass", "Wing.Length"), drop = FALSE]
#' rownames(traits) <- tree$tip.label
#' cv <- cross_validate(preprocess_traits(traits, tree), tree, k = 3L,
#'                      seeds = 1L, verbose = FALSE)
#' print(cv)
#' summary(cv)
#' # Whole-species validation, with the full tree retained:
#' cv_species <- cross_validate(preprocess_traits(traits, tree), tree,
#'                              k = 3L, seeds = 1L, holdout = "species",
#'                              gnn = FALSE, verbose = FALSE)
#' cv_species$fold_assignments
#' # Hide all rows of one group at a time (here three made-up research groups):
#' lab <- rep(c("lab1", "lab2", "lab3"), 4L)
#' cv_lab <- cross_validate(preprocess_traits(traits, tree), tree, k = 3L,
#'                          seeds = 1L, row_group = lab, verbose = FALSE)
#' cv_lab$by_group
#' }
#' @export
cross_validate <- function(data, tree, k = 5L, seeds = NULL,
                           epochs = 500L, verbose = TRUE,
                           holdout = c("cell", "species", "clade"), ..., threads = NULL,
                           row_group = NULL) {
  force(data)
  .local_threads(threads)
  if (!is.null(row_group) && !missing(holdout)) {
    stop("Give `holdout` or `row_group`, not both. With `row_group`, whole groups are hidden.", call. = FALSE)
  }
  holdout <- match.arg(holdout)
  if (!is.null(seeds)) withr::local_preserve_seed()

  if (!inherits(data, "pigauto_data")) {
    stop("'data' must be a pigauto_data object (output of preprocess_traits).")
  }
  if (!inherits(tree, "phylo")) stop("'tree' must be a phylo object.")
  .check_no_decimals(list(k = k, epochs = epochs, seeds = seeds))
  if (!is.numeric(k) || length(k) != 1L || !is.finite(k) || k < 3) {
    stop("cross_validate() needs k >= 3, so that folds remain for training ",
         "after the test and validation folds.", call. = FALSE)
  }
  k <- as.integer(k)
  given <- intersect(names(list(...)), c("baseline", "baseline_full"))
  if (length(given)) {
    stop("cross_validate() does not accept '", given[1L], "': each fold needs a ",
         "baseline that has not seen the fold's hidden values, so ",
         "cross_validate() fits one per fold. Leave the argument out.",
         call. = FALSE)
  }
  if (is.null(seeds)) {
    seeds <- list(NULL)
  } else {
    if (!is.numeric(seeds) || !length(seeds) || any(!is.finite(seeds))) {
      stop("`seeds` must be NULL or a finite numeric vector with at least one value.", call. = FALSE)
    }
    if (anyDuplicated(seeds)) {
      warning("The same seed gives the same folds, so each value in `seeds` is used once.", call. = FALSE)
      seeds <- unique(seeds)
    }
    seeds <- as.list(as.integer(seeds))
  }

  X_scaled  <- data$X_scaled
  trait_map <- data$trait_map
  n         <- nrow(X_scaled)
  p         <- ncol(X_scaled)
  if (!is.null(row_group)) {
    row_group <- .cv_row_group(row_group, data)
    holdout <- "group"
  }

  # Pre-compute graph (depends only on tree, reuse across all folds)
  dots <- list(...)
  k_eigen <- dots$k_eigen %||% 8L
  gnn <- if (is.null(dots$gnn)) eval(formals(fit_pigauto)$gnn) else dots$gnn
  graph <- NULL
  need <- if (!isFALSE(gnn)) .graph_needs_early(dots, data$multi_obs)
  if (length(need)) {
    if (verbose) message("Building phylogenetic graph (reused across folds)...")
    graph <- .graph_parts(tree, need, .resolve_k_eigen(k_eigen, length(tree$tip.label)))
  }

  # Collect per-fold results

  all_results   <- list()
  all_conformal <- list()
  all_assignments <- list()
  all_groups <- list()
  empty <- list()                # (per repeat: the folds in which a trait has no measured value)

  for (rep_i in seq_along(seeds)) {
    seed <- seeds[[rep_i]]

    # Create k non-overlapping folds from observed cells
    folds <- switch(holdout,
      cell = make_cv_folds(X_scaled, k, seed, trait_map),
      group = .cv_group_folds(X_scaled, row_group, k, seed),
      make_grouped_cv_folds(data, tree, k, seed, holdout))
    traits_in <- lapply(folds, function(cells) unique((cells - 1L) %/% n + 1L))
    empty[[rep_i]] <- vapply(trait_map, function(tm) {
      if (all(is.na(X_scaled[, tm$latent_cols[1L]]))) return(0L)
      sum(!vapply(traits_in, function(j) any(tm$latent_cols %in% j), logical(1)))
    }, integer(1))
    if (holdout == "group") {
      all_assignments[[rep_i]] <- data.frame(rep = rep_i, attr(folds, "groups"), stringsAsFactors = FALSE)
    } else if (holdout != "cell") {
      species_folds <- attr(folds, "species_folds")
      for (i in seq_len(k)) {
        members <- sort(species_folds[[i]])
        assigned <- data.frame(rep = rep_i, fold = i,
                               species = data$species_names[members],
                               stringsAsFactors = FALSE)
        if (holdout == "clade") assigned$clade <- attr(folds, "clade_of")[members]
        all_assignments[[length(all_assignments) + 1L]] <- assigned
      }
    }

    for (fold_i in seq_len(k)) {
      if (verbose) {
        message(sprintf("Rep %d/%d, Fold %d/%d%s...",
                        rep_i, length(seeds), fold_i, k,
                        if (is.null(seed)) "" else paste0(" (seed=", seed, ")")))
      }

      # Build splits: fold_i = test, fold_i+1 (mod k) = val, rest = train
      val_fold <- ((fold_i %% k) + 1L)  # next fold wraps around
      test_idx <- folds[[fold_i]]
      val_idx  <- folds[[val_fold]]

      splits <- list(
        val_idx  = val_idx,
        test_idx = test_idx,
        n        = n,
        p        = p
      )

      # Re-estimate trait scaling on training rows for grouped holdouts.
      fold_data <- if (holdout == "cell") data else prepare_grouped_cv_data(data, splits)
      fold_truth <- fold_data$X_scaled
      fold_trait_map <- fold_data$trait_map

      # Fit pigauto for this fold
      # Which model runs is said for the first fold only.
      once <- if (length(all_results)) .muffle_model_notes else identity
      fit <- once(fit_pigauto(
        data    = fold_data,
        tree    = tree,
        splits  = splits,
        graph   = graph,
        epochs  = as.integer(epochs),
        seed    = seed,
        verbose = FALSE,
        ...
      ))

      # Predict on test fold with validation/test cells hidden from DAE
      # context, matching the held-out input used during fit/calibration.
      pred <- predict(fit, return_se = TRUE,
                      .mask_observed_idx = c(splits$val_idx, splits$test_idx))

      few <- .few_training(fold_truth, fold_trait_map, c(val_idx, test_idx))
      splits$test_idx <- .scorable_cells(test_idx, n, fold_trait_map, few)
      splits$val_idx <- .scorable_cells(val_idx, n, fold_trait_map, few, say = FALSE)
      pred$few_training <- NULL                 # (said here)

      # Evaluate using evaluate_imputation (test split)
      eval_df <- evaluate_imputation(
        pred   = pred,
        truth  = fold_truth,
        splits = splits
      )

      # Keep only test-set rows
      eval_test <- eval_df[eval_df$split == "test", , drop = FALSE]

      if (nrow(eval_test) > 0L) {
        # Pivot to long format: one row per (fold, rep, trait, type, metric)
        fold_results <- pivot_eval_to_long(eval_test, fold_i, rep_i)
        all_results[[length(all_results) + 1L]] <- fold_results
      }

      # Coverage of the limits (if available)
      if (!is.null(trait_map)) {
        cov_df <- compute_conformal_coverage_fold(
          pred, fold_truth, splits$test_idx, fold_trait_map, fold_i, rep_i
        )
        if (!is.null(cov_df)) {
          all_conformal[[length(all_conformal) + 1L]] <- cov_df
        }
      }

      if (holdout == "group") {
        all_groups[[length(all_groups) + 1L]] <-
          .cv_score_groups(pred, fold_truth, splits, fold_trait_map, row_group, fold_i, rep_i)
      }
    }
  }

  empty <- Reduce(`+`, empty)
  if (any(empty > 0L)) {
    warning("Some folds hold no measured value of a trait, so its score rests on fewer folds: ",
            paste(paste0(vapply(trait_map, `[[`, "", "name"), " (", empty, " of ", k * length(seeds), " folds empty)")[empty > 0L],
                  collapse = ", "),
            ". Use a smaller `k`.", call. = FALSE)
  }

  # Combine results
  if (length(all_results) == 0L) {
    results <- data.frame(
      fold = integer(0), rep = integer(0), trait = character(0),
      type = character(0), metric = character(0), value = double(0),
      stringsAsFactors = FALSE
    )
  } else {
    results <- do.call(rbind, all_results)
    rownames(results) <- NULL
  }

  # Aggregate: mean and sd per trait + metric
  summary_df <- aggregate_cv_results(results)

  # Coverage of the limits
  interval_coverage <- NULL
  if (length(all_conformal) > 0L) {
    interval_coverage <- do.call(rbind, all_conformal)
    rownames(interval_coverage) <- NULL
  }

  structure(
    list(
      results            = results,
      summary            = summary_df,
      interval_coverage  = interval_coverage,
      conformal_coverage = interval_coverage,   # (old copy)
      coverage_summary   = .cv_coverage_summary(interval_coverage),
      k                  = k,
      n_reps             = length(seeds),
      holdout            = holdout,
      by_group           = if (length(all_groups)) do.call(rbind, all_groups) else NULL,
      fold_assignments   = if (length(all_assignments)) do.call(rbind, all_assignments) else NULL
    ),
    class = "pigauto_cv"
  )
}


# ---- Internal: create k non-overlapping folds from observed cells -----------
#
# For each trait, the observed cells are randomly assigned to k folds.
# This ensures every fold has cells from every trait (when possible).
# Returns a list of k integer vectors (linear column-major indices into
# the n x p matrix).

make_cv_folds <- function(X_scaled, k, seed, trait_map = NULL) {
  if (!is.null(seed)) set.seed(seed)
  n <- nrow(X_scaled)
  p <- ncol(X_scaled)

  if (!is.null(trait_map)) {
    # Trait-level folding: assign observed (species, trait) cells to folds,
    # then expand to latent indices.
    n_traits <- length(trait_map)
    folds_latent <- vector("list", k)
    for (i in seq_len(k)) folds_latent[[i]] <- integer(0)

    for (ti in seq_along(trait_map)) {
      tm <- trait_map[[ti]]
      lc <- tm$latent_cols

      # Observed rows for this trait (check first latent column)
      obs_rows <- which(!is.na(X_scaled[, lc[1]]))
      if (length(obs_rows) == 0L) next

      # Randomly assign observed rows to folds
      fold_assign <- sample(rep(seq_len(k), length.out = length(obs_rows)))

      for (fi in seq_len(k)) {
        rows_fi <- obs_rows[fold_assign == fi]
        if (length(rows_fi) == 0L) next
        # Expand to latent column indices (column-major)
        for (lj in lc) {
          folds_latent[[fi]] <- c(folds_latent[[fi]],
                                  rows_fi + (lj - 1L) * n)
        }
      }
    }
    return(folds_latent)
  }

  # Fallback: no trait_map, fold at individual cell level
  observed <- which(!is.na(X_scaled))
  if (length(observed) == 0L) {
    stop("No observed cells in X_scaled.")
  }
  fold_assign <- sample(rep(seq_len(k), length.out = length(observed)))
  lapply(seq_len(k), function(i) observed[fold_assign == i])
}


# ---- Internal: pivot evaluate_imputation output to long format ---------------

pivot_eval_to_long <- function(eval_df, fold, rep) {
  metric_cols <- c("rmse", "pearson_r", "coverage_95", "mae",
                   "spearman_rho", "accuracy", "brier", "zero_accuracy",
                   "aitchison", "rmse_clr", "simplex_mae")
  metric_cols <- intersect(metric_cols, names(eval_df))
  rows <- list()

  for (i in seq_len(nrow(eval_df))) {
    for (mc in metric_cols) {
      val <- eval_df[[mc]][i]
      if (!is.na(val)) {
        rows[[length(rows) + 1L]] <- data.frame(
          fold   = fold,
          rep    = rep,
          trait  = eval_df$trait[i],
          type   = eval_df$type[i],
          metric = mc,
          value  = val,
          stringsAsFactors = FALSE
        )
      }
    }
  }

  if (length(rows) == 0L) return(NULL)
  do.call(rbind, rows)
}


# ---- Internal: aggregate CV results to mean +/- sd --------------------------

aggregate_cv_results <- function(results) {
  if (nrow(results) == 0L) {
    return(data.frame(
      trait = character(0), type = character(0), metric = character(0),
      mean = double(0), sd = double(0), n_folds = integer(0),
      stringsAsFactors = FALSE
    ))
  }

  keys <- unique(results[, c("trait", "type", "metric")])
  rows <- vector("list", nrow(keys))

  for (i in seq_len(nrow(keys))) {
    mask <- results$trait  == keys$trait[i] &
            results$type   == keys$type[i] &
            results$metric == keys$metric[i]
    vals <- results$value[mask]

    rows[[i]] <- data.frame(
      trait   = keys$trait[i],
      type    = keys$type[i],
      metric  = keys$metric[i],
      mean    = mean(vals, na.rm = TRUE),
      sd      = stats::sd(vals, na.rm = TRUE),
      n_folds = length(vals),
      stringsAsFactors = FALSE
    )
  }

  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}


# ---- Internal: conformal coverage on test fold cells -------------------------

compute_conformal_coverage_fold <- function(pred, X_scaled, test_idx,
                                            trait_map, fold, rep) {
  lower_all <- pred$interval_lower %||% pred$conformal_lower   # (objects of older versions)
  upper_all <- pred$interval_upper %||% pred$conformal_upper
  if (is.null(lower_all) || is.null(upper_all)) {
    return(NULL)
  }

  n <- nrow(X_scaled)
  rows <- list()

  for (tm in trait_map) {
    nm <- tm$name
    lc <- tm$latent_cols

    if (!(tm$type %in% c("continuous", "count", "ordinal", "proportion", "zi_count"))) next
    # A zero-heavy count has limits for its size, given that it is not zero.
    size <- if (tm$type == "zi_count") lc[2L] else lc[1L]

    # Find test rows for this trait's first latent column
    row_i <- ((test_idx - 1L) %% n) + 1L
    col_j <- ((test_idx - 1L) %/% n) + 1L
    keep  <- which(col_j == lc[1])
    ri    <- row_i[keep]
    if (length(ri) == 0L) next

    # Truth in original scale
    truth_latent <- X_scaled[ri, size]
    if (tm$type == "zi_count") truth_latent[!(X_scaled[ri, lc[1L]] > 0.5)] <- NA
    ok <- is.finite(truth_latent)
    if (sum(ok) == 0L) next

    # Back-transform truth to original scale for comparison with intervals
    if (tm$type == "continuous") {
      truth_orig <- truth_latent[ok] * tm$sd + tm$mean
      if (isTRUE(tm$log_transform)) truth_orig <- exp(truth_orig)
    } else if (tm$type == "count") {
      truth_orig <- count_from_latent(truth_latent[ok], tm)
    } else if (tm$type == "zi_count") {
      truth_orig <- count_from_latent(truth_latent[ok], tm)
    } else if (tm$type == "proportion") {
      truth_orig <- stats::plogis(truth_latent[ok] * tm$sd + tm$mean)
    } else {
      truth_orig <- round(truth_latent[ok] * tm$sd + tm$mean)
    }

    lower <- lower_all[ri[ok], nm]
    upper <- upper_all[ri[ok], nm]

    # Only finite, ordered intervals count towards coverage and n
    valid <- is.finite(lower) & is.finite(upper) & lower <= upper
    if (!any(valid)) next
    covered <- .inside_trait(truth_orig, lower, upper, tm)
    coverage <- mean(covered[valid])

    rows[[length(rows) + 1L]] <- data.frame(
      fold     = fold,
      rep      = rep,
      trait    = nm,
      type     = tm$type,
      coverage = coverage,
      n        = sum(valid),
      # The rule that made the bounds; it can differ between folds.
      interval_method = if (nm %in% names(pred$interval_method)) {
        pred$interval_method[[nm]]
      } else "conformal",
      stringsAsFactors = FALSE
    )
  }

  if (length(rows) == 0L) return(NULL)
  do.call(rbind, rows)
}


# One row per trait and interval method: every fold counts equally in `mean`
# and `sd`, and every test value counts equally in `weighted`.
.cv_coverage_summary <- function(coverage) {
  if (is.null(coverage) || !nrow(coverage)) return(NULL)
  # Results saved by an older version may not name the method.
  if (is.null(coverage$interval_method)) coverage$interval_method <- "conformal"
  keys <- unique(coverage[c("trait", "interval_method")])
  out <- do.call(rbind, lapply(seq_len(nrow(keys)), function(i) {
    d <- coverage[coverage$trait == keys$trait[i] &
                    coverage$interval_method == keys$interval_method[i], , drop = FALSE]
    data.frame(trait = keys$trait[i], type = d$type[1L],
               interval_method = keys$interval_method[i], mean = mean(d$coverage),
               sd = stats::sd(d$coverage),
               weighted = sum(d$coverage * d$n) / sum(d$n), n = sum(d$n),
               n_folds = nrow(d),
               stringsAsFactors = FALSE)
  }))
  rownames(out) <- NULL
  out
}

# Species per fold, one line per replicate (at most three lines).
.cv_print_fold_sizes <- function(x) {
  a <- x$fold_assignments
  if (is.null(a)) return(invisible())
  if (identical(x$holdout, "group")) {
    cat(length(unique(a$group)), " groups, each hidden as a whole. Scores of each group: see $by_group\n", sep = "")
    return(invisible())
  }
  sizes <- table(factor(a$rep), factor(a$fold, levels = seq_len(x$k)))
  for (i in seq_len(min(3L, nrow(sizes)))) {
    clades <- if (!is.null(a$clade)) {
      here <- a[a$rep == as.integer(rownames(sizes)[i]), ]
      sprintf(" (cut into %d clades, the largest with %d species)",
              length(unique(here$clade)), max(table(here$clade)))
    } else ""
    cat(if (nrow(sizes) > 1L) sprintf("Species per fold, replicate %d: ", i) else "Species per fold: ",
        paste(sizes[i, ], collapse = ", "), clades, "\n", sep = "")
  }
  if (nrow(sizes) > 3L) cat("Other replicates: see $fold_assignments\n")
  invisible()
}

# ---- Print and summary methods -----------------------------------------------

#' Print a cross-validation summary.
#'
#' Displays the number of folds and replicates, then reports each trait's
#' mean and standard deviation for every metric. Returns \code{x} invisibly.
#' Additional arguments are ignored by this print method.
#'
#' @param x A \code{pigauto_cv} object returned by \code{cross_validate()}.
#' @rdname cross_validate
#' @section Printing:
#' \code{print.pigauto_cv()} reports \code{k} folds and the replicate count,
#' the number of species per fold (species and clade modes),
#' followed by each trait's metric means and SDs. Displayed \code{n} is the
#' number of represented fold-by-replicate metric rows, not just the fold
#' count. This count includes rows with missing metric values; means and
#' SDs omit those values. When available, a separate conformal block shows
#' mean coverage and its SD over folds against a nominal 95% target, and
#' the coverage when every test value counts equally. If the SE rule made
#' some of the intervals, each line names its interval method. The target is
#' not a guarantee. Empty summaries print \dQuote{No results.} The method
#' ignores \code{...} and returns \code{x} invisibly.
#' @export
print.pigauto_cv <- function(x, ...) {
  cat(sprintf("%d-fold cross-validation (%d replicate%s)\n",
              x$k, x$n_reps, if (x$n_reps > 1L) "s" else ""))
  .cv_print_fold_sizes(x)
  rule <- paste(rep("\u2500", 50), collapse = "")
  cat(rule, "\n")


  if (nrow(x$summary) == 0L) {
    cat("No results.\n")
    return(invisible(x))
  }

  # Build display table
  traits <- unique(x$summary$trait)
  for (tr in traits) {
    sub <- x$summary[x$summary$trait == tr, , drop = FALSE]
    tp  <- sub$type[1]
    cat(sprintf("%-25s [%s]\n", tr, tp))

    for (i in seq_len(nrow(sub))) {
      cat(sprintf("  %-18s %7.4f +/- %.4f  (n=%d)\n",
                  sub$metric[i], sub$mean[i], sub$sd[i], sub$n_folds[i]))
    }
  }

  # Conformal coverage summary
  covered <- x$interval_coverage %||% x$conformal_coverage   # (objects of older versions)
  if (!is.null(covered) && nrow(covered) > 0L) {
    cat(if (any(c("se", "mixed") %in% covered$interval_method)) {
      "\nInterval coverage (95% target; [se] = value +/- 1.96 SE, on the log scale for logged traits):\n"
    } else {
      "\nConformal coverage (95% target):\n"
    })
    cov <- .cv_coverage_summary(covered)
    label <- if (any(c("se", "mixed") %in% cov$interval_method)) {
      sprintf("%s [%s]", cov$trait, cov$interval_method)
    } else cov$trait
    for (i in seq_len(nrow(cov))) {
      cat(sprintf("  %-25s %.3f +/- %.3f  (n=%d; %.3f when all %d test values%s count equally)\n",
                  label[i], cov$mean[i], cov$sd[i], cov$n_folds[i], cov$weighted[i], cov$n[i],
                  if (isTRUE(x$n_reps > 1L)) sprintf(" of the %d replicates", x$n_reps) else ""))
    }
  }

  invisible(x)
}

#' Print a compact summary of cross-validation results
#'
#' @rdname cross_validate
#' @aliases summary.pigauto_cv
#' @usage \method{summary}{pigauto_cv}(object, ...)
#' @param object A \code{pigauto_cv} object returned by
#'   \code{cross_validate()}.
#' @param ... Other arguments for \code{\link{fit_pigauto}}, for example \code{gnn = TRUE}. \code{baseline} and
#'   \code{baseline_full} are refused, because each fold fits its own baseline without the hidden
#'   values. The print and summary methods ignore \code{...}.
#' @return Invisibly returns the summary data frame stored in
#'   \code{object$summary}.
#' @section Summary method:
#' \code{summary.pigauto_cv()} prints a compact per-trait table with RMSE,
#' Pearson \eqn{r} for continuous traits, Spearman \eqn{\rho} for ordinal
#' traits, and accuracy when returned (binary/categorical accuracy or
#' multi-proportion dominant-component accuracy). A dash means the metric
#' row is absent. A present but nonfinite metric may display \code{NA} or
#' \code{NaN}. An empty summary prints \dQuote{No results.} The full
#' \code{object$summary} data frame, which can contain metrics omitted from
#' this display, is returned invisibly. The method ignores \code{...}.
#' @export
summary.pigauto_cv <- function(object, ...) {
  cat(sprintf("%d-fold cross-validation (%d replicate%s)\n",
              object$k, object$n_reps,
              if (object$n_reps > 1L) "s" else ""))
  rule <- paste(rep("\u2500", 70), collapse = "")
  cat(rule, "\n")

  if (nrow(object$summary) == 0L) {
    cat("No results.\n")
    return(invisible(object$summary))
  }

  # Wide-format display with key metrics per trait type
  traits <- unique(object$summary$trait)

  # Header
  cat(sprintf("%-25s %-12s %15s %15s %15s\n",
              "Trait", "Type", "RMSE (mean+/-sd)",
              "r (mean+/-sd)", "Acc (mean+/-sd)"))
  cat(paste(rep("\u2500", 85), collapse = ""), "\n")

  for (tr in traits) {
    sub <- object$summary[object$summary$trait == tr, , drop = FALSE]
    tp  <- sub$type[1]

    # Extract key metrics
    fmt_metric <- function(metric_name) {
      row <- sub[sub$metric == metric_name, , drop = FALSE]
      if (nrow(row) == 0L) return("\u2500")
      sprintf("%.3f +/- %.3f", row$mean[1], row$sd[1])
    }

    rmse_str <- fmt_metric("rmse")
    r_str    <- if (!tp %in% c("ordinal", "binary", "categorical")) {
      fmt_metric("pearson_r")
    } else if (tp == "ordinal") {
      s <- fmt_metric("spearman_rho")
      if (s != "\u2500") paste0(s, " (rho)") else s
    } else {
      "\u2500"
    }
    acc_str <- fmt_metric("accuracy")

    cat(sprintf("%-25s %-12s %15s %15s %15s\n",
                tr, tp, rmse_str, r_str, acc_str))
  }

  invisible(object$summary)
}

# The group label of each row of X_scaled, whose order can differ from the user's table.
.cv_row_group <- function(row_group, data) {
  used <- data$input_row_order
  if (is.null(used)) stop("`row_group` needs data made by the current preprocess_traits(); run it again.", call. = FALSE)
  if (is.data.frame(row_group) || is.list(row_group) || !is.null(dim(row_group))) {
    stop("`row_group` must be a vector with one label for each row, for example my_data$lab.", call. = FALSE)
  }
  last <- max(used, na.rm = TRUE)
  if (length(row_group) < last) {
    stop("`row_group` has ", length(row_group), " label(s), but the table given to preprocess_traits() has at least ",
         last, " rows. Give one label for each row.", call. = FALSE)
  }
  if (length(row_group) > last) {
    warning("`row_group` has ", length(row_group), " labels, but the last row that pigauto uses is row ", last,
            ". This is right only if the rows after it belong to species outside the tree.", call. = FALSE)
  }
  as.character(row_group)[used]
}

# Whole groups into k folds with similar numbers of rows.
.cv_group_folds <- function(X_scaled, row_group, k, seed) {
  if (!is.null(seed)) set.seed(seed)
  n <- nrow(X_scaled)
  measured <- rowSums(!is.na(X_scaled)) > 0L & !is.na(row_group)
  rows <- split(which(measured), row_group[measured])
  if (length(rows) < k) {
    stop("`row_group` has ", length(rows), " group(s) with measured values, fewer than k = ", k, ". ",
         if (length(rows) >= 3L) paste0("Use k = ", length(rows), " or less.") else "At least three groups are needed.",
         call. = FALSE)
  }
  fold_of <- .cv_balance_clades(lengths(rows), k)
  folds <- lapply(seq_len(k), function(i) {
    here <- sort(unlist(rows[fold_of == i], use.names = FALSE))
    idx <- as.integer(outer(here, seq_len(ncol(X_scaled)) - 1L, function(r, j) r + j * n))
    idx[!is.na(X_scaled[idx])]
  })
  groups <- data.frame(fold = fold_of, group = names(rows), rows = lengths(rows, use.names = FALSE), stringsAsFactors = FALSE)
  attr(folds, "groups") <- groups[order(groups$fold), ]
  rownames(attr(folds, "groups")) <- NULL
  folds
}

# The scores of each group hidden in one fold, in the long format of `results`.
.cv_score_groups <- function(pred, truth, splits, trait_map, row_group, fold, rep) {
  group <- row_group[((splits$test_idx - 1L) %% nrow(truth)) + 1L]
  out <- lapply(unique(group), function(g) {
    one <- splits
    one$test_idx <- splits$test_idx[group == g]
    e <- evaluate_imputation(pred = pred, truth = truth, splits = one)
    e <- e[e$split == "test", , drop = FALSE]
    if (!nrow(e)) return(NULL)
    long <- pivot_eval_to_long(e, fold, rep)
    more <- function(trait, metric, value) data.frame(
      fold = fold, rep = rep, trait = trait, type = e$type[match(trait, e$trait)], metric = metric, value = value,
      stringsAsFactors = FALSE)
    long <- rbind(long, more(e$trait, "n_values", as.numeric(e$n)))
    cov <- compute_conformal_coverage_fold(pred, truth, one$test_idx, trait_map, fold, rep)
    if (!is.null(cov)) long <- rbind(long, more(cov$trait, "interval_coverage", cov$coverage))
    data.frame(group = g, long, stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, out)
  rownames(out) <- NULL
  out
}

# Assign complete species or complete rooted subtrees to folds. Every latent
# column and every observation belonging to a selected species is masked.
make_grouped_cv_folds <- function(data, tree, k, seed, holdout) {
  if (!is.null(seed)) set.seed(seed)
  if (!identical(data$species_names, tree$tip.label)) {
    stop("Data species must match tree tips in the same order.", call. = FALSE)
  }
  n_tip <- length(tree$tip.label)
  if (k > n_tip) stop("k cannot exceed the number of species.", call. = FALSE)
  if (holdout == "species") {
    assignment <- sample(rep(seq_len(k), length.out = n_tip))
    species_folds <- lapply(seq_len(k), function(i) which(assignment == i))
  } else {
    if (!ape::is.rooted(tree)) stop("A rooted tree is required for clade holdouts.", call. = FALSE)
    edge <- tree$edge
    roots <- setdiff(unique(edge[, 1L]), edge[, 2L])
    if (length(roots) != 1L) stop("A rooted tree is required for clade holdouts.", call. = FALSE)
    clades <- .cv_clades(edge, roots, n_tip, max_size = .cv_clade_cap(n_tip, k))
    if (sum(lengths(clades) == 1L) > n_tip / 2) {
      message("With this tree and k = ", k, ", ", sum(lengths(clades) == 1L), " of ", n_tip,
              " species are hidden as clades of one, so holdout = \"clade\" is close to ",
              "holdout = \"species\".")
    }
    fold_of <- .cv_balance_clades(lengths(clades), k)
    species_folds <- lapply(seq_len(k), function(i) unlist(clades[fold_of == i]))
    clade_of <- integer(n_tip)
    clade_of[unlist(clades)] <- rep(seq_along(clades), lengths(clades))
  }
  n <- nrow(data$X_scaled)
  p <- ncol(data$X_scaled)
  row_species <- if (isTRUE(data$multi_obs)) data$obs_to_species else seq_len(n)
  folds <- lapply(species_folds, function(species) {
    rows <- which(row_species %in% species)
    idx <- as.integer(as.vector(outer(rows, seq_len(p) - 1L, function(r, j) r + j * n)))
    idx <- idx[!is.na(data$X_scaled[idx])]
    if (!length(idx)) {
      stop("A grouped fold has no observed trait values; use fewer folds or a different seed.", call. = FALSE)
    }
    idx
  })
  attr(folds, "species_folds") <- species_folds
  if (holdout == "clade") attr(folds, "clade_of") <- clade_of
  folds
}

# Largest clade that is hidden as one piece: half a fold, so that a fold holds
# several clades and folds can be filled evenly. At least two species, unless
# the tree has fewer than 2k species.
.cv_clade_cap <- function(n_tip, k) {
  min(n_tip %/% k, max(2L, n_tip %/% (2L * k)))
}

# Cut the tree into the largest complete clades of at most `max_size` species.
# Returns a list of tip numbers, one element per clade. A species that branches
# off alone between larger clades is a clade of its own.
.cv_clades <- function(edge, root, n_tip, max_size) {
  children <- split(edge[, 2L], factor(edge[, 1L], levels = seq_len(max(edge))))
  # Parents before children, without recursion (trees can be very deep).
  order <- integer(max(edge))
  order[1L] <- root
  filled <- 1L
  at <- 1L
  while (at <= filled) {
    ch <- children[[order[at]]]
    if (length(ch)) {
      order[filled + seq_along(ch)] <- ch
      filled <- filled + length(ch)
    }
    at <- at + 1L
  }
  order <- order[seq_len(filled)]
  parent <- integer(max(edge))
  parent[edge[, 2L]] <- edge[, 1L]
  size <- as.integer(seq_len(max(edge)) <= n_tip)
  for (node in rev(order)) {
    if (parent[node] > 0L) size[parent[node]] <- size[parent[node]] + size[node]
  }
  top <- integer(max(edge))
  for (node in order) {
    above <- if (parent[node] > 0L) top[parent[node]] else 0L
    top[node] <- if (above > 0L) above else if (size[node] <= max_size) node else 0L
  }
  unname(split(seq_len(n_tip), top[seq_len(n_tip)]))
}

# Put clades into k folds of similar size, larger clades first. Each clade goes
# to a random fold that still has room, or to the smallest fold when none has.
# Room is rounded down, so that what is left over is shared out one by one.
# Seeds therefore give different folds.
.cv_balance_clades <- function(sizes, k) {
  room <- sum(sizes) %/% k
  load <- integer(k)
  fold <- integer(length(sizes))
  todo <- order(-sizes, stats::runif(length(sizes)))
  for (i in seq_along(todo)) {
    empty <- which(load == 0L)
    fits <- which(load + sizes[todo[i]] <= room)
    pick <- if (length(todo) - i + 1L <= length(empty)) empty else
      if (length(fits)) fits else which(load == min(load))
    f <- pick[sample.int(length(pick), 1L)]
    fold[todo[i]] <- f
    load[f] <- load[f] + sizes[todo[i]]
  }
  fold
}

.cv_trait_help <- "Every trait needs measured values outside the hidden groups. Leave this trait out of the table, or hide single values (holdout = \"cell\")."

# Holdout rows are hidden when estimating trait-specific transformations.
# The original trait types, factor levels, and log-transform choices are
# treated as an input schema; the numerical scaling is learned per fold.
prepare_grouped_cv_data <- function(data, splits) {
  if (is.null(data$X_original) || is.null(data$preprocess_center) || is.null(data$preprocess_scale)) {
    stop("Grouped cross-validation requires a freshly preprocessed data object; rerun preprocess_traits().", call. = FALSE)
  }
  n <- nrow(data$X_scaled)
  held_rows <- unique(((c(splits$val_idx, splits$test_idx) - 1L) %% n) + 1L)
  training <- data$X_original
  training[held_rows, ] <- NA
  tmap <- data$trait_map
  for (tm in tmap) {
    cols <- if (tm$type == "multi_proportion") tm$input_cols else tm$name
    observed <- stats::complete.cases(training[, cols, drop = FALSE])
    if (sum(observed) < 2L) {
      stop("Trait ", sQuote(tm$name), " has fewer than two training observations in a grouped fold. ", .cv_trait_help, call. = FALSE)
    }
    row_species <- if (isTRUE(data$multi_obs)) data$obs_to_species else seq_len(n)
    if (length(unique(row_species[observed])) < 2L) {
      stop("Trait ", sQuote(tm$name), " has fewer than two training species in a grouped fold. ", .cv_trait_help, call. = FALSE)
    }
  }
  standalone <- tmap[vapply(tmap, function(x) x$type != "multi_proportion", logical(1))]
  types <- vapply(standalone, `[[`, character(1), "type")
  groups <- lapply(tmap[vapply(tmap, function(x) x$type == "multi_proportion", logical(1))], `[[`, "input_cols")
  logs <- vapply(standalone, function(x) isTRUE(x$log_transform), logical(1))
  new_map <- build_trait_map(training, types, names(logs)[logs],
                             data$preprocess_center, data$preprocess_scale,
                             multi_proportion_groups = groups)
  if (!identical(vapply(tmap, `[[`, integer(1), "n_latent"),
                 vapply(new_map, `[[`, integer(1), "n_latent"))) {
    stop("Grouped fold changed the trait schema.", call. = FALSE)
  }
  data$trait_map <- new_map
  data$X_scaled <- encode_to_latent(data$X_original, new_map)$X
  data$means <- vapply(new_map, function(x) if (length(x$mean) == 1L) x$mean else NA_real_, numeric(1))
  data$sds <- vapply(new_map, function(x) if (length(x$sd) == 1L) x$sd else NA_real_, numeric(1))
  data
}
