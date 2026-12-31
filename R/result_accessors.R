#' Get the completed data set
#'
#' @param result A `pigauto_result`.
#' @return The input-shaped data frame returned by [impute()], with observed
#'   trait values and non-trait columns retained. Predictions fill modeled
#'   missing trait cells when available; cells that could not be filled remain
#'   `NA`.
#' @seealso [impute()]. For analyses that should carry imputation
#'   uncertainty, use [multi_impute()] and extract its `m` datasets with
#'   [get_imputed_datasets()] instead of a single completion.
#' @examples
#' \dontrun{completed_data(result)}
#' @export
completed_data <- function(result) {
  if (inherits(result, "pigauto_mi")) {
    stop("`result` comes from multi_impute() and holds ", length(result$datasets), " completed data sets. ",
         "Use get_imputed_datasets(), or result$datasets[[1]] for the first one.", call. = FALSE)
  }
  if (!inherits(result, "pigauto_result")) stop("`result` must be a pigauto_result.", call. = FALSE)
  result$completed
}

#' Get the completed data sets from multiple imputation
#'
#' Returns the list of completed data sets stored in a multiple-imputation
#' object, equivalent to `mi$datasets`.
#'
#' @param mi A `pigauto_mi` object from [multi_impute()],
#'   [multi_impute_trees()], or the deprecated [multi_impute_analysis()].
#' @return A list of `mi$m` input-shaped data frames. Observed cells are
#'   preserved; missing trait cells vary across datasets according to the
#'   draw mechanism. Check `mi$draws_method` before analysing them:
#'   `"joint"` (the default) and `"posterior"` draws support the documented pooling workflow via
#'   [with_imputations()] and [pool_mi()], while `"conformal"` and
#'   `"mc_dropout"` draws are prediction diagnostics that describe the
#'   spread of plausible imputed values and are refused by the pooling
#'   functions. Datasets from [multi_impute_analysis()] have
#'   \code{draws_method = "analysis_aware"} and can also be pooled. So can the datasets that [multi_impute_trees()] makes by
#'   default (`"joint"`); `mi$tree_index` records the tree behind each one.
#' @seealso [multi_impute()], [with_imputations()], [pool_mi()], and
#'   [completed_data()] for the single completion returned by [impute()].
#' @examples
#' \dontrun{
#' mi <- multi_impute(traits, tree, m = 20)
#' datasets <- get_imputed_datasets(mi)
#' }
#' @export
get_imputed_datasets <- function(mi) {
  if (inherits(mi, "pigauto_result")) {
    stop("`mi` is a pigauto_result from impute(), which holds a single ",
         "completion; use completed_data(), or call multi_impute() for m ",
         "imputed datasets.", call. = FALSE)
  }
  if (!inherits(mi, "pigauto_mi")) {
    stop("`mi` must be a pigauto_mi object from multi_impute() ",
         "or multi_impute_trees().", call. = FALSE)
  }
  mi$datasets
}

.describe_pigauto_result <- function() {
  data.frame(
    role = c("completed", "prediction", "uncertainty", "conformal", "inference"),
    text = c("Completed data preserve observed cells and fill only modeled missing cells.",
             "Predictions are all-cell diagnostic outputs, not a second completed data set.",
             "Uncertainty is type-dependent; discrete values are not Gaussian standard errors.",
             "Each interval has a nominal 95% level, which holds as far as the model fits the data.",
             paste("This is one filled table. A regression on it treats filled values as measured,",
                   "so its standard errors are usually too small. See ?multi_impute.")),
    stringsAsFactors = FALSE
  )
}

#' Summarise a pigauto result
#'
#' @param object A `pigauto_result`.
#' @param ... Unused.
#' @return Visibly returns a `summary_pigauto_result` list with:
#'   \describe{
#'     \item{`check`}{The stored input check, or a notice when unavailable.}
#'     \item{`counts`}{`filled`: successfully filled target trait cells;
#'       `observed`: observed target trait cells; `unresolved`: target trait
#'       cells still missing; `not_modeled`: missing trait cells in excluded
#'       data-only rows.}
#'     \item{`per_trait`}{A data.frame of per-trait successful fill counts.}
#'     \item{`output_roles`}{Descriptions of completed data, prediction,
#'       uncertainty, conformal, and inference roles.}
#'     \item{`evaluation`}{The stored evaluation results.}
#'   }
#' @details The summary object is returned visibly. Its print method shows
#'   only the four aggregate counts and a generic role notice. Inspect the
#'   corresponding fields for per-trait counts, check details, and evaluation
#'   metrics; these are not printed. The dots argument is unused.
#' @seealso [completed_data()] for the filled table; [plot.pigauto_result()]; [pigauto_report()].
#' @examples
#' \donttest{
#' data(avonet300, tree300)
#' tree <- ape::keep.tip(tree300, tree300$tip.label[seq_len(30L)])
#' traits <- avonet300[match(tree$tip.label, avonet300$Species_Key),
#'                     c("Mass", "Wing.Length"), drop = FALSE]
#' rownames(traits) <- tree$tip.label
#' traits$Mass[1:3] <- NA
#' result <- impute(traits, tree, verbose = FALSE, seed = 1)
#' summary(result)
#' }
#' @export
summary.pigauto_result <- function(object, ...) {
  mask <- object$imputed_mask
  trait_cols <- if (!is.null(mask)) colnames(mask) else character()
  target_rows <- rep(TRUE, nrow(object$completed))
  if (inherits(object$check, "pigauto_check")) {
    data_only <- object$check$species$data_only$names
    ids <- if (is.null(object$check$species$species_col)) .row_names_text(object$completed) else .as_species_names(object$completed[[object$check$species$species_col]])
    target_rows <- !(ids %in% data_only)
  }
  completed_traits <- if (length(trait_cols)) object$completed[, trait_cols, drop = FALSE] else NULL
  successful_fills <- if (length(trait_cols)) mask & !is.na(as.matrix(completed_traits)) else NULL
  per_trait <- if (length(trait_cols)) stats::setNames(
    as.integer(colSums(successful_fills[target_rows, , drop = FALSE])), trait_cols
  ) else integer()
  unresolved <- if (length(trait_cols)) sum(is.na(completed_traits[target_rows, , drop = FALSE])) else NA_integer_
  not_modeled <- 0L
  if (length(trait_cols) && inherits(object$check, "pigauto_check")) {
    data_only <- object$check$species$data_only$names %||% character()
    if (length(data_only)) {
      not_modeled <- sum(is.na(completed_traits[!target_rows, , drop = FALSE]))
    }
  }
  target_cells <- if (length(trait_cols)) sum(target_rows) * length(trait_cols) else NA_integer_
  filled <- if (length(per_trait)) sum(successful_fills[target_rows, , drop = FALSE]) else 0L
  observed <- if (is.na(target_cells)) NA_integer_ else target_cells - filled - unresolved
  structure(list(check = object$check %||% "Input check unavailable",
                 counts = list(filled = filled, observed = observed,
                               unresolved = unresolved, not_modeled = not_modeled),
                 per_trait = data.frame(trait = names(per_trait), filled = unname(per_trait), stringsAsFactors = FALSE),
                 output_roles = .describe_pigauto_result(), evaluation = object$evaluation),
            class = "summary_pigauto_result")
}

#' Print a pigauto result summary
#'
#' @param x A `summary_pigauto_result` object.
#' @param ... Unused.
#' @return `x`, invisibly.
#' @details Prints the four aggregate counts and, when available, a generic
#'   output-role notice. It does not print the per-trait table, check details,
#'   or evaluation metrics. Inspect \code{x$per_trait}, \code{x$check}, and
#'   \code{x$evaluation} for those fields. The dots argument is unused.
#' @seealso [summary.pigauto_result()].
#' @examples
#' \donttest{
#' data(avonet300, tree300)
#' tree <- ape::keep.tip(tree300, tree300$tip.label[seq_len(30L)])
#' traits <- avonet300[match(tree$tip.label, avonet300$Species_Key),
#'                     c("Mass", "Wing.Length"), drop = FALSE]
#' rownames(traits) <- tree$tip.label
#' traits$Mass[1:3] <- NA
#' result <- impute(traits, tree, verbose = FALSE, seed = 1)
#' out <- summary(result)
#' print(out)
#' out$per_trait
#' }
#' @export
print.summary_pigauto_result <- function(x, ...) {
  cat("pigauto result summary\n")
  cat("  observed cells:", x$counts$observed, "\n")
  cat("  filled cells:", x$counts$filled, "\n")
  cat("  unresolved cells:", x$counts$unresolved, "\n")
  cat("  not-modeled cells:", x$counts$not_modeled %||% 0L, "\n")
  if (is.data.frame(x$output_roles)) {
    cat("  One filled table: use it for a map or a plot, not for a regression (see ?multi_impute).\n")
  }
  invisible(x)
}

#' List filled values that are far from any measured relative
#'
#' Lists each filled value of the continuous traits together with how far its species is from the
#' nearest species that have a measured value for the same trait. Values whose
#' species is unusually far from measured relatives are marked `far = TRUE`.
#' Where phylogenetic signal is strong, the 95% intervals of such values can be
#' too narrow.
#'
#' @param result A `pigauto_result` from [impute()] with one row per species.
#' @param quantile Number in (0, 1). A filled value is marked `far` when its
#'   `share_closer` is at least this large. Default 0.9. See Details.
#'
#' @details
#' For one trait, the distance of a species is the mean tree distance to its 5
#' nearest species with a measured value (the species itself excluded). The
#' same number is computed for every measured species, using the other
#' measured species, to show what is usual for these data. `share_closer` is
#' the share of measured species whose distance is smaller than that of the
#' filled value (equal distances count half). A value with `share_closer >= quantile` is marked
#' `far`. Distances are in the units of the tree.
#'
#' We tested the marks on 960 simulated data sets (300 species, three continuous
#' traits evolving by Brownian motion, 30% of values missing, `gnn = FALSE`), with
#' the intervals of version 0.13.0 (one width for all gaps of a trait). The
#' present default widens the interval of a gap far from measured relatives, and
#' was not part of this test.
#' One half set the cut-off. This table is from the other half. It shows how
#' often the 95% intervals held the true value.
#'
#' | Missing values | Pagel's lambda | Share marked | Marked | Not marked |
#' |:--|--:|--:|--:|--:|
#' | Whole groups of species | 1 | 67% | 57% | 87% |
#' | Scattered | 1 | 10% | 90% | 98% |
#' | Whole groups of species | 0.5 | 67% | 95% | 97% |
#' | Scattered | 0.5 | 10% | 96% | 96% |
#'
#' Lambda is 1 when related species resemble each other as much as Brownian
#' motion predicts, and lower when they resemble each other less. At lambda 0.5
#' a mark was a false alarm. When whole groups are missing, most filled values
#' can be marked, so the marks are then a broad warning and not a short list.
#'
#' We chose 0.9 because marked values were then covered about 85% of the time,
#' averaged over the four settings. A higher cut-off marks fewer values, and
#' more of their intervals fail.
#'
#' A value without a mark is not shown to be safe, as the first row of the table
#' shows. Other trait types are left out because we did not test them. We also
#' did not test the marks with the GNN on, with covariates, with other trees or
#' with other kinds of missing values. The marks change no prediction and no
#' interval.
#'
#' @return A data frame with one row per filled value of a continuous trait and
#'   columns `species`, `trait`, `value` (as stored in `result$completed`),
#'   `distance`, `share_closer` and `far`. The last three are `NA` when fewer
#'   than two species have a measured value for the trait. The cut-off is stored in
#'   `attr(, "quantile")`.
#' @seealso [impute()], [completed_data()]
#' @examples
#' \dontrun{
#' result <- impute(traits, tree)
#' fr <- far_from_relatives(result)
#' fr[which(fr$far), ]
#' }
#' @export
far_from_relatives <- function(result, quantile = 0.9) {
  force(result)
  .local_threads()
  if (!inherits(result, "pigauto_result")) {
    stop("`result` must be a pigauto_result.", call. = FALSE)
  }
  if (!is.numeric(quantile) || length(quantile) != 1L || is.na(quantile) ||
      quantile <= 0 || quantile >= 1) {
    stop("`quantile` must be a single number between 0 and 1.", call. = FALSE)
  }
  if (isTRUE(result$data$multi_obs)) {
    stop("far_from_relatives() needs one row per species; this result has ",
         "several rows for some species.", call. = FALSE)
  }
  mask <- result$imputed_mask
  tree <- result$tree
  completed <- result$completed
  if (is.null(mask) || is.null(tree) || is.null(completed)) {
    stop("`result` does not hold the completed data, the filled-cell mask ",
         "and the tree.", call. = FALSE)
  }
  species_col <- result$check$species$species_col
  ids <- if (is.null(species_col)) .row_names_text(completed) else .as_species_names(completed[[species_col]])
  tip_idx <- match(ids, tree$tip.label)
  if (all(is.na(tip_idx))) {
    stop("No row of the completed data matches a tip of the tree. A result saved ",
         "by an older version of pigauto may lack the species names; run impute() ",
         "again.", call. = FALSE)
  }
  empty <- data.frame(species = character(), trait = character(),
                      value = numeric(), distance = numeric(),
                      share_closer = numeric(), far = logical(),
                      stringsAsFactors = FALSE)
  rows <- list()
  dsq <- NULL; unit <- 1
  continuous <- names(Filter(function(tm) identical(tm$type, "continuous"),
                             result$data$trait_map))
  for (nm in intersect(colnames(mask), continuous)) {
    col <- completed[[nm]]
    ok <- !is.na(tip_idx) & !is.na(col)
    filled <- which(mask[, nm] & ok)
    if (!length(filled)) next
    measured <- which(!mask[, nm] & ok)
    n_f <- length(filled)
    dist <- share <- rep(NA_real_, n_f)
    if (length(measured) >= 2L) {
      if (is.null(dsq)) {
        # (squared in units of the largest one, or they could overflow)
        dsq <- .all_pairs_distance(tree, "far_from_relatives()"); unit <- max(dsq); dsq <- (dsq / unit)^2
      }
      dist <- mondrian_locality(dsq, tip_idx[measured], tip_idx[filled], k = 5L)
      ref <- mondrian_locality(dsq, tip_idx[measured], tip_idx[measured], k = 5L)
      ref <- ref[!is.na(ref)]
      if (length(ref)) {
        # Ties count half, so equal distances (a star tree) are not "far".
        share <- vapply(dist, function(d) mean(ref < d) + 0.5 * mean(ref == d), 0)
      }
    }
    rows[[nm]] <- data.frame(
      species = ids[filled], trait = nm,
      value = col[filled],
      distance = dist * unit, share_closer = share,
      far = share >= quantile,
      stringsAsFactors = FALSE
    )
  }
  out <- if (length(rows)) do.call(rbind, unname(rows)) else empty
  rownames(out) <- NULL
  attr(out, "quantile") <- quantile
  out
}
