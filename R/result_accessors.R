#' Extract completed trait data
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
  if (!inherits(result, "pigauto_result")) stop("`result` must be a pigauto_result.", call. = FALSE)
  result$completed
}

#' Extract the imputed datasets from a multiple-imputation object
#'
#' Returns the list of completed datasets stored in a multiple-imputation
#' object, equivalent to `mi$datasets`.
#'
#' @param mi A `pigauto_mi` object from [multi_impute()],
#'   [multi_impute_analysis()], or [multi_impute_trees()].
#' @return A list of `mi$m` input-shaped data frames. Observed cells are
#'   preserved; missing trait cells vary across datasets according to the
#'   draw mechanism. Check `mi$draws_method` before analysing them:
#'   `"posterior"` draws support the documented pooling workflow via
#'   [with_imputations()] and [pool_mi()], while `"conformal"` and
#'   `"mc_dropout"` draws are prediction diagnostics that describe the
#'   spread of plausible imputed values and are refused by the pooling
#'   functions. Datasets from [multi_impute_trees()] are tree-sensitivity
#'   diagnostics; `mi$tree_index` records the tree behind each one.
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
    stop("`mi` must be a pigauto_mi object from multi_impute(), ",
         "multi_impute_analysis(), or multi_impute_trees().", call. = FALSE)
  }
  mi$datasets
}

.describe_pigauto_result <- function(result) {
  data.frame(
    role = c("completed", "prediction", "uncertainty", "conformal", "inference"),
    text = c("Completed data preserve observed cells and fill only modeled missing cells.",
             "Predictions are all-cell diagnostic outputs, not a second completed dataset.",
             "Uncertainty is type-dependent; discrete values are not Gaussian standard errors.",
             "Conformal bounds are nominal diagnostic bounds and do not make a broad certification claim.",
             "A pigauto_result does not authorize inference; use multi_impute_analysis() only in its documented narrow route."),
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
#' @export
summary.pigauto_result <- function(object, ...) {
  mask <- object$imputed_mask
  trait_cols <- if (!is.null(mask)) colnames(mask) else character()
  target_rows <- rep(TRUE, nrow(object$completed))
  if (inherits(object$check, "pigauto_check")) {
    data_only <- object$check$species$data_only$names
    ids <- if (is.null(object$check$species$species_col)) rownames(object$completed) else as.character(object$completed[[object$check$species$species_col]])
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
  structure(list(check = object$check %||% "Preflight check unavailable",
                 counts = list(filled = filled, observed = observed,
                               unresolved = unresolved, not_modeled = not_modeled),
                 per_trait = data.frame(trait = names(per_trait), filled = unname(per_trait), stringsAsFactors = FALSE),
                 output_roles = .describe_pigauto_result(object), evaluation = object$evaluation),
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
#' @export
print.summary_pigauto_result <- function(x, ...) {
  cat("pigauto result summary\n")
  cat("  observed cells:", x$counts$observed, "\n")
  cat("  filled cells:", x$counts$filled, "\n")
  cat("  unresolved cells:", x$counts$unresolved, "\n")
  cat("  not-modeled cells:", x$counts$not_modeled %||% 0L, "\n")
  if (is.data.frame(x$output_roles)) cat("  roles: completed=filled data; prediction=diagnostic; inference=not authorized\n")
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
#'   distance to measured relatives is at least as large as that of this share
#'   of the measured species. Default 0.9. See Details.
#'
#' @details
#' For one trait, the distance of a species is the mean tree distance to its 5
#' nearest species with a measured value (the species itself excluded). The
#' same number is computed for every measured species, using the other
#' measured species, to show what is usual for these data. `share_closer` is
#' the share of measured species whose distance is no larger than the distance
#' of the filled value. A value with `share_closer >= quantile` is marked
#' `far`. Distances are in the units of the tree.
#'
#' We set the cut-off at 0.9 so that, in one half of 960 simulated data sets,
#' the intervals of marked values held the true value about 85% of the time on
#' average. In the other half the figure was 84%. A higher cut-off marks fewer
#' values, and more of their intervals fail. The data sets had 300 species and
#' three continuous traits evolving by Brownian motion, 30% of values missing,
#' and `gnn = FALSE`. With whole
#' clades missing and strong phylogenetic signal (lambda = 1), 95% intervals
#' held the true value in 57% of marked values and 87% of the others.
#' With scattered gaps and lambda = 1, the figures were 90% and 98%. With
#' lambda = 0.5, distance did not separate good from poor intervals, and
#' marked values were covered about as often as the rest (95% to 96%).
#'
#' The marking is a warning only. A value that is not marked is not shown to
#' be safe: in the whole-clade tests with lambda = 1, intervals of unmarked
#' values still held the true value in only 87% of cases. The marking says
#' nothing about other trait types, which are left out because we did not test
#' them, and it was not tested with the GNN on, with covariates, with
#' other trees or with other kinds of missingness. It does not change any
#' prediction or interval.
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
  ids <- if (is.null(species_col)) rownames(completed) else as.character(completed[[species_col]])
  tip_idx <- match(ids, tree$tip.label)
  empty <- data.frame(species = character(), trait = character(),
                      value = numeric(), distance = numeric(),
                      share_closer = numeric(), far = logical(),
                      stringsAsFactors = FALSE)
  rows <- list()
  dsq <- NULL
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
      if (is.null(dsq)) dsq <- ape::cophenetic.phylo(tree)^2
      dist <- mondrian_locality(dsq, tip_idx[measured], tip_idx[filled], k = 5L)
      ref <- mondrian_locality(dsq, tip_idx[measured], tip_idx[measured], k = 5L)
      ref <- ref[!is.na(ref)]
      if (length(ref)) {
        share <- vapply(dist, function(d) if (is.na(d)) NA_real_ else mean(ref <= d), 0)
      }
    }
    rows[[nm]] <- data.frame(
      species = ids[filled], trait = nm,
      value = col[filled],
      distance = dist, share_closer = share,
      far = share >= quantile,
      stringsAsFactors = FALSE
    )
  }
  out <- if (length(rows)) do.call(rbind, unname(rows)) else empty
  rownames(out) <- NULL
  attr(out, "quantile") <- quantile
  out
}
