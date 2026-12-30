#' Plot training history (ggplot2, deprecated)
#'
#' @description
#' \[Deprecated\] `plot_history_gg()` is deprecated and will be removed in the next version. Use
#' `plot(fit, type = "history")`. If the fit has GNN training history, use the base-R S3 method
#' with \code{type = "history"}. The default \code{gnn = FALSE} fit has no
#' training history; for that fit, use \code{plot(fit)} to show its gates or
#' request \code{type = "gates"} explicitly.
#'
#' Produces a ggplot2 validation loss training curve. With \code{gnn = TRUE},
#' the default network (\code{network = "columns"}) records no validation
#' loss, so for it this function stops with a message. Use \code{plot(fit)} instead.
#'
#' @param x object of class \code{"pigauto_fit"}.
#' @param ... ignored.
#' @return A \code{ggplot} object.
#' @importFrom ggplot2 ggplot aes geom_point geom_abline facet_wrap
#' @importFrom ggplot2 theme_minimal labs geom_line
#' @importFrom rlang .data
#' @seealso [plot.pigauto_fit()], which to use instead.
#' @examples
#' fit <- structure(
#'   list(history = data.frame(epoch = 1:3, val_loss = c(1, 0.7, 0.5))),
#'   class = "pigauto_fit"
#' )
#' plot_history_gg(fit)
#' @export
plot_history_gg <- function(x, ...) {
  .warn_deprecated_once("plot_history_gg", "plot_history_gg()", "plot(fit, type = \"history\")")
  if (!inherits(x, "pigauto_fit")) {
    stop("'x' must be a pigauto_fit object.")
  }
  if (nrow(x$history) == 0L) {
    if (isFALSE(x$model_config$gnn)) {
      stop("No training history available: this fit was produced with ",
           "gnn = FALSE (no GNN was trained).")
    }
    if (!is.null(x$model_config$net_reads)) stop("No training history: no other trait or covariate helped to explain what the baseline missed, so no network was trained.")
    stop("No training history available.")
  }

  val_col <- if ("val_loss" %in% names(x$history)) "val_loss" else "val_rmse"
  df <- x$history[is.finite(x$history[[val_col]]), ]
  if (nrow(df) == 0L) {
    stop("This fit recorded no validation loss. Use plot(fit, type = \"history\") ",
         "to see the losses that were recorded.", call. = FALSE)
  }

  ggplot2::ggplot(df, ggplot2::aes(x = .data$epoch, y = .data[[val_col]])) +
    ggplot2::geom_line(colour = "#1f78b4") +
    ggplot2::geom_point(size = 1.5, colour = "#1f78b4") +
    ggplot2::theme_minimal() +
    ggplot2::labs(
      title = "Training history",
      x = "Epoch", y = "Validation loss"
    )
}


#' Plot predictions and uncertainty displays for filled values
#'
#' @description
#' For continuous, count, proportion and ordinal traits, and for zero-inflated
#' counts (where it shows the count if it is not zero), plots the 95% prediction
#' intervals when present; otherwise it shows an approximate
#' \code{prediction +/- 1.96 * SE} interval. Species are sorted by predicted value, and each has
#' its own bar. The axis is on a log scale when all values are above 0 and span a factor of
#' more than 50. The axis of
#' an ordinal trait shows its ordered classes.
#' If \code{truth} is supplied, observed values are overlaid as points.
#' Binary and categorical predictions are refused because their uncertainty
#' scores are not standard errors. Their probability plots are available
#' through \code{plot(prediction, type = "probabilities")}.
#' See \code{\link{predict.pigauto_fit}} for type-specific uncertainty meanings.
#'
#' @param pred_result list with \code{imputed} and \code{se} components
#'   (output of \code{predict.pigauto_fit}), or a \code{pigauto_result}
#'   from \code{\link{impute}} (its \code{$prediction} is used).
#' @param truth matrix or data.frame of true values (same scale as
#'   \code{pred_result$imputed}), or \code{NULL}. When \code{truth} has
#'   row names and \code{pred_result$imputed} has species row names, rows
#'   are matched by name, so the order may differ and species absent from
#'   \code{truth} are not drawn. Names that match no species are an error;
#'   row numbers left from a larger table are ignored, with a warning.
#'   Without row names, rows are paired by position. With several rows per
#'   species and a \code{pigauto_result}, \code{truth} has the rows of the
#'   table given to \code{\link{impute}}, in that order.
#' @param trait_name character. Which trait to plot (must match column name).
#'   Binary and categorical traits are not supported by this interval plot:
#'   their uncertainty scores are not Gaussian standard errors. Use
#'   \code{plot(prediction, type = "probabilities")} for those traits.
#' @details Uses the interval limits of the prediction when supplied. Otherwise the displayed
#'   bands use an analytic standard error and a Normal approximation; these
#'   bands do not establish calibrated prediction coverage.
#' @return A \code{ggplot} object.
#' @importFrom ggplot2 ggplot aes geom_linerange geom_line geom_point scale_y_log10
#' @importFrom ggplot2 theme_minimal labs geom_hline
#' @importFrom rlang .data
#' @seealso [plot.pigauto_pred()]; [far_from_relatives()].
#' @examples
#' pred <- list(
#'   imputed = data.frame(mass = c(10, 12, 15)),
#'   se = matrix(c(1, 1.5, 2), ncol = 1,
#'               dimnames = list(NULL, "mass"))
#' )
#' plot_uncertainty(pred, trait_name = "mass")
#' @export
plot_uncertainty <- function(pred_result, truth = NULL, trait_name) {
  input_rows <- NULL
  if (inherits(pred_result, "pigauto_result")) {
    if (isTRUE(pred_result$data$multi_obs)) input_rows <- pred_result$data$input_row_order
    n_input <- nrow(pred_result$completed)
    pred_result <- pred_result$prediction
  }
  # Determine trait type from trait_map if available
  tm_info <- NULL
  classes <- NULL
  if (!is.null(pred_result$trait_map)) {
    for (tm in pred_result$trait_map) {
      if (tm$name == trait_name) { tm_info <- tm; break }
    }
  }

  discrete <- !is.null(tm_info) && tm_info$type %in% c("binary", "categorical")
  factor_output <- is.data.frame(pred_result$imputed) &&
    is.factor(pred_result$imputed[[trait_name]]) &&
    !is.ordered(pred_result$imputed[[trait_name]])
  if (discrete || factor_output) {
    stop("Binary/categorical uncertainty scores are not Gaussian standard errors. ",
         "Use plot(prediction, type = \"probabilities\") instead.", call. = FALSE)
  }

  # Get predicted values (numeric)
  if (is.data.frame(pred_result$imputed)) {
    pred_j <- pred_result$imputed[[trait_name]]
    if (is.null(pred_j)) {
      stop("'", trait_name, "' not found in pred_result$imputed.")
    }
    classes <- if (is.ordered(pred_j)) levels(pred_j)
    pred_j <- as.numeric(pred_j)
  } else {
    if (!trait_name %in% colnames(pred_result$imputed)) {
      stop("'", trait_name, "' not found in pred_result$imputed.")
    }
    pred_j <- pred_result$imputed[, trait_name]
  }

  # The interval of a zero-inflated count is for the count if it is not zero, and
  # the filled value is not: so show that count with its interval.
  zi <- identical(tm_info$type, "zi_count") && !is.null(pred_result$imputed_latent)
  if (zi) {
    size <- pred_result$imputed_latent[, tm_info$latent_cols[2L]]
    pred_j <- .zi_size(size, tm_info)
  }

  lower <- pred_result$interval_lower %||% pred_result$conformal_lower
  upper <- pred_result$interval_upper %||% pred_result$conformal_upper
  has_interval <- !is.null(lower) && !is.null(upper) &&
    trait_name %in% colnames(lower) && any(is.finite(lower[, trait_name]))

  if (has_interval) {
    # The bounds of an ordered trait count its classes from 0.
    from0 <- as.numeric(identical(tm_info$type, "ordinal"))
    lower_j <- lower[, trait_name] + from0
    upper_j <- upper[, trait_name] + from0
  } else {
    if (is.null(pred_result$se) || is.null(dim(pred_result$se)) ||
        !trait_name %in% colnames(pred_result$se)) {
      stop("No SE available for trait '", trait_name, "'.", call. = FALSE)
    }
    if (zi) {
      # (`se` is for the chance times the size)
      se_j <- pred_result$se_latent[, tm_info$latent_cols[2L]]
      lower_j <- .zi_size(size - 1.96 * se_j, tm_info)
      upper_j <- .zi_size(size + 1.96 * se_j, tm_info)
    } else {
      se_j <- pred_result$se[, trait_name]
      lower_j <- pred_j - 1.96 * se_j
      upper_j <- pred_j + 1.96 * se_j
    }
  }

  # A measured value has no interval.
  measured <- .was_measured(pred_result, trait_name)
  lower_j[measured] <- upper_j[measured] <- NA_real_

  idx <- order(pred_j)

  df <- data.frame(
    i     = seq_along(pred_j),
    pred  = pred_j[idx],
    lower = lower_j[idx],
    upper = upper_j[idx]
  )

  # Determine y-axis label
  y_label <- trait_name

  # One bar for each interval: a joined ribbon would show intervals between
  # neighbours that have none.
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$i)) +
    ggplot2::geom_linerange(
      ggplot2::aes(ymin = .data$lower, ymax = .data$upper),
      colour = "#1f78b4", alpha = 0.35, linewidth = 0.8, na.rm = TRUE
    ) +
    ggplot2::geom_line(ggplot2::aes(y = .data$pred),
                       colour = "#1f78b4", linewidth = 0.8) +
    ggplot2::theme_minimal() +
    ggplot2::labs(
      title = paste0("Imputation uncertainty: ", trait_name, if (zi) ", if not zero"),
      subtitle = paste0("Line: prediction. Bars: 95% intervals.", if (zi) " The chance that it is not zero is in prediction$probabilities."),
      x = "Species (sorted by prediction)", y = y_label
    )

  if (!is.null(classes)) {
    p <- p + ggplot2::scale_y_continuous(breaks = seq_along(classes),
                                         labels = classes)
  }

  if (!is.null(truth)) {
    if (length(dim(truth)) == 2L && !is.null(colnames(truth)) && !trait_name %in% colnames(truth)) {
      warning("'truth' has no column '", trait_name, "', so its values are not shown.", call. = FALSE)
      truth <- NULL
    }
  }
  if (!is.null(truth)) {
    if (is.matrix(truth) && is.null(colnames(truth))) {
      if (ncol(truth) != 1L) stop("Give 'truth' column names, so that the trait can be found.", call. = FALSE)
      colnames(truth) <- trait_name
    }
    if (is.data.frame(truth)) {
      truth_j <- .plot_numbers(truth[[trait_name]], classes)
    } else if (is.matrix(truth) && trait_name %in% colnames(truth)) {
      truth_j <- .plot_numbers(truth[, trait_name], classes)
    } else {
      truth_j <- NULL
    }
    # Pair by species when both sides carry species names; otherwise by
    # position. Row numbers are not names, unless they were given and some are
    # species (tips called "1", "2", ...).
    pred_names <- rownames(pred_result$imputed)
    if (!is.null(input_rows) && identical(nrow(truth), n_input)) {
      # Several rows per species: `truth` has the rows of the table given to impute().
      truth_j <- truth_j[input_rows]
      pred_names <- NULL
    }
    named <- function(x) {
      if (is.data.frame(x) && !is.character(at <- attr(x, "row.names"))) {
        own <- .as_species_names(at)
        # (when the species are numbers too, given row numbers are species)
        return(if (.row_names_info(x) > 0L &&
                   (any(own %in% pred_names) || all(grepl("^[0-9]+$", pred_names)))) own)
      }
      rownames(x)
    }
    # (rows matched above: row names are then those of single animals or plants)
    truth_names <- if (!is.null(pred_names)) named(truth)
    if (is.data.frame(truth) && is.null(truth_names) && !is.null(pred_names) && .row_names_info(truth) > 0L) {
      warning("The row names of 'truth' are numbers and no species, so its rows are paired with the ",
              "predictions by position. Give 'truth' the species names as row names to pair by species.",
              call. = FALSE)
    }
    if (!is.null(truth_names) && !is.null(named(pred_result$imputed)) &&
        !any(pred_names %in% truth_names)) {
      stop("No row name of 'truth' is a species in the predictions. Give ",
           "'truth' the species names as row names, or remove its row names ",
           "to pair the rows by position.", call. = FALSE)
    }
    if (!is.null(truth_j) && !is.null(truth_names) && !is.null(pred_names) &&
        any(pred_names %in% truth_names)) {
      twice <- intersect(truth_names[duplicated(truth_names)], pred_names)
      if (length(twice)) {
        stop("'truth' has more than one row for ", twice[1L], ". Give one row per species.", call. = FALSE)
      }
      truth_j <- truth_j[match(pred_names, truth_names)]
    } else if (is.data.frame(truth) && !is.null(pred_names) &&
               any(vapply(truth[setdiff(names(truth), trait_name)], function(v) {
                 v <- as.character(v)
                 length(v) == length(pred_names) && !anyNA(v) && all(v %in% pred_names) &&
                   !identical(v, pred_names)
               }, logical(1)))) {
      warning("Rows of 'truth' are paired with predictions by position, but its species are in ",
              "another order. Use species names as row names to pair them by species. With several ",
              "rows per species, give the result of impute(), not its prediction: ",
              "'truth' then has the rows of the table given to impute().", call. = FALSE)
    }
    if (!is.null(truth_j) && length(truth_j) != length(pred_j)) {
      stop("'truth' has ", length(truth_j), " rows and there are ", length(pred_j), " predictions. ",
           "Give 'truth' the species names as row names, so that they can be paired.", call. = FALSE)
    }
    if (!is.null(truth_j)) {
      if (zi) truth_j[truth_j %in% 0] <- NA
      df$truth <- truth_j[idx]
      p <- p + ggplot2::geom_point(
        data = df[is.finite(df$truth), ],
        ggplot2::aes(y = .data$truth),
        colour = "grey30", size = 1.2, alpha = 0.6
      )
    }
  }

  if (is.null(classes) && .wide_range(c(df$pred, df$lower, df$upper, df$truth), list())) {
    p <- p + ggplot2::scale_y_log10() + ggplot2::labs(y = paste(y_label, "(log scale)"))
  }

  p
}

# Values as numbers for a plot. With `classes`, the levels of an ordered trait,
# the number of the class, found by its label.
.plot_numbers <- function(x, classes = NULL) {
  if (is.null(x)) return(NULL)
  if (is.null(classes)) {
    if (!is.factor(x) && !is.character(x)) return(as.numeric(x))
    # numbers stored as text or as the labels of a factor
    n <- suppressWarnings(as.numeric(as.character(x)))
    if (any(is.na(n) & !is.na(x))) {
      stop("The values supplied for a numeric trait include text that is not a number.", call. = FALSE)
    }
    return(n)
  }
  code <- match(as.character(x), classes)
  if (is.numeric(x) && all(is.na(code))) as.numeric(x) else as.numeric(code)
}
