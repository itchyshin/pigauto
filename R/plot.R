# Base R plotting functions for pigauto objects
#
# These functions use only base R graphics (no ggplot2 dependency).
# They supersede the ggplot2-based methods in plot_pigauto.R.
# To avoid an S3 method conflict, the old plot.pigauto_fit in
# plot_pigauto.R should be removed or renamed once these are adopted.


# -- Colour constants ---------------------------------------------------------

.pigauto_colours <- list(
  gnn      = "#2b8cbe",
  baseline = "#636363",
  worse    = "#e34a33",
  better   = "#31a354",
  # Trait type palette
  continuous  = "#31a354",
  count       = "#2b8cbe",
  ordinal     = "#e6ab02",
  binary      = "#e34a33",
  categorical = "#7570b3"
)


# -- 1. plot.pigauto_fit ------------------------------------------------------

#' Plot diagnostics for a fitted pigauto model
#'
#' S3 \code{plot} method for \code{pigauto_fit} objects, using base R
#' graphics.  Three plot types are available: training history,
#' calibrated gate values, and conformal prediction scores.
#'
#' @param x An object of class \code{"pigauto_fit"}.
#' @param type Character.
#'   \code{"history"} (default when a GNN was trained): one panel for each
#'     part of the training loss that was recorded, over epochs. The default
#'     network (\code{network = "columns"}) records reconstruction and
#'     shrinkage; the older network also records gate regularisation and
#'     validation loss. A fit with
#'     \code{gnn = FALSE} (the default) has no training history, so
#'     \code{plot(fit)} then shows \code{"gates"} instead.
#'   \code{"gates"}: bar plot of calibrated gate values per trait,
#'     coloured by trait type (green = continuous, blue = count,
#'     orange = ordinal, red = binary, purple = categorical). With
#'     \code{gnn = FALSE}, or when the network improved no trait, every
#'     weight is zero, so there are no bars and the plot says so.
#'   \code{"conformal"}: bar plot of conformal prediction scores per
#'     trait with a dashed median line and its value labelled above the bars.
#'     Only traits whose intervals use the score are shown. Traits with
#'     intervals of value +/- 1.96 SE (the default where possible) are named
#'     below the plot, and when no trait uses a score the plot says so.
#' @param ... Additional arguments passed to base plotting functions.
#' @return Invisible \code{NULL}. Called for its side effect (plotting).
#' @seealso [summary.pigauto_fit()]; [plot_uncertainty()].
#' @examples
#' \donttest{
#' data(avonet300, tree300)
#' tree <- ape::keep.tip(tree300, tree300$tip.label[seq_len(30L)])
#' traits <- avonet300[match(tree$tip.label, avonet300$Species_Key),
#'                      c("Mass", "Wing.Length"), drop = FALSE]
#' rownames(traits) <- tree$tip.label
#' data <- preprocess_traits(traits, tree)
#' splits <- make_missing_splits(data$X_scaled, trait_map = data$trait_map)
#' # The package default disables the optional GNN, so this example works
#' # without torch or its Lantern runtime.
#' fit <- fit_pigauto(data, tree, splits = splits, epochs = 5L,
#'                    eval_every = 1L, verbose = FALSE, gnn = FALSE)
#' plot(fit)
#' plot(fit, type = "gates")
#' plot(fit, type = "conformal")
#' }
#' @importFrom graphics par plot plot.new points lines abline
#' @importFrom graphics barplot axis text legend mtext segments arrows rect
#' @importFrom graphics polygon boxplot hist
#' @importFrom grDevices adjustcolor dev.cur dev.new
#' @importFrom stats predict setNames
#' @export
plot.pigauto_fit <- function(x, type = "history", ...) {
  # A gnn = FALSE fit (the default) trains no network and has no history;
  # an unqualified plot(fit) shows the calibrated gates instead of erroring.
  if (missing(type) && (is.null(x$history) || NROW(x$history) == 0L)) {
    type <- "gates"
  }
  type <- match.arg(type, c("history", "gates", "conformal"))

  if (type == "history") {
    .plot_history(x, ...)
  } else if (type == "gates") {
    .plot_gates(x, ...)
  } else {
    .plot_conformal_fit(x, ...)
  }
  invisible(NULL)
}


#' Plot diagnostics for a pigauto result
#'
#' S3 \code{plot} method for \code{pigauto_result} objects. Delegates to
#' \code{\link{plot.pigauto_fit}} on \code{x$fit}.
#'
#' @param x An object of class \code{"pigauto_result"}.
#' @param ... Passed to \code{\link{plot.pigauto_fit}}.
#' @return Invisible \code{NULL}. Called for its side effect (plotting).
#' @seealso [plot.pigauto_fit()]; [summary.pigauto_result()].
#' @examples
#' \donttest{
#' data(avonet300, tree300)
#' tree <- ape::keep.tip(tree300, tree300$tip.label[seq_len(30L)])
#' traits <- avonet300[match(tree$tip.label, avonet300$Species_Key),
#'                     c("Mass", "Wing.Length"), drop = FALSE]
#' rownames(traits) <- tree$tip.label
#' traits$Mass[1:3] <- NA
#' result <- impute(traits, tree, verbose = FALSE, seed = 1)
#' plot(result)   # the weights of the model, per trait
#' }
#' @export
plot.pigauto_result <- function(x, ...) {
  if (!inherits(x, "pigauto_result") || is.null(x$fit)) {
    stop("'x' must be a pigauto_result with a $fit component.", call. = FALSE)
  }
  plot(x$fit, ...)
}


# -- History panel (2x2) -----------------------------------------------------

.plot_history <- function(x, ...) {
  h <- x$history
  if (is.null(h) || nrow(h) == 0L) {
    if (isFALSE(x$model_config$gnn)) {
      stop("No training history available: this fit was produced with ",
           "gnn = FALSE (no GNN was trained). Use type = \"gates\", or refit ",
           "with gnn = TRUE.", call. = FALSE)
    }
    if (!is.null(x$model_config$net_reads)) stop("No training history: no other trait or covariate helped to explain what the baseline missed, so no network was trained.")
    stop("No training history available in this pigauto_fit object.")
  }

  # Support both old (val_rmse) and new (val_loss) columns
  val_col <- if ("val_loss" %in% names(h)) "val_loss" else "val_rmse"
  panels <- list(list(h$loss_rec, "Reconstruction loss", "Reconstruction"),
                 list(h$loss_shrink, "Shrinkage loss", "Shrinkage"),
                 list(h$loss_gate, "Gate penalty", "Gate regularisation"),
                 list(h[[val_col]], "Validation loss", "Validation"))
  # The default network records only the first two.
  panels <- Filter(function(p) any(is.finite(p[[1L]])), panels)
  if (!length(panels)) stop("The training history has no finite values to plot.", call. = FALSE)

  op <- par(mfrow = if (length(panels) > 2L) c(2, 2) else c(1, length(panels)),
            mar = c(4, 5.5, 2.5, 1), mgp = c(4, 0.8, 0), cex.lab = 1.1,
            cex.main = 1.1, family = "")
  on.exit(par(op), add = TRUE)

  col_line <- .pigauto_colours$gnn

  # Helper for each panel
  .panel <- function(y, ylab, main) {
    ok <- is.finite(y)
    ep <- h$epoch[ok]
    yy <- y[ok]
    plot(ep, yy, type = "n", xlab = "", ylab = ylab, main = main,
         las = 1, bty = "l", ...)
    mtext("Epoch", side = 1, line = 2.5, cex = par("cex") * 1.1)
    lines(ep, yy, col = col_line, lwd = 1.8)
  }

  for (p in panels) .panel(p[[1L]], p[[2L]], p[[3L]])
}


# Margins for bars with upright names: room for the longest name below and for
# the axis title left of the numbers. `below`: lines for a note under the names.
.bar_margins <- function(labels, below = 0) {
  names_in <- max(graphics::strwidth(labels, units = "inches"))
  lines <- names_in / par("csi") + 1.5
  # (never more than half of the figure)
  lines <- min(max(lines, 4), 0.5 * par("fin")[2L] / par("csi") - below)
  par(mar = c(lines + below, 5.5, 3, 1), mgp = c(4, 0.8, 0), las = 2, cex.lab = 1.1)
}


# -- Gate bar plot ------------------------------------------------------------

.plot_gates <- function(x, ...) {
  gates <- x$calibrated_gates
  if (is.null(gates)) {
    stop("No calibrated gates available. Run fit_pigauto() with validation ",
         "splits to enable gate calibration.")
  }

  trait_map <- x$trait_map
  if (is.null(trait_map)) {
    # Legacy: no trait map, plot raw gate vector
    op <- par(mar = c(6, 4.5, 3, 1), las = 2, cex.lab = 1.1)
    on.exit(par(op), add = TRUE)
    nms <- x$latent_names %||% paste0("col", seq_along(gates))
    barplot(gates, names.arg = nms, col = .pigauto_colours$gnn,
            ylab = "Weight (gate), from 0 to 1", main = "Weight of the neural network for each column",
            border = NA, ...)
    return(invisible(NULL))
  }

  # Aggregate gates to trait level (mean over latent columns per trait)
  n_traits <- length(trait_map)
  trait_names <- vapply(trait_map, "[[", character(1), "name")
  trait_types <- vapply(trait_map, "[[", character(1), "type")
  gate_vals <- numeric(n_traits)
  for (i in seq_len(n_traits)) {
    lc <- trait_map[[i]]$latent_cols
    gate_vals[i] <- mean(gates[lc])
  }

  colours <- vapply(trait_types, function(tp) {
    .pigauto_colours[[tp]] %||% "#999999"
  }, character(1))

  cap <- x$model_config$gate_cap %||% 0.8
  none <- all(gate_vals == 0)
  if (dev.cur() == 1L) dev.new()
  op <- .bar_margins(trait_names)
  on.exit(par(op), add = TRUE)
  par(mar = par("mar") + c(0, 0, 1, 0))   # room for the key under the title

  bp <- barplot(gate_vals, names.arg = trait_names, col = colours,
                ylab = "Weight (gate), from 0 to 1", border = NA,
                ylim = c(0, (if (none) cap else max(gate_vals)) * 1.15), ...)

  graphics::title(main = "Weight of the neural network for each trait", line = 2.4)

  if (none) {
    text(mean(par("usr")[1:2]), mean(par("usr")[3:4]),
         if (isFALSE(x$model_config$gnn)) {
           "No neural network was trained (gnn = FALSE),\nso every weight is zero."
         } else {
           "The neural network did not improve any trait,\nso every weight is zero."
         })
  }

  # Reference line at gate_cap, when it is on the plot
  if (cap <= par("usr")[4L]) {
    abline(h = cap, lty = 2, col = "#636363", lwd = 0.8)
    text(par("usr")[1L] + 0.6 * par("cxy")[1L], cap, paste0("largest weight allowed: ", cap), adj = c(0, -0.4),
         cex = 0.7, col = "#636363", xpd = NA)
  }

  # Legend: no bars, no colours to explain
  if (none) return(invisible(NULL))
  present_types <- unique(trait_types)
  legend_cols <- vapply(present_types, function(tp) {
    .pigauto_colours[[tp]] %||% "#999999"
  }, character(1))
  # (above the plot, so that it covers no bar)
  legend("bottom", inset = c(0, 1), legend = present_types, fill = legend_cols,
         horiz = TRUE, border = NA, bty = "n", cex = 0.85, xpd = NA)
}


# -- Conformal scores bar plot -----------------------------------------------

.plot_conformal_fit <- function(x, ...) {
  cs <- x$conformal_scores
  if (is.null(cs)) {
    stop("No conformal scores available. Ensure fit_pigauto() was run ",
         "with validation splits.")
  }

  cs <- cs[!is.na(cs)]
  none <- .no_interval_traits(x)
  if (length(cs) == 0L && length(none) == 0L) {
    stop("All conformal scores are NA.")
  }
  used <- names(cs) %in% .conformal_score_traits(x)
  unused <- setdiff(names(cs)[!used], none)
  cs <- cs[used]
  if (length(cs) == 0L) {
    plot.new()
    text(0.5, 0.5, paste(c("No trait uses a conformal score:",
                           if (length(unused)) "the intervals are value +/- 1.96 SE.",
                           if (length(none)) .no_interval_note(none)), collapse = "\n"))
    return(invisible(NULL))
  }

  # Colour by trait type
  trait_map <- x$trait_map
  if (!is.null(trait_map)) {
    type_map <- stats::setNames(
      vapply(trait_map, "[[", character(1), "type"),
      vapply(trait_map, "[[", character(1), "name")
    )
    colours <- vapply(names(cs), function(nm) {
      tp <- type_map[nm]
      if (is.na(tp)) return("#999999")
      .pigauto_colours[[tp]] %||% "#999999"
    }, character(1))
  } else {
    colours <- rep(.pigauto_colours$gnn, length(cs))
  }

  if (dev.cur() == 1L) dev.new()
  op <- .bar_margins(names(cs), below = if (length(unused) || length(none)) 1.5 else 0)
  on.exit(par(op), add = TRUE)

  bp <- barplot(cs, names.arg = names(cs), col = colours,
                ylab = "Conformal score (latent scale)", border = NA,
                main = "Conformal prediction scores (95%)",
                ylim = c(0, max(cs) * 1.15), ...)

  if (length(unused) || length(none)) {
    mtext(paste(c(if (length(unused)) paste("Not shown, intervals are value +/- 1.96 SE:",
                                            paste(unused, collapse = ", ")),
                  if (length(none)) .no_interval_note(none)), collapse = ". "),
          side = 1, line = par("mar")[1L] - 1.2, cex = 0.7, las = 1)
  }

  # Reference line at median
  med <- stats::median(cs)
  abline(h = med, lty = 2, col = "#636363", lwd = 0.8)
  text(x = max(bp), y = max(cs) * 1.08,
       labels = paste0("Median: ", round(med, 3)), adj = 1,
       cex = 0.7, col = "#636363")
}


.no_interval_note <- function(none) {
  paste0("No interval, too few or equal measured values: ", paste(none, collapse = ", "))
}

# Traits whose intervals use the conformal score. The others have intervals of
# value +/- 1.96 SE, or none (.no_interval_traits()). With several rows per
# species, a gap whose row has no SE keeps the score (see predict()).
.conformal_score_traits <- function(fit) {
  nms <- names(fit$conformal_scores)
  se <- .se_interval_traits(fit, fit$trait_map)
  if (length(se) && isTRUE(fit$multi_obs) && identical(fit$interval_requested, "auto")) {
    row_se <- (fit$baseline_full %||% fit$baseline)$row_se
    some <- vapply(fit$trait_map, function(tm) {
      # (a zero-heavy count: the size, as in .se_interval_traits())
      j <- tm$latent_cols[if (identical(tm$type, "zi_count")) 2L else 1L]
      gap <- if (is.null(fit$X_scaled)) TRUE else is.na(fit$X_scaled[, j])
      if (!any(gap)) gap <- TRUE
      tm$name %in% se && anyNA(row_se[gap, j])
    }, logical(1L))
    se <- setdiff(se, vapply(fit$trait_map[some], `[[`, "", "name"))
  }
  setdiff(nms, c(se, .no_interval_traits(fit)))
}


# -- 2. plot.pigauto_pred ----------------------------------------------------

#' Plot predictions from a pigauto model
#'
#' S3 \code{plot} method for \code{pigauto_pred} objects, using base R
#' graphics.  Three plot types are available: scatter plots of observed
#' vs predicted values, interval plots per species, and probability
#' charts for discrete traits.
#'
#' @param x An object of class \code{"pigauto_pred"}.
#' @param data Optional numeric matrix or data.frame of observed values
#'   in original scale. Trait columns are selected by name. Values are overlaid
#'   on scatter and interval plots. For the prediction of an \code{\link{impute}} result, the scatter
#'   plot shows the filled gaps only, so \code{data} needs values for them. For probability plots, class labels are used
#'   to group predictions; rows with missing or unrecognized labels are omitted
#'   from these groups.
#'
#'   Rows are matched to predictions by the column named in \code{species_col},
#'   or otherwise by row names that are species names. Other columns are never
#'   guessed to be species. A partial match is allowed: predictions with no
#'   matching row are drawn without an observed value, and rows for species that
#'   were not predicted are ignored. With repeated observations,
#'   \code{species_col} is required for matching, rows of one species are matched
#'   in the order they appear (so keep the order used for fitting), and each
#'   species in \code{data} needs all of its observations. Without a usable key
#'   rows are paired by position, in the order of \code{x$imputed}, with a
#'   warning if \code{data} appears to identify species in some other way.
#'   Pairing by position needs one row per prediction; another number of rows is
#'   an error. A plotted trait without a column of its name in \code{data} gives
#'   a warning.
#' @param splits Optional list (output of \code{\link{make_missing_splits}}).
#'   Currently unused by this plotting method. All finite pairs in
#'   \code{data} and \code{x$imputed} are plotted, so the scatter is not a
#'   held-out performance estimate. To display held-out cells, obtain
#'   \code{predict(fit, evaluation = TRUE)}, and supply a truth frame with
#'   every cell outside the desired validation/test subset set to NA.
#' @param type Character.
#'   \code{"scatter"} (default): grid of observed-vs-predicted scatter
#'     plots for continuous, count, and proportion traits, with 1:1 line and
#'     a vertical line for the 95% interval of each point where
#'     available. An interval covers the observed value when its line crosses
#'     the 1:1 line.
#'   \code{"intervals"}: for each trait, species sorted by predicted
#'     value with a bar for the 95% interval of each filled value; observed values shown as
#'     crosses where available. The axis of an ordinal trait shows its
#'     ordered classes.
#'   \code{"probabilities"}: for binary traits, the probability of the
#'     second class level is shown in boxplots grouped by observed class when
#'     usable labels are present; otherwise a histogram shows the
#'     probabilities. For categorical traits, usable labels give stacked
#'     bars of mean predicted probabilities by observed class; without usable
#'     labels, stacked bars show up to 100 observations, ordered by their
#'     most probable class. These plots are descriptive: grouping by observed
#'     class does not itself assess calibration. Unless the predictions are
#'     for cells held out from fitting and \code{data} supplies their truth,
#'     they are not held-out performance assessments. To inspect held-out
#'     predictions, use \code{predict(fit, evaluation = TRUE)} and provide a
#'     truth frame with all other cells set to \code{NA}. Select only
#'     traits with at least one usable held-out class label; otherwise the
#'     fallback plot uses predictions without restricting them to held-out
#'     cells.
#' @param trait Character vector of trait names to plot.  If \code{NULL}
#'   (default), all traits appropriate for the chosen \code{type} are
#'   plotted.
#' @param species_col Optional name of the column of \code{data} that holds
#'   species names. A column that is missing, or that matches no predicted
#'   species, is an error.
#' @param ... Additional arguments passed to base plotting functions.
#' @return Invisible \code{NULL}. Called for its side effect (plotting).
#' @seealso [plot_uncertainty()] and [calibration_df()]; [evaluate_imputation()].
#' @examples
#' \donttest{
#' data(avonet300, tree300)
#' tree <- ape::keep.tip(tree300, tree300$tip.label[seq_len(30L)])
#' traits <- avonet300[match(tree$tip.label, avonet300$Species_Key),
#'                      c("Mass", "Wing.Length"), drop = FALSE]
#' rownames(traits) <- tree$tip.label
#' traits$Mass[seq_len(3L)] <- NA_real_
#' result <- impute(traits, tree, epochs = 5L, verbose = FALSE)
#' pred <- result$prediction
#' plot(pred)
#' plot(pred, type = "scatter", data = traits) # descriptive all-finite pairs
#' plot(pred, type = "intervals", trait = "Mass")
#' # These two continuous traits each occupy one latent column.
#' evaluation_pred <- predict(result$fit, evaluation = TRUE)
#' # Test indices follow prediction order, so put the truth in that order first.
#' truth <- as.matrix(traits)[rownames(evaluation_pred$imputed), ]
#' heldout_truth <- truth
#' heldout_truth[] <- NA_real_
#' idx <- result$fit$splits$test_idx
#' heldout_truth[idx] <- truth[idx]
#' plot(evaluation_pred, type = "scatter", data = heldout_truth)
#' }
#' @importFrom graphics par plot points lines abline barplot axis text
#' @importFrom graphics legend mtext segments arrows rect polygon boxplot hist
#' @importFrom grDevices adjustcolor
#' @export
plot.pigauto_pred <- function(x, data = NULL, splits = NULL,
                              type = "scatter", trait = NULL, ...,
                              species_col = NULL) {
  type <- match.arg(type, c("scatter", "intervals", "probabilities"))
  data <- .pigauto_align_observed(x, data, species_col)
  if (!is.null(data)) .pigauto_check_observed(x, data, type, trait)

  if (type == "scatter") {
    .plot_scatter(x, data = data, splits = splits, traits = trait, ...)
  } else if (type == "intervals") {
    .plot_intervals(x, data = data, traits = trait, ...)
  } else {
    .plot_probabilities(x, data = data, traits = trait, ...)
  }
  invisible(NULL)
}


# -- Match observed rows to predictions ---------------------------------------

# Returns `data` with one row per prediction, in prediction order. Predictions
# come out in tree-tip order (grouped by species when observations repeat), so
# pairing by position is wrong for a table in any other order. The only keys
# used are the named `species_col` and row names that are species names.
.pigauto_align_observed <- function(x, data, species_col = NULL) {
  if (is.null(data)) return(NULL)
  multi <- isTRUE(x$multi_obs)
  pred <- if (multi) x$obs_species else rownames(x$imputed)
  nth <- function(v) paste(v, stats::ave(seq_along(v), v, FUN = seq_along))

  if (!is.null(species_col)) {
    if (!is.data.frame(data) || length(species_col) != 1L ||
        !species_col %in% names(data)) {
      stop("`species_col` must name one column of a data.frame `data`.",
           call. = FALSE)
    }
    key <- .as_species_names(data[[species_col]])
    known <- key[key %in% pred]
    if (!length(known)) {
      stop("No value in column '", species_col, "' matches a predicted ",
           "species.", call. = FALSE)
    }
    if (!multi && anyDuplicated(known)) {
      stop("`data` must have one row per species for these predictions.",
           call. = FALSE)
    }
    if (multi) {
      have <- table(known)
      need <- table(pred)[names(have)]
      if (any(have != need)) {
        stop("`data` must hold all observations of each species it includes, ",
             "as used for fitting.", call. = FALSE)
      }
    }
    return(data[match(nth(pred), nth(key)), , drop = FALSE])
  }

  if (is.null(pred)) return(data)
  named <- if (is.data.frame(data)) .row_names_info(data) > 0L else
    !is.null(rownames(data))
  if (!multi && named && any(rownames(data) %in% pred)) {
    return(data[match(pred, rownames(data)), , drop = FALSE])
  }

  # No key: pair by position, and say so if `data` identifies species anyway.
  has_species <- is.data.frame(data) && any(vapply(data, function(v)
    (is.character(v) || is.factor(v)) && any(as.character(v) %in% pred),
    logical(1)))
  if (multi || has_species || named) {
    warning("Rows of `data` are paired with predictions by position. ",
            if (multi || has_species) "Name the species column with `species_col`."
            else "Use species names as row names, or `species_col`.",
            call. = FALSE)
  }
  data
}


# Stop or warn when the aligned `data` cannot show what it was given for.
.pigauto_check_observed <- function(x, data, type, traits) {
  if (!(is.data.frame(data) || is.matrix(data)) || is.null(colnames(data))) {
    stop("`data` must be a data.frame or a matrix whose columns are named after the traits.",
         call. = FALSE)
  }
  if (!is.null(x$imputed) && nrow(data) != nrow(x$imputed)) {
    stop("`data` has ", nrow(data), " rows and there are ", nrow(x$imputed), " predictions. ",
         if (isTRUE(x$multi_obs)) "Name the species column with `species_col`, and give all rows of each species, "
         else "Give it species names as row names, or name the species column with `species_col`, ",
         "so that rows can be paired.", call. = FALSE)
  }
  types <- switch(type,
                  scatter = c("continuous", "count", "proportion"),
                  intervals = c("continuous", "count", "ordinal", "proportion"),
                  probabilities = c("binary", "categorical"))
  drawn <- if (is.null(x$trait_map)) x$trait_names else
    vapply(Filter(function(tm) tm$type %in% types, x$trait_map), `[[`, "", "name")
  if (!is.null(traits)) drawn <- intersect(drawn, traits)
  lack <- setdiff(drawn, colnames(data))
  if (length(lack)) {
    warning("`data` has no column named ", paste(lack, collapse = ", "),
            ", so no observed values are shown there.", call. = FALSE)
  }
  invisible(NULL)
}


# -- Scatter: observed vs predicted -------------------------------------------

# Room, in margin lines, for a y-axis title beside horizontal tick labels, so
# that long numbers do not run into the title.
.y_title_line <- function(lim, labels = format(pretty(lim), trim = TRUE)) {
  width <- max(graphics::strwidth(labels, units = "inches", cex = par("cex.axis")))
  max(3, 1.6 + width / par("csi"))
}


.plot_scatter <- function(x, data = NULL, splits = NULL, traits = NULL, ...) {
  lower_all <- x$interval_lower %||% x$conformal_lower   # (objects of older versions)
  upper_all <- x$interval_upper %||% x$conformal_upper
  trait_map <- x$trait_map

  # Identify plottable traits (continuous, count, and proportion)
  if (!is.null(trait_map)) {
    plot_traits <- Filter(function(tm) {
      tm$type %in% c("continuous", "count", "proportion")
    }, trait_map)
    if (!is.null(traits)) {
      plot_traits <- Filter(function(tm) tm$name %in% traits, plot_traits)
    }
    if (length(plot_traits) == 0L) {
      stop("No continuous, count, or proportion traits available for scatter plots.")
    }
    trait_names <- vapply(plot_traits, "[[", character(1), "name")
  } else {
    trait_names <- x$trait_names
    if (!is.null(traits)) trait_names <- intersect(trait_names, traits)
    if (length(trait_names) == 0L) {
      stop("No traits available for scatter plots.")
    }
  }

  # Imputed values (original scale)
  imp <- x$imputed

  # Layout grid
  nt <- length(trait_names)
  nc <- ceiling(sqrt(nt))
  nr <- ceiling(nt / nc)

  op <- par(mfrow = c(nr, nc), mar = c(4, 4.5, 2.5, 1), cex.lab = 1.0,
            cex.main = 1.0)
  on.exit(par(op), add = TRUE)

  col_pt   <- adjustcolor(.pigauto_colours$gnn, alpha.f = 0.4)
  col_int  <- adjustcolor(.pigauto_colours$gnn, alpha.f = 0.30)

  for (nm in trait_names) {
    pred_vals <- if (is.data.frame(imp)) as.numeric(imp[[nm]]) else imp[, nm]

    # Observed values
    obs_vals <- NULL
    if (!is.null(data)) {
      obs_vals <- if (is.data.frame(data)) {
        .plot_numbers(data[[nm]])
      } else if (nm %in% colnames(data)) {
        .plot_numbers(data[, nm])
      }
    }

    if (!is.null(obs_vals) && length(obs_vals) == length(pred_vals)) {
      # A measured value is kept as it is, so it says nothing about the predictions.
      measured <- .was_measured(x, nm)
      if (any(is.finite(obs_vals[measured]))) pred_vals[measured] <- NA_real_
      ok <- is.finite(obs_vals) & is.finite(pred_vals)
      if (sum(ok) == 0L) {
        plot.new()
        mtext(nm, side = 3, line = 0.5, cex = 0.9)
        if (length(measured)) text(0.5, 0.5, "`data` has no value for a filled gap.")
        next
      }

      has_int <- !is.null(lower_all) && !is.null(upper_all) &&
        nm %in% colnames(lower_all) && any(is.finite(lower_all[, nm]))
      lo <- hi <- NULL
      if (has_int) {
        lo <- lower_all[, nm]
        hi <- upper_all[, nm]
      }
      wide <- .wide_range(c(obs_vals[ok], pred_vals[ok], lo[ok], hi[ok]), list(...))
      lim <- .padded(c(obs_vals[ok], pred_vals[ok]), wide)
      ylim <- .padded(c(obs_vals[ok], pred_vals[ok], lo[ok], hi[ok]), wide)
      if (has_int) {
        # An unbounded interval runs to the edge of the plot.
        lo[lo %in% -Inf] <- ylim[1L]
        hi[hi %in% Inf] <- ylim[2L]
      }

      line <- .y_title_line(ylim)
      par(mar = c(4, line + 1.5, 2.5, 1))
      .draw(plot, list(x = obs_vals[ok], y = pred_vals[ok], type = "n",
                       xlim = lim, ylim = ylim, log = if (wide) "xy" else "",
                       xlab = paste0("Observed", if (wide) " (log scale)"), ylab = "", main = nm,
                       las = 1, bty = "l"), list(...))
      graphics::title(ylab = paste0("Predicted", if (wide) " (log scale)"), line = line)

      # The conformal interval of each point
      if (has_int) {
        segments(obs_vals[ok], lo[ok], obs_vals[ok], hi[ok],
                 col = col_int, lwd = 1)
      }

      abline(0, 1, lty = 2, col = "#636363", lwd = 0.8)
      points(obs_vals[ok], pred_vals[ok], pch = 16, cex = 0.7, col = col_pt)

      # Correlation annotation
      # (of the filled values alone where the plot can tell: a measured value comes
      # back unchanged and would raise r)
      own <- if (has_int) ok & (hi > lo) %in% TRUE else ok
      if (sum(own) <= 2L) own <- ok
      if (sum(own) > 2L) {
        # on the scale that is drawn
        scale_of <- if (wide) log else identity
        r_val <- cor_for_scoring(scale_of(obs_vals[own]), scale_of(pred_vals[own]))
        legend("bottomright", bty = "n", cex = 0.8, text.col = "#636363", inset = 0.01,
               legend = paste0("r = ", format(round(r_val, 2), nsmall = 2),
                               if (length(measured) || sum(own) < sum(ok)) paste0(" (", sum(own), " filled values)")))
      }
    } else {
      # No observed data -- show predicted distribution as a ranked curve
      line <- .y_title_line(range(pred_vals, finite = TRUE))
      par(mar = c(4, line + 1.5, 2.5, 1))
      plot(seq_along(pred_vals), sort(pred_vals), type = "n",
           xlab = "Species (rank)", ylab = "", main = nm,
           las = 1, bty = "l", ...)
      graphics::title(ylab = "Predicted", line = line)
      lines(seq_along(pred_vals), sort(pred_vals),
            col = .pigauto_colours$gnn, lwd = 1.5)
    }
  }
}


# A log axis when all values are above 0 and the largest is more than 50 times the
# smallest: on a plain axis most species would then lie on one flat line. A
# `log` given by the user decides.
.wide_range <- function(v, dots) {
  v <- v[is.finite(v)]
  is.null(dots[["log"]]) && length(v) > 1L && all(v > 0) && max(v) > 50 * min(v)
}

# Call a base graphics function; an argument given by the user replaces ours.
.draw <- function(fun, ours, users) {
  do.call(fun, c(ours[!names(ours) %in% names(users)], users))
}

# Rows whose value of the trait was measured; none when the prediction does not say.
.was_measured <- function(x, nm) {
  mask <- x$imputed_mask
  if (nm %in% colnames(mask)) which(!mask[, nm]) else integer(0)
}

# A range with room at both ends, on the scale of the axis.
.padded <- function(v, log = FALSE) {
  v <- range(v, finite = TRUE)
  if (log) v <- log10(v)
  pad <- diff(v) * 0.05
  if (pad == 0) pad <- if (log) 0.1 else 0.5
  v <- v + c(-pad, pad)
  if (log) 10^v else v
}


# -- Intervals: species sorted by prediction, one bar for each interval ------

.plot_intervals <- function(x, data = NULL, traits = NULL, ...) {
  lower_all <- x$interval_lower %||% x$conformal_lower   # (objects of older versions)
  upper_all <- x$interval_upper %||% x$conformal_upper
  trait_map <- x$trait_map

  # Select traits with numeric predictions
  if (!is.null(trait_map)) {
    avail <- Filter(function(tm) {
      tm$type %in% c("continuous", "count", "ordinal", "proportion")
    }, trait_map)
    avail_names <- vapply(avail, "[[", character(1), "name")
  } else {
    avail_names <- x$trait_names
  }

  if (!is.null(traits)) {
    avail_names <- intersect(avail_names, traits)
  }
  if (length(avail_names) == 0L) {
    stop("No traits with interval information available.")
  }

  imp <- x$imputed
  has_conformal <- !is.null(lower_all) && !is.null(upper_all)

  nt <- length(avail_names)
  nc <- ceiling(sqrt(nt))
  nr <- ceiling(nt / nc)

  op <- par(mfrow = c(nr, nc), mar = c(4, 4.5, 2.5, 1), cex.lab = 1.0,
            cex.main = 1.0)
  on.exit(par(op), add = TRUE)

  col_line <- .pigauto_colours$gnn
  col_band <- adjustcolor(col_line, alpha.f = 0.35)

  for (nm in avail_names) {
    pred_vals <- if (is.data.frame(imp)) as.numeric(imp[[nm]]) else imp[, nm]
    classes <- if (is.data.frame(imp) && is.ordered(imp[[nm]])) levels(imp[[nm]])
    n <- length(pred_vals)
    ord <- order(pred_vals)
    pred_sorted <- pred_vals[ord]
    xi <- seq_len(n)

    obs_vals <- if (is.data.frame(data)) {
      .plot_numbers(data[[nm]], classes)
    } else if (nm %in% colnames(data)) {
      .plot_numbers(data[, nm], classes)
    }
    obs_sorted <- if (length(obs_vals) == n) obs_vals[ord]

    lo <- hi <- NULL
    # (a trait without a score has a column of NA there: no band)
    has_band <- has_conformal && nm %in% colnames(lower_all) &&
      any(is.finite(lower_all[, nm]))
    if (has_band) {
      # The bounds of an ordered trait count its classes from 0.
      lo <- lower_all[ord, nm] + !is.null(classes)
      hi <- upper_all[ord, nm] + !is.null(classes)
      measured <- which(ord %in% .was_measured(x, nm))
      lo[measured] <- hi[measured] <- NA_real_
    }
    # (with the supplied values, so that a bad miss is on the plot)
    values <- c(pred_sorted, obs_sorted, lo, hi)
    wide <- is.null(classes) && .wide_range(values, list(...))
    ylim <- .padded(values, wide)
    # (the bars of classes often reach the highest one: room for the key above it)
    if (!is.null(classes)) ylim[2L] <- ylim[2L] + 0.3 * diff(ylim)
    if (has_band) {
      # An unbounded interval runs to the edge of the plot.
      lo[lo %in% -Inf] <- ylim[1L]
      hi[hi %in% Inf] <- ylim[2L]
    }

    line <- if (is.null(classes)) .y_title_line(ylim) else
      .y_title_line(ylim, classes)
    par(mar = c(4, line + 1.5, 2.5, 1))
    .draw(plot, list(x = xi, y = pred_sorted, type = "n",
                     xlab = "Species (sorted by prediction)", ylab = "",
                     main = nm, ylim = ylim, log = if (wide) "y" else "",
                     las = 1, bty = "l",
                     yaxt = if (is.null(classes)) "s" else "n"), list(...))
    if (!is.null(classes)) {
      axis(2, at = seq_along(classes), labels = classes, las = 1)
    }
    graphics::title(ylab = paste0(nm, if (wide) " (log scale)"), line = line)

    # One bar for each interval. (Joined shading would show intervals between
    # neighbours that have none.)
    has_obs <- FALSE
    if (has_band) {
      own <- which(hi > lo)
      segments(xi[own], lo[own], xi[own], hi[own], col = col_band, lend = 1,
               lwd = min(6, max(1.5, 0.8 * 96 * par("pin")[1L] / n)))
    }

    lines(xi, pred_sorted, col = col_line, lwd = 1.5)

    # Overlay observed values
    ok <- which(is.finite(obs_sorted))
    if (length(ok)) {
      has_obs <- TRUE
      points(xi[ok], obs_sorted[ok], pch = 4, cex = 0.9, lwd = 1.5)
    }

    # Predictions rise from left to right, so the top left corner is free.
    key <- c(TRUE, has_band, has_obs)
    legend("topleft", bty = "n", cex = 0.9, inset = c(0.03, 0),
           legend = c("Prediction",
                      if (identical(unname(x$interval_method[nm]), "se")) {
                        "95% interval (value +/- 1.96 SE)"
                      } else if (identical(unname(x$interval_method[nm]), "mixed")) {
                        "95% interval"
                      } else {
                        "95% conformal interval"
                      },
                      "Supplied value")[key],
           col = c(col_line, col_band, "black")[key],
           lty = c(1, 1, NA)[key], lwd = c(1.5, 5, 1.5)[key],
           pch = c(NA, NA, 4)[key])
  }
}


# -- Probabilities: visualisation for discrete traits -------------------------

.plot_probabilities <- function(x, data = NULL, traits = NULL, ...) {
  trait_map <- x$trait_map
  probs <- x$probabilities
  # (zero-inflated counts and compositions have probabilities, but no plot here)
  if (!is.null(trait_map)) {
    drawn <- vapply(trait_map, function(tm) tm$type %in% c("binary", "categorical"), logical(1))
    probs <- probs[names(probs) %in% vapply(trait_map[drawn], `[[`, "", "name")]
  }

  if (is.null(probs) || length(probs) == 0L) {
    stop("No probability predictions available (binary/categorical traits).")
  }

  avail_names <- names(probs)
  if (!is.null(traits)) {
    avail_names <- intersect(avail_names, traits)
  }
  if (length(avail_names) == 0L) {
    stop("No matching probability traits found.")
  }

  nt <- length(avail_names)
  nc <- ceiling(sqrt(nt))
  nr <- ceiling(nt / nc)

  op <- par(mfrow = c(nr, nc), mar = c(5, 4.5, 3, 1), cex.lab = 1.0,
            cex.main = 1.0)
  on.exit(par(op), add = TRUE)

  for (nm in avail_names) {
    prob_data <- probs[[nm]]

    # Identify trait type
    tp <- "binary"
    tm_info <- NULL
    if (!is.null(trait_map)) {
      for (tm in trait_map) {
        if (tm$name == nm) { tm_info <- tm; tp <- tm$type; break }
      }
    }

    if (tp == "binary") {
      .plot_binary_probs(nm, prob_data, data, tm_info, ...)
    } else if (tp == "categorical") {
      .plot_categorical_probs(nm, prob_data, data, tm_info, ...)
    }
  }
}


.plot_binary_probs <- function(nm, prob_vec, data, tm_info, ...) {
  # Get true classes if available
  truth <- NULL
  if (!is.null(data)) {
    truth <- if (is.data.frame(data)) data[[nm]] else {
      if (nm %in% colnames(data)) data[, nm] else NULL
    }
  }

  if (!is.null(truth) && !is.null(tm_info)) {
    lvls <- tm_info$levels
    truth_fac <- factor(truth, levels = lvls)

    col_box <- c(adjustcolor(.pigauto_colours$worse, alpha.f = 0.4),
                 adjustcolor(.pigauto_colours$gnn, alpha.f = 0.4))

    ok <- !is.na(truth_fac)
    if (any(ok)) {
      boxplot(prob_vec[ok] ~ truth_fac[ok],
              col = col_box,
              border = c(.pigauto_colours$worse, .pigauto_colours$gnn),
              ylab = paste0("P(", lvls[2], ")"),
              xlab = "True class", main = nm,
              las = 1, bty = "l", outline = FALSE, ...)
      abline(h = 0.5, lty = 2, col = "#636363", lwd = 0.8)
      # Jittered points
      for (k in seq_along(lvls)) {
        idx <- which(truth_fac[ok] == lvls[k])
        if (length(idx) > 0L) {
          jit <- jitter(rep(k, length(idx)), amount = 0.15)
          points(jit, prob_vec[ok][idx], pch = 16, cex = 0.4,
                 col = adjustcolor("#333333", alpha.f = 0.4))
        }
      }
      return(invisible(NULL))
    }
  }

  # No truth available: histogram of predicted probabilities
  hist(prob_vec, breaks = 20,
       col = adjustcolor(.pigauto_colours$gnn, 0.4),
       border = .pigauto_colours$gnn, main = nm,
       xlab = "Predicted probability", ylab = "Frequency", las = 1, ...)
  abline(v = 0.5, lty = 2, col = "#636363", lwd = 0.8)
}


.plot_categorical_probs <- function(nm, prob_mat, data, tm_info, ...) {
  if (!is.matrix(prob_mat) || ncol(prob_mat) < 2L) {
    plot.new()
    mtext(paste(nm, "-- not enough categories"), side = 3, cex = 0.9)
    return(invisible(NULL))
  }

  lvls <- colnames(prob_mat)
  if (is.null(lvls)) lvls <- paste0("C", seq_len(ncol(prob_mat)))
  K <- ncol(prob_mat)

  # Generate K distinct colours
  pal <- if (K <= 5L) {
    # (Okabe and Ito: distinct also with red-green colour blindness)
    c("#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9")[seq_len(K)]
  } else {
    grDevices::hcl.colors(K, palette = "Dark 3")
  }

  # The key stands right of the bars, so that it covers none of them.
  room <- max(graphics::strwidth(c(lvls, "Predicted"), units = "inches", cex = 0.75)) / par("csi") + 2.5
  mar <- par("mar")
  op <- par(mar = c(mar[1:3], room))
  on.exit(par(op), add = TRUE)
  key <- function(...) {
    legend(par("usr")[2L], par("usr")[4L], legend = rev(lvls), fill = rev(pal),
           border = NA, bty = "n", cex = 0.75, xpd = NA, ...)
  }

  # Group by true class if available
  truth <- NULL
  if (!is.null(data)) {
    truth <- if (is.data.frame(data)) data[[nm]] else {
      if (nm %in% colnames(data)) data[, nm] else NULL
    }
  }

  if (!is.null(truth)) {
    truth_fac <- factor(truth, levels = lvls)
    ok <- !is.na(truth_fac)

    if (any(ok)) {
      # Average predicted probabilities by true class
      avg_probs <- matrix(0, K, K, dimnames = list(lvls, lvls))
      for (k in seq_len(K)) {
        idx <- which(truth_fac[ok] == lvls[k])
        if (length(idx) > 0L) {
          avg_probs[k, ] <- colMeans(prob_mat[which(ok)[idx], , drop = FALSE])
        }
      }

      barplot(t(avg_probs), beside = FALSE, col = pal,
              names.arg = lvls, ylab = "Mean predicted probability",
              xlab = "True class", main = nm, las = 1,
              border = NA, ...)
      key(title = "Predicted")
      return(invisible(NULL))
    }
  }

  # No truth: stacked bar of all predictions sorted by dominant class
  dominant <- apply(prob_mat, 1, which.max)
  ord <- order(dominant, -apply(prob_mat, 1, max))
  # Subsample if too many species to keep bars legible
  if (length(ord) > 100L) {
    idx_sub <- round(seq(1, length(ord), length.out = 100))
    ord <- ord[idx_sub]
  }

  barplot(t(prob_mat[ord, , drop = FALSE]), col = pal, border = NA,
          names.arg = rep("", length(ord)),
          ylab = "Predicted probability", xlab = "Species, grouped by their most likely class",
          main = nm, las = 1, space = 0, ...)
  key()
}


# -- 3. plot_comparison -------------------------------------------------------

#' Forest-plot style comparison of benchmark results
#'
#' Takes a data.frame of benchmark results and produces a forest-plot
#' style figure comparing baseline and pigauto performance per trait.
#' Each trait appears on the y-axis; points mark RMSE (continuous/count)
#' or accuracy (binary/categorical) for the two methods, connected by
#' a line that is solid for an improvement and dashed for a worse result.
#'
#' When both RMSE and accuracy metrics are present and \code{metric} is
#' \code{NULL}, a two-panel figure is produced automatically.
#'
#' @param results A data.frame with columns \code{trait}, \code{type},
#'   \code{metric}, \code{method}, and \code{value}.  Typically the
#'   output of \code{\link{evaluate}},
#'   or reshaped output from \code{\link{evaluate_imputation}}.
#' @param metric Character.  Which metric to compare.
#'   Default \code{NULL} auto-selects: \code{"rmse"} for
#'   continuous/count traits and \code{"accuracy"} for
#'   binary/categorical traits.  If a single metric name is supplied,
#'   only traits with that metric are shown.
#' @param methods Character vector of length 2: the baseline method
#'   name and the pigauto method name.  Default
#'   \code{c("baseline", "pigauto")}, matching the labels returned by
#'   \code{\link{evaluate}}.
#' @param ... Additional graphical arguments passed to \code{plot()}, such
#'   as \code{cex.axis}. The function supplies its own \code{xlim},
#'   \code{ylim}, \code{xlab}, \code{ylab}, \code{yaxt}, \code{main},
#'   \code{las}, and \code{bty}. Supplying one again causes an error.
#' @return Invisible \code{NULL}. Called for its side effect (plotting).
#' @seealso [evaluate_imputation()], which makes the scores to compare.
#' @examples
#' \donttest{
#' # Illustrative holdout scores on a common standardised scale.
#' # Lower RMSE is better. Pigauto improves body mass and bill depth,
#' # while the baseline predicts wing length more accurately.
#' scores <- data.frame(
#'   trait = rep(c("Body mass", "Wing length", "Bill depth"), each = 2),
#'   type = "continuous",
#'   metric = "rmse",
#'   method = rep(c("baseline", "pigauto"), 3),
#'   value = c(0.82, 0.63, 0.55, 0.68, 0.74, 0.60)
#' )
#' plot_comparison(scores)
#'
#' # Higher accuracy is better. Here 0.76 means 76% correctly classified.
#' classes <- data.frame(
#'   trait = rep(c("Diet", "Habitat"), each = 2),
#'   type = "categorical",
#'   metric = "accuracy",
#'   method = rep(c("baseline", "pigauto"), 2),
#'   value = c(0.70, 0.76, 0.81, 0.75)
#' )
#' combined <- rbind(scores, classes)
#' plot_comparison(combined, metric = "accuracy")
#'
#' # Omit metric to see RMSE and accuracy side by side.
#' plot_comparison(combined)
#' }
#' @importFrom graphics par plot points lines abline barplot axis text
#' @importFrom graphics legend mtext segments arrows rect
#' @importFrom grDevices adjustcolor
#' @export
plot_comparison <- function(results, metric = NULL,
                            methods = c("baseline", "pigauto"),
                            ...) {
  if (!is.data.frame(results)) {
    stop("'results' must be a data.frame.")
  }
  required <- c("trait", "type", "metric", "method", "value")
  missing_cols <- setdiff(required, names(results))
  if (length(missing_cols) > 0L) {
    stop("Missing columns in results: ", paste(missing_cols, collapse = ", "))
  }

  # Filter to the two methods
  d <- results[results$method %in% methods, ]
  if (nrow(d) == 0L) {
    stop("No rows match methods: ", paste(methods, collapse = ", "))
  }

  # Auto-select metric when NULL
  if (is.null(metric)) {
    d_rmse <- d[d$metric == "rmse", ]
    d_acc  <- d[d$metric == "accuracy", ]

    if (nrow(d_rmse) > 0L && nrow(d_acc) > 0L) {
      # Two-panel layout: RMSE on the left, accuracy on the right
      op <- par(mfrow = c(1, 2), mar = c(9, 9, 3, 2), cex.lab = 1.0)
      on.exit(par(op), add = TRUE)
      .forest_panel(d_rmse, "rmse", methods, lower_is_better = TRUE, ...)
      .forest_panel(d_acc, "accuracy", methods, lower_is_better = FALSE, ...)
      return(invisible(NULL))
    } else if (nrow(d_rmse) > 0L) {
      metric <- "rmse"
    } else if (nrow(d_acc) > 0L) {
      metric <- "accuracy"
    } else {
      stop("No rmse or accuracy data found in results.")
    }
  }

  d <- d[d$metric == metric, ]
  if (nrow(d) == 0L) {
    stop("No data for metric '", metric, "'.")
  }

  lower_is_better <- metric %in% c("rmse", "mae", "brier", "aitchison",
                                   "rmse_clr", "simplex_mae")

  op <- par(mar = c(9, 9, 3, 2), cex.lab = 1.0)
  on.exit(par(op), add = TRUE)
  .forest_panel(d, metric, methods, lower_is_better, ...)
  invisible(NULL)
}


.forest_panel <- function(d, metric, methods, lower_is_better, ...) {
  # Aggregate across replicates (mean)
  agg <- stats::aggregate(value ~ trait + type + method, data = d, FUN = mean)

  traits <- unique(as.character(agg$trait))
  n_traits <- length(traits)

  if (n_traits == 0L) {
    plot.new()
    mtext(paste("No traits for", metric), side = 3, cex = 0.9)
    return(invisible(NULL))
  }

  # Build comparison table
  comp <- data.frame(trait = traits, stringsAsFactors = FALSE)
  comp$type <- vapply(traits, function(tr) {
    as.character(agg$type[agg$trait == tr][1])
  }, character(1))
  comp$baseline <- vapply(traits, function(tr) {
    v <- agg$value[agg$trait == tr & agg$method == methods[1]]
    if (length(v) == 0L) NA_real_ else mean(v)
  }, numeric(1))
  comp$gnn <- vapply(traits, function(tr) {
    v <- agg$value[agg$trait == tr & agg$method == methods[2]]
    if (length(v) == 0L) NA_real_ else mean(v)
  }, numeric(1))

  # Sort by baseline value
  comp <- comp[order(comp$baseline), ]

  # Compare the supplied second method with the reference
  if (lower_is_better) {
    comp$gnn_better <- comp$gnn < comp$baseline
  } else {
    comp$gnn_better <- comp$gnn > comp$baseline
  }

  col_better <- .pigauto_colours$better
  col_worse  <- .pigauto_colours$worse
  col_gnn    <- .pigauto_colours$gnn
  col_base   <- .pigauto_colours$baseline

  # Y positions

  yi <- seq_len(n_traits)
  xlim <- range(c(comp$baseline, comp$gnn), na.rm = TRUE)
  pad <- diff(xlim) * 0.08
  if (pad == 0) pad <- 0.1
  xlim <- xlim + c(-pad, pad)

  plot(NA, xlim = xlim, ylim = c(0.5, n_traits + 0.5),
       xlab = if (lower_is_better) "Lower is better" else "Higher is better",
       ylab = "", yaxt = "n",
       main = toupper(metric),
       las = 1, bty = "l", ...)

  axis(2, at = yi, labels = comp$trait, las = 1, tick = FALSE,
       cex.axis = 0.85)

  # Connecting segments colour-coded by direction
  for (i in yi) {
    seg_col <- if (is.na(comp$gnn_better[i])) {
      "#cccccc"
    } else if (comp$gnn_better[i]) {
      col_better
    } else {
      col_worse
    }
    segments(comp$baseline[i], i, comp$gnn[i], i,
             col = seg_col, lwd = 2, lty = if (isFALSE(comp$gnn_better[i])) 2 else 1)
  }

  # Method points
  points(comp$baseline, yi, pch = 16, cex = 1.2, col = col_base)
  points(comp$gnn, yi, pch = 17, cex = 1.2, col = col_gnn)

  # Light horizontal grid
  abline(h = yi, col = adjustcolor("#cccccc", 0.3), lwd = 0.5)

  plot_limits <- par("usr")
  legend_y <- plot_limits[3] - 4.8 * par("csi") *
    diff(plot_limits[3:4]) / par("pin")[2]
  legend_labels <- c(methods, paste(methods[2], c("better", "worse")))
  legend_x <- graphics::grconvertX(mean(par("fig")[1:2]), "ndc", "user")
  position <- list(x = legend_x, y = legend_y)
  legend_width <- graphics::legend(position, legend = legend_labels, ncol = 2,
                         pch = c(16, 17, NA, NA), lty = c(NA, NA, 1, 2),
                         lwd = c(NA, NA, 2, 2), cex = 1.25, x.intersp = 0.8,
                         plot = FALSE)$rect$w
  available_width <- diff(plot_limits[1:2]) * par("fin")[1] / par("pin")[1]
  legend_cex <- 1.25 * min(1, 0.8 * available_width / legend_width)
  legend(position, xjust = 0.5,
         legend = legend_labels,
         pch = c(16, 17, NA, NA),
         lty = c(NA, NA, 1, 2),
         lwd = c(NA, NA, 2, 2),
         col = c(col_base, col_gnn, col_better, col_worse),
         bty = "n", cex = legend_cex, ncol = 2, x.intersp = 0.8, y.intersp = 1.4, xpd = NA)
}
