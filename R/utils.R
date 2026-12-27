# Internal utility functions -- not exported

rmse_vec <- function(truth, pred) .rms(.difference(truth, pred))

# a - b, as list(e, size) with the difference e * size: the difference of two
# values near the largest number is infinite.
.difference <- function(a, b) {
  ok <- !is.na(a) & !is.na(b)
  a <- as.double(a[ok]); b <- as.double(b[ok])
  if (all(is.finite(a - b)) || !all(is.finite(c(a, b)))) return(list(e = a - b, size = 1))
  size <- max(abs(a), abs(b))
  list(e = a / size - b / size, size = size)
}

# Root mean square. The squares of very large values are infinite and those of
# very small ones zero, so divide first.
.rms <- function(d) {
  if (!is.list(d)) d <- list(e = d, size = 1)
  e <- d$e[!is.na(d$e)]
  size <- if (length(e)) max(abs(e)) else 0
  if (!is.finite(size) || size == 0) return(d$size * sqrt(mean(e^2)))
  d$size * (size * sqrt(mean((e / size)^2)))
}

# sqrt(a^2 + b^2) for values of any size.
.hypot <- function(a, b) {
  size <- pmax(abs(a), abs(b))
  ifelse(is.finite(size) & size > 0, size * sqrt((a / size)^2 + (b / size)^2), size)
}

all_grads_finite <- function(parameters) {
  for (pp in parameters) {
    g <- pp$grad
    if (!is.null(g)) {
      ok <- tryCatch(
        isTRUE(torch::torch_isfinite(g)$all()$item()),
        error = function(e) {
          # Some parameter types (e.g. 0-d tensors on certain backends)
          # do not support isfinite; assume finite if we cannot check.
          TRUE
        }
      )
      if (!ok) return(FALSE)
    }
  }
  TRUE
}

logit <- function(p) {
  p <- pmin(pmax(p, 1e-7), 1 - 1e-7)
  log(p / (1 - p))
}

expit <- function(x) {
  1 / (1 + exp(-x))
}

softmax_rows <- function(mat) {
  e <- exp(mat - apply(mat, 1, max))
  e / rowSums(e)
}

accuracy_vec <- function(truth, pred) {
  ok <- !is.na(truth) & !is.na(pred)
  if (sum(ok) == 0) return(NA_real_)
  mean(truth[ok] == pred[ok])
}

brier_vec <- function(truth_binary, pred_prob) {
  ok <- !is.na(truth_binary) & !is.na(pred_prob)
  if (sum(ok) == 0) return(NA_real_)
  mean((pred_prob[ok] - truth_binary[ok])^2)
}

mae_vec <- function(truth, pred) {
  ok <- is.finite(truth) & is.finite(pred)
  if (sum(ok) == 0) return(NA_real_)
  d <- .difference(truth[ok], pred[ok])
  d$size * mean(abs(d$e))
}

# Counts from their latent values. Rounding error is taken off whole numbers, so
# that a count does not move off a bound; counts with decimals keep their value.
# The tolerance is the rounding error of the scaling in double precision, which
# expm1() multiplies by x + 1.
count_from_latent <- function(latent, tm) {
  x <- expm1(latent * tm$sd + tm$mean)
  whole <- round(x)
  tol <- 8 * .Machine$double.eps *
    (1 + abs(latent * tm$sd) + abs(tm$mean)) * (1 + abs(x))
  snap <- which(abs(x - whole) <= tol)
  x[snap] <- whole[snap]
  x
}

# Stop when an argument that counts something has decimals, which as.integer()
# would drop without a word. `args` is a named list.
.check_no_decimals <- function(args) {
  for (nm in names(args)) {
    x <- args[[nm]]
    if (is.numeric(x) && any(is.finite(x) & x != round(x))) {
      stop("'", nm, "' must be a whole number, not ",
           paste(x[x != round(x)], collapse = ", "), ".", call. = FALSE)
    }
  }
  invisible(NULL)
}

# `idx` and the other latent columns of the same traits in the same rows.
.whole_trait_cells <- function(idx, n, trait_map) {
  out <- idx
  for (tm in trait_map) {
    in_trait <- ((idx - 1L) %/% n + 1L) %in% tm$latent_cols
    rows <- unique((idx[in_trait] - 1L) %% n + 1L)
    out <- c(out, outer(rows, (tm$latent_cols - 1L) * n, `+`))
  }
  unique(out)
}

# Stop when `idx` holds out only some of the latent columns of a trait: the
# columns left in training give the hidden value away. A cell that is NA in `X`
# was never measured (the size of a count of zero), so it need not be listed.
# `n` of the elements of x. (sample(24, 1) would choose from 1 to 24.)
.pick <- function(x, n, prob = NULL) x[sample.int(length(x), n, prob = prob)]

# No cell twice in a split, and none in both when `apart`.
# `cells`: the number of cells of the table.
.check_splits <- function(splits, apart = TRUE, cells = Inf) {
  for (part in c("val_idx", "test_idx")) {
    i <- splits[[part]]
    if (length(i) && !(is.numeric(i) && all(is.finite(i)) && all(i == round(i)) && all(i >= 1) && all(i <= cells))) {
      stop("'splits$", part, "' must hold cell numbers: whole numbers from 1 to ",
           if (is.finite(cells)) cells else "the number of cells", ".", call. = FALSE)
    }
    if (anyDuplicated(i)) {
      stop("'splits$", part, "' lists a cell more than once (", i[anyDuplicated(i)], ").", call. = FALSE)
    }
  }
  both <- intersect(splits$val_idx, splits$test_idx)
  if (apart && length(both)) {
    stop("'splits$val_idx' and 'splits$test_idx' share ", length(both), " cell(s), the first ",
         "being ", both[1L], ". Test cells must play no part in calibration.", call. = FALSE)
  }
  invisible(NULL)
}

.check_whole_traits <- function(idx, X, trait_map, what) {
  hidden <- matrix(FALSE, nrow(X), ncol(X))
  hidden[idx] <- TRUE
  for (tm in trait_map) {
    lc <- tm$latent_cols
    if (length(lc) < 2L) next
    h <- hidden[, lc, drop = FALSE]
    part <- which(rowSums(h) > 0L & rowSums(!h & !is.na(X[, lc, drop = FALSE])) > 0L)
    if (length(part)) {
      stop("'", what, "' holds out only some of the ", length(lc), " columns ",
           "of trait '", tm$name, "' in ", length(part), " row(s), the first ",
           "being row ", part[1L], ". Hold out all of them together, as ",
           "make_missing_splits() does when it is given 'trait_map'.",
           call. = FALSE)
    }
  }
  invisible(NULL)
}

# Root mean squared error over the latent cells `idx`. Yes/no and class columns
# are compared as probabilities with their 0/1 values, all others as they are.
.pigauto_split_rmse <- function(latent, truth, trait_map, idx, splits = NULL) {
  if (!is.null(splits)) {              # (without traits that cannot be scored)
    few <- .few_training(truth, trait_map, c(splits$val_idx, splits$test_idx))
    idx <- .scorable_cells(idx, nrow(truth), trait_map, few, say = FALSE)
  }
  for (tm in trait_map) {
    lc <- tm$latent_cols
    if (tm$type %in% c("binary", "zi_count")) {
      latent[, lc[1L]] <- expit(latent[, lc[1L]])
    } else if (tm$type == "categorical") {
      latent[, lc] <- softmax_rows(latent[, lc, drop = FALSE])
    }
  }
  a <- latent[idx]; b <- truth[idx]
  ok <- is.finite(a) & is.finite(b)
  if (any(ok)) rmse_vec(b[ok], a[ok]) else NA_real_
}

# Species names as text. as.character() gives "1e+05" for the number 100000.
.as_species_names <- function(x) {
  out <- as.character(x)
  if (is.numeric(x)) {
    whole <- which(x == trunc(x))
    out[whole] <- sprintf("%.0f", x[whole])
  }
  out
}

# TRUE when validation cells set the blend weights of a fit. Without them the
# stored weights are defaults.
.gates_calibrated <- function(fit) {
  !is.null(fit$calibrated_gates) && length(fit$splits$val_idx) > 0L
}

# Helper: get trait type for a given latent column index
get_trait_for_latent_col <- function(j, trait_map) {
  for (tm in trait_map) {
    if (j %in% tm$latent_cols) return(tm)
  }
  NULL
}

# Helper: get all latent column indices for traits of a given type
get_latent_cols_by_type <- function(trait_map, type) {
  cols <- integer(0)
  for (tm in trait_map) {
    if (tm$type == type) cols <- c(cols, tm$latent_cols)
  }
  cols
}


#' Compute a confusion matrix for categorical or binary predictions
#'
#' @param truth factor or character vector of true classes. Element \code{i} is
#'   compared with element \code{i} of \code{predicted}; names are ignored.
#'   Predictions from \code{\link{impute}} are in the order of the tree, so put
#'   them in the order of your table first:
#'   \code{result$prediction$imputed[match(seq_len(nrow(traits)), result$data$input_row_order), "Diet"]}.
#' @param predicted factor or character vector of predicted classes. A table
#'   with one column, for \code{truth} or \code{predicted}, is read as that
#'   column.
#' @param levels character vector of class labels (default: sorted union of
#'   labels observed in truth and predicted). If you supply this, include
#'   every label
#'   you want counted. Any truth or prediction label not listed is treated
#'   as missing; that pair is omitted from the confusion table and the
#'   denominator used to calculate accuracy.
#' @details Pairs with a missing truth or prediction are omitted from the
#'   confusion table and accuracy denominator. If no complete pairs remain,
#'   accuracy is \code{NaN} (undefined). Per-class precision or recall is
#'   \code{NA} when its denominator is zero. F1 is zero for a class that is never
#'   predicted rightly, and \code{NA} only for one that is neither in the truth
#'   nor predicted.
#' @return A list with:
#'   \describe{
#'     \item{table}{Confusion matrix (rows = truth, columns = predicted).}
#'     \item{accuracy}{Overall accuracy.}
#'     \item{per_class}{Data.frame with per-class precision, recall, F1.}
#'   }
#' @examples
#' confusion_matrix(
#'   truth = c("a", "a", "b", "b"),
#'   predicted = c("a", "b", "b", "b")
#' )
#' @export
confusion_matrix <- function(truth, predicted, levels = NULL) {
  # A table of one column, as tibble[, "x"] gives, stands for that column.
  one_column <- function(x, what) {
    if (length(dim(x)) != 2L) return(x)
    if (ncol(x) != 1L) {
      stop("'", what, "' must be one column of classes, not a table of ", ncol(x),
           " columns.", call. = FALSE)
    }
    if (is.data.frame(x)) x[[1L]] else x[, 1L]
  }
  truth <- one_column(truth, "truth")
  predicted <- one_column(predicted, "predicted")
  if (is.null(levels)) {
    levels <- sort(union(unique(as.character(truth)),
                         unique(as.character(predicted))))
  }
  truth     <- factor(truth, levels = levels)
  predicted <- factor(predicted, levels = levels)

  tab <- table(Truth = truth, Predicted = predicted)
  acc <- sum(diag(tab)) / sum(tab)

  per_class <- data.frame(
    class     = levels,
    tp        = integer(length(levels)),
    precision = double(length(levels)),
    recall    = double(length(levels)),
    f1        = double(length(levels)),
    stringsAsFactors = FALSE
  )

  for (i in seq_along(levels)) {
    tp <- tab[i, i]
    fp <- sum(tab[, i]) - tp
    fn <- sum(tab[i, ]) - tp
    per_class$tp[i]        <- tp
    per_class$precision[i] <- if ((tp + fp) > 0) tp / (tp + fp) else NA_real_
    per_class$recall[i]    <- if ((tp + fn) > 0) tp / (tp + fn) else NA_real_
    # (0 for a class that is never right; NA only for one that never occurs)
    per_class$f1[i] <- if ((tp + fp + fn) > 0) 2 * tp / (2 * tp + fp + fn) else NA_real_
  }

  list(table = tab, accuracy = acc, per_class = per_class)
}


#' Compute calibration data for probability predictions
#'
#' Bins predicted probabilities and computes observed frequencies within
#' each bin.  Useful for calibration plots of binary classifiers.
#'
#' @param truth numeric vector (0/1 or TRUE/FALSE), in the same order as
#'   \code{prob}; names are ignored. Probabilities from \code{\link{impute}} are
#'   in the order of the tree, so look them up by name first.
#' @param prob numeric vector of predicted probabilities in \code{[0, 1]}.
#'   Pairs with an \code{NA} in either vector are dropped with a warning;
#'   an error is raised if no complete pairs remain.
#' @param n_bins integer, number of bins (default 10). Must be a positive
#'   integer.
#' @return A data.frame with columns \code{bin_mid}, \code{obs_freq},
#'   \code{mean_pred}, and \code{n}. Empty bins are omitted. For each
#'   returned bin, \code{n} counts the complete \code{truth}/\code{prob}
#'   pairs assigned to that bin.
#' @examples
#' calibration_df(
#'   truth = c(0, 0, 1, 1),
#'   prob = c(0.1, 0.3, 0.7, 0.9),
#'   n_bins = 2
#' )
#' @export
calibration_df <- function(truth, prob, n_bins = 10L) {
  n_bins <- .check_positive_integer(n_bins, "n_bins")
  if (is.factor(truth) || !(is.logical(truth) || is.numeric(truth))) {
    stop("'truth' must be 0/1 or logical.", call. = FALSE)
  }
  if (!is.numeric(prob)) {
    stop("'prob' must be a numeric vector of probabilities in [0, 1].",
         call. = FALSE)
  }
  if (length(truth) != length(prob)) {
    stop("'truth' and 'prob' must have the same length.", call. = FALSE)
  }
  if (length(truth) == 0L) {
    stop("'truth' and 'prob' must have length greater than 0.", call. = FALSE)
  }

  ok <- !is.na(truth) & !is.na(prob)
  n_drop <- sum(!ok)
  if (n_drop > 0L) {
    warning(n_drop, " incomplete pair", if (n_drop == 1L) "" else "s",
            " dropped.", call. = FALSE)
  }
  truth <- as.numeric(truth[ok])
  prob  <- as.numeric(prob[ok])
  if (length(truth) == 0L) {
    stop("no complete truth/prob pairs remain.", call. = FALSE)
  }
  if (any(!is.finite(truth)) || any(!truth %in% c(0, 1))) {
    stop("'truth' must be 0/1 or logical.", call. = FALSE)
  }
  if (any(!is.finite(prob)) || any(prob < 0 | prob > 1)) {
    stop("'prob' must be in [0, 1].", call. = FALSE)
  }

  breaks <- seq(0, 1, length.out = n_bins + 1L)
  bins   <- cut(prob, breaks = breaks, include.lowest = TRUE, labels = FALSE)

  result <- data.frame(
    bin_mid   = double(n_bins),
    obs_freq  = double(n_bins),
    mean_pred = double(n_bins),
    n         = integer(n_bins)
  )

  for (b in seq_len(n_bins)) {
    idx <- which(bins == b)
    result$bin_mid[b]   <- (breaks[b] + breaks[b + 1]) / 2
    result$n[b]         <- length(idx)
    result$obs_freq[b]  <- if (length(idx) > 0) mean(truth[idx]) else NA_real_
    result$mean_pred[b] <- if (length(idx) > 0) mean(prob[idx]) else NA_real_
  }

  result[result$n > 0, ]
}

# Percentage for console output. A small non-zero share is shown as "<0.1%"
# instead of a rounded "0.0%", so that 1 cell of 2,700 is not read as none.
.fmt_pct <- function(pct) {
  if (!is.finite(pct)) return("NA%")
  if (pct > 0 && pct < 0.1) return("<0.1%")
  sprintf("%.1f%%", pct)
}

# Size of a zero-inflated count, given that it is not zero, from its latent value:
# never below 1 (or the smallest measured size, for data with decimals).
.zi_size <- function(latent, tm) {
  low <- min(1, tm$obs_min, na.rm = TRUE)
  pmax(count_from_latent(latent, tm), low)
}
