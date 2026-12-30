#' Evaluate a fitted pigauto model on its test set
#'
#' Computes type-specific performance metrics for each trait.  By default
#' the model is evaluated on the test split stored in the fit object. An
#' alternative \code{data} can provide the truth matrix, and alternative
#' \code{splits} can select compatible held-out cells from the original fit;
#' evaluation does not refit the baseline or GNN for a new holdout design.
#'
#' @details
#' **Metrics by trait type:**
#' \describe{
#'   \item{continuous}{RMSE, Pearson r, and MAE on the z-scored latent scale}
#'   \item{count}{RMSE, MAE, and Pearson r on the z-scored log1p latent scale}
#'   \item{binary}{Accuracy, Brier score}
#'   \item{categorical}{Accuracy over all test values (\code{accuracy}), and for each class
#'     among the values that belong to it (\code{accuracy_<class>})}
#'   \item{ordinal}{RMSE on the z-scored latent scale, Spearman rho}
#'   \item{proportion}{RMSE and MAE on the transformed latent scale, Pearson r}
#'   \item{zi_count}{RMSE, MAE, and Pearson r on the original count scale,
#'     comparing observed counts with filled counts; zero-accuracy
#'     and Brier score are computed for the zero/nonzero gate}
#'   \item{multi_proportion}{Aitchison distance in CLR space, z-scored CLR
#'     RMSE, and decoded simplex MAE}
#' }
#'
#' When conformal scores are present in the fit, \code{conformal_coverage_95}
#' is reported for continuous, count, ordinal, and proportion traits. This is
#' the empirical fraction of test predictions inside the same trait-level
#' conformal radius around each prediction. It uses one score per trait, not
#' cell-specific or Mondrian bounds. \code{interval_coverage_95} is the
#' share of the test values inside the intervals that \code{predict()} returns, whatever
#' rule made them. By default each gap has its own interval, so this is the one to report.
#' Cross-validation and model reports also use those intervals. Neither is given for
#' values that set the interval width (\code{splits$val_idx}) or that a supplied
#' baseline was fitted to.
#'
#' When the fit includes a baseline, baseline metrics are appended with
#' \code{method = "baseline"} for direct comparison. This uses the baseline
#' already stored in the fit and its selected defaults; \code{evaluate()} has
#' no argument for alternative baseline settings. To compare another
#' baseline, construct it explicitly in a separate evaluation workflow.
#'
#' @param fit pigauto_fit object.
#' @param data pigauto_data object (default: \code{NULL}, uses the
#'   training data stored in the fit via \code{predict()}).
#' @param splits splits object (default: \code{NULL}, uses
#'   \code{fit$splits}). Alternative indices must be a compatible subset of
#'   the cells held out when the fit was made; this argument does not refit
#'   for a new holdout design. A test cell that was used for training is an
#'   error. Validation cells are accepted, but they were also used for
#'   calibration, so their scores are not independent of the fit.
#' @return A \code{data.frame} with columns: \code{method}, \code{trait},
#'   \code{type}, \code{metric}, \code{value}, \code{n_test}.
#' @seealso [cross_validate()] for scores over folds; [evaluate_imputation()] for predictions you made yourself.
#' @examples
#' \donttest{
#' data(avonet300, tree300)
#' tree <- ape::keep.tip(tree300, tree300$tip.label[seq_len(30L)])
#' traits <- avonet300[match(tree$tip.label, avonet300$Species_Key),
#'                      c("Mass", "Wing.Length"), drop = FALSE]
#' rownames(traits) <- tree$tip.label
#' pd <- preprocess_traits(traits, tree)
#' splits <- make_missing_splits(pd$X_scaled, trait_map = pd$trait_map)
#' fit <- fit_pigauto(pd, tree, splits = splits, epochs = 5L,
#'                    verbose = FALSE)
#' eval_df <- evaluate(fit)
#' eval_df[eval_df$metric == "rmse", ]
#' }
#' @export
evaluate <- function(fit, data = NULL, splits = NULL) {
  force(fit)
  .local_threads()
  if (!inherits(fit, "pigauto_fit")) {
    stop("'fit' must be a pigauto_fit object.")
  }

  # Resolve splits
  if (is.null(splits)) splits <- fit$splits
  if (is.null(splits) || length(splits$test_idx) == 0L) {
    stop("No test split available. Supply 'splits' or refit with splits.")
  }

  # Get truth in latent scale
  trait_map <- .fit_trait_map(fit)

  # Truth in latent scale. Current fits retain X_scaled (Phase G',
  # 2026-05-01) so evaluate(fit) can score the stored test split
  # without the original pigauto_data. Older saved fits still need
  # `data`. An explicit pigauto_data wins when supplied.
  if (!is.null(data)) {
    if (!inherits(data, "pigauto_data")) {
      stop("'data' must be a pigauto_data object.")
    }
    truth_latent <- data$X_scaled
    if (isTRUE(data$multi_obs) != isTRUE(fit$multi_obs)) {
      stop("'data' does not match the data used for this fit: only one of them has several rows ",
           "per species.", call. = FALSE)
    }
  } else if (!is.null(fit$X_scaled)) {
    truth_latent <- fit$X_scaled
  } else {
    stop("'data' is required. Pass the pigauto_data object used for fitting.")
  }

  .check_scored_data(fit, truth_latent)
  .check_scored_cells(fit, splits, truth_latent)

  # Get predictions, masking validation/test cells from DAE context so
  # held-out truth is not fed back into the prediction being scored.
  # (all columns of a trait, also when the split lists only one of them)
  pred <- predict(fit, return_se = TRUE, .mask_observed_idx =
                    .whole_trait_cells(c(splits$val_idx, splits$test_idx),
                                       nrow(truth_latent), trait_map))

  n <- nrow(truth_latent)
  p <- ncol(truth_latent)

  # Linear indices for test cells
  # (`splits` can be a part of the cells hidden at fitting, so count from both)
  few <- .few_training(fit$X_scaled %||% truth_latent, trait_map,
                       c(fit$splits$val_idx, fit$splits$test_idx, splits$val_idx, splits$test_idx))
  # (one latent column of a class, composition or zero-inflated count stands for all)
  test_idx <- .whole_trait_cells(.scorable_cells(splits$test_idx, nrow(truth_latent), trait_map, few),
                                 nrow(truth_latent), trait_map)

  # Convert linear indices to (row, col)
  row_i <- ((test_idx - 1L) %% n) + 1L
  col_j <- ceiling(test_idx / n)

  # ---- Evaluate pigauto predictions ----------------------------------------
  # (coverage: not for values that helped to set the limits, or that the model saw)
  seen <- !is.null(fit$X_scaled) && .baseline_saw_holdout(fit$baseline, fit, list(test_idx = test_idx))
  if (seen) {
    warning("The baseline of this fit was fitted to values that are scored here, so the errors ",
            "are too small. The coverage of the intervals is left out.", call. = FALSE)
  }
  pigauto_rows <- eval_test_cells(
    pred_latent  = pred$imputed_latent,
    pred_obj     = pred,
    truth_latent = truth_latent,
    row_i        = row_i,
    col_j        = col_j,
    trait_map    = trait_map,
    n            = n,
    method       = "pigauto",
    conformal_scores = if (!seen) fit$conformal_scores,
    set_width    = test_idx %in% fit$splits$val_idx
  )

  # Coverage of the limits that predict() returns, whatever rule made them.
  given <- if (!seen) compute_conformal_coverage_fold(
    pred, truth_latent, setdiff(test_idx, fit$splits$val_idx), trait_map, 1L, 1L)
  if (!is.null(given)) {
    pigauto_rows <- rbind(pigauto_rows, data.frame(
      method = "pigauto", trait = given$trait, type = given$type,
      metric = "interval_coverage_95", value = given$coverage, n_test = given$n,
      stringsAsFactors = FALSE))
  }

  # ---- Evaluate baseline predictions if available --------------------------
  # Always reads the HELD-OUT fit$baseline here, never fit$baseline_full
  # (the gnn = FALSE production baseline fit on all observed cells): scoring
  # against test cells must never see a baseline that was itself fit on
  # those same test cells (docs/dev-log/arc/2026-09-18-gnn-off-contract.md).
  baseline_rows <- NULL
  if (!is.null(fit$baseline)) {
    baseline_rows <- eval_test_cells(
      pred_latent  = .baseline_by_row(fit),
      pred_obj     = NULL,
      truth_latent = truth_latent,
      row_i        = row_i,
      col_j        = col_j,
      trait_map    = trait_map,
      n            = n,
      method       = "baseline",
      conformal_scores = NULL
    )
  }

  out <- rbind(pigauto_rows, baseline_rows)
  if (is.null(out)) {
    out <- data.frame(method = character(), trait = character(), type = character(),
                      metric = character(), value = numeric(), n_test = integer())
  }
  rownames(out) <- NULL
  out
}


# ---- Internal: evaluate test cells for a single method -----------------------

# Latent prediction of the held-out baseline for each row of the data. With
# repeated records of a species, a record can differ from its species mean.
# @noRd
.baseline_by_row <- function(fit) {
  mu <- fit$baseline$mu
  if (is.null(mu) || !isTRUE(fit$multi_obs)) return(mu)
  mu <- mu[fit$obs_to_species, , drop = FALSE]
  rownames(mu) <- NULL
  if (!is.null(fit$baseline$row_shift)) mu <- mu + fit$baseline$row_shift
  mu
}

# Observed (`truth`) and filled values of a zero-inflated count. The fill
# follows the rules of predict(): the product of P(non-zero) and the count size,
# rounded, and 0 where zero is the more likely outcome.
# @noRd
.zi_count_truth <- function(latent, tm) {
  size <- count_from_latent(latent[, tm$latent_cols[2L]], tm)
  ifelse(latent[, tm$latent_cols[1L]] > 0.5 & is.finite(size), size, 0)
}
.zi_count_fill <- function(latent, tm) {
  decoded <- decode_from_latent(latent, list(tm),
                                as.character(seq_len(nrow(latent))))
  as.numeric(.fill_likely_zeros(decoded, list(tm))[[tm$name]])
}

# The settings in `args` that fit_baseline() has too: both fits need them.
.baseline_args <- function(args) {
  args[names(args) %in% setdiff(names(formals(fit_baseline)), c("data", "tree", "splits"))]
}

# Stop if `truth` does not line up with the matrix the fit was made from. Cells
# present in both must agree, which catches another column or row order and
# another mean or SD. `truth` may hold values that the fit did not see.
# @noRd
.check_scored_data <- function(fit, truth) {
  names_ok <- is.null(colnames(truth)) || is.null(fit$latent_names) ||
    identical(colnames(truth), as.character(fit$latent_names))
  same <- names_ok
  if (!is.null(fit$X_scaled)) {
    # (a value that trades places with a gap differs in no cell that both have)
    rows_ok <- is.null(rownames(truth)) || is.null(rownames(fit$X_scaled)) ||
      identical(rownames(truth), rownames(fit$X_scaled))
    # (with several rows per species the row names are numbers)
    lab <- list(attr(truth, "row_labels"), attr(fit$X_scaled, "row_labels") %||%
                  if (isTRUE(fit$multi_obs) && !is.null(fit$obs_species)) .row_labels(fit$obs_species))
    rows_ok <- rows_ok && (is.null(lab[[1L]]) || is.null(lab[[2L]]) || identical(lab[[1L]], lab[[2L]]))
    same <- names_ok && rows_ok && identical(dim(truth), dim(fit$X_scaled)) &&
      isTRUE(all(abs(truth - fit$X_scaled) < 1e-6, na.rm = TRUE))
  }
  if (!same) {
    stop("'data' does not match the data used for this fit: the traits, the ",
         "rows or the scaling differ. Pass the pigauto_data object used for ",
         "fitting, or leave 'data' out.", call. = FALSE)
  }
  invisible(NULL)
}


# Numeric traits that a fit cannot be scored for. The scaling of the data comes
# from the whole table. A trait with fewer than two values outside the held-out
# cells (`held`) is filled with the centre of that scaling, which the hidden values
# themselves have set: its error would be too small, even zero.
# @noRd
.few_training <- function(X, trait_map, held) {
  if (is.null(X)) return(character())
  X[held] <- NA
  few <- vapply(trait_map %||% list(), function(tm) {
    !tm$type %in% c("binary", "categorical") &&
      sum(!is.na(X[, tm$latent_cols[length(tm$latent_cols)]])) < 2L
  }, logical(1L))
  as.character(vapply(trait_map[few], `[[`, "", "name"))
}

# Conformal scores without those traits: their errors say nothing.
# @noRd
.drop_few <- function(scores, X, trait_map, splits) {
  few <- .few_training(X, trait_map, c(splits$val_idx, splits$test_idx))
  scores[names(scores) %in% few] <- NA_real_
  scores
}

# The cells `idx` without those of the traits `few`, with a warning that names them.
# @noRd
.scorable_cells <- function(idx, n, trait_map, few, say = TRUE) {
  if (!length(few) || !length(idx)) return(idx)
  out <- (idx - 1L) %/% n + 1L
  hit <- Filter(function(tm) tm$name %in% few && any(tm$latent_cols %in% out), trait_map)
  if (length(hit) && say) {
    warning("Not scored, because fewer than two measured values are left for training: ",
            paste(vapply(hit, `[[`, "", "name"), collapse = ", "), ".", call. = FALSE)
  }
  idx[!out %in% unlist(lapply(hit, `[[`, "latent_cols"))]
}

# Stop if `splits$test_idx` includes cells that were used to train the fit.
# @noRd
.check_scored_cells <- function(fit, splits, truth_latent) {
  .check_splits(splits, apart = FALSE, cells = length(truth_latent))
  # Cells observed at fitting and outside the stored splits were training cells.
  # Older fits have no X_scaled, so the supplied data shows what was observed.
  observed <- which(!is.na(if (is.null(fit$X_scaled)) truth_latent else
                             fit$X_scaled))
  trained <- setdiff(observed, c(fit$splits$val_idx, fit$splits$test_idx))
  # A class, composition or zero-inflated count fills several latent columns,
  # which must all be held out: one left in training gives the answer away.
  test_cells <- .whole_trait_cells(splits$test_idx, nrow(truth_latent),
                                   fit$trait_map)
  if (any(test_cells %in% trained)) {
    if (is.null(fit$X_scaled)) {
      stop("This fit comes from an older version and does not record which ",
           "cells it was trained on, so only the cells in fit$splits can be ",
           "scored. Refit to score other cells.", call. = FALSE)
    }
    stop("'splits$test_idx' includes cells used to train this fit. ",
         "Choose from the cells held out at fitting (see fit$splits). ",
         "If you made the splits with make_missing_splits(), pass it ",
         "'trait_map' and use the same splits for fitting.",
         call. = FALSE)
  }
  invisible(NULL)
}


eval_test_cells <- function(pred_latent, pred_obj, truth_latent,
                            row_i, col_j, trait_map, n,
                            method, conformal_scores = NULL,
                            set_width = logical(length(row_i))) {

  # Legacy path: no trait_map (all continuous)
  if (is.null(trait_map)) {
    return(eval_test_cells_legacy(
      pred_latent, truth_latent, row_i, col_j, n, method
    ))
  }

  rows <- list()

  for (tm in trait_map) {
    nm <- tm$name
    tp <- tm$type
    lc <- tm$latent_cols

    if (tp %in% c("continuous", "count", "ordinal", "proportion")) {
      # Single latent column per trait
      keep <- which(col_j == lc[1])
      ri   <- row_i[keep]
      if (length(ri) == 0L) next

      p_j <- pred_latent[ri, lc[1]]
      t_j <- truth_latent[ri, lc[1]]
      ok  <- is.finite(p_j) & is.finite(t_j)
      if (sum(ok) == 0L) next

      n_ok <- sum(ok)

      if (tp %in% c("continuous", "proportion")) {
        rmse_val <- rmse_vec(t_j[ok], p_j[ok])
        mae_val  <- mae_vec(t_j[ok], p_j[ok])
        r_val    <- if (n_ok > 2L) cor_for_scoring(t_j[ok], p_j[ok]) else NA_real_

        rows <- c(rows, list(
          data.frame(method = method, trait = nm, type = tp,
                     metric = "rmse", value = rmse_val, n_test = n_ok,
                     stringsAsFactors = FALSE),
          data.frame(method = method, trait = nm, type = tp,
                     metric = "pearson_r", value = r_val, n_test = n_ok,
                     stringsAsFactors = FALSE),
          data.frame(method = method, trait = nm, type = tp,
                     metric = "mae", value = mae_val, n_test = n_ok,
                     stringsAsFactors = FALSE)
        ))

      } else if (tp == "count") {
        rmse_val <- rmse_vec(t_j[ok], p_j[ok])
        mae_val  <- mae_vec(t_j[ok], p_j[ok])
        r_val    <- if (n_ok > 2L) cor_for_scoring(t_j[ok], p_j[ok]) else NA_real_

        rows <- c(rows, list(
          data.frame(method = method, trait = nm, type = tp,
                     metric = "rmse", value = rmse_val, n_test = n_ok,
                     stringsAsFactors = FALSE),
          data.frame(method = method, trait = nm, type = tp,
                     metric = "mae", value = mae_val, n_test = n_ok,
                     stringsAsFactors = FALSE),
          data.frame(method = method, trait = nm, type = tp,
                     metric = "pearson_r", value = r_val, n_test = n_ok,
                     stringsAsFactors = FALSE)
        ))

      } else {
        # ordinal: RMSE on integer scale, Spearman rho
        rmse_val <- rmse_vec(t_j[ok], p_j[ok])
        rho_val  <- if (n_ok > 2L) {
          cor_for_scoring(t_j[ok], p_j[ok], method = "spearman")
        } else {
          NA_real_
        }

        rows <- c(rows, list(
          data.frame(method = method, trait = nm, type = tp,
                     metric = "rmse", value = rmse_val, n_test = n_ok,
                     stringsAsFactors = FALSE),
          data.frame(method = method, trait = nm, type = tp,
                     metric = "spearman_rho", value = rho_val, n_test = n_ok,
                     stringsAsFactors = FALSE)
        ))
      }

      # Conformal coverage for this trait (not of the cells that set the width)
      fair <- ok & !set_width[keep]
      if (!is.null(conformal_scores) && !is.na(conformal_scores[nm]) && any(fair)) {
        q <- conformal_scores[nm]
        lower <- p_j[fair] - q
        upper <- p_j[fair] + q
        cov <- mean(.inside(t_j[fair], lower, upper, even = TRUE))
        rows <- c(rows, list(
          data.frame(method = method, trait = nm, type = tp,
                     metric = "conformal_coverage_95",
                     value = cov, n_test = sum(fair),
                     stringsAsFactors = FALSE)
        ))
      }

    } else if (tp == "binary") {
      keep <- which(col_j == lc[1])
      ri   <- row_i[keep]
      if (length(ri) == 0L) next

      t_j <- truth_latent[ri, lc[1]]
      ok  <- is.finite(t_j)
      if (sum(ok) == 0L) next

      n_ok <- sum(ok)

      # Probabilities: from pred_obj if available, else sigmoid of latent
      if (!is.null(pred_obj) && !is.null(pred_obj$probabilities[[nm]])) {
        prob_j <- pred_obj$probabilities[[nm]][ri]
      } else {
        prob_j <- expit(pred_latent[ri, lc[1]])
      }

      pred_class  <- as.integer(prob_j >= 0.5)
      truth_class <- as.integer(round(t_j))

      acc_val   <- accuracy_vec(truth_class[ok], pred_class[ok])
      brier_val <- brier_vec(t_j[ok], prob_j[ok])

      rows <- c(rows, list(
        data.frame(method = method, trait = nm, type = tp,
                   metric = "accuracy", value = acc_val, n_test = n_ok,
                   stringsAsFactors = FALSE),
        data.frame(method = method, trait = nm, type = tp,
                   metric = "brier", value = brier_val, n_test = n_ok,
                   stringsAsFactors = FALSE)
      ))

    } else if (tp == "categorical") {
      keep <- which(col_j == lc[1])
      ri   <- row_i[keep]
      if (length(ri) == 0L) next

      truth_oh <- truth_latent[ri, lc, drop = FALSE]
      ok       <- stats::complete.cases(truth_oh)
      if (sum(ok) == 0L) next

      n_ok <- sum(ok)
      truth_class <- apply(truth_oh[ok, , drop = FALSE], 1, which.max)
      scores <- pred_obj$probabilities[[nm]] %||% pred_latent[, lc, drop = FALSE]
      pred_class <- .top_class(scores[ri[ok], , drop = FALSE], tm$levels)

      acc_val <- mean(truth_class == pred_class)

      rows <- c(rows, list(
        data.frame(method = method, trait = nm, type = tp,
                   metric = "accuracy", value = acc_val, n_test = n_ok,
                   stringsAsFactors = FALSE)
      ))

      # Per-class accuracy
      K <- length(tm$levels)
      for (k in seq_len(K)) {
        in_class <- truth_class == k
        if (sum(in_class) == 0L) next
        acc_k <- mean(pred_class[in_class] == k)
        rows <- c(rows, list(
          data.frame(method = method, trait = nm, type = tp,
                     metric = paste0("accuracy_", tm$levels[k]),
                     value = acc_k, n_test = sum(in_class),
                     stringsAsFactors = FALSE)
        ))
      }

    } else if (tp == "zi_count") {
      # ZI count: evaluate on the gate column (col 1)
      keep <- which(col_j == lc[1])
      ri   <- row_i[keep]
      if (length(ri) == 0L) next

      # Gate evaluation: truth column 1 is 0/1
      t_gate <- truth_latent[ri, lc[1]]
      ok_gate <- is.finite(t_gate)
      if (sum(ok_gate) == 0L) next
      n_ok <- sum(ok_gate)

      # Probability of a non-zero count
      if (!is.null(pred_obj) && !is.null(pred_obj$probabilities[[nm]])) {
        p_nz <- pred_obj$probabilities[[nm]][ri]
      } else {
        p_nz <- expit(pred_latent[ri, lc[1]])
      }

      # Zero-accuracy: predict zero if p_nz < 0.5
      pred_zero <- as.integer(p_nz < 0.5)
      truth_zero <- as.integer(t_gate < 0.5)
      zero_acc <- mean(pred_zero[ok_gate] == truth_zero[ok_gate])

      # Brier score on the gate
      brier_val <- brier_vec(t_gate[ok_gate], p_nz[ok_gate])

      # Errors compare observed with filled counts
      truth_n <- .zi_count_truth(truth_latent[ri, , drop = FALSE], tm)
      fill_n  <- if (is.null(pred_obj$imputed[[nm]])) {
        .zi_count_fill(pred_latent[ri, , drop = FALSE], tm)
      } else {
        as.numeric(pred_obj$imputed[[nm]][ri])
      }
      rmse_val <- rmse_vec(truth_n[ok_gate], fill_n[ok_gate])
      mae_val  <- mae_vec(truth_n[ok_gate], fill_n[ok_gate])
      r_val    <- if (n_ok > 2L) {
        cor_for_scoring(truth_n[ok_gate], fill_n[ok_gate])
      } else {
        NA_real_
      }

      rows <- c(rows, list(
        data.frame(method = method, trait = nm, type = tp,
                   metric = "rmse", value = rmse_val, n_test = n_ok,
                   stringsAsFactors = FALSE),
        data.frame(method = method, trait = nm, type = tp,
                   metric = "mae", value = mae_val, n_test = n_ok,
                   stringsAsFactors = FALSE),
        data.frame(method = method, trait = nm, type = tp,
                   metric = "pearson_r", value = r_val, n_test = n_ok,
                   stringsAsFactors = FALSE),
        data.frame(method = method, trait = nm, type = tp,
                   metric = "zero_accuracy", value = zero_acc, n_test = n_ok,
                   stringsAsFactors = FALSE),
        data.frame(method = method, trait = nm, type = tp,
                   metric = "brier", value = brier_val, n_test = n_ok,
                   stringsAsFactors = FALSE)
      ))

    } else if (tp == "multi_proportion") {
      # Row-level evaluation: a held-out row has ALL K latent cells missing
      # together (group-corruption). We evaluate the full composition.
      keep <- which(col_j == lc[1])
      ri   <- row_i[keep]
      if (length(ri) == 0L) next

      # Truth in CLR space: the first CLR column as a row-selector proxy.
      truth_clr <- truth_latent[ri, lc, drop = FALSE]
      ok <- stats::complete.cases(truth_clr)
      if (sum(ok) == 0L) next
      n_ok <- sum(ok)
      ri_ok <- ri[ok]

      pred_clr  <- pred_latent[ri_ok, lc, drop = FALSE]
      truth_clr <- truth_clr[ok, , drop = FALSE]

      # Aitchison distance = Euclidean distance in CLR space (per cell).
      # We report the average Aitchison distance across held-out rows,
      # calculated on the un-z-scored CLR values. A shift shared by all parts
      # leaves the composition as it is, so it is taken out first.
      pred_clr_un  <- pred_clr
      truth_clr_un <- truth_clr
      for (k in seq_len(tm$n_latent)) {
        pred_clr_un[, k]  <- pred_clr[, k]  * tm$sd[k] + tm$mean[k]
        truth_clr_un[, k] <- truth_clr[, k] * tm$sd[k] + tm$mean[k]
      }
      pred_clr_un <- pred_clr_un - rowMeans(pred_clr_un)
      truth_clr_un <- truth_clr_un - rowMeans(truth_clr_un)
      aitch <- sqrt(rowSums((pred_clr_un - truth_clr_un)^2))
      aitch_mean <- mean(aitch)

      # RMSE on z-scored CLR (directly comparable to continuous traits)
      rmse_val <- rmse_vec(as.vector(truth_clr), as.vector(pred_clr))

      # MAE on the simplex after softmax decode
      #   pred probabilities:
      ex_p <- exp(pred_clr_un  - apply(pred_clr_un,  1, max))
      ex_t <- exp(truth_clr_un - apply(truth_clr_un, 1, max))
      prop_pred  <- ex_p / rowSums(ex_p)
      prop_truth <- ex_t / rowSums(ex_t)
      simplex_mae <- mean(abs(prop_pred - prop_truth))

      rows <- c(rows, list(
        data.frame(method = method, trait = nm, type = tp,
                   metric = "aitchison", value = aitch_mean, n_test = n_ok,
                   stringsAsFactors = FALSE),
        data.frame(method = method, trait = nm, type = tp,
                   metric = "rmse_clr", value = rmse_val, n_test = n_ok,
                   stringsAsFactors = FALSE),
        data.frame(method = method, trait = nm, type = tp,
                   metric = "simplex_mae", value = simplex_mae, n_test = n_ok,
                   stringsAsFactors = FALSE)
      ))
    }
  }

  if (length(rows) == 0L) return(NULL)
  do.call(rbind, rows)
}


# ---- Internal: legacy all-continuous evaluation ------------------------------

eval_test_cells_legacy <- function(pred_latent, truth_latent,
                                   row_i, col_j, n, method) {
  trait_names <- colnames(truth_latent)
  if (is.null(trait_names)) {
    trait_names <- paste0("trait", seq_len(ncol(truth_latent)))
  }

  rows <- list()
  for (j in seq_len(ncol(truth_latent))) {
    keep <- which(col_j == j)
    ri   <- row_i[keep]
    if (length(ri) == 0L) next

    p_j <- pred_latent[ri, j]
    t_j <- truth_latent[ri, j]
    ok  <- is.finite(p_j) & is.finite(t_j)
    if (sum(ok) == 0L) next

    n_ok     <- sum(ok)
    rmse_val <- rmse_vec(t_j[ok], p_j[ok])
    mae_val  <- mae_vec(t_j[ok], p_j[ok])
    r_val    <- if (n_ok > 2L) cor_for_scoring(t_j[ok], p_j[ok]) else NA_real_

    rows <- c(rows, list(
      data.frame(method = method, trait = trait_names[j], type = "continuous",
                 metric = "rmse", value = rmse_val, n_test = n_ok,
                 stringsAsFactors = FALSE),
      data.frame(method = method, trait = trait_names[j], type = "continuous",
                 metric = "pearson_r", value = r_val, n_test = n_ok,
                 stringsAsFactors = FALSE),
      data.frame(method = method, trait = trait_names[j], type = "continuous",
                 metric = "mae", value = mae_val, n_test = n_ok,
                 stringsAsFactors = FALSE)
    ))
  }

  if (length(rows) == 0L) return(NULL)
  do.call(rbind, rows)
}


# ===========================================================================
# compare_methods
# ===========================================================================

#' Compare the baseline and the network across replicates
#'
#' \[Deprecated\] `compare_methods()` is deprecated and will be removed in the next version. Use
#' [cross_validate()], with `gnn = TRUE` and `FALSE` and the same `seeds`, so that both hide the same values.
#'
#' Compares the baseline alone with pigauto's neural network on top of it (with
#' calibration).
#' The default performs one run using the current random-number state; supply a
#' vector of seeds for replicated runs. Returns a tidy data.frame
#' suitable for plotting or downstream analysis. Both methods use the joint
#' model, or the older model of version 0.13.0 with `trait_model = "older"` or
#' `network = "legacy"` (both deprecated). Settings
#' in `...` that [fit_baseline()] has too, such as `trait_model` and
#' `lambda_mode`, change both fits.
#'
#' @param threads The most threads the call asks for, or `NULL` (default).
#'   See [impute()] for what it limits and how the default is chosen.
#' @details
#' For each seed the function:
#' \enumerate{
#'   \item Creates train/val/test splits.
#'   \item Fits the phylogenetic baseline.
#'   \item Fits pigauto with the network and its calibration.
#'   \item Evaluates both methods on the test split.
#'   \item Collects results into a single data.frame.
#' }
#'
#' @param data pigauto_data object.
#' @param tree phylo object.
#' @param splits pre-computed splits (applied to all reps) or \code{NULL}
#'   to create fresh splits per seed.
#' @param seeds optional integer vector of random seeds for replication. The
#'   default \code{NULL} performs one run using the current random-number state.
#' @param epochs number of training epochs.
#' @param verbose logical.
#' @param gnn logical. Whether the pigauto arm trains the GNN. Default
#'   \code{TRUE}, so this function keeps comparing the baseline with the
#'   GNN-corrected model even though \code{\link{fit_pigauto}} and
#'   \code{\link{impute}} default to \code{gnn = FALSE}.
#' @param ... additional arguments passed to \code{\link{fit_pigauto}}.
#'   Those that \code{\link{fit_baseline}} has too are also passed to it.
#' @return A \code{data.frame} with columns: \code{method}, \code{trait},
#'   \code{type}, \code{metric}, \code{value}, \code{n_test}, \code{rep}.
#' @details The default comparison trains the optional torch GNN. The example
#'   checks that torch can create a tensor before fitting; it reports a skip
#'   when the Lantern runtime is unavailable.
#' @seealso [cross_validate()], which to use instead.
#' @examples
#' \donttest{
#' data(avonet300, tree300)
#' tree <- ape::keep.tip(tree300, tree300$tip.label[seq_len(30L)])
#' traits <- avonet300[match(tree$tip.label, avonet300$Species_Key),
#'                      c("Mass", "Wing.Length"), drop = FALSE]
#' rownames(traits) <- tree$tip.label
#' torch_ready <- requireNamespace("torch", quietly = TRUE) &&
#'   isTRUE(tryCatch(torch::torch_is_installed(), error = function(e) FALSE)) &&
#'   isTRUE(tryCatch({
#'     probe <- torch::torch_tensor(1)
#'     as.numeric(probe$item()) == 1
#'   }, error = function(e) FALSE))
#' if (torch_ready) {
#'   cmp <- compare_methods(preprocess_traits(traits, tree), tree, seeds = 1L,
#'                          epochs = 5L, verbose = FALSE, gnn = TRUE)
#'   aggregate(value ~ method + trait + metric, data = cmp, FUN = mean)
#' } else {
#'   message("Skipping GNN comparison: install torch and its Lantern runtime.")
#' }
#' }
#' @export
compare_methods <- function(data, tree, splits = NULL, seeds = NULL,
                            epochs = 500L, verbose = TRUE, gnn = TRUE, ..., threads = NULL) {
  .warn_deprecated_once("compare_methods", "compare_methods()", "cross_validate(), with gnn = TRUE and FALSE")
  force(data)
  .local_threads(threads)
  if (!inherits(data, "pigauto_data")) {
    stop("'data' must be a pigauto_data object.")
  }
  if (!inherits(tree, "phylo")) {
    stop("'tree' must be a phylo object.")
  }
  .check_no_decimals(list(epochs = epochs, seeds = seeds))
  # One model for the splits, the baseline and the fit.
  .hold_model(.pick_model(list(...)$trait_model %||% "auto", gnn, network = list(...)$network))
  .hold_older(data, list(...))
  if (is.null(seeds)) {
    seeds <- list(NULL)
  } else {
    if (!is.numeric(seeds) || anyNA(seeds) || any(!is.finite(seeds))) {
      stop("`seeds` must be NULL or a finite numeric vector.", call. = FALSE)
    }
    seeds <- as.list(as.integer(seeds))
  }

  all_results <- vector("list", length(seeds))

  for (i in seq_along(seeds)) {
    s <- seeds[[i]]
    if (verbose) message("=== Replicate ", i, "/", length(seeds),
                         if (is.null(s)) "" else paste0(" (seed ", s, ")"),
                         " ===")

    # ---- Splits -----------------------------------------------------------
    if (is.null(splits)) {
      sp <- make_missing_splits(data$X_scaled, seed = s,
                                trait_map = data$trait_map)
    } else {
      sp <- splits
    }

    # ---- Baseline ---------------------------------------------------------
    if (verbose) message("Fitting baseline...")
    bl <- do.call(fit_baseline, c(list(data, tree, splits = sp), .baseline_args(list(...))))

    # ---- Pigauto (attention + calibration) --------------------------------
    if (verbose) message("Fitting pigauto...")
    fit <- fit_pigauto(
      data    = data,
      tree    = tree,
      splits  = sp,
      baseline = bl,
      epochs  = as.integer(epochs),
      verbose = verbose,
      seed    = s,
      gnn     = gnn,
      ...
    )

    # ---- Evaluate ---------------------------------------------------------
    if (verbose) message("Evaluating...")
    eval_df <- evaluate(fit, data = data, splits = sp)
    eval_df$rep <- i

    all_results[[i]] <- eval_df
  }

  out <- do.call(rbind, all_results)
  rownames(out) <- NULL
  out
}


# ===========================================================================
# summary.pigauto_fit
# ===========================================================================

#' Summary method for pigauto_fit objects
#'
#' Prints a formatted evaluation table including per-trait metrics,
#' gate weights, conformal scores (for the traits whose intervals use them) and
#' the coverage of the 95% intervals on the test cells. For a trait represented by
#' multiple latent columns, the displayed gate uses its first latent column.
#' Requires the original
#' \code{pigauto_data} object to compute test-set performance.
#'
#' @param object pigauto_fit object.
#' @param data pigauto_data object used for fitting (optional; when
#'   \code{NULL} the summary skips per-trait test metrics).
#' @param ... ignored.
#' @return Invisibly returns the evaluation data.frame, or \code{NULL} if
#'   \code{data} is not supplied, the fit has no test cells, or evaluation
#'   fails. If evaluation fails, the method prints a message and returns
#'   \code{NULL}.
#' @seealso [plot.pigauto_fit()]; [evaluate()].
#' @examples
#' \donttest{
#' data(avonet300, tree300)
#' tree <- ape::keep.tip(tree300, tree300$tip.label[seq_len(30L)])
#' traits <- avonet300[match(tree$tip.label, avonet300$Species_Key),
#'                      c("Mass", "Wing.Length"), drop = FALSE]
#' rownames(traits) <- tree$tip.label
#' pd <- preprocess_traits(traits, tree)
#' splits <- make_missing_splits(pd$X_scaled, trait_map = pd$trait_map)
#' fit <- fit_pigauto(pd, tree, splits = splits,
#'                    verbose = FALSE)
#' # This small test set illustrates the output; it is too small for a
#' # stable performance conclusion. Use a held-out design sized for your
#' # question. Repeated splits or seeds assess split/training variability,
#' # but do not by themselves establish generalisation.
#' summary(fit, data = pd)
#' }
#' @export
summary.pigauto_fit <- function(object, ..., data = NULL) {
  force(object)
  .local_threads()
  cfg       <- object$model_config
  trait_map <- .fit_trait_map(object)
  n_species <- object$n_species %||% length(object$species_names)
  n_traits  <- if (!is.null(trait_map)) length(trait_map) else length(object$trait_names)

  # ---- Header -------------------------------------------------------------
  rule <- strrep("-", 56)
  cat("pigauto_fit summary\n")
  cat(rule, "\n")
  n_epochs <- if (nrow(object$history) > 0L) max(object$history$epoch) else 0L
  cat(sprintf("Species: %d | Traits: %d | Epochs: %d\n",
              n_species, n_traits, n_epochs))
  if (!isFALSE(cfg$gnn)) {
    cat(sprintf("Architecture: hidden_dim=%d, k_eigen=%d, n_gnn=%d, attention=%s\n",
                cfg$hidden_dim, cfg$k_eigen,
                cfg$n_gnn_layers %||% 1L,
                if (isTRUE(cfg$use_attention)) "TRUE" else "FALSE"))
  }
  if (isFALSE(cfg$gnn)) {
    cat("GNN: off (baseline only)\n")
  }

  if (!is.null(trait_map)) {
    types <- vapply(trait_map, "[[", character(1), "type")
    type_tab <- table(types)
    cat("Trait types: ",
        paste(names(type_tab), type_tab, sep = "=", collapse = ", "), "\n")
  }
  cat("\n")

  # ---- Validation / test loss ---------------------------------------------
  if (is.finite(object$val_rmse)) {
    cat(sprintf("Best validation loss: %.4f\n", object$val_rmse))
  }
  if (!is.na(object$test_rmse)) {
    cat(sprintf("Test loss:            %.4f\n", object$test_rmse))
  }
  cat("\n")

  # ---- Per-trait performance (if data available) ---------------------------
  eval_df <- NULL
  if (!is.null(data) && !is.null(object$splits) &&
      length(object$splits$test_idx) > 0L) {

    eval_df <- tryCatch(
      evaluate(object, data = data, splits = object$splits),
      error = function(e) {
        message("Could not compute test metrics: ", conditionMessage(e))
        NULL
      }
    )

    if (!is.null(eval_df)) {
      cat("Trait Performance (test set):\n")
      cat(strrep("-", 56), "\n")

      # Pivot to wide format for display: one row per (method, trait)
      pigauto_df <- eval_df[eval_df$method == "pigauto", ]
      trait_names_unique <- unique(pigauto_df$trait)

      # Determine which metric columns to show
      has_rmse     <- any(pigauto_df$metric == "rmse")
      has_pearson  <- any(pigauto_df$metric == "pearson_r")
      has_accuracy <- any(pigauto_df$metric == "accuracy")
      has_brier    <- any(pigauto_df$metric == "brier")
      has_spearman <- any(pigauto_df$metric == "spearman_rho")
      has_mae      <- any(pigauto_df$metric == "mae")

      # Header
      hdr <- sprintf("  %-25s %-13s %6s", "Trait", "Type", "n")
      if (has_rmse)     hdr <- paste0(hdr, sprintf(" %8s", "RMSE"))
      if (has_pearson)  hdr <- paste0(hdr, sprintf(" %8s", "r"))
      if (has_spearman) hdr <- paste0(hdr, sprintf(" %8s", "rho"))
      if (has_accuracy) hdr <- paste0(hdr, sprintf(" %8s", "Acc"))
      if (has_brier)    hdr <- paste0(hdr, sprintf(" %8s", "Brier"))
      if (has_mae)      hdr <- paste0(hdr, sprintf(" %8s", "MAE"))
      cat(hdr, "\n")
      cat("  ", strrep("-", nchar(hdr) - 2), "\n", sep = "")

      for (tnm in trait_names_unique) {
        sub <- pigauto_df[pigauto_df$trait == tnm &
                            !grepl("^accuracy_", pigauto_df$metric) &
                            pigauto_df$metric != "conformal_coverage_95", ]
        if (nrow(sub) == 0L) next

        tp   <- sub$type[1]
        n_t  <- sub$n_test[1]

        get_val <- function(m) {
          v <- sub$value[sub$metric == m]
          if (length(v) == 0L) NA_real_ else v[1]
        }

        line <- sprintf("  %-25s %-13s %6d", tnm, tp, n_t)
        if (has_rmse)     line <- paste0(line, format_metric(get_val("rmse")))
        if (has_pearson)  line <- paste0(line, format_metric(get_val("pearson_r")))
        if (has_spearman) line <- paste0(line, format_metric(get_val("spearman_rho")))
        if (has_accuracy) line <- paste0(line, format_metric(get_val("accuracy")))
        if (has_brier)    line <- paste0(line, format_metric(get_val("brier")))
        if (has_mae)      line <- paste0(line, format_metric(get_val("mae")))
        cat(line, "\n")
      }

      # Baseline comparison row (if available)
      bl_df <- eval_df[eval_df$method == "baseline", ]
      if (nrow(bl_df) > 0L) {
        cat("\n  Baseline only, for comparison:\n")
        cat("  ", strrep("-", nchar(hdr) - 2), "\n", sep = "")

        for (tnm in trait_names_unique) {
          sub <- bl_df[bl_df$trait == tnm &
                         !grepl("^accuracy_", bl_df$metric) &
                         bl_df$metric != "conformal_coverage_95", ]
          if (nrow(sub) == 0L) next

          tp   <- sub$type[1]
          n_t  <- sub$n_test[1]

          get_val <- function(m) {
            v <- sub$value[sub$metric == m]
            if (length(v) == 0L) NA_real_ else v[1]
          }

          line <- sprintf("  %-25s %-13s %6d", tnm, tp, n_t)
          if (has_rmse)     line <- paste0(line, format_metric(get_val("rmse")))
          if (has_pearson)  line <- paste0(line, format_metric(get_val("pearson_r")))
          if (has_spearman) line <- paste0(line, format_metric(get_val("spearman_rho")))
          if (has_accuracy) line <- paste0(line, format_metric(get_val("accuracy")))
          if (has_brier)    line <- paste0(line, format_metric(get_val("brier")))
          if (has_mae)      line <- paste0(line, format_metric(get_val("mae")))
          cat(line, "\n")
        }
      }
      cat("\n")
    }
  }

  # ---- Gate calibration ---------------------------------------------------
  if (!is.null(object$calibrated_gates)) {
    cat(if (.gates_calibrated(object)) "Gate Calibration:\n" else
      "Gate Calibration: none (no validation cells; default weights)\n")

    gates <- object$calibrated_gates
    if (!is.null(trait_map)) {
      # Show one gate value per original trait (first latent col)
      gate_vals <- vapply(trait_map, function(tm) {
        gates[tm$latent_cols[1]]
      }, numeric(1))
      names(gate_vals) <- vapply(trait_map, "[[", character(1), "name")
    } else {
      gate_vals <- gates
      names(gate_vals) <- object$trait_names
    }

    # Print in rows of up to 5
    nms <- names(gate_vals)
    n_gates <- length(nms)
    chunk_size <- 5L
    for (start in seq(1L, n_gates, by = chunk_size)) {
      end <- min(start + chunk_size - 1L, n_gates)
      items <- vapply(start:end, function(k) {
        sprintf("%s: %.3f", nms[k], gate_vals[k])
      }, character(1))
      cat("  ", paste(items, collapse = "  "), "\n")
    }
    cat("\n")
  }

  # ---- Conformal coverage -------------------------------------------------
  if (!is.null(object$conformal_scores)) {
    cs <- object$conformal_scores[!is.na(object$conformal_scores)]
    none <- .no_interval_traits(object)
    if (length(cs) > 0L || length(none) > 0L) {
      by_se <- setdiff(names(cs), c(none, .conformal_score_traits(object)))
      cs <- cs[names(cs) %in% .conformal_score_traits(object)]
      if (length(cs) > 0L) {
        cat("Conformal Scores (latent scale, 95% nominal):\n")
        items <- vapply(names(cs), function(nm) {
          sprintf("%s: %.4f", nm, cs[nm])
        }, character(1))
        cat("  ", paste(items, collapse = "  "), "\n")
      } else {
        cat("Conformal scores: not used.",
            if (length(by_se)) " The intervals are value +/- 1.96 SE.", "\n", sep = "")
      }
      if (length(none)) cat("  ", .no_interval_note(none), "\n", sep = "")

      # If we computed eval_df, show actual coverage
      if (!is.null(eval_df)) {
        cov_rows <- eval_df[eval_df$method == "pigauto" &
                              eval_df$metric == "interval_coverage_95", ]
        if (nrow(cov_rows) > 0L) {
          cat("Coverage of the 95% intervals (test set):\n")
          items <- vapply(seq_len(nrow(cov_rows)), function(k) {
            sprintf("%s: %.1f%%", cov_rows$trait[k], cov_rows$value[k] * 100)
          }, character(1))
          cat("  ", paste(items, collapse = "  "), "\n")
        }
      }
      cat("\n")
    }
  }

  invisible(eval_df)
}


# ---- Internal: format a metric value for display ----------------------------

format_metric <- function(x) {
  if (is.na(x)) {
    sprintf(" %8s", "-")
  } else {
    sprintf(" %8.3f", x)
  }
}
