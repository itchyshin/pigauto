#' Evaluate imputation performance against known values
#'
#' Computes type-specific metrics for each trait on the validation and test
#' splits.  When a \code{trait_map} is supplied, metrics are dispatched per
#' trait type; otherwise the function falls back to continuous-only metrics
#' (RMSE, Pearson r, 95% coverage).
#'
#' @details
#' Predictions must exclude the cells being scored from both fitting and
#' prediction inputs. Use \code{predict(fit, evaluation = TRUE)} or
#' \code{\link{evaluate}(fit)}. Plain \code{predict(fit)} uses observed
#' values for production imputation and must not be scored as held-out data.
#' Predictions with provenance are rejected if scored indices were not held out.
#' For raw matrices or older prediction objects this cannot be checked; callers
#' must ensure the cells were held out themselves.
#'
#' For predictions from fits with repeated species rows, baseline
#' \code{coverage_95} is \code{NA}: species-summary SEs do not quantify
#' record-level uncertainty. (The joint model for all traits has SEs for
#' single rows, and then \code{coverage_95} is given; see \code{\link{impute}}.) \code{evaluate(fit)} reports separately labelled
#' conformal prediction coverage where available. Neither metric measures
#' coverage of downstream Rubin-pooled coefficient confidence intervals.
#'
#' **Metrics by trait type:**
#' \describe{
#'   \item{continuous}{RMSE on the latent scale, Pearson r, and
#'     \code{coverage_95}: empirical coverage of the symmetric
#'     \eqn{\hat y +/- 1.96 SE} interval on that scale, when SE is supplied
#'     (over the cells that have an SE; \code{NA} when none has)}
#'   \item{proportion}{RMSE on the latent scale, Pearson r, and
#'     \code{coverage_95} on that scale, when SE is supplied}
#'   \item{count}{RMSE, MAE, and Pearson r on the z-scored log1p latent scale}
#'   \item{ordinal}{RMSE on the z-scored latent scale, Spearman rho}
#'   \item{binary}{Accuracy, Brier score}
#'   \item{categorical}{Accuracy}
#'   \item{zi_count}{RMSE, MAE, and Pearson r on the original count scale,
#'     comparing observed counts with filled counts;
#'     zero-accuracy and Brier score on the zero/nonzero gate}
#'   \item{multi_proportion}{Aitchison distance in CLR space, RMSE on the
#'     z-scored CLR latent scale, and MAE on the decoded simplex}
#' }
#'
#' For binary, categorical and multi_proportion traits, use a
#' \code{pigauto_pred} object to score the returned probabilities or
#' composition, including averages across stochastic predictions. For a
#' composition this holds for the Aitchison distance, the MAE and the accuracy
#' of the largest component. With a raw matrix, scores are based on the latent predictions.
#' In a raw matrix, give binary predictions and the zero/nonzero column of a \code{zi_count} trait as log-odds, for example
#' \code{qlogis(p)}. The true values stay 0 and 1. Cells without a prediction
#' are not scored and not counted in \code{n}.
#'
#' @param pred predicted values: either a numeric matrix in latent scale
#'   (same dimensions as \code{truth}), or a \code{"pigauto_pred"} object
#'   from \code{\link{predict.pigauto_fit}}.
#' @param truth numeric matrix of true values in latent scale (from
#'   \code{pigauto_data$X_scaled}).
#' @param splits list (output of \code{\link{make_missing_splits}}). All
#'   latent columns of a categorical, \code{zi_count} or
#'   \code{multi_proportion} trait must have been hidden together. For a
#'   \code{pigauto_pred} this is read from its record of hidden cells; for a
#'   matrix, a split that lists only some of the measured columns is an error.
#' @param pred_se numeric matrix of prediction SEs on the scale of the
#'   predictions being evaluated. For a \code{pigauto_pred}, this means
#'   the latent predictions in \code{pred$imputed_latent}; it does not
#'   accept original-scale SEs as an override. Only \code{pred$se} itself (also
#'   when rounded) is recognised and refused; other SEs in the wrong units give a
#'   wrong coverage without a message. Used for empirical coverage of the symmetric
#'   \eqn{\hat y +/- 1.96 SE} interval on the latent scale for continuous
#'   and proportion traits. This \code{coverage_95} is distinct from the
#'   conformal bound coverage metric reported by \code{evaluate()}. When
#'   \code{pred} is a \code{pigauto_pred}, an explicit \code{pred_se} takes
#'   precedence; otherwise its \code{se_latent} is used when available.
#' @param trait_map list of trait descriptors (from \code{pigauto_data}).
#'   If \code{NULL} and \code{pred} is not a \code{pigauto_pred}, the
#'   v0.1 all-continuous evaluation is used. Not used when \code{pred} is a
#'   \code{pigauto_pred}, which has its own.
#' @return A \code{data.frame} with columns \code{split}, \code{trait},
#'   \code{type}, \code{n}, and for each score one column: \code{rmse}, \code{pearson_r},
#'   \code{coverage_95}, \code{mae}, \code{spearman_rho}, \code{accuracy}, \code{brier},
#'   \code{zero_accuracy}, \code{aitchison}, \code{rmse_clr} and \code{simplex_mae}. A score that
#'   does not apply to a trait is \code{NA}.
#' @seealso [evaluate()] for a fit; [predict.pigauto_fit()] with `evaluation = TRUE`.
#' @examples
#' \donttest{
#' truth <- matrix(c(1, 2, 3, 4), nrow = 2L)
#' splits <- list(test_idx = 1L, val_idx = 2L, n = 2L, p = 2L)
#' # Equal inputs illustrate the interface and output shape only: RMSE is zero
#' # by construction, correlation is unavailable with one cell per split, and
#' # this is not a performance evaluation.
#' evaluate_imputation(truth, truth, splits)
#' }
#' @importFrom stats complete.cases
#' @export
evaluate_imputation <- function(pred, truth, splits, pred_se = NULL,
                                trait_map = NULL) {
  # Extract from pigauto_pred if supplied
  if (inherits(pred, "pigauto_pred")) {
    if (!is.null(pred$evaluation_safe_idx)) {
      # All columns of a trait count: one that was not hidden gives it away.
      scored <- .whole_trait_cells(c(splits$val_idx, splits$test_idx),
                                   nrow(truth), pred$trait_map)
      if (length(setdiff(scored, pred$evaluation_safe_idx))) {
        stop("Predictions include cells not held out for evaluation. Use ",
             "predict(fit, evaluation = TRUE) or evaluate(fit).", call. = FALSE)
      }
    }
    trait_map <- pred$trait_map
    for (part in c("val_idx", "test_idx")) {
      splits[[part]] <- .scorable_cells(splits[[part]], nrow(truth), trait_map, pred$few_training)
    }
    probs     <- pred$probabilities
    filled    <- pred$imputed
    pred_mat  <- pred$imputed_latent
    # Use latent-scale SE for coverage computation (matches truth scale)
    if (is.null(pred_se) && !is.null(pred$se_latent)) {
      pred_se <- pred$se_latent
    }
  } else {
    pred_mat <- pred
    probs    <- NULL
    filled   <- NULL
  }

  if (!is.matrix(pred_mat) || !is.matrix(truth)) {
    stop("'pred' and 'truth' must be matrices (or pred a pigauto_pred).")
  }
  if (!identical(dim(pred_mat), dim(truth))) {
    stop("Prediction and truth matrices must have identical dimensions.")
  }
  # Rows and columns are compared by position. Names that are partly the same
  # must be the same throughout; two unrelated sets of names say nothing.
  mixed_up <- function(a, b) {
    !is.null(a) && !is.null(b) && !identical(as.character(a), as.character(b)) && any(a %in% b)
  }
  a <- rownames(pred_mat); b <- given <- rownames(truth)
  # Several rows per species: predictions carry the species, and the rows of the
  # truth are numbered. Numbers 1, 2, ... are then not species names, and in
  # another order they are other rows.
  wrong <- NA
  if (anyDuplicated(a)) {
    rows <- attr(truth, "row_labels")
    if (length(rows) == length(a)) {
      wrong <- !identical(.row_labels(a), as.character(rows))
    } else if (setequal(b, seq_along(a))) wrong <- !identical(as.character(b), as.character(seq_along(a)))
    if (!is.na(wrong)) b <- NULL
  }
  if (isTRUE(wrong) || mixed_up(a, b)) {
    stop("The rows of 'truth' are in another order than the predictions, or are other rows. ",
         "Rows are compared by position, as the cells in 'splits' are: ",
         "use truth[rownames(prediction), ], or data$X_scaled of the fit.", call. = FALSE)
  }
  # Columns too are compared by position.
  other_columns <- function(x, y) mixed_up(colnames(x), colnames(y))
  if (other_columns(pred_mat, truth)) {
    stop("The columns of 'truth' are in another order than the predictions, or are other columns. ",
         "Columns are compared by position, as the cells in 'splits' are: ",
         "use the same order in both, for example data$X_scaled of the fit.", call. = FALSE)
  }
  .check_splits(splits, apart = FALSE, cells = length(truth))
  # A data.frame gets the same checks as a matrix.
  if (is.data.frame(pred_se)) pred_se <- as.matrix(pred_se)
  if (!is.null(pred_se) && !(is.matrix(pred_se) && (is.numeric(pred_se) || all(is.na(pred_se))))) {
    stop("'pred_se' must be a numeric matrix with the dimensions of the predictions.", call. = FALSE)
  }
  if (is.numeric(pred_se) && any(pred_se < 0, na.rm = TRUE)) {
    stop("'pred_se' has negative values. Use NA where a standard error is unknown.", call. = FALSE)
  }
  same <- function(a, b, tol) isTRUE(all.equal(unname(a), unname(b), tolerance = tol, check.attributes = FALSE))
  if (is.list(pred) && is.matrix(pred_se) && !is.null(pred$se_latent) && is.matrix(pred$se) &&
      identical(dim(pred_se), dim(pred$se)) && !same(pred_se, pred$se_latent, 0) &&
      (same(pred_se, pred$se, 0) || (same(pred_se, pred$se, .01) && !same(pred_se, pred$se_latent, .01)))) {
    stop("'pred_se' is `se` of the prediction, in the units of the traits. The comparison is on the ",
         "scale of the model: leave 'pred_se' out, or use `se_latent`.", call. = FALSE)
  }
  if (is.matrix(pred_se)) {
    if (!identical(dim(pred_se), dim(truth))) {
      stop("'pred_se' must have the dimensions of the predictions.", call. = FALSE)
    }
    r <- rownames(pred_se)
    if (other_columns(pred_se, truth) || other_columns(pred_se, pred_mat) ||
        mixed_up(r, a) || mixed_up(r, b) ||
        # (the rows of the truth are numbered, and so can those of the SEs be)
        (!anyDuplicated(r) && mixed_up(r, given))) {
      stop("The rows or columns of 'pred_se' are in another order than the predictions or 'truth', ",
           "or are other rows or columns. ",
           "They are compared by position.", call. = FALSE)
    }
  }

  n <- nrow(truth)
  p <- ncol(truth)

  # ---- Legacy: no trait_map, all-continuous --------------------------------
  if (is.null(trait_map)) {
    return(evaluate_continuous_legacy(pred_mat, truth, splits, pred_se) %||%
             .no_scores())
  }

  # Without a record of the hidden cells, the split itself must show that all
  # columns of a trait were hidden together.
  if (!inherits(pred, "pigauto_pred") || is.null(pred$evaluation_safe_idx)) {
    for (part in c("val_idx", "test_idx")) {
      .check_whole_traits(splits[[part]], truth, trait_map, paste0("splits$", part))
    }
  }

  # Predictions for yes/no columns are log-odds. Several values that all lie
  # between 0 and 1 are almost certainly probabilities or classes.
  if (!inherits(pred, "pigauto_pred")) {
    for (tm in trait_map) {
      if (!tm$type %in% c("binary", "zi_count")) next
      v <- pred_mat[, tm$latent_cols[1]]
      v <- v[is.finite(v)]
      if (length(v) >= 5L && all(v >= 0 & v <= 1)) {
        warning("Predictions for '", tm$name, "' all lie between 0 and 1, but ",
                "they are read as log-odds, so every one counts as a yes. ",
                "Convert probabilities with qlogis().", call. = FALSE)
      }
    }
  }

  # ---- Mixed-type evaluation -----------------------------------------------
  eval_split <- function(idx_latent, label) {
    # Convert latent linear indices to (row, col)
    idx_latent <- .whole_trait_cells(idx_latent, n, trait_map)
    row_i <- ((idx_latent - 1L) %% n) + 1L
    col_j <- ceiling(idx_latent / n)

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

        p_j <- pred_mat[ri, lc[1]]
        t_j <- truth[ri, lc[1]]
        ok  <- is.finite(p_j) & is.finite(t_j)
        if (sum(ok) == 0L) next

        rmse_val <- rmse_vec(t_j[ok], p_j[ok])

        if (tp %in% c("continuous", "proportion")) {
          r_val <- if (sum(ok) > 1L) cor_for_scoring(t_j[ok], p_j[ok]) else NA_real_

          cov95 <- NA_real_
          if (!is.null(pred_se)) {
            se_j  <- pred_se[ri, lc[1]]
            lower <- p_j - 1.96 * se_j
            upper <- p_j + 1.96 * se_j
            cov95 <- .share_covered(t_j[ok], lower[ok], upper[ok])
          }

          rows[[length(rows) + 1L]] <- data.frame(
            split = label, trait = nm, type = tp, n = sum(ok),
            rmse = rmse_val, pearson_r = r_val, coverage_95 = cov95,
            mae = NA_real_, spearman_rho = NA_real_,
            accuracy = NA_real_, brier = NA_real_,
            zero_accuracy = NA_real_,
            aitchison = NA_real_, rmse_clr = NA_real_, simplex_mae = NA_real_,
          stringsAsFactors = FALSE
          )

        } else if (tp == "count") {
          r_val   <- if (sum(ok) > 1L) cor_for_scoring(t_j[ok], p_j[ok]) else NA_real_
          mae_val <- mae_vec(t_j[ok], p_j[ok])

          rows[[length(rows) + 1L]] <- data.frame(
            split = label, trait = nm, type = tp, n = sum(ok),
            rmse = rmse_val, pearson_r = r_val, coverage_95 = NA_real_,
            mae = mae_val, spearman_rho = NA_real_,
            accuracy = NA_real_, brier = NA_real_,
            zero_accuracy = NA_real_,
            aitchison = NA_real_, rmse_clr = NA_real_, simplex_mae = NA_real_,
          stringsAsFactors = FALSE
          )

        } else {
          # ordinal
          rho_val <- if (sum(ok) > 1L) {
            cor_for_scoring(t_j[ok], p_j[ok], method = "spearman")
          } else {
            NA_real_
          }

          rows[[length(rows) + 1L]] <- data.frame(
            split = label, trait = nm, type = tp, n = sum(ok),
            rmse = rmse_val, pearson_r = NA_real_, coverage_95 = NA_real_,
            mae = NA_real_, spearman_rho = rho_val,
            accuracy = NA_real_, brier = NA_real_,
            zero_accuracy = NA_real_,
            aitchison = NA_real_, rmse_clr = NA_real_, simplex_mae = NA_real_,
          stringsAsFactors = FALSE
          )
        }

      } else if (tp == "binary") {
        keep <- which(col_j == lc[1])
        ri   <- row_i[keep]
        if (length(ri) == 0L) next

        t_j <- truth[ri, lc[1]]
        ok  <- is.finite(t_j) & !is.na(pred_mat[ri, lc[1]])
        if (sum(ok) == 0L) next

        # Pooled probabilities need not equal the sigmoid of pooled logits.
        prob_j <- if (!is.null(probs[[nm]])) probs[[nm]][ri] else
          expit(pred_mat[ri, lc[1]])
        pred_class <- as.integer(prob_j >= 0.5)
        truth_class <- as.integer(round(t_j))

        acc_val   <- accuracy_vec(truth_class[ok], pred_class[ok])
        brier_val <- brier_vec(t_j[ok], prob_j[ok])

        rows[[length(rows) + 1L]] <- data.frame(
          split = label, trait = nm, type = tp, n = sum(ok),
          rmse = NA_real_, pearson_r = NA_real_, coverage_95 = NA_real_,
          mae = NA_real_, spearman_rho = NA_real_,
          accuracy = acc_val, brier = brier_val,
          zero_accuracy = NA_real_,
          aitchison = NA_real_, rmse_clr = NA_real_, simplex_mae = NA_real_,
          stringsAsFactors = FALSE
        )

      } else if (tp == "categorical") {
        # Species are masked if ALL K latent cols are masked
        keep <- which(col_j == lc[1])
        ri   <- row_i[keep]
        if (length(ri) == 0L) next

        # Truth: one-hot in latent columns -> argmax
        truth_oh <- truth[ri, lc, drop = FALSE]
        ok       <- complete.cases(truth_oh) &
          complete.cases(pred_mat[ri, lc, drop = FALSE])
        if (sum(ok) == 0L) next

        truth_class <- apply(truth_oh[ok, , drop = FALSE], 1, which.max)

        scores <- probs[[nm]] %||% pred_mat[, lc, drop = FALSE]
        pred_class <- .top_class(scores[ri[ok], , drop = FALSE], tm$levels %||% as.character(seq_along(lc)))

        acc_val <- mean(truth_class == pred_class)

        rows[[length(rows) + 1L]] <- data.frame(
          split = label, trait = nm, type = tp, n = sum(ok),
          rmse = NA_real_, pearson_r = NA_real_, coverage_95 = NA_real_,
          mae = NA_real_, spearman_rho = NA_real_,
          accuracy = acc_val, brier = NA_real_,
          zero_accuracy = NA_real_,
          aitchison = NA_real_, rmse_clr = NA_real_, simplex_mae = NA_real_,
          stringsAsFactors = FALSE
        )

      } else if (tp == "zi_count") {
        # ZI count: 2 latent columns (gate + magnitude)
        keep <- which(col_j == lc[1])
        ri   <- row_i[keep]
        if (length(ri) == 0L) next

        # Gate column truth (0/1)
        t_gate <- truth[ri, lc[1]]
        ok_gate <- is.finite(t_gate) & !is.na(pred_mat[ri, lc[1]]) &
          is.finite(pred_mat[ri, lc[2]])
        if (sum(ok_gate) == 0L) next
        n_ok <- sum(ok_gate)

        # Gate probability: sigmoid of latent
        if (!is.null(probs) && !is.null(probs[[nm]])) {
          p_nz <- probs[[nm]][ri]
        } else {
          p_nz <- expit(pred_mat[ri, lc[1]])
        }

        # Zero-accuracy: predict zero if p_nz < 0.5
        pred_zero  <- as.integer(p_nz < 0.5)
        truth_zero <- as.integer(t_gate < 0.5)
        zero_acc   <- mean(pred_zero[ok_gate] == truth_zero[ok_gate])

        # Brier score on the gate
        brier_val <- brier_vec(t_gate[ok_gate], p_nz[ok_gate])

        # Errors compare observed with filled counts
        truth_n <- .zi_count_truth(truth[ri, , drop = FALSE], tm)
        fill_n  <- if (is.null(filled[[nm]])) {
          .zi_count_fill(pred_mat[ri, , drop = FALSE], tm)
        } else {
          as.numeric(filled[[nm]][ri])
        }

        rmse_val <- rmse_vec(truth_n[ok_gate], fill_n[ok_gate])
        mae_val  <- mae_vec(truth_n[ok_gate], fill_n[ok_gate])
        r_val    <- if (n_ok > 2L) {
          cor_for_scoring(truth_n[ok_gate], fill_n[ok_gate])
        } else {
          NA_real_
        }

        rows[[length(rows) + 1L]] <- data.frame(
          split = label, trait = nm, type = tp, n = n_ok,
          rmse = rmse_val, pearson_r = r_val, coverage_95 = NA_real_,
          mae = mae_val, spearman_rho = NA_real_,
          accuracy = NA_real_, brier = brier_val,
          zero_accuracy = zero_acc,
          aitchison = NA_real_, rmse_clr = NA_real_, simplex_mae = NA_real_,
          stringsAsFactors = FALSE
        )

      } else if (tp == "multi_proportion") {
        # Row-level: all K CLR cells of a held-out row are held out together.
        # Use column lc[1] as the proxy row selector.
        keep <- which(col_j == lc[1])
        ri   <- row_i[keep]
        if (length(ri) == 0L) next

        truth_clr <- truth[ri, lc, drop = FALSE]
        ok <- stats::complete.cases(truth_clr) &
          stats::complete.cases(pred_mat[ri, lc, drop = FALSE])
        if (sum(ok) == 0L) next
        n_ok <- sum(ok)
        ri_ok <- ri[ok]
        pred_clr  <- pred_mat[ri_ok, lc, drop = FALSE]
        truth_clr <- truth_clr[ok, , drop = FALSE]

        # Aitchison distance on UN-z-scored CLR values, without the shift shared
        # by all parts, which leaves the composition as it is
        pred_un  <- pred_clr
        truth_un <- truth_clr
        for (k in seq_len(tm$n_latent)) {
          pred_un[, k]  <- pred_clr[, k]  * tm$sd[k] + tm$mean[k]
          truth_un[, k] <- truth_clr[, k] * tm$sd[k] + tm$mean[k]
        }
        pred_un  <- pred_un  - rowMeans(pred_un)
        truth_un <- truth_un - rowMeans(truth_un)
        ex_p <- exp(pred_un  - apply(pred_un,  1, max))
        ex_t <- exp(truth_un - apply(truth_un, 1, max))
        prop_p <- ex_p / rowSums(ex_p)
        prop_t <- ex_t / rowSums(ex_t)
        if (!is.null(probs[[nm]])) {
          # Several draws: the returned composition is the mean of the decoded draws.
          prop_p  <- probs[[nm]][ri_ok, , drop = FALSE]
          pred_un <- log(pmax(prop_p, .Machine$double.xmin))
          pred_un <- pred_un - rowMeans(pred_un)
        }
        aitch_mean <- mean(sqrt(rowSums((pred_un - truth_un)^2)))

        # RMSE on z-scored CLR
        rmse_val <- rmse_vec(as.vector(truth_clr), as.vector(pred_clr))

        # Simplex MAE + argmax accuracy after softmax decode.
        simplex_mae <- mean(abs(prop_p - prop_t))

        # Argmax accuracy: fraction of rows where the predicted dominant
        # component matches the true dominant component. Interpretable like
        # a categorical accuracy — useful when rows have a clear mode.
        pred_argmax  <- max.col(prop_p, ties.method = "first")
        truth_argmax <- max.col(truth_un, ties.method = "first")
        argmax_acc   <- mean(pred_argmax == truth_argmax)

        rows[[length(rows) + 1L]] <- data.frame(
          split = label, trait = nm, type = tp, n = n_ok,
          rmse = NA_real_, pearson_r = NA_real_, coverage_95 = NA_real_,
          mae = NA_real_, spearman_rho = NA_real_,
          accuracy = argmax_acc, brier = NA_real_, zero_accuracy = NA_real_,
          aitchison = aitch_mean, rmse_clr = rmse_val,
          simplex_mae = simplex_mae,
          stringsAsFactors = FALSE
        )
      }
    }

    if (length(rows) == 0L) return(NULL)
    do.call(rbind, rows)
  }

  result <- list()
  if (length(splits$val_idx) > 0L) {
    result$val <- eval_split(splits$val_idx, "val")
  }
  if (length(splits$test_idx) > 0L) {
    result$test <- eval_split(splits$test_idx, "test")
  }

  out <- do.call(rbind, result[!sapply(result, is.null)])
  if (is.null(out)) out <- .no_scores()
  rownames(out) <- NULL
  out
}

# The result when no cell was scored: all columns, no rows.
.no_scores <- function() {
  data.frame(
    split = character(0), trait = character(0), type = character(0),
    n = integer(0), rmse = double(0), pearson_r = double(0),
    coverage_95 = double(0), mae = double(0), spearman_rho = double(0),
    accuracy = double(0), brier = double(0), zero_accuracy = double(0),
    aitchison = double(0), rmse_clr = double(0), simplex_mae = double(0),
    stringsAsFactors = FALSE
  )
}


# ---- Legacy continuous-only evaluation ----------------------------------------

evaluate_continuous_legacy <- function(pred, truth, splits, pred_se) {
  trait_names <- colnames(truth)
  if (is.null(trait_names)) trait_names <- paste0("trait", seq_len(ncol(truth)))
  n <- nrow(truth)

  eval_split <- function(idx, label) {
    row_i <- ((idx - 1L) %% n) + 1L
    col_j <- ceiling(idx / n)

    lapply(seq_len(ncol(truth)), function(j) {
      keep <- which(col_j == j)
      ri   <- row_i[keep]
      if (length(ri) == 0L) return(NULL)

      p_j <- pred[ri, j]
      t_j <- truth[ri, j]
      ok  <- is.finite(p_j) & is.finite(t_j)
      if (sum(ok) == 0L) return(NULL)

      rmse_j <- rmse_vec(t_j[ok], p_j[ok])
      r_j    <- if (sum(ok) > 1L) cor_for_scoring(t_j[ok], p_j[ok]) else NA_real_

      cov95 <- NA_real_
      if (!is.null(pred_se) && sum(ok) > 0L) {
        se_j  <- pred_se[ri, j]
        lower <- p_j - 1.96 * se_j
        upper <- p_j + 1.96 * se_j
        cov95 <- .share_covered(t_j[ok], lower[ok], upper[ok])
      }

      data.frame(
        split = label, trait = trait_names[j], type = "continuous",
        n = sum(ok), rmse = rmse_j, pearson_r = r_j,
        coverage_95 = cov95, mae = NA_real_, spearman_rho = NA_real_,
        accuracy = NA_real_, brier = NA_real_, zero_accuracy = NA_real_,
        aitchison = NA_real_, rmse_clr = NA_real_, simplex_mae = NA_real_,
          stringsAsFactors = FALSE
      )
    }) |>
      (\(lst) do.call(rbind, lst[!sapply(lst, is.null)]))()
  }

  rows <- list()
  if (length(splits$val_idx) > 0L) rows$val <- eval_split(splits$val_idx, "val")
  if (length(splits$test_idx) > 0L) rows$test <- eval_split(splits$test_idx, "test")

  do.call(rbind, rows[!sapply(rows, is.null)])
}

# Correlation is undefined when either scored vector is constant.
cor_for_scoring <- function(x, y, method = "pearson") {
  if (all(is.finite(x)) && all(is.finite(y)) &&
      (length(unique(x)) < 2L || length(unique(y)) < 2L)) {
    return(NA_real_)
  }
  # (the products of very large or very small values are infinite or zero)
  unit <- function(v) { size <- max(abs(v)); if (is.finite(size) && size > 0) v / size else v }
  stats::cor(unit(x), unit(y), method = method)
}

# Share of the values inside their interval, over the cells that have one.
# @noRd
.share_covered <- function(x, lower, upper) {
  ok <- is.finite(lower) & is.finite(upper) & lower <= upper
  if (any(ok)) mean(.inside(x[ok], lower[ok], upper[ok])) else NA_real_
}

# Values on a bound are inside. Bounds come from a prediction plus or minus a width,
# so a tie can miss by the rounding of a double, which has the size of the bound
# and, for bounds at equal distances (`even`), of the width. No fixed amount: any
# would be large in some unit.
.inside <- function(x, lower, upper, even = FALSE) {
  eps <- .Machine$double.eps
  width <- upper - lower
  extra <- if (even) 4 * eps * ifelse(is.finite(width), width, 0) else 0
  tol <- function(b) extra + 2 * eps * ifelse(is.finite(b), pmax(abs(b), abs(x)), 0)
  x >= lower - tol(lower) & x <= upper + tol(upper)
}

# The same for a trait in its own units, from bounds decoded from the latent scale.
.inside_trait <- function(x, lower, upper, tm) {
  if (tm$type == "continuous" && isTRUE(tm$log_transform)) {
    return(.inside(log(x), log(lower), log(upper), even = TRUE))
  }
  .inside(x, lower, upper, even = tm$type %in% c("continuous", "proportion"))
}
