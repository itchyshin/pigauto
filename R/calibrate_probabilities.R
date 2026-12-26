# Opt-in recalibration of binary and categorical probabilities.
#
# The threshold baseline replaces an observed class by a fixed liability and
# treats it as exact, so its probabilities cannot approach 0 or 1. One slope b
# per trait is fitted on the validation cells: logit(p) becomes b * logit(p)
# for binary traits, and p becomes p^b (renormalised) for categorical traits.
# Within a draw, this preserves the most probable class. Pooling the
# rescaled probabilities across stochastic draws can change the final class.

# prob: matrix (cells x classes) of predicted probabilities; truth: class index.
# Targets are smoothed as in Platt (1999), so a perfectly predicted validation
# set cannot push probabilities to 0 or 1. Returns 1 with under 10 cells, and when
# no slope fits better than 1: with equal probabilities for all classes every
# slope gives the same loss, and the cells say nothing about it.
.pigauto_fit_slope <- function(prob, truth, min_cells = 10L) {
  n <- length(truth)
  if (n < min_cells) return(1)
  K <- ncol(prob)
  top <- (n + 1) / (n + 2)
  target <- matrix((1 - top) / (K - 1L), n, K)
  target[cbind(seq_len(n), truth)] <- top
  logp <- log(pmin(pmax(prob, 1e-6), 1))
  loss <- function(log_b) {
    z <- exp(log_b) * logp
    z <- z - apply(z, 1L, max)
    -sum(target * (z - log(rowSums(exp(z)))))
  }
  best <- stats::optimize(loss, log(c(0.25, 20)))
  if (loss(0) - best$objective < 1e-8) return(1)
  exp(best$minimum)
}

# Slopes from the fit's own held-out predictions on its validation cells.
.pigauto_probability_calibration <- function(fit) {
  discrete <- Filter(function(tm) tm$type %in% c("binary", "categorical"),
                     fit$trait_map)
  val <- fit$splits$val_idx
  if (!length(discrete) || !length(val)) return(list())
  pred <- stats::predict(fit, evaluation = TRUE)
  n <- nrow(fit$X_scaled)
  rows <- (val - 1L) %% n + 1L
  cols <- (val - 1L) %/% n + 1L
  out <- lapply(discrete, function(tm) {
    i <- unique(rows[cols %in% tm$latent_cols])
    prob <- pred$probabilities[[tm$name]]
    if (tm$type == "binary") {
      prob <- cbind(1 - prob, prob)
      truth <- as.integer(fit$X_scaled[i, tm$latent_cols]) + 1L
    } else {
      truth <- max.col(fit$X_scaled[i, tm$latent_cols, drop = FALSE],
                       ties.method = "first")
    }
    .pigauto_fit_slope(prob[i, , drop = FALSE], truth)
  })
  stats::setNames(out, vapply(discrete, function(tm) tm$name, character(1)))
}

# Apply the slopes on the latent scale (binary logit, categorical log-prob).
.pigauto_scale_latent <- function(latent, trait_map, slopes) {
  for (tm in trait_map) {
    b <- slopes[[tm$name]]
    if (is.null(b) || b == 1) next
    j <- tm$latent_cols
    latent[, j] <- b * latent[, j]
    if (tm$type == "binary") {
      limit <- stats::qlogis(0.99)
      latent[, j] <- pmin(pmax(latent[, j], -limit), limit)
    }
  }
  latent
}

.pigauto_add_probability_calibration <- function(fit, calibrate) {
  if (isTRUE(calibrate)) {
    fit$probability_calibration <- .pigauto_probability_calibration(fit)
    # The stored errors are those of the rescaled predictions.
    if (length(fit$probability_calibration) && isFALSE(fit$model_config$gnn)) {
      latent <- stats::predict(fit, evaluation = TRUE)$imputed_latent
      rmse <- function(idx) {
        .pigauto_split_rmse(latent, fit$X_scaled, fit$trait_map, idx, fit$splits)
      }
      fit$val_rmse  <- rmse(fit$splits$val_idx)
      fit$test_rmse <- rmse(fit$splits$test_idx)
    }
  }
  fit
}

# Test loss of a fit with a network. `pred` holds its latent predictions made
# with the held-out cells hidden, before probabilities are rescaled.
.pigauto_test_loss <- function(pred, fit) {
  pred <- .pigauto_scale_latent(pred, fit$trait_map, fit$probability_calibration)
  truth <- fit$X_scaled
  mask <- matrix(FALSE, nrow(truth), ncol(truth))
  few <- .few_training(truth, fit$trait_map, c(fit$splits$val_idx, fit$splits$test_idx))
  mask[.scorable_cells(fit$splits$test_idx, nrow(truth), fit$trait_map, few, say = FALSE)] <- TRUE
  # The size of a zero-inflated count is undefined (NA) where the count is 0.
  mask[is.na(truth)] <- FALSE
  pred  <- torch::torch_tensor(unname(pred), dtype = torch::torch_float())
  truth <- torch::torch_tensor(unname(truth), dtype = torch::torch_float())
  mask  <- torch::torch_tensor(mask, dtype = torch::torch_bool())
  if (is.null(fit$trait_map)) {
    return(as.numeric(rmse_torch(pred, truth, mask)$item()))
  }
  composite_val_loss(pred, truth, mask, fit$trait_map)
}
