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
# set cannot push probabilities to 0 or 1. Returns 1 with under 10 cells.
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
  exp(stats::optimize(loss, log(c(0.25, 20)))$minimum)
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
  }
  fit
}
