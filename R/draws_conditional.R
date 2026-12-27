# ---- Internal: decode one z-scored latent matrix back to original scale ---
# Continuous-only decode: raw = z * sd + mean, then exp() if log_transform.
# Mirrors the continuous branch of .sample_conformal_draw() (R/multi_impute.R).
.dcb_decode_latent <- function(Xk, trait_map) {
  nms <- vapply(trait_map, `[[`, character(1), "name")
  out <- as.data.frame(matrix(NA_real_, nrow(Xk), length(trait_map)))
  names(out) <- nms
  rownames(out) <- rownames(Xk)
  for (tm in trait_map) {
    z   <- Xk[, tm$latent_cols]
    raw <- z * tm$sd + tm$mean
    if (isTRUE(tm$log_transform)) raw <- exp(raw)
    out[[tm$name]] <- raw
  }
  out
}
