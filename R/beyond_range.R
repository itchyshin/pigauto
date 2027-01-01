# How far the predictors of a row lie outside the values seen where a trait was
# measured. There the shape of a relation cannot be learned, by any method.

# Intervals and draws widen by 1 + 1.5 times the distance. Without this about 41%
# of the values more than one SD outside were covered (five relations, 100 and
# 300 species, the trait never measured where a predictor is above 0.8).
.widen_beyond <- function(d) {
  d[is.na(d)] <- 0
  1 + 1.5 * d
}

# The traits whose intervals are not widened there: all but those with a conformal rule.
.never_widened <- function(trait_map, interval_method) {
  setdiff(vapply(trait_map, `[[`, "", "name"),
          names(interval_method)[interval_method %in% c("conformal", "conformal_se")])
}

# Gaps at random also fall just outside now and then: with m measured rows, a
# numeric predictor of a random gap does so with probability 2 / (m + 1).
# `own`: traits whose gaps have the interval of the joint model, never widened.
.warn_beyond <- function(d, X, n_covariates, trait_map, own = character()) {
  if (is.null(d)) return(invisible(NULL))
  k <- length(trait_map) - 1L + n_covariates
  m <- colSums(!is.na(X[, vapply(trait_map, function(tm) tm$latent_cols[1L],
                                 integer(1L)), drop = FALSE]))
  outside <- colSums(d > 0, na.rm = TRUE)
  chance <- colSums(!is.na(d)) * pmin((2 * k + 1) / (m + 1), 1)
  many <- outside > chance + 2 * sqrt(chance)
  far <- colSums(d > 1, na.rm = TRUE) > 0
  tell <- (many | far) & outside > 0
  if (any(tell)) {
    wide <- setdiff(colnames(d)[tell], own)
    warning("Some fills go beyond the measured data: ",
            paste0(outside[tell], " in ", colnames(d)[tell], collapse = ", "),
            ". The other traits or covariates of those rows have values, or ",
            "combinations of values, that no row with a measured value of the ",
            "trait comes near. The data cannot show the relation there, so ",
            "these fills may be far off. ",
            if (length(wide) == sum(tell)) "Their intervals were widened. " else
              if (length(wide)) paste0("Intervals were widened for ", paste(wide, collapse = ", "), " only. "),
            "`prediction$beyond_range` shows which fills they are.",
            call. = FALSE)
  }
  invisible(NULL)
}

#' Distance of each gap from the measured predictor values
#'
#' The predictors of a trait are the other traits and the covariates measured in
#' the same row. For each gap they are compared with the rows where the trait is
#' measured: first one by one with the smallest and largest value there, then,
#' for two or more numeric predictors, together, by the Mahalanobis distance
#' and its largest value there.
#'
#' @param X Latent matrix, NA where a cell cannot be read.
#' @param covariates Numeric matrix or NULL.
#' @return Matrix, rows by traits: 0 at a gap inside the measured values, else
#'   the distance beyond them in standard deviations of the predictors. NA where
#'   the trait is measured.
#' @noRd
.beyond_range <- function(X, covariates, trait_map) {
  Z <- cbind(X, covariates)
  n <- nrow(Z)
  p <- ncol(X)
  numeric_type <- c("continuous", "count", "ordinal", "proportion")
  is_numeric <- seq_len(ncol(Z)) %in% unlist(lapply(trait_map, function(tm) {
    if (tm$type %in% numeric_type) tm$latent_cols
  }))
  for (j in seq_len(ncol(Z) - p) + p) {
    is_numeric[j] <- length(unique(stats::na.omit(Z[, j]))) > 2L
  }
  out <- matrix(NA_real_, n, length(trait_map), dimnames = list(
    rownames(X), vapply(trait_map, `[[`, character(1L), "name")))
  for (k in seq_along(trait_map)) {
    own <- trait_map[[k]]$latent_cols
    measured <- !is.na(X[, own[1L]])
    others <- setdiff(seq_len(ncol(Z)), own)
    if (all(measured)) next
    out[!measured, k] <- 0
    if (!any(measured) || !length(others)) next
    gaps <- Z[!measured, others, drop = FALSE]
    known <- Z[measured, others, drop = FALSE]
    out[!measured, k] <- pmax(.beyond_box(gaps, known),
                              .beyond_cloud(gaps, known, is_numeric[others]))
  }
  out
}

.beyond_box <- function(gaps, known) {
  d2 <- numeric(nrow(gaps))
  for (j in seq_len(ncol(gaps))) {
    v <- stats::na.omit(known[, j])
    if (!length(v)) next
    s <- if (length(v) > 1L) stats::sd(v) else 0
    if (s < 1e-8) s <- 1
    over <- pmax(min(v) - gaps[, j], gaps[, j] - max(v), 0) / s
    over[is.na(over)] <- 0
    over[over < 1e-6] <- 0
    d2 <- d2 + over^2
  }
  sqrt(d2)
}

.beyond_cloud <- function(gaps, known, is_numeric) {
  out <- numeric(nrow(gaps))
  gaps <- gaps[, is_numeric, drop = FALSE]
  known <- known[, is_numeric, drop = FALSE]
  if (ncol(gaps) < 2L) return(out)
  # Rows with the same predictors measured are compared together.
  pattern <- apply(!is.na(gaps), 1L, function(x) paste(which(x), collapse = " "))
  for (one in setdiff(unique(pattern), "")) {
    cols <- as.integer(strsplit(one, " ")[[1L]])
    ref <- known[stats::complete.cases(known[, cols, drop = FALSE]), cols, drop = FALSE]
    if (length(cols) < 2L || nrow(ref) < max(20L, 5L * length(cols))) next
    # Predictors that repeat each other add nothing to the box.
    S <- stats::cov(ref)
    if (rcond(S) < 1e-8) next
    centre <- colMeans(ref)
    r <- function(x) sqrt(stats::mahalanobis(x, centre, S))
    here <- pattern == one
    out[here] <- pmax(r(gaps[here, cols, drop = FALSE]) - max(r(ref)), 0)
  }
  out
}
