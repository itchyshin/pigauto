# R/active_impute.R
#
# Which gaps to measure next. The scores come from the fitted joint model
# (R/active_joint.R). The formulas in this file are for traits outside that
# model and for results of the older model: Brownian motion with lambda = 1
# for one numeric trait at a time, and label propagation for classes.
#
# One row per species only.
#
# References:
#   Hansen, T.F. (1997). Stabilizing selection and the comparative
#     analysis of adaptation. Evolution 51(5):1341-1351.  Sec 2.3
#     gives the conditional-MVN BM formulas pigauto inherits.
#   Cohn, D.A. et al. (1996). Active learning with statistical models.
#     JAIR 4:129-145.  General framework for variance-reduction-based
#     active sampling.

# ---- bm_variance_reduction --------------------------------------------------
#
# Closed-form variance reduction (single-obs continuous BM):
#
# Given y (length n_species, NA at miss_idx) and R (n x n correlation
# matrix), for each currently-missing cell s_new in miss_idx, return:
#     delta_V(s_new) := sum_{i in miss_idx} ( var_i_current - var_i_after )
# where var_i_current = sigma2 * (1 - h_i) is the current BM posterior
# variance at i and var_i_after is the new variance after additionally
# observing s_new (at any value -- the variance update is value-free).
#
# Math (Sherman-Morrison rank-1 inverse update on adding row+col to
# R_oo):
#   R_oo' = [R_oo, r; r', 1]      where r = R[obs, s_new]
#   R_oo'^{-1}  = [R_oo^{-1} + uu'/alpha, -u/alpha; -u'/alpha, 1/alpha]
#   where u = R_oo^{-1} r, alpha = 1 - r' u = 1 - h_{s_new}.
# For another miss cell i, with v = R[i, obs]:
#   h_i' = (v, R[i, s_new]) R_oo'^{-1} (v, R[i, s_new])'
#        = h_i + (R[i, s_new] - v' u)^2 / alpha
# So Delta_h_i = (R[i, s_new] - h_i_to_s_new)^2 / alpha
#    Delta_var_i = sigma2 * Delta_h_i.
# Plus at s_new itself, current variance sigma2 * alpha drops to 0.
#
# Total over ALL currently-missing cells (including s_new):
#   delta_V(s_new) = sigma2 * (alpha + sum_{i != s_new} Delta_h_i)
#                   = sigma2 * sum_{i in miss} D[i, k]^2 / alpha
# where D[i, k] = R[miss[i], miss[k]] - h_to_full[i, k] is the residual
# matrix and D[k, k] = alpha by construction.
#
# Vectorised: U = R_oo^{-1} %*% R[obs, miss], h_to_full = t(U) %*% R[obs, miss],
# D = R[miss, miss] - h_to_full, output = sigma2 * colSums(D^2) / diag(D).
#
# Cost: O(n_o^2 n_m) for U and h_to_full, O(n_m^2) per query thereafter.
# Total complexity O(n_m^2 + n_o^2 n_m) per trait, dominated by the
# matrix solve at small n_m.
#
# @param y      numeric vector (length n_species).  NA marks missing.
# @param R      phylogenetic correlation matrix (n x n).
# @param nugget numeric scalar.  Added to diag(R[obs, obs]) before
#               solve(); same default as bm_impute_col().
# @param target logical (length n_species) or NULL. Missing cells that are
#   suggested and counted; NULL means all of them.
# @return Named numeric vector of length(miss_idx) with total variance
#   reduction at each candidate cell.  Empty if n_obs < 5 or
#   length(miss_idx) == 0.
# @keywords internal
bm_variance_reduction <- function(y, R, nugget = 1e-6, target = NULL) {
  post <- bm_missing_cov(y, R, nugget, target)
  if (is.null(post)) return(numeric(0L))
  total_reduction <- bm_total_reduction(post$D, post$sigma2)
  names(total_reduction) <- names(y)[post$miss_idx]
  total_reduction
}

# Total variance reduction for each candidate.
bm_total_reduction <- function(D, sigma2) {
  alpha <- pmax(diag(D), .Machine$double.eps)   # guard against tiny / zero
  pmax(as.numeric(sigma2 * colSums(D^2) / alpha), 0)     # numerical floor
}

# Remaining BM correlation of the missing cells given the observed ones (D),
# and the REML variance (sigma2). NULL if n_obs < 5 or nothing is missing.
bm_missing_cov <- function(y, R, nugget = 1e-6, target = NULL) {
  obs_idx  <- which(!is.na(y))
  miss_idx <- which(is.na(y) & (target %||% TRUE))
  n_o <- length(obs_idx)
  n_m <- length(miss_idx)
  if (n_o < 5L || n_m == 0L) return(NULL)

  R_oo  <- R[obs_idx, obs_idx, drop = FALSE]
  R_om  <- R[obs_idx, miss_idx, drop = FALSE]
  R_mm  <- R[miss_idx, miss_idx, drop = FALSE]

  # Cholesky with nugget back-off (matches bm_impute_col)
  L <- NULL
  nug <- nugget
  for (attempt in seq_len(6L)) {
    R_oo_reg <- R_oo + diag(nug, n_o)
    L <- tryCatch(chol(R_oo_reg), error = function(e) NULL)
    if (!is.null(L)) break
    nug <- nug * 2
  }
  if (is.null(L)) {
    warning("bm_variance_reduction: Cholesky failed after nugget back-off; ",
            "returning zeros", call. = FALSE)
    return(list(D = R_mm, sigma2 = 0, miss_idx = miss_idx))
  }
  chol_solve <- function(b) backsolve(L, forwardsolve(t(L), b))

  # GLS phylogenetic mean + REML variance (same as bm_impute_col)
  ones    <- rep(1, n_o)
  y_o     <- y[obs_idx]
  a       <- chol_solve(ones)
  b       <- chol_solve(y_o)
  mu_hat  <- sum(b) / sum(a)
  e       <- y_o - mu_hat
  e_solve <- chol_solve(e)
  sigma2  <- as.numeric(crossprod(e, e_solve)) / max(n_o - 1L, 1L)

  # Closed-form variance update
  U        <- chol_solve(R_om)              # n_o x n_m, U = R_oo^{-1} R_om
  h_full   <- crossprod(R_om, U)            # n_m x n_m, t(U) R_om = R_mo R_oo^{-1} R_om
  list(D = R_mm - h_full, sigma2 = sigma2, miss_idx = miss_idx)
}

# One species at a time: take the best candidate, treat it as measured, update
# the remaining variance, and choose again. The update needs only the tree and
# the pattern of gaps, because under BM the variance does not depend on the
# value measured. sigma2 stays at its present estimate.
#
# `states`: one list(trait, type, species, D, sigma2) per trait.
suggest_one_at_a_time <- function(states, top_n, by) {
  picks <- list()
  while (length(picks) < top_n) {
    cells <- do.call(rbind, lapply(seq_along(states), function(k) {
      st <- states[[k]]
      if (!length(st$species)) return(NULL)
      data.frame(species = st$species, k = k,
                 delta = bm_total_reduction(st$D, st$sigma2))
    }))
    if (is.null(cells)) break
    if (identical(by, "species")) {
      total <- tapply(cells$delta, cells$species, sum)
      sp <- names(total)[which.max(total)]
      hit <- cells[cells$species == sp, , drop = FALSE]
      picks[[length(picks) + 1L]] <- data.frame(
        species = sp, delta_var_total = sum(hit$delta),
        delta_entropy_total = 0, n_traits_missing = nrow(hit))
    } else {
      hit <- cells[which.max(cells$delta), , drop = FALSE]
      st <- states[[hit$k]]
      picks[[length(picks) + 1L]] <- data.frame(
        species = hit$species, trait = st$trait, type = st$type,
        metric = "variance", delta = hit$delta, delta_var_total = hit$delta,
        delta_entropy_total = NA_real_)
    }
    for (k in hit$k) {
      st <- states[[k]]
      j <- match(hit$species[1L], st$species)
      st$D <- (st$D - tcrossprod(st$D[, j]) /
                 max(st$D[j, j], .Machine$double.eps))[-j, -j, drop = FALSE]
      st$species <- st$species[-j]
      states[[k]] <- st
    }
  }
  do.call(rbind, picks)
}

# Weights with 1 for the nearest relative of each row. Shares do not change, and the
# floors below then do not touch species whose relatives are all far away.
.row_scaled <- function(sim) {
  top <- apply(sim, 1L, max)
  sim / ifelse(top > 0, top, 1)
}

# ---- lp_entropy_reduction_binary --------------------------------------------
#
# Closed-form expected entropy reduction (single-obs binary trait, LP).
#
# Given y in {0, 1, NA} and sim (n x n similarity matrix, diag = 0 by
# convention -- self-exclusion for label propagation), for each
# currently-missing cell s_new in miss_idx, return the expected total
# entropy reduction across all currently-missing cells if s_new were
# observed next.
#
# The current LP probability at species i is:
#     p_i = (sim[i, obs] %*% y_obs) / sum(sim[i, obs])
# Entropy at i is H(p_i) = -p log p - (1 - p) log(1 - p) (binary).
#
# If we imagine observing s_new with unknown value y_new, the new LP
# probability is:
#     p_i_new = (sim[i, obs] %*% y_obs + sim[i, s_new] * y_new) /
#                (row_w[i] + sim[i, s_new])
# We don't know y_new ahead of time, so we use the current LP estimate
# at s_new (call it q = p_s_new) as P(y_new = 1).  The expected new
# entropy at i is:
#     E[H_i | obs s_new] = (1 - q) * H(p_i_y0) + q * H(p_i_y1)
# where p_i_y0, p_i_y1 are the LP updates with y_new = 0, 1 respectively.
#
# Total expected entropy reduction = current_total_H - expected_new_total_H,
# accounting for the fact that observing s_new drops its own entropy to 0.
#
# Cost: O(n) per candidate, O(n * n_m) total.
#
# @param y    numeric vector (length n).  NA = missing; non-NA values must
#             be 0 or 1.
# @param sim  n x n similarity matrix.  diag = 0 by LP convention.
# @return Named numeric vector of length(miss_idx) with total entropy
#   reduction at each candidate cell.  Empty if no observed or no
#   missing.  Non-negative (numerical floor at 0).
# @keywords internal
lp_entropy_reduction_binary <- function(y, sim, target = NULL) {
  obs_idx  <- which(!is.na(y))
  miss_idx <- which(is.na(y) & (target %||% TRUE))
  n_o <- length(obs_idx); n_m <- length(miss_idx)
  if (n_o == 0L || n_m == 0L) return(numeric(0L))
  sim <- .row_scaled(sim)

  H <- function(p) {
    # Vectorised binary entropy with H(0) = H(1) = 0
    out <- rep(0, length(p))
    keep <- p > 0 & p < 1
    out[keep] <- -p[keep] * log(p[keep]) - (1 - p[keep]) * log(1 - p[keep])
    out
  }

  # Current LP probabilities at every species
  sim_obs <- sim[, obs_idx, drop = FALSE]                    # n x n_o
  numerator <- as.numeric(sim_obs %*% y[obs_idx])           # length n
  row_w   <- rowSums(sim_obs)                                # length n
  row_w_safe <- pmax(row_w, 1e-12)
  p_all <- numerator / row_w_safe
  p_all <- pmin(pmax(p_all, 0.01), 0.99)   # match LP path's clamp
  H_cur <- H(p_all[miss_idx])

  total_H_cur <- sum(H_cur)

  out <- numeric(n_m)
  for (k in seq_len(n_m)) {
    s_new <- miss_idx[k]
    q <- p_all[s_new]                          # current LP estimate
    sim_to_s_new <- sim[, s_new]               # length n
    denom_new <- row_w + sim_to_s_new
    denom_new <- pmax(denom_new, 1e-12)
    # LP after observing s_new with y_new = 0 / 1
    p_y0 <- numerator / denom_new
    p_y1 <- (numerator + sim_to_s_new) / denom_new
    p_y0 <- pmin(pmax(p_y0, 0.01), 0.99)
    p_y1 <- pmin(pmax(p_y1, 0.01), 0.99)
    # Expected entropy at miss cells (other than s_new -- s_new drops to 0)
    miss_other <- miss_idx[miss_idx != s_new]
    if (length(miss_other) == 0L) {
      sum_E <- 0
    } else {
      E_H <- (1 - q) * H(p_y0[miss_other]) + q * H(p_y1[miss_other])
      sum_E <- sum(E_H)
    }
    out[k] <- total_H_cur - sum_E
  }
  out <- pmax(out, 0)   # numerical floor
  if (!is.null(names(y))) names(out) <- names(y)[miss_idx]
  out
}

# ---- lp_entropy_reduction_categorical ---------------------------------------
#
# K-ary version of the binary entropy-reduction formula.  Given a
# K-class one-hot matrix `oh` (n x K, NA in entire row = missing) and
# similarity matrix `sim`, return expected total entropy reduction
# across all currently-missing rows for each candidate.
#
# Current K-class LP at species i:
#     p_i_k = (sim[i, obs] %*% oh_obs[, k]) / row_w[i]
#     where oh_obs is the one-hot matrix at observed rows.
# Entropy: H(p_i) = -sum_k p_i_k log p_i_k (with floors).
#
# After observing s_new with class k_new:
#     p_i_k_new = (numerator[i, k] + (k == k_new) * sim[i, s_new]) /
#                  (row_w[i] + sim[i, s_new])
# Expected entropy: sum_k_new q_k_new * H(p_i | y_new = k_new), where
# q_k_new = current LP estimate at s_new.
#
# Cost: O(n * K) per candidate, O(n * n_m * K) total.
#
# @param oh   n x K one-hot matrix (numeric 0/1, NA in entire row = missing)
# @param sim  n x n similarity matrix
# @return Named numeric vector of length(miss_rows) with total entropy
#   reduction.
# @keywords internal
lp_entropy_reduction_categorical <- function(oh, sim, target = NULL) {
  K <- ncol(oh)
  n <- nrow(oh)
  obs_idx  <- which(stats::complete.cases(oh))
  miss_idx <- setdiff(seq_len(n), obs_idx)
  if (!is.null(target)) miss_idx <- miss_idx[target[miss_idx]]
  n_o <- length(obs_idx); n_m <- length(miss_idx)
  if (n_o == 0L || n_m == 0L) return(numeric(0L))
  sim <- .row_scaled(sim)

  H_cat <- function(P) {
    # Row-wise K-ary entropy: P is m x K with rows summing to 1
    P <- pmax(P, 1e-12)
    P <- P / rowSums(P)
    -rowSums(P * log(P))
  }

  sim_obs <- sim[, obs_idx, drop = FALSE]            # n x n_o
  numerator <- sim_obs %*% oh[obs_idx, , drop = FALSE]  # n x K
  row_w <- rowSums(sim_obs)                          # length n
  row_w_safe <- pmax(row_w, 1e-12)
  p_all <- numerator / row_w_safe
  p_all <- pmax(p_all, 1e-12)
  p_all <- p_all / rowSums(p_all)                    # row-stochastic

  H_cur <- H_cat(p_all[miss_idx, , drop = FALSE])
  total_H_cur <- sum(H_cur)

  out <- numeric(n_m)
  for (k in seq_len(n_m)) {
    s_new <- miss_idx[k]
    q <- p_all[s_new, ]                              # K-vector
    sim_to_s_new <- sim[, s_new]                     # length n
    denom_new <- row_w + sim_to_s_new
    denom_new <- pmax(denom_new, 1e-12)
    miss_other <- miss_idx[miss_idx != s_new]
    if (length(miss_other) == 0L) {
      out[k] <- total_H_cur
      next
    }
    sum_E <- 0
    for (kc in seq_len(K)) {
      # Observing s_new in class kc
      num_kc <- numerator
      num_kc[, kc] <- num_kc[, kc] + sim_to_s_new
      P_kc <- num_kc / denom_new
      P_kc <- pmax(P_kc, 1e-12)
      P_kc <- P_kc / rowSums(P_kc)
      H_kc <- H_cat(P_kc[miss_other, , drop = FALSE])
      sum_E <- sum_E + q[kc] * sum(H_kc)
    }
    out[k] <- total_H_cur - sum_E
  }
  out <- pmax(out, 0)
  if (!is.null(rownames(oh))) names(out) <- rownames(oh)[miss_idx]
  out
}

# ---- suggest_next_observation -----------------------------------------------

#' Rank the gaps to measure next
#'
#' Which missing values, or which species, would help most to fill the other gaps of the table? This function
#' scores every gap with the model that \code{\link{impute}} fitted: how much less uncertain would all gaps
#' become if you measured this one? Use the scores for a shortlist. They have not been checked against fieldwork,
#' and they know nothing about cost, permits or your question.
#'
#' Only species with a row in the table given to \code{\link{impute}} are suggested, and only their gaps are
#' counted. To include another tip of the tree, add a row with its name and missing traits.
#'
#' @details
#' \strong{How to use it.} Choose \code{by = "cell"} for single gaps or \code{by = "species"} when you measure
#' everything on the animal in your hand. For a list of several measurements take \code{method = "one_at_a_time"}:
#' the default scores each gap as if it were the only one, so its top rows can be close relatives that tell you
#' much the same.
#'
#' \strong{The score.} In the joint model of \code{impute()} the gaps have, given all measured values, a normal
#' distribution on the latent scale, with covariance \eqn{P}. Measuring gap \eqn{s} takes
#' \eqn{P_{is}^2 / P_{ss}} from the variance of every gap \eqn{i}. So the score uses the tree signal of each trait, the
#' links between traits, the covariates and what the classes tell. A number or an ordered class also counts for the gaps of
#' related numeric and ordered traits, and a yes/no value or an unordered class for the gaps of related traits of those two types.
#' No score counts what a number tells about classes, or the reverse. It does not depend on the value you will find. The optional neural network has no part in it.
#'
#' \itemize{
#'   \item \strong{Numbers, counts and proportions:} \code{delta} is the expected fall of the variance, summed over all gaps in numeric and
#'     ordered traits, compositions and the sizes of zero-heavy counts (also when \code{types} asks for some of them only). Each trait counts in units of its own variance (on the scale of the model,
#'     for example the log), so that no trait dominates because of its unit.
#'   \item \strong{Ordered classes:} the same, for the number of the class. A class tells less than a number does: the
#'     score takes the share of the latent variance that knowing the class removes on average. The effect on other gaps
#'     in ordered traits is an approximation, rough where the class is nearly sure.
#'   \item \strong{Yes/no and unordered classes:} \code{delta} is the expected fall of the entropy (how unsure the
#'     class is, in natural-log units), summed over all gaps in such traits, averaged over the classes that you could find. The latent
#'     distribution given a class is taken as normal.
#'   \item \strong{Zero-heavy counts} (\code{zi_count}): one row with both scores, the entropy of zero or not
#'     and the variance of the sizes, the latter in proportion to the chance that the count is not zero.
#'   \item \strong{Compositions} (\code{multi_proportion}): the whole row is measured at once. The score is too high
#'     for a row with some components measured, and a row whose measured components fix the missing one is not suggested.
#' }
#'
#' \strong{Variance and entropy cannot be compared.} Rows are sorted by \code{delta} over both, so look at them
#' separately, and ask for enough rows (\code{top_n}) before you filter. With \code{by = "species"} all gaps of a species in numeric and
#' ordered traits and compositions are measured together, so the total is less than the sum of the single scores;
#' entropies are added up. Species are sorted by the first total where it is above 0, otherwise by the second.
#'
#' \strong{Traits outside the joint model.} A trait that the joint model could not take (see
#' \code{traits_not_in_model} in \code{result$fit$baseline_full$joint_latent}), and every trait of a result made with
#' \code{trait_model = "older"}, \code{row_group} or \code{species_slopes}, gets the score of versions up to 0.14.0: for one trait at a time,
#' Brownian motion on the tree as given (Pagel's \eqn{\lambda = 1}) for numbers, from five measured values, and label
#' propagation for classes. A message names such traits. Do not compare their scores with the others. These formulas need a table of all pairs of species.
#'
#' \strong{Time.} One pass along the tree for each gap. With one core, a table of 5,000 species with two numeric and two
#' class traits and 4,000 gaps took about half a minute.
#'
#' @param result A \code{pigauto_result} object returned by
#'   \code{\link{impute}}.  Must have been produced from single-obs
#'   data; multi-obs inputs error with a clear message.
#' @param top_n positive integer, default \code{10L}. Number of suggestions to
#'   return. With \code{by = "cell"}, rows are sorted globally by decreasing
#'   \code{delta} and truncated to the first \code{top_n} rows after applying
#'   the \code{types} filter. Set \code{top_n} large enough to retain the
#'   candidates you need before applying any further filters. With \code{by = "species"},
#'   species are ranked by summed variance reduction when positive, otherwise
#'   by summed entropy reduction.
#' @param by character, one of \code{"cell"} (default) or
#'   \code{"species"}. \code{"cell"} returns individual
#'   \code{(species, trait)} pairs. \code{"species"} returns
#'   \code{species}, \code{delta_var_total},
#'   \code{delta_entropy_total}, and \code{n_traits_missing}.
#' @param types character vector of pigauto trait types to include.
#'   Default includes all eight supported types: \code{continuous},
#'   \code{count}, \code{ordinal}, \code{proportion}, \code{binary},
#'   \code{categorical}, \code{zi_count}, and \code{multi_proportion}.
#' @param method character. \code{"ranked"} (default) scores every candidate
#'   once, as if it were the only one you measured, so the top rows can be close
#'   relatives that tell the model much the same thing. \code{"one_at_a_time"}
#'   takes the best candidate, treats it as measured, scores the rest again, and
#'   repeats, so rows are in the order to measure them (not re-sorted) and \code{delta} is the
#'   extra reduction expected from each. The fitted model stays as it is. It covers numeric, ordered and composition traits, also in
#'   the totals of \code{by = "species"}. Other traits are left out, with a message, because their
#'   next score depends on the class you would find.
#' @return A data.frame of class \code{"pigauto_active"}.  Columns
#'   when \code{by = "cell"}: \code{species}, \code{trait},
#'   \code{type}, \code{metric} (\code{"variance"} or \code{"entropy"}),
#'   \code{delta}, \code{delta_var_total} (NA for entropy-only rows), and
#'   \code{delta_entropy_total} (NA for variance-only rows), sorted globally
#'   by decreasing \code{delta}, including across metrics. Cross-metric order
#'   is approximate because the metrics have different units. When
#'   \code{by = "species"} and rows are returned, columns are:
#'   \code{species}, \code{delta_var_total}, \code{delta_entropy_total},
#'   \code{n_traits_missing}, sorted by \code{delta_var_total} when positive
#'   and otherwise by \code{delta_entropy_total}. If no candidates remain,
#'   the empty result instead has the seven cell-mode columns and does not
#'   include \code{n_traits_missing}.
#' @examples
#' \donttest{
#' data(avonet300, tree300, package = "pigauto")
#' tree <- ape::keep.tip(tree300, tree300$tip.label[seq_len(30L)])
#' traits <- avonet300[match(tree$tip.label, avonet300$Species_Key),
#'                      c("Mass", "Wing.Length"), drop = FALSE]
#' rownames(traits) <- tree$tip.label
#' traits$Mass[seq_len(3L)] <- NA_real_
#' res <- impute(traits, tree, epochs = 5L, verbose = FALSE)
#' # Request enough rows before filtering to one trait.
#' ranked <- suggest_next_observation(res, top_n = 50L)
#' subset(ranked, trait == "Mass")
#' suggest_next_observation(res, top_n = 5L, by = "species")
#' }
#' @seealso \code{\link{impute}}
#' @export
suggest_next_observation <- function(result, top_n = 10L,
                                       by = c("cell", "species"),
                                       types = c("continuous", "count",
                                                 "ordinal", "proportion",
                                                 "binary", "categorical",
                                                 "zi_count",
                                                 "multi_proportion"),
                                       method = c("ranked",
                                                  "one_at_a_time")) {
  force(result)
  .local_threads()
  by <- match.arg(by)
  method <- match.arg(method)
  if (!inherits(result, "pigauto_result")) {
    stop("'result' must be a pigauto_result object (from impute()).",
         call. = FALSE)
  }
  top_n <- .check_positive_integer(top_n, "top_n")
  bad_types <- setdiff(types, eval(formals()$types))
  if (length(bad_types)) {
    stop("Unknown trait type in `types`: ", paste(bad_types, collapse = ", "),
         ".", call. = FALSE)
  }

  data <- result$data
  fit  <- result$fit

  if (isTRUE(data$multi_obs)) {
    stop("suggest_next_observation() needs one row per species; ",
         "this result has several rows for some species.",
         call. = FALSE)
  }

  X <- data$X_scaled
  trait_map <- data$trait_map
  spp <- data$species_names
  # Tree tips with no row in the user's table are not suggested or counted.
  listed <- if (is.null(data$input_row_order)) rep(TRUE, length(spp)) else
    !is.na(data$input_row_order)

  # Compositions whose missing components follow from the measured ones: one is
  # missing, or the others sum to 1 already.
  known <- function(tm) {
    x <- data$X_original[tm$input_cols %||% tm$levels]
    gone <- rowSums(is.na(x))
    gone > 0L & gone < length(x) & (gone == 1L | rowSums(x, na.rm = TRUE) >= 1 - 1e-8)
  }

  cont_types <- c("continuous", "count", "ordinal", "proportion")
  disc_types <- c("binary", "categorical")

  # Traits in the fitted joint model get their scores from it (R/active_joint.R).
  # The formulas below are for the others, and for results of the older model.
  jt <- .active_joint(result)
  joint <- vapply(trait_map, function(tm) !is.null(jt$at[[tm$name]]), logical(1))
  joint_cells <- joint_species <- NULL
  older <- character(0)                         # traits that get the older scores beside the joint ones
  if (any(joint)) {
    use <- trait_map[joint]
    if (method == "one_at_a_time") {
      left_out <- vapply(trait_map, function(tm) tm$type %in% types && anyNA(X[listed, tm$latent_cols[1L]]), NA) &
        (!joint | vapply(trait_map, function(tm) tm$type %in% c(disc_types, "zi_count"), NA))
      if (any(left_out)) {
        message("method = \"one_at_a_time\" left out: ",
                paste(vapply(trait_map[left_out], `[[`, character(1), "name"), collapse = ", "),
                ". It works only for numeric, ordered and composition traits in the joint model.")
      }
    }
    # Only the chosen types are suggested, but the gaps of all traits count.
    pick <- vapply(use, function(tm) tm$type %in% types && (method == "ranked" || !(tm$type %in% c(disc_types, "zi_count"))), NA)
    # Rows of each trait, in the order of the fit, that are gaps to measure.
    open <- lapply(use, function(tm) {
      gap <- is.na(X[, tm$latent_cols[1L]]) & listed
      if (tm$type == "multi_proportion") gap <- gap & !known(tm)
      gap[jt$ord]
    })
    is_disc <- vapply(use, function(tm) tm$type %in% disc_types, NA)
    is_zi <- vapply(use, function(tm) tm$type == "zi_count", NA)
    v <- .active_variance(jt, use[!is_disc], open[!is_disc], pick[!is_disc], top_n, by, method == "one_at_a_time")
    if (method == "one_at_a_time") {
      if (!is.null(v)) return(structure(v, class = c("pigauto_active", "data.frame"), by = by))
      trait_map <- list()                       # no candidates: the empty table below
    } else {
      e <- .active_entropy(jt, use[is_disc | is_zi], open[is_disc | is_zi], pick[is_disc | is_zi])
      if (by == "species") {
        joint_species <- v
        if (!is.null(v)) v <- .active_variance_rows(use[!is_disc & pick], open[!is_disc & pick], spp[jt$ord])
      }
      # (a zero-heavy count has one row: the size and the zero part)
      zi <- if (!is.null(e) && !is.null(v)) match(paste(e$species, e$trait, sep = "\r"), paste(v$species, v$trait, sep = "\r"))
      if (any(!is.na(zi))) {
        v$delta_entropy_total[zi[!is.na(zi)]] <- e$delta[!is.na(zi)]
        e <- e[is.na(zi), , drop = FALSE]
      }
      joint_cells <- rbind(v, e)
      trait_map <- trait_map[!joint]
      older <- vapply(trait_map, `[[`, character(1), "name")
    }
  }

  # v2 (2026-05-01): zi_count needs BOTH R_phy (magnitude) and sim_phylo
  # (gate); multi_proportion needs R_phy only (per-component BM).
  has_cont <- any(types %in% cont_types) &&
              any(vapply(trait_map,
                          function(tm) tm$type %in% intersect(types, cont_types),
                          logical(1)))
  has_disc <- any(types %in% disc_types) &&
              any(vapply(trait_map,
                          function(tm) tm$type %in% intersect(types, disc_types),
                          logical(1)))
  has_zi   <- "zi_count" %in% types &&
              any(vapply(trait_map, function(tm) identical(tm$type, "zi_count"),
                          logical(1)))
  has_mp   <- "multi_proportion" %in% types &&
              any(vapply(trait_map,
                          function(tm) identical(tm$type, "multi_proportion"),
                          logical(1)))
  if (method == "one_at_a_time") {
    skipped <- vapply(trait_map, function(tm) {
      tm$type %in% intersect(types, c(disc_types, "zi_count")) &&
        anyNA(X[, tm$latent_cols[1L]])
    }, logical(1))
    if (any(skipped)) {
      message("method = \"one_at_a_time\" left out: ",
              paste(vapply(trait_map[skipped], `[[`, character(1), "name"),
                    collapse = ", "),
              ". It works only for numeric, ordered and composition traits.")
    }
    types <- setdiff(types, c(disc_types, "zi_count"))
    has_disc <- has_zi <- FALSE
  }
  needs_R_phy    <- has_cont || has_zi || has_mp
  needs_sim_phylo <- has_disc || has_zi

  # Recover R_phy: needed for continuous variance reduction (continuous
  # family + zi_count magnitude + multi_proportion per-component).
  R_phy <- NULL
  if (needs_R_phy) {
    R_phy <- fit$graph$R_phy
    if (is.null(R_phy) && !is.null(result$tree)) {
      R_phy <- phylo_cor_matrix(result$tree, "suggest_next_observation()")
    }
    if (is.null(R_phy)) {
      stop("suggest_next_observation: phylogenetic correlation matrix not ",
           "available in fit$graph$R_phy and tree not in result. Refit via ",
           "impute() to populate.", call. = FALSE)
    }
    R_phy <- R_phy[spp, spp, drop = FALSE]
  }

  # Recover sim_phylo (Gaussian kernel on cophenetic distances): needed
  # for discrete entropy reduction (binary + categorical + zi_count gate).
  # Reconstruct from result$tree (the similarity matrix is not cached
  # in fit$graph after impute()'s cleanup block).
  sim_phylo <- NULL
  if (needs_sim_phylo) {
    if (is.null(result$tree)) {
      stop("suggest_next_observation: result$tree is missing; cannot ",
           "reconstruct similarity matrix for discrete traits. Refit ",
           "via impute() (>=v0.9.1.9008 stores tree in result).",
           call. = FALSE)
    }
    D_phylo <- .all_pairs_distance(result$tree, "suggest_next_observation()")
    D_phylo <- D_phylo[spp, spp]
    sigma_lp <- stats::median(D_phylo) * 0.5
    sim_phylo <- exp(-(D_phylo / sigma_lp)^2 / 2)
    diag(sim_phylo) <- 0   # LP convention: exclude self
  }

  if (method == "one_at_a_time") {
    states <- list()
    for (tm in trait_map) {
      if (!(tm$type %in% types)) next
      # Every component of a composition is missing in the same rows, so the
      # components share D and their variances add up.
      posts <- lapply(tm$latent_cols,
                      function(j) bm_missing_cov(X[, j], R_phy, target = listed))
      if (is.null(posts[[1L]])) next
      open <- if (tm$type == "multi_proportion") !known(tm)[posts[[1L]]$miss_idx] else TRUE
      if (!any(open)) next
      posts[[1L]]$miss_idx <- posts[[1L]]$miss_idx[open]
      posts[[1L]]$D <- posts[[1L]]$D[open, open, drop = FALSE]
      states[[length(states) + 1L]] <- list(
        trait = tm$name, type = tm$type, species = spp[posts[[1L]]$miss_idx],
        D = posts[[1L]]$D, sigma2 = sum(vapply(posts, `[[`, numeric(1), "sigma2")))
    }
    out <- suggest_one_at_a_time(states, top_n, by)
    if (!is.null(out)) {
      return(structure(out, class = c("pigauto_active", "data.frame"), by = by))
    }
    trait_map <- list()   # no candidates: return the empty table below
  }

  # Per-trait loop: dispatch by type
  cell_dfs <- if (is.null(joint_cells)) list() else list(joint_cells)
  for (tm in trait_map) {
    if (!(tm$type %in% types)) next

    if (tm$type %in% cont_types) {
      j <- tm$latent_cols[1L]
      y <- X[, j]
      names(y) <- spp
      if (sum(!is.na(y)) < 5L || !any(is.na(y) & listed)) next

      delta_v <- bm_variance_reduction(y, R_phy, target = listed)

      miss_idx <- which(is.na(y) & listed)
      cell_dfs[[length(cell_dfs) + 1L]] <- data.frame(
        species              = spp[miss_idx],
        trait                = tm$name,
        type                 = tm$type,
        metric               = "variance",
        delta                = as.numeric(delta_v),
        delta_var_total      = as.numeric(delta_v),
        delta_entropy_total  = NA_real_,
        stringsAsFactors = FALSE)

    } else if (identical(tm$type, "binary")) {
      j <- tm$latent_cols[1L]
      y <- X[, j]
      names(y) <- spp
      if (sum(!is.na(y)) < 1L || !any(is.na(y) & listed)) next

      delta_e <- lp_entropy_reduction_binary(y, sim_phylo, target = listed)

      miss_idx <- which(is.na(y) & listed)
      cell_dfs[[length(cell_dfs) + 1L]] <- data.frame(
        species              = spp[miss_idx],
        trait                = tm$name,
        type                 = tm$type,
        metric               = "entropy",
        delta                = as.numeric(delta_e),
        delta_var_total      = NA_real_,
        delta_entropy_total  = as.numeric(delta_e),
        stringsAsFactors = FALSE)

    } else if (identical(tm$type, "categorical")) {
      lc <- tm$latent_cols
      oh <- X[, lc, drop = FALSE]
      rownames(oh) <- spp
      # rows where any latent col is NA -> entire row missing
      row_obs <- stats::complete.cases(oh)
      if (sum(row_obs) < 1L || !any(!row_obs & listed)) next

      delta_e <- lp_entropy_reduction_categorical(oh, sim_phylo, target = listed)

      miss_idx <- which(!row_obs & listed)
      cell_dfs[[length(cell_dfs) + 1L]] <- data.frame(
        species              = spp[miss_idx],
        trait                = tm$name,
        type                 = tm$type,
        metric               = "entropy",
        delta                = as.numeric(delta_e),
        delta_var_total      = NA_real_,
        delta_entropy_total  = as.numeric(delta_e),
        stringsAsFactors = FALSE)

    } else if (identical(tm$type, "zi_count")) {
      # v2 (2026-05-01): hybrid variance + entropy.
      # Layout: lc[1] = gate (0/1, NA at user-missing), lc[2] = magnitude
      # (z-scored log1p, NA when gate=0 OR user-missing).
      lc_gate <- tm$latent_cols[1L]
      lc_mag  <- tm$latent_cols[2L]
      y_gate  <- X[, lc_gate]
      y_mag   <- X[, lc_mag]
      names(y_gate) <- spp
      names(y_mag)  <- spp

      miss_gate <- which(is.na(y_gate) & listed)    # user-missing cells
      if (length(miss_gate) == 0L)        next
      if (sum(!is.na(y_gate)) < 1L)       next

      # Gate entropy reduction (binary LP)
      delta_e <- lp_entropy_reduction_binary(y_gate, sim_phylo, target = listed)

      # Probability gate is 1 at user-missing cells (current LP estimate)
      obs_gate_idx <- which(!is.na(y_gate))
      sim_obs_g    <- .row_scaled(sim_phylo)[, obs_gate_idx, drop = FALSE]
      row_w_g      <- rowSums(sim_obs_g)
      row_w_g_safe <- pmax(row_w_g, 1e-12)
      p_gate_all   <- as.numeric(sim_obs_g %*% y_gate[obs_gate_idx]) / row_w_g_safe
      p_gate_all   <- pmin(pmax(p_gate_all, 0.01), 0.99)
      p_gate_user  <- p_gate_all[miss_gate]

      # Magnitude variance reduction (BM Sherman-Morrison) on the gate=1
      # subset.  bm_variance_reduction returns one value per
      # magnitude-missing cell; we pick the values for user-missing cells
      # (subset of magnitude-missing).
      delta_v_full <- bm_variance_reduction(y_mag, R_phy, target = listed)
      miss_mag <- which(is.na(y_mag) & listed)
      if (length(delta_v_full) != length(miss_mag)) {
        # bm_variance_reduction returned empty (e.g. n_obs < 5); skip
        # variance contribution but still report entropy
        var_red_user <- rep(0, length(miss_gate))
      } else {
        var_red_user <- delta_v_full[match(miss_gate, miss_mag)]
        var_red_user[is.na(var_red_user)] <- 0   # not in mag-miss (impossible)
      }
      delta_v_expected <- p_gate_user * var_red_user

      cell_dfs[[length(cell_dfs) + 1L]] <- data.frame(
        species              = spp[miss_gate],
        trait                = tm$name,
        type                 = tm$type,
        metric               = "variance",
        delta                = as.numeric(delta_v_expected),
        delta_var_total      = as.numeric(delta_v_expected),
        delta_entropy_total  = as.numeric(delta_e),
        stringsAsFactors = FALSE)

    } else if (identical(tm$type, "multi_proportion")) {
      # v2 (2026-05-01): per-component BM variance reduction summed
      # across K components.  Per CLAUDE.md, multi_proportion has K
      # latent CLR-z-scored cols and rows are EITHER fully observed OR
      # fully missing (no partial observations of K-component
      # composition).  So miss_idx is well-defined as rows with any
      # latent col missing (= all latent cols missing).
      lc <- tm$latent_cols
      n_components <- length(lc)
      X_mp <- X[, lc, drop = FALSE]
      rownames(X_mp) <- spp
      row_obs <- stats::complete.cases(X_mp)
      # (a composition whose last part follows from the others is no gap)
      want <- listed & !known(tm)
      if (sum(row_obs) < 5L || !any(!row_obs & want)) next

      # Whole-row composition masks give each component the same missing cells;
      # each BM call returns one score per cell after the count check above.
      delta_v_per_component <- numeric(0)
      for (k in seq_along(lc)) {
        y_k <- X_mp[, k]
        names(y_k) <- spp
        delta_k <- bm_variance_reduction(y_k, R_phy, target = want)
        if (length(delta_v_per_component) == 0L) {
          delta_v_per_component <- delta_k
        } else {
          # Component-wise sum (each component has the same miss_idx by
          # the row-level masking convention)
          delta_v_per_component <- delta_v_per_component + delta_k
        }
      }

      miss_idx <- which(!row_obs & want)
      cell_dfs[[length(cell_dfs) + 1L]] <- data.frame(
        species              = spp[miss_idx],
        trait                = tm$name,
        type                 = tm$type,
        metric               = "variance",
        delta                = as.numeric(delta_v_per_component),
        delta_var_total      = as.numeric(delta_v_per_component),
        delta_entropy_total  = NA_real_,
        stringsAsFactors = FALSE)
    }
  }

  if (length(older)) {
    older <- intersect(older, unlist(lapply(cell_dfs, `[[`, "trait")))
    if (length(older)) {
      message("Not in the joint model: ", paste(older, collapse = ", "),
              ". The scores of such traits come from older formulas for one trait at a time, so do not compare them with the others.")
    }
  }
  if (length(cell_dfs) == 0L) {
    out <- data.frame(species = character(0L),
                      trait = character(0L),
                      type = character(0L),
                      metric = character(0L),
                      delta = numeric(0L),
                      delta_var_total = numeric(0L),
                      delta_entropy_total = numeric(0L),
                      stringsAsFactors = FALSE)
    return(structure(out, class = c("pigauto_active", "data.frame"),
                     by = by))
  }

  all_cells <- do.call(rbind, cell_dfs)

  out <- if (identical(by, "cell")) {
    all_cells <- all_cells[order(-all_cells$delta), , drop = FALSE]
    rownames(all_cells) <- NULL
    utils::head(all_cells, top_n)
  } else {
    # Aggregate to species: sum of variance + entropy per species.
    # Use the data.frame interface (not the formula interface) so all-NA
    # columns -- e.g. delta_entropy_total when only continuous traits are
    # present, or delta_var_total when only binary/categorical traits are
    # present -- do NOT trigger "no rows to aggregate".  The formula
    # interface routes through model.frame() which na.omit's rows, leaving
    # zero rows when every value is NA.
    sum_skipna <- function(x) sum(x, na.rm = TRUE)
    agg_var <- stats::aggregate(all_cells["delta_var_total"],
                                  by = list(species = all_cells$species),
                                  FUN = sum_skipna)
    agg_ent <- stats::aggregate(all_cells["delta_entropy_total"],
                                  by = list(species = all_cells$species),
                                  FUN = sum_skipna)
    agg_n   <- stats::aggregate(all_cells["trait"],
                                  by = list(species = all_cells$species),
                                  FUN = length)
    agg <- merge(merge(agg_var, agg_ent, by = "species", all = TRUE),
                  agg_n, by = "species", all = TRUE)
    names(agg)[names(agg) == "trait"] <- "n_traits_missing"
    # Convert NaN/NA to 0 for sums
    agg$delta_var_total[is.na(agg$delta_var_total) |
                        is.nan(agg$delta_var_total)]     <- 0
    agg$delta_entropy_total[is.na(agg$delta_entropy_total) |
                            is.nan(agg$delta_entropy_total)] <- 0
    # The traits of a species in the joint model are measured together, so their
    # reduction is less than the sum of the single ones.
    if (!is.null(joint_species)) {
      at <- match(joint_species$species, agg$species)
      agg$delta_var_total[at] <- agg$delta_var_total[at] + joint_species$delta_var_total
    }
    # For ranking: use delta_var_total when present, else delta_entropy_total
    rank_score <- ifelse(agg$delta_var_total > 0,
                         agg$delta_var_total,
                         agg$delta_entropy_total)
    agg <- agg[order(-rank_score), , drop = FALSE]
    rownames(agg) <- NULL
    utils::head(agg, top_n)
  }

  structure(out, class = c("pigauto_active", "data.frame"), by = by)
}

#' Print a compact summary of active-imputation rankings
#'
#' @rdname suggest_next_observation
#' @aliases print.pigauto_active
#' @usage \method{print}{pigauto_active}(x, ...)
#' @param x A \code{pigauto_active} object returned by
#'   \code{suggest_next_observation()}.
#' @param ... Further arguments passed to the data-frame print method when
#'   rankings are nonempty.
#' @return Invisibly returns \code{x}. For nonempty rankings, the printed
#'   object is converted to a plain data frame, so the returned object no
#'   longer has the \code{"pigauto_active"} class or its \code{"by"}
#'   attribute. An empty result returns the original object unchanged.
#' @section Printing:
#' The print method always reports the ranking mode and number of rows.
#' Nonempty rankings are printed as a plain data frame, with \code{...}
#' forwarded to its print method, followed by a caution.
#' An empty result means no eligible candidates under the selected trait
#' types and scoring requirements. Missing cells may remain when their trait
#' does not meet a minimum-observation requirement. The console message reports
#' candidate eligibility; it does not mean that the whole dataset is complete.
#' The nonempty branch invisibly returns the plain data frame without the
#' \code{by} attribute; the empty branch invisibly returns the original
#' \code{x}.
#' @export
print.pigauto_active <- function(x, ...) {
  by <- attr(x, "by")
  if (is.null(by)) by <- "cell"
  cat("Active-imputation suggestions (",
      sprintf("by = %s, n = %d", by, nrow(x)), ")\n", sep = "")
  if (nrow(x) == 0L) {
    cat("  No eligible candidates under the selected settings.\n")
    return(invisible(x))
  }
  attrs <- attributes(x)
  attrs$class <- "data.frame"
  attrs$by <- NULL
  attributes(x) <- attrs
  print(x, ...)
  cat("\nThese scores come from the model and have not been checked against fieldwork; ",
      "use them for a shortlist.\n", sep = "")
  invisible(x)
}
