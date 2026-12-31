# R/fit_helpers.R
#
# Internal helpers extracted from fit_pigauto() to keep the training
# function below ~600 lines and each logical block independently readable.
# None of these functions are exported.

# ---------------------------------------------------------------------------
# make_covs_tensor()
# ---------------------------------------------------------------------------
#
# Concatenate the baseline-mean matrix (t_MU), the corruption/inference
# indicator (mask_ind), and any user-supplied covariates into the single
# covs tensor expected by ResidualPhyloDAE$forward().
#
# Signature:
#   covs_t = [t_MU | mask_ind | t_covariates]   (n_obs × (p + 1 + k))
#
# Called during the training loop (mask_ind = actual corruption mask) and
# during evaluation/calibration/test passes (mask_ind = zeros).
#
# @param t_MU         torch tensor (n_obs × p) — baseline mean predictions
# @param mask_ind     torch tensor (n_obs × 1) — 1 if cell was corrupted
# @param t_covariates torch tensor or NULL — user covariates (n_obs × k)
# @return torch tensor (n_obs × (p + 1 + k))
make_covs_tensor <- function(t_MU, mask_ind, t_covariates) {
  cov_parts <- list(t_MU, mask_ind)
  if (!is.null(t_covariates)) {
    cov_parts[[length(cov_parts) + 1L]] <- t_covariates
  }
  torch::torch_cat(cov_parts, dim = 2L)
}

# The part of the blend that no weight changes: `fixed_cal`, or zeros without one.
.fixed_part <- function(fixed_cal, mu_cal) {
  if (is.null(fixed_cal)) return(matrix(0, nrow = nrow(mu_cal), ncol = ncol(mu_cal)))
  if (!identical(dim(fixed_cal), dim(mu_cal))) {
    stop(
      "`fixed_cal` must have the same dimensions as `mu_cal`.",
      call. = FALSE
    )
  }
  fixed_cal
}

# ---------------------------------------------------------------------------
# compute_corner_loss()
# ---------------------------------------------------------------------------
#
# Per-trait calibration-time loss of a candidate weight vector `g` on a
# set of validation rows.  Used by `calibrate_gates()` for both the
# half-A grid search and the post-calibration full-val invariant check.
#
# Extracted from a closure inside `calibrate_gates()` (2026-04-30) to
# (a) make the formula testable per trait type, and (b) eliminate the
# closure-capture footgun that previously hid a zi_count `mean_j`
# contamination bug across the gate and magnitude latent columns
# (Opus adversarial review, 2026-04-30).
#
# @param g                     numeric, length-1 (legacy) or length-3 (simplex
#                              `(r_BM, r_GNN, r_MEAN)`).
# @param rows                  integer, row indices into the val set.
# @param tm                    trait_map entry for this trait.
# @param mu_cal                numeric (n_obs x p_latent), baseline preds.
# @param delta_cal             numeric (n_obs x p_latent), GNN preds.
# @param fixed_cal             optional numeric (n_obs x p_latent), direct
#                              fixed-effect predictions to add outside the
#                              BM/GNN/MEAN blend.
# @param X_truth_r             numeric (n_obs x p_latent), ground truth (NA
#                              outside masked cells; finite at val rows).
# @param safety_floor          logical; when TRUE g is the simplex weight,
#                              when FALSE g is a scalar GNN weight.
# @param mean_baseline_per_col numeric (length p_latent) per-column grand
#                              mean on the latent scale; required when
#                              safety_floor = TRUE.  Each latent column
#                              has its OWN mean (gate logit and magnitude
#                              z-score for zi_count, K log-probs for
#                              categorical, etc.) -- callers must NOT
#                              substitute one column's mean for another.
# @param cells                 logical; TRUE returns one loss per row instead
#                              of the mean, and scores probabilities: Brier
#                              score for binary and categorical, squared error
#                              of log1p(expected count) for zi_count.
# @return numeric scalar (Inf for zero-row, multi_proportion under
#         safety_floor, or unsupported types).
compute_corner_loss <- function(
  g,
  rows,
  tm,
  mu_cal,
  delta_cal,
  X_truth_r,
  safety_floor,
  mean_baseline_per_col = NULL,
  fixed_cal = NULL,
  cells = FALSE
) {
  if (length(rows) == 0L) {
    return(Inf)
  }
  lc <- tm$latent_cols
  r_gnn <- if (length(g) == 1L) g else g[2L]
  # A non-finite neural output cannot improve a positive-weight candidate.
  # For an exactly closed gate the neural output is unused.
  if (r_gnn != 0 && any(!is.finite(delta_cal[rows, lc, drop = FALSE]))) {
    return(Inf)
  }
  if (r_gnn == 0) delta_cal[rows, lc] <- 0
  fixed_mat <- .fixed_part(fixed_cal, mu_cal)
  if (any(!is.finite(fixed_mat[rows, lc, drop = FALSE]))) return(Inf)

  # Per-column latent blend.  When safety_floor = TRUE the caller passes
  # the column-specific mean explicitly via `mean_scalar`; the default
  # NA_real_ exists only for the safety_floor = FALSE branch where the
  # mean term is unused.
  blend1 <- function(x_bm, x_delta, mean_scalar = NA_real_) {
    if (safety_floor) {
      g[1] * x_bm + g[2] * x_delta + g[3] * mean_scalar
    } else {
      r_gnn <- if (length(g) == 1L) g else g[2L]
      (1 - r_gnn) * x_bm + r_gnn * x_delta
    }
  }

  if (tm$type %in% c("continuous", "count", "ordinal", "proportion")) {
    mean_j <- if (safety_floor) mean_baseline_per_col[lc[1]] else NA_real_
    pred_j <- fixed_mat[rows, lc[1]] +
      blend1(mu_cal[rows, lc[1]], delta_cal[rows, lc[1]], mean_j)
    loss <- (pred_j - X_truth_r[rows, lc[1]])^2
    if (cells) loss else mean(loss)
  } else if (tm$type == "multi_proportion") {
    # multi_proportion NOT supported in safety_floor (requires per-component
    # mean vector; out of scope for this spec).
    if (safety_floor) {
      return(Inf)
    }
    r_gnn <- if (length(g) == 1L) g else g[2L]
    pred_mat <- fixed_mat[rows, lc, drop = FALSE] +
      (1 - r_gnn) * mu_cal[rows, lc, drop = FALSE] +
      r_gnn * delta_cal[rows, lc, drop = FALSE]
    truth_mat <- X_truth_r[rows, lc, drop = FALSE]
    mean((pred_mat - truth_mat)^2)
  } else if (tm$type == "binary") {
    mean_j <- if (safety_floor) mean_baseline_per_col[lc[1]] else NA_real_
    pred_j <- fixed_mat[rows, lc[1]] +
      blend1(mu_cal[rows, lc[1]], delta_cal[rows, lc[1]], mean_j)
    truth_j <- X_truth_r[rows, lc[1]]
    if (cells) return((expit(pred_j) - truth_j)^2)
    pred_class <- as.numeric(pred_j >= 0)         # (0 is the second class, as in predict())
    mean(pred_class != truth_j)
  } else if (tm$type == "categorical") {
    logits <- matrix(0, nrow = length(rows), ncol = length(lc))
    for (kk in seq_along(lc)) {
      mean_k <- if (safety_floor) mean_baseline_per_col[lc[kk]] else NA_real_
      logits[, kk] <- fixed_mat[rows, lc[kk]] +
        blend1(
          mu_cal[rows, lc[kk]],
          delta_cal[rows, lc[kk]],
          mean_scalar = mean_k
        )
    }
    truth_mat <- X_truth_r[rows, lc, drop = FALSE]
    if (cells) return(rowSums((softmax_rows(logits) - truth_mat)^2))
    pred_class <- max.col(logits, ties.method = "first")
    truth_class <- max.col(truth_mat, ties.method = "first")
    mean(pred_class != truth_class)
  } else if (tm$type == "zi_count") {
    # Gate column (lc[1], logit-scale) and magnitude column (lc[2],
    # z-scored log1p) have DIFFERENT mean baselines.  The pre-2026-04-30
    # closure version of this branch used a single
    # `mean_j = mean_baseline_per_col[lc[1]]` for both blend calls, which
    # contaminated the magnitude formula's pure-MEAN corner with the
    # gate's logit value.  Fixed here per the Opus adversarial review of
    # 2026-04-30.  Each column now uses its own column mean.
    mean_gate <- if (safety_floor) mean_baseline_per_col[lc[1]] else NA_real_
    mean_mag <- if (safety_floor) mean_baseline_per_col[lc[2]] else NA_real_
    gate_pred <- fixed_mat[rows, lc[1]] +
      blend1(mu_cal[rows, lc[1]], delta_cal[rows, lc[1]], mean_gate)
    mag_pred <- fixed_mat[rows, lc[2]] +
      blend1(mu_cal[rows, lc[2]], delta_cal[rows, lc[2]], mean_mag)
    p_nz <- expit(gate_pred)
    count_hat <- .zi_size(mag_pred, tm)
    pred_ev <- p_nz * count_hat
    truth_gate <- X_truth_r[rows, lc[1]]
    truth_mag <- X_truth_r[rows, lc[2]]
    truth_ev <- rep(0, length(rows))
    nz <- which(truth_gate > 0.5 & is.finite(truth_mag))
    truth_ev[nz] <- expm1(truth_mag[nz] * tm$sd + tm$mean)
    if (cells) return((log1p(pred_ev) - log1p(truth_ev))^2)
    mean((pred_ev - truth_ev)^2)
  } else {
    Inf
  }
}

# Which rule gives the trait average its weight (safety_floor = TRUE)?
# TRUE: average_weight() below. FALSE: the search of version 0.13.0, brought
# back by options(pigauto.safety_floor_rule = "old").
use_average_weight <- function() {
  !identical(getOption("pigauto.safety_floor_rule"), "old")
}

# ---------------------------------------------------------------------------
# average_weight()
# ---------------------------------------------------------------------------
#
# Weight of the trait average in the fill of one trait (safety_floor = TRUE).
# The model keeps the whole weight unless the average has the smaller mean
# loss on the validation cells. For binary and categorical traits, where a
# wrong move changes whole classes, the difference must also be larger than
# its standard error. Otherwise the weight m minimises
#   sum of losses + (smallest mean loss) * m^2,
# so with few validation cells the fill stays closer to the model.
#
# @param type trait type.
# @param w_model numeric, length 2: weights of baseline and GNN, sum 1.
# @param cell_loss function of a weight vector (baseline, GNN, average) that
#   returns one loss per validation cell.
# @param step grid step for m.
# @return the weight m, between 0 and 1.
average_weight <- function(type, w_model, cell_loss, step = 0.05) {
  m <- seq(0, 1, by = step)
  loss <- lapply(m, function(x) cell_loss(c((1 - x) * w_model, x)))
  n_cells <- length(loss[[1L]])
  risk <- vapply(loss, mean, numeric(1L))
  gain <- loss[[1L]] - loss[[length(m)]]
  need <- if (type %in% c("binary", "categorical")) {
    stats::sd(gain) / sqrt(n_cells)
  } else {
    0
  }
  # (more than rounding: one cell that differs gives a gain equal to its error)
  slack <- 1e-9 * (need + mean(abs(gain)))
  if (!all(is.finite(risk)) || !isTRUE(mean(gain) - need > slack)) return(0)
  m[which.min(n_cells * risk + min(risk) * m^2)]
}

# ---------------------------------------------------------------------------
# calibrate_gates()
# ---------------------------------------------------------------------------
#
# Post-training per-trait gate calibration on a held-out validation set.
#
# Uses a 9-point grid search with a half-A / half-B split-validation
# cross-check to prevent the GNN from degrading traits the BM baseline
# already handles well.  For discrete traits the calibration metric is
# 0-1 loss (not cross-entropy) so the val signal matches the test metric.
#
# The gate is accepted only if the improvement passes BOTH a relative-gain
# floor (cal_min_rel_gain) AND, for discrete traits, an absolute cell-level
# floor (2 correctly-flipped cells on half A, 1 on half B).
#
# @param trait_map        list of trait descriptors from preprocess_traits()
# @param mu_cal           numeric matrix (n_obs × p) — baseline predictions
# @param delta_cal        numeric matrix (n_obs × p) — GNN predictions
# @param fixed_cal        optional numeric matrix (n_obs × p) — fixed-effect
#                         predictions added outside the blend.
# @param safety_floor     logical. TRUE: the baseline/GNN weights are chosen as
#                         with FALSE, then average_weight() decides how much
#                         weight the trait average gets.
# @param X_truth_r        numeric matrix (n_obs × p) — original data with NAs
# @param val_mask_mat     logical matrix (n_obs × p) — TRUE = validation cell
# @param val_mask_conf    logical matrix (n_obs × p) — the cells that intervals
#                         use; the small-sample warnings count these.
# @param bound_se         numeric — the network gets weight only when its gain
#                         over the baseline is more than this many standard errors.
# @param cluster          species of each row, or NULL: rows of one species err together.
# @param gate_grid        numeric vector — candidate gate values (9-pt grid)
# @param gate_cap         numeric scalar — maximum allowed gate value
# @param cal_min_rel_gain numeric — minimum relative improvement (default 0.02)
# @param seed             integer — random seed for half-split (seed + 17L)
# @param latent_names     character vector or NULL — for verbose output
# @param verbose          logical
# @return named numeric vector of length p; values in [0, gate_cap]
calibrate_gates <- function(trait_map, mu_cal, delta_cal,
                            X_truth_r, val_mask_mat,
                            gate_grid, gate_cap,
                            cal_min_rel_gain = 0.02,
                            gate_method = c("single_split", "median_splits",
                                             "cv_folds"),
                            gate_splits_B = 31L,
                            gate_cv_folds = 5L,
                            safety_floor = FALSE,
                            mean_baseline_per_col = NULL,
                            simplex_step = 0.05,
                            min_val_cells = 10L,
                            seed = NULL,
                            latent_names = NULL,
                            verbose = FALSE,
                            fixed_cal = NULL,
                            gnn_trained = TRUE,
                            val_mask_conf = val_mask_mat,
                            own_interval = NULL,
                            bound_se = 0, cluster = NULL) {
  gate_method <- match.arg(gate_method)
  if (gate_method == "cv_folds") {
    if (
      !is.numeric(gate_cv_folds) ||
        length(gate_cv_folds) != 1L ||
        !is.finite(gate_cv_folds) ||
        gate_cv_folds < 2L ||
        gate_cv_folds != as.integer(gate_cv_folds)
    ) {
      stop(
        "'gate_cv_folds' must be a single integer >= 2 when ",
        "gate_method = 'cv_folds'",
        call. = FALSE
      )
    }
    gate_cv_folds <- as.integer(gate_cv_folds)
  }
  add_average <- safety_floor && use_average_weight()
  if (safety_floor) {
    if (is.null(mean_baseline_per_col)) {
      stop(
        "safety_floor = TRUE requires mean_baseline_per_col (numeric, length = ncol(mu_cal))"
      )
    }
    stopifnot(length(mean_baseline_per_col) == ncol(mu_cal))
  }
  # Below, `safety_floor` stands for the three-way search of the old rule.
  if (add_average) safety_floor <- FALSE
  simplex <- if (safety_floor) simplex_grid(step = simplex_step) else NULL
  p <- ncol(mu_cal)
  calibrated_gates <- numeric(p)
  r_cal_bm_vec <- numeric(p)
  r_cal_gnn_vec <- numeric(p)
  r_cal_mean_vec <- numeric(p)
  low_val_traits <- character(0)
  low_val_n <- integer(0)
  conf_unreachable_traits <- character(0)

  for (tm in trait_map) {
    lc <- tm$latent_cols

    # Restrict to validation rows that have finite truth values
    val_cells <- val_mask_mat[, lc[1]]
    if (identical(tm$type, "zi_count")) {
      # Magnitude is NA at observed zeros; keep those rows (gate observed).
      gate_t <- X_truth_r[, lc[1]]
      truth_ok <- !is.na(gate_t) &
        (gate_t < 0.5 | !is.na(X_truth_r[, lc[2]]))
    } else if (length(lc) > 1L) {
      truth_ok <- rowSums(is.na(X_truth_r[, lc, drop = FALSE])) == 0L
    } else {
      truth_ok <- !is.na(X_truth_r[, lc[1]])
    }
    val_cells <- val_cells & truth_ok
    val_row_idx <- which(val_cells)
    n_val <- length(val_row_idx)

    if (n_val == 0) {
      calibrated_gates[lc] <- 0
      r_cal_bm_vec[lc] <- 1 # pure BM fallback
      r_cal_gnn_vec[lc] <- 0
      r_cal_mean_vec[lc] <- 0
      next
    }

    # The warnings below count the cells that the conformal score will use:
    # its own half when the cells are split, and for zi_count only the
    # non-zero (finite magnitude) ones.
    conf_rows <- which(val_mask_conf[, lc[1]] & truth_ok)
    n_conf <- if (identical(tm$type, "zi_count")) {
      sum(!is.na(X_truth_r[conf_rows, lc[2]]))
    } else {
      length(conf_rows)
    }

    n_low <- min(n_conf, n_val)
    # (a class trait has no conformal score, and no gate without a network)
    if (n_low < min_val_cells && (gnn_trained || !tm$type %in% c("binary", "categorical"))) {
      low_val_traits <- c(low_val_traits, sprintf("%s (n=%d)", tm$name, n_low))
      low_val_n <- c(low_val_n, n_low)
    }
    # Independent of min_val_cells: whatever the distribution of the errors,
    # split-conformal intervals can guarantee a coverage of n_val / (n_val + 1)
    # at most, with the largest residual as score. That is below 0.95 with fewer
    # than 19 cells. (The coverage itself can be higher, for example with ties.)
    # Conformal scores are only computed for non-discrete types.
    if (n_conf < 19L && !tm$type %in% c("binary", "categorical")) {
      conf_unreachable_traits <- c(conf_unreachable_traits,
                                   sprintf("%s (n=%d)", tm$name, n_conf))
    }

    # ------------------------------------------------------------------
    # Select the half-A / half-B split(s) used for grid search.
    #
    # "single_split" (default, backward-compat): one deterministic split
    # keyed off `seed + 17L`. Fast; unstable when n_val is small (e.g.
    # 7 val cells -> 3-4 in half_a -> gate picks are essentially random
    # between 0 and the max grid value).
    #
    # "median_splits": repeat the whole grid + half-B-verify procedure
    # for each of `gate_splits_B` random splits, take the MEDIAN gate
    # across the B runs. Shrinks the bimodal-gate flip-flop observed at
    # small n_val without any retraining. Default B = 31 gives a cheap
    # variance reduction and is odd so the median is well-defined.
    #
    # "cv_folds" (2026-04-30, NEW): partition val cells into K=`gate_cv_folds`
    # deterministic non-overlapping folds; each fold becomes the "held-out"
    # set (half_b) while the union of the other K-1 folds is the "training"
    # set (half_a).  Run the grid + half-B-verify procedure K times, take
    # the componentwise MEDIAN of K winning weight vectors as w_final.
    # Compared to median_splits: uses larger half_a per split (4/5 vs 1/2),
    # has non-overlapping splits, and has a standard cross-validation
    # interpretation.  Falls back to single_split when n_val < 2 (CV ill-
    # defined).  Edge: when n_val < gate_cv_folds we cap K_eff = n_val
    # so each fold has at least 1 cell.
    # ------------------------------------------------------------------
    split_seeds <- if (gate_method == "single_split") {
      if (is.null(seed)) list(NULL) else .offset_seed(seed, 17L)
    } else {
      if (is.null(seed)) rep(list(NULL), gate_splits_B) else
        vapply(seq_len(gate_splits_B), function(b) .offset_seed(seed, 16L + b), 1L)
    }

    resolve_best_g_one_split <- function(ss) {
      if (!is.null(ss)) set.seed(ss)
      perm_i <- sample(n_val)
      half_a_i <- val_row_idx[perm_i[seq_len(floor(n_val / 2))]]
      half_b_i <- val_row_idx[perm_i[(floor(n_val / 2) + 1L):n_val]]
      if (length(half_a_i) == 0L || length(half_b_i) == 0L) {
        half_a_i <- val_row_idx
        half_b_i <- val_row_idx
      }
      list(half_a = half_a_i, half_b = half_b_i)
    }

    split_pairs <- if (gate_method != "cv_folds") {
      lapply(split_seeds, resolve_best_g_one_split)
    } else {
      K_eff <- min(gate_cv_folds, n_val)
      if (K_eff < 2L) {
        # CV ill-defined at n_val < 2; fall back to a single split.
        list(resolve_best_g_one_split(if (is.null(seed)) NULL else .offset_seed(seed, 17L)))
      } else {
        if (!is.null(seed)) set.seed(.offset_seed(seed, 17L))
        # rep(seq_len(K_eff), length.out = n_val) gives a balanced fold
        # assignment (within +/- 1 cell across folds); sample() randomises
        # which val_row gets which fold id, fixed by the seed above.
        fold_id <- sample(rep(seq_len(K_eff), length.out = n_val))
        lapply(seq_len(K_eff), function(k) {
          train_local <- val_row_idx[fold_id != k]
          held_out <- val_row_idx[fold_id == k]
          # 2 <= K_eff <= n_val, so every balanced fold and complement is nonempty.
          list(half_a = train_local, half_b = held_out)
        })
      }
    }

    # Helper: mean loss for gate g on a set of row indices, closing over
    # the trait-loop variables (lc, tm, mu_cal, delta_cal, X_truth_r,
    # safety_floor, mean_baseline_per_col) and forwarding to the
    # standalone `compute_corner_loss()` function below.  The closure
    # exists to preserve the original two-arg call signature in the
    # half-A/half-B grid search and post-calibration check.
    cal_mean_loss <- function(g, rows) {
      compute_corner_loss(
        g,
        rows,
        tm,
        mu_cal,
        delta_cal,
        X_truth_r,
        safety_floor = safety_floor,
        mean_baseline_per_col = mean_baseline_per_col,
        fixed_cal = fixed_cal
      )
    }

    # Absolute minimum cell-level improvement floor for discrete traits
    # (relative gains on 0-1 loss are small: a 2% relative gain over 0.35
    # baseline is only ~0.007, easily noise on small val sets).
    is_discrete <- tm$type %in% c("binary", "categorical")

    # Inner: grid search on half_a + half_b verification, returns best weight vector.
    resolve_one_split <- function(ha, hb) {
      min_abs_a <- if (is_discrete) 2 / max(length(ha), 1L) else 0
      min_abs_b <- if (is_discrete) 1 / max(length(hb), 1L) else 0

      # Candidate grid is 3-column: for safety_floor use the simplex,
      # for legacy 1-D use the scalar gate_grid promoted to (1-g, g, 0).
      cand_grid <- if (safety_floor) {
        simplex
      } else {
        matrix(
          c(1 - gate_grid, gate_grid, rep(0, length(gate_grid))),
          ncol = 3L,
          dimnames = list(NULL, c("r_bm", "r_gnn", "r_mean"))
        )
      }

      # "Pure BM" reference: (1,0,0) in simplex form when safety_floor = TRUE;
      # scalar 0 (i.e. g=0, no GNN) in legacy form when safety_floor = FALSE.
      # Both cal_mean_loss calls use the same dispatch path so no recycling occurs.
      ref_w <- if (safety_floor) c(1, 0, 0) else 0
      loss_a_pure_bm <- cal_mean_loss(ref_w, ha)
      best_w <- ref_w
      # Defensive: if loss_a_pure_bm is non-finite (e.g. multi_proportion
      # CLR latents with too few half-A cells for some component), seed
      # best_la with Inf so any finite candidate la beats it.  Same NA-
      # safety pattern as the half-B fix in commit 573decd.  Without
      # this, `la < best_la` errors with "missing value where TRUE/FALSE
      # needed" when best_la is NA.
      best_la <- if (is.finite(loss_a_pure_bm)) loss_a_pure_bm else Inf
      pure_bm_is_finite <- is.finite(loss_a_pure_bm)
      for (ci in seq_len(nrow(cand_grid))) {
        w_try <- cand_grid[ci, ]
        la <- cal_mean_loss(w_try, ha)
        if (!is.finite(la)) {
          next
        }
        if (!safety_floor) {
          # Legacy half-A filter (bit-identical to Task 3): skip candidates
          # that do not beat pure-BM by cal_min_rel_gain AND min_abs_a.
          r_gnn_try <- w_try[2L]
          if (r_gnn_try == 0) {
            next
          }
          # If pure-BM loss is non-finite, the legacy filter cannot
          # evaluate; admit the candidate (the half-B verification step
          # is the safety net).
          if (pure_bm_is_finite) {
            rel <- (loss_a_pure_bm - la) / max(loss_a_pure_bm, 1e-300)
            abs_gain <- loss_a_pure_bm - la
            if (rel < cal_min_rel_gain || abs_gain < min_abs_a) next
          }
        }
        if (la < best_la) {
          best_la <- la
          best_w <- w_try
        }
      }

      # Half-B verification: require the winning w's half-B loss to also
      # beat the pure-BM half-B loss by cal_min_rel_gain (legacy: /2) AND
      # by the discrete absolute cell floor.
      loss_b_pure_bm <- cal_mean_loss(ref_w, hb)
      loss_b_best <- cal_mean_loss(best_w, hb)
      rel_gain_b <- (loss_b_pure_bm - loss_b_best) / max(loss_b_pure_bm, 1e-300)
      abs_gain_b <- loss_b_pure_bm - loss_b_best
      rel_gain_threshold <- if (safety_floor) {
        cal_min_rel_gain
      } else {
        cal_min_rel_gain / 2
      }
      # Defensive: if either half-B loss is NA (e.g. a multi_proportion CLR
      # column with too few cells in half-B for some component), the gain
      # cannot be evaluated.  Treat as "verification failed" -> fall back
      # to the safe reference, preserving the safety guarantee.
      verification_failed <-
        !is.finite(rel_gain_b) ||
        rel_gain_b < rel_gain_threshold ||
        (is_discrete && (!is.finite(abs_gain_b) || abs_gain_b < min_abs_b))
      if (verification_failed) {
        # Revert to best safe fallback.  When safety_floor = TRUE the pure-mean
        # point (0,0,1) is always a valid option — pick whichever of BM and mean
        # is better on half-B so the safety guarantee is preserved.
        if (safety_floor) {
          mean_ref_w <- c(0, 0, 1)
          loss_b_mean <- cal_mean_loss(mean_ref_w, hb)
          # If either loss is NA, prefer the BM ref (safer than mean
          # for continuous-like latents); otherwise pick whichever is
          # smaller on half-B.
          best_w <- if (is.finite(loss_b_mean) && is.finite(loss_b_pure_bm)) {
            if (loss_b_mean <= loss_b_pure_bm) mean_ref_w else ref_w
          } else {
            ref_w
          }
        } else {
          best_w <- ref_w
        }
      }

      # Always return a length-3 vector so vapply(., numeric(3L)) works uniformly.
      if (length(best_w) == 1L) c(1 - best_w, best_w, 0) else best_w
    }

    best_w_across_splits <- vapply(
      split_pairs,
      function(pair) {
        resolve_one_split(pair$half_a, pair$half_b)
      },
      numeric(3L)
    ) # 3 rows x B cols
    w_final <- apply(best_w_across_splits, 1L, stats::median)
    # Guard against degenerate median = c(0, 0, 0), which can occur when
    # adversarial splits alternate between corners (e.g. >50% of splits pick
    # (1,0,0), >50% pick (0,0,1), and each coordinate's median is 0). Pure-mean
    # (0,0,1) is the safe fallback matching the invariant guarantee.
    if (!is.finite(sum(w_final)) || sum(w_final) < 1e-10) {
      w_final <- if (safety_floor) c(0, 0, 1) else c(1, 0, 0)
    } else {
      w_final <- w_final / sum(w_final) # renormalise (medians don't preserve sum)
    }

    # ---- Post-calibration full-val invariant check ------------------
    # Single dispatcher (refactored 2026-04-30 per Opus adversarial
    # review #5; unified both-corners check 2026-08-15 per issue #157).
    # All families route through the shared `compute_corner_loss()`
    # helper via the `cal_mean_loss` closure.  The asymmetry between
    # trait families is captured in a per-family POLICY:
    #
    #   continuous family (continuous / count / ordinal / proportion):
    #     override if blend loses to pure-MEAN on the full val set
    #     (strict at float tolerance), OR loses to pure-BM by MORE
    #     than a relative margin (cal_min_rel_gain / 2, default 1%).
    #     The margin exists because a STRICT pure-BM check is too
    #     sensitive to sampling noise at typical val sizes — in the
    #     2026-04-29 AVONET Mass over-correction (commit 1ac34b1)
    #     blend's val MSE was numerically equal to pure-BM's on a
    #     450-cell val set yet blend was meaningfully better on test.
    #     Issue #157 is the opposite regime: a gate accepted from
    #     half-set comparisons (or a half-B fallback corner) can be
    #     MATERIALLY worse than pure BM on the full val set (+2.1%
    #     measured), and pre-#157 no check caught it for this family.
    #     The margin separates the regimes: near-ties survive, material
    #     losses close the gate.
    #
    #   discrete family (binary / categorical / zi_count):
    #     override if blend loses to EITHER pure-BM or pure-MEAN on the
    #     full val set, strict at float tolerance.  Discrete 0-1 /
    #     argmax losses are step functions on a small set, so the
    #     strict-tie comparison is well-conditioned even at typical
    #     val sizes (val→test extrapolation noise survives, but is at
    #     most a few cell-flips per trait).
    #
    #   Override target (both families): whichever pure corner has
    #   lower full-val loss; BM wins ties over MEAN (`lm_bm <= lm_mean`).
    #
    #   multi_proportion: skipped entirely.  cal_mean_loss returns Inf
    #     under safety_floor = TRUE for this type by design (no
    #     per-component mean vector); the legacy gate-naturally-closes
    #     path produces pigauto = baseline at every signal level.
    #
    # Tie semantics (lb ≤ corner + 1e-12, or within the continuous
    # margin): blend wins.  The `1e-12` is a numerical floor against
    # floating-point drift, not a meaningful tolerance — typical loss
    # scales (0.07 for 0-1 discrete, 0.3 for z-scored MSE, ~1000 for
    # zi_count count^2 MSE) are all >> 1e-12.  This enforces the
    # invariant on the PRE-REFINE calibration surface (fixed delta_cal,
    # val/test cells hidden).  A second, identical margin floor runs in
    # `fit_pigauto()` on the POST-refine calibrated surface (the one
    # `predict()` delivers) after the conformal re-refine — see the
    # "Post-refine delivered-surface floor (issue #157)" block there.
    # The Task 12 invariant test evaluates on the calibration-matched
    # surface (`.mask_observed_idx`, issue #157) and keeps its `* 1.05`
    # slack for residual refine drift.
    clear_gain <- function(bm_corner) {
      cell_loss <- function(g) {
        vapply(val_row_idx, function(i) {
          row <- function(m) if (is.null(m)) NULL else m[i, , drop = FALSE]
          compute_corner_loss(g, 1L, tm, row(mu_cal), row(delta_cal),
                              row(X_truth_r), safety_floor = safety_floor,
                              mean_baseline_per_col = mean_baseline_per_col,
                              fixed_cal = row(fixed_cal))
        }, numeric(1L))
      }
      gain <- cell_loss(bm_corner) - cell_loss(if (safety_floor) w_final else w_final[2L])
      # Rows of one species err together.
      by_species <- rowsum(gain - mean(gain),
                           (cluster %||% seq_len(nrow(mu_cal)))[val_row_idx])
      isTRUE(mean(gain) > bound_se * sqrt(sum(by_species^2)) / length(gain))
    }
    is_continuous_family <-
      tm$type %in% c("continuous", "count", "ordinal", "proportion")
    is_discrete_family <-
      tm$type %in% c("binary", "categorical", "zi_count")
    if (
      length(val_row_idx) > 0L &&
        (is_continuous_family || is_discrete_family) &&
        # multi_proportion has tm$type "multi_proportion" and falls
        # outside both family flags, so it is skipped.
        TRUE
    ) {
      coerce_loss <- function(x) if (is.finite(x)) x else Inf
      lb <- coerce_loss(cal_mean_loss(w_final, val_row_idx))
      lm_mean <- if (safety_floor) {
        coerce_loss(cal_mean_loss(c(0, 0, 1), val_row_idx))
      } else {
        Inf
      }
      tol <- 1e-12

      # BM is always a valid corner; MEAN only when safety_floor = TRUE
      # (legacy path's `cal_mean_loss` is undefined for the (0,0,1)
      # gate).
      bm_corner <- if (safety_floor) c(1, 0, 0) else 0
      lm_bm <- coerce_loss(cal_mean_loss(bm_corner, val_row_idx))
      tol <- tol * min(1, lm_bm)
      # Continuous-family BM comparison is margin-based (see POLICY
      # above, issue #157); discrete stays strict at float tolerance.
      bm_threshold <- if (is_continuous_family) {
        lm_bm * (1 + cal_min_rel_gain / 2)
      } else {
        lm_bm + tol
      }
      if (lb > bm_threshold || lb > lm_mean + tol) {
        # On ties, BM wins via `<=`.
        w_final <- if (lm_bm <= lm_mean) c(1, 0, 0) else c(0, 0, 1)
      }
      # Open only when the gain over the baseline is larger than `bound_se`
      # standard errors. A few cells can favour a poor network by chance.
      if (bound_se > 0 && w_final[2L] > 0 && !clear_gain(bm_corner)) {
        w_final <- if (lm_bm <= lm_mean) c(1, 0, 0) else c(0, 0, 1)
      }
      # Present rule: the average enters only here. The comparisons with
      # pure-MEAN above belong to the old rule.
      if (add_average) {
        m <- average_weight(tm$type, w_final[1:2], function(w) {
          compute_corner_loss(
            w, val_row_idx, tm, mu_cal, delta_cal, X_truth_r,
            safety_floor = TRUE,
            mean_baseline_per_col = mean_baseline_per_col,
            fixed_cal = fixed_cal, cells = TRUE
          )
        }, step = simplex_step)
        w_final <- c((1 - m) * w_final[1:2], m)
      }
    }

    # Compositions stay at the pure baseline with safety_floor = TRUE.
    # Without it the same rule as above: a clear gain, or no network.
    if (identical(tm$type, "multi_proportion") && !safety_floor && bound_se > 0 &&
        length(val_row_idx) && w_final[2L] > 0 && !clear_gain(0)) w_final <- c(1, 0, 0)
    if (add_average && tm$type == "multi_proportion") w_final <- c(1, 0, 0)

    calibrated_gates[lc] <- w_final[2] # legacy scalar = r_gnn
    r_cal_bm_vec[lc] <- w_final[1]
    r_cal_gnn_vec[lc] <- w_final[2]
    r_cal_mean_vec[lc] <- w_final[3]
  }

  if (verbose && !gnn_trained) {
    message("Calibrated gates: none. gnn = FALSE: no neural network was trained, ",
            "so there are no network weights to show.")
  } else if (verbose) {
    gate_summary <- round(calibrated_gates, 3)
    names(gate_summary) <- if (!is.null(latent_names)) {
      latent_names
    } else {
      paste0("col", seq_len(p))
    }
    message(
      "Calibrated gates: ",
      paste(names(gate_summary), gate_summary, sep = "=", collapse = ", ")
    )
    message("A gate is the weight of the neural network for one column of the ",
            "prepared data.")
    if (all(calibrated_gates == 0, na.rm = TRUE)) {
      message("All gates are 0, so the gated GNN component has zero weight. ",
              if (!is.null(fixed_cal)) {
                "The learned linear covariate term can still contribute. "
              },
              "This is not an error.")
    }
  }

  # Small-val warning: if any trait had fewer than `min_val_cells`
  # validation cells, the gate calibration AND the conformal score will
  # be noisy for that trait. Users see under-/over-coverage in that
  # regime; surface this up-front so they know to (a) increase the
  # fraction of held-out data, (b) use gate_method = "median_splits" +
  # conformal_method = "bootstrap" to smooth the per-split variance,
  # or (c) accept that intervals are approximate.
  # (not about traits whose gaps all have an interval of their own: `own_interval`
  # names them, given the weights)
  if (!is.null(own_interval)) {
    own <- own_interval(r_cal_bm_vec, r_cal_mean_vec)
    # (a composition gets no interval)
    if (length(own)) own <- c(own, vapply(Filter(function(tm) tm$type == "multi_proportion", trait_map), `[[`, "", "name"))
    low_val_traits <- low_val_traits[!sub(" \\(n=[0-9]+\\)$", "", low_val_traits) %in% own]
    conf_unreachable_traits <-
      conf_unreachable_traits[!sub(" \\(n=[0-9]+\\)$", "", conf_unreachable_traits) %in% own]
  }
  # With no validation cells at all (`missing_frac = 0`) no interval was asked for.
  if (any(val_mask_conf) &&
      (length(low_val_traits) > 0L || length(conf_unreachable_traits) > 0L)) {
    warning(
      if (length(low_val_traits) > 0L) {
        paste0(
          "Small validation set for ", length(low_val_traits),
          " trait(s): ", paste(low_val_traits, collapse = ", "),
          if (gnn_trained) ". Calibrated gates, and conformal scores of numeric and ordered traits," else
            ". Conformal scores", " will be noisy for these trait(s). "
        )
      } else {
        ""
      },
      if (length(conf_unreachable_traits) > 0L) {
        paste0(
          "95% coverage of the split-conformal intervals cannot be guaranteed for ",
          length(conf_unreachable_traits), " trait(s) with fewer than 19 ",
          "validation cells (", paste(conf_unreachable_traits,
                                      collapse = ", "),
          "): with n cells the guarantee is n / (n + 1) at most. "
        )
      } else {
        ""
      },
      "See `?fit_pigauto` under 'Calibration at small n' for ",
      "smoothing options.",
      call. = FALSE
    )
  }

  if (!is.null(latent_names)) {
    if (length(latent_names) == length(calibrated_gates)) {
      names(calibrated_gates) <- latent_names
    }
    if (length(latent_names) == length(r_cal_bm_vec)) {
      names(r_cal_bm_vec) <- latent_names
      names(r_cal_gnn_vec) <- latent_names
      names(r_cal_mean_vec) <- latent_names
    }
  }
  list(
    r_cal_bm = r_cal_bm_vec,
    r_cal_gnn = r_cal_gnn_vec,
    r_cal_mean = r_cal_mean_vec
  )
}

# ---------------------------------------------------------------------------
# compute_conformal_scores()
# ---------------------------------------------------------------------------
#
# Compute per-trait conformal prediction scores from validation residuals.
#
# Produces the (1 - alpha) conformal quantile of |truth - pred| on held-out
# validation cells for continuous, count, ordinal, proportion, and zi_count
# (magnitude / log1p-z column only; the gate is discrete). Used at prediction
# time to construct marginal conformal intervals and as the MI draw width.
#
# Three estimators are supported:
#
# - `"split"` (default, backward compat): the classical Vovk conformal
#   quantile at level `ceil((1 - alpha)(n + 1))/n` on the val residuals.
#   Fast, exact finite-sample coverage guarantee under exchangeability,
#   but extremely noisy when `n_val` is small (~10 cells): at `n_val = 7`
#   the estimator is essentially `max(residuals)`, and a single seed
#   reshuffle can move it by an order of magnitude.
#
# - `"bootstrap"` (new): compute `B` bootstrap resamples of the val
#   residuals, take the split-conformal quantile on each resample, then
#   average (mean). This reduces the score's Monte-Carlo variance ~√B×
#   at the cost of a single `B`-sample loop per trait.  It loses the
#   exact exchangeability guarantee from split conformal but stays in the
#   same asymptotic regime.  Recommended when `n_val` per trait is < 30.
#
# - `"mondrian"` (B2, 2026-08-16): stratified conformal that conditions on
#   phylogenetic sampling locality, fixing the exchangeability failure
#   documented in `docs/dev-log/2026-08-16-mechanism-coverage-results.md`
#   (split conformal calibrates on the observed complement, which is
#   systematically closer to other observed cells than genuinely-missing
#   cells are -- worst under clade-structured (MAR_phylo) missingness).
#   For each val cell, a locality statistic is the mean cophenetic
#   distance to its 5 nearest species with an OBSERVED (non-NA,
#   non-split-masked) value for that trait (`obs_mask_mat`, `D_sq`). Val
#   cells are split into two strata at the median locality and a
#   split-conformal quantile is computed within each stratum at the same
#   adjusted level. If either stratum has fewer than 19 residuals (the coverage-ceiling minimum), the
#   trait falls back to the global `"split"` score (recorded in the
#   `"mondrian"` attribute's `fallback` flag). Per-trait near/far scores
#   and the stratification threshold are returned via
#   `attr(., "mondrian")`; the base named-vector value stays the global
#   split score so callers that ignore the attribute keep a sane single
#   number. Single-obs only -- see the `multi_obs` guard in
#   `fit_pigauto()`.
#
# @param trait_map         list of trait descriptors
# @param calibrated_gates  named numeric vector (length p), legacy GNN gate
#                           used when three-way calibration weights are NULL.
# @param mu_cal            numeric matrix (n × p) — baseline predictions
# @param delta_cal         numeric matrix (n × p) — GNN predictions
# @param r_cal_bm          optional numeric vector (length p), BM weights.
# @param r_cal_gnn         optional numeric vector (length p), GNN weights.
# @param r_cal_mean        optional numeric vector (length p), MEAN weights.
# @param mean_baseline_per_col optional numeric vector (length p), MEAN corner.
# @param fixed_cal         optional numeric matrix (n × p), direct
#                          fixed-effect predictions added outside the blend.
# @param X_truth_r         numeric matrix (n × p) — truth with NAs
# @param val_mask_mat      logical matrix (n × p) — TRUE = validation cell
# @param alpha             numeric — miscoverage level; default 0.05 (→ 95%)
# @param method            `"split"`, `"bootstrap"`, or `"mondrian"`
# @param bootstrap_B       integer — bootstrap resamples when `method = "bootstrap"`
# @param D_sq              numeric matrix (n_species × n_species), squared
#                          cophenetic distances (`build_phylo_graph()$D_sq`).
#                          Required when `method = "mondrian"`.
# @param obs_mask_mat      logical matrix (n × p) — TRUE = observed AND used
#                          for training (i.e. not held out for val/test).
#                          Required when `method = "mondrian"`.
# @param k_locality         integer — nearest-observed-species count for the
#                          Mondrian locality statistic (default 5).
# @param verbose           logical
# @return named numeric vector; NA for binary/categorical or empty val sets.
#   zi_count scores are on the magnitude (log1p-z) latent, not E[X]. When
#   `method = "mondrian"`, carries an additional `"mondrian"` attribute
#   (see above).
compute_conformal_scores <- function(
  trait_map,
  calibrated_gates,
  mu_cal,
  delta_cal,
  X_truth_r,
  val_mask_mat,
  alpha = 0.05,
  method = c("split", "bootstrap", "mondrian"),
  bootstrap_B = 500L,
  D_sq = NULL,
  obs_mask_mat = NULL,
  k_locality = 5L,
  verbose = FALSE,
  r_cal_bm = NULL,
  r_cal_gnn = NULL,
  r_cal_mean = NULL,
  mean_baseline_per_col = NULL,
  fixed_cal = NULL
) {
  method <- match.arg(method)
  if (method == "mondrian" && (is.null(D_sq) || is.null(obs_mask_mat))) {
    stop(
      "`D_sq` and `obs_mask_mat` are required when method = \"mondrian\".",
      call. = FALSE
    )
  }
  p <- ncol(mu_cal)
  n <- nrow(mu_cal)

  if (!identical(dim(delta_cal), dim(mu_cal))) {
    stop(
      "`delta_cal` must have the same dimensions as `mu_cal`.",
      call. = FALSE
    )
  }
  if (!identical(dim(X_truth_r), dim(mu_cal))) {
    stop(
      "`X_truth_r` must have the same dimensions as `mu_cal`.",
      call. = FALSE
    )
  }
  if (!identical(dim(val_mask_mat), dim(mu_cal))) {
    stop(
      "`val_mask_mat` must have the same dimensions as `mu_cal`.",
      call. = FALSE
    )
  }

  fixed_mat <- .fixed_part(fixed_cal, mu_cal)

  if (!is.null(r_cal_bm) && !is.null(r_cal_gnn) && !is.null(r_cal_mean)) {
    w_bm <- as.numeric(r_cal_bm)
    w_gnn <- as.numeric(r_cal_gnn)
    w_mean <- as.numeric(r_cal_mean)
  } else {
    w_gnn <- as.numeric(calibrated_gates)
    w_bm <- 1 - w_gnn
    w_mean <- rep(0, p)
  }
  mean_vec <- if (is.null(mean_baseline_per_col)) {
    rep(0, p)
  } else {
    as.numeric(mean_baseline_per_col)
  }
  if (
    length(w_bm) != p ||
      length(w_gnn) != p ||
      length(w_mean) != p ||
      length(mean_vec) != p
  ) {
    stop(
      "Calibration weights and means must have length ncol(`mu_cal`).",
      call. = FALSE
    )
  }

  # Blended predictions using the same calibrated weights used by predict().
  pred_cal <- matrix(0, n, p)
  for (j in seq_len(p)) {
    pred_cal[, j] <- fixed_mat[, j] +
      w_bm[j] * mu_cal[, j] +
      (if (w_gnn[j] == 0) 0 else w_gnn[j] * delta_cal[, j]) +
      w_mean[j] * mean_vec[j]
  }

  conformal_scores <- rep(NA_real_, length(trait_map))
  names(conformal_scores) <- vapply(trait_map, "[[", character(1), "name")
  mondrian_info <- if (method == "mondrian") list() else NULL

  for (tm in trait_map) {
    if (
      !(tm$type %in%
        c("continuous", "count", "ordinal", "proportion", "zi_count"))
    ) {
      next
    }
    lc <- tm$latent_cols
    # zi_count: score the magnitude (log1p-z) column, not the Bernoulli gate
    # and not decoded E[X]. Zeros leave mag NA, so val cells are non-zeros.
    score_col <- if (identical(tm$type, "zi_count")) lc[2L] else lc[1L]
    val_cells <- val_mask_mat[, score_col]
    if (sum(val_cells) == 0) {
      next
    }

    # species_idx tracks row indices in step with `residuals` so the
    # Mondrian branch can look up per-cell locality after the finite
    # filter below.
    species_idx <- which(val_cells)
    residuals <- abs(
      X_truth_r[species_idx, score_col] -
        pred_cal[species_idx, score_col]
    )
    finite <- is.finite(residuals)
    residuals <- residuals[finite]
    species_idx <- species_idx[finite]
    n_val <- length(residuals)
    if (n_val == 0L) {
      next
    }

    if (method == "split") {
      conformal_scores[tm$name] <- conformal_rank_score(residuals, 1 - alpha)
    } else if (method == "bootstrap") {
      # bootstrap: average the split score over B resamples
      B <- as.integer(bootstrap_B)
      qs <- vapply(
        seq_len(B),
        function(b) {
          idx <- sample.int(n_val, n_val, replace = TRUE)
          conformal_rank_score(residuals[idx], 1 - alpha)
        },
        numeric(1)
      )
      conformal_scores[tm$name] <- mean(qs, na.rm = TRUE)
    } else {
      # mondrian: global (split) score is always computed first, both as
      # the base named-vector value and as the fallback score.
      global_score <- conformal_rank_score(residuals, 1 - alpha)
      conformal_scores[tm$name] <- global_score

      obs_idx <- which(obs_mask_mat[, score_col])
      fallback <- length(obs_idx) == 0L
      n_near <- NA_integer_  # realised stratum sizes; kept on fallback
      n_far  <- NA_integer_
      near_score <- global_score
      far_score  <- global_score
      threshold  <- NA_real_
      n_near <- NA_integer_
      n_far  <- NA_integer_

      if (!fallback) {
        locality <- mondrian_locality(D_sq, obs_idx, species_idx,
                                      k = k_locality)
        loc_ok <- is.finite(locality)
        if (sum(loc_ok) == 0L) {
          fallback <- TRUE
        } else {
          threshold <- stats::median(locality[loc_ok])
          near <- loc_ok & (locality <= threshold)
          far  <- loc_ok & (locality > threshold)
          n_near <- sum(near)
          n_far  <- sum(far)
          # Each stratum needs >= 19 residuals or its own achievable
          # coverage ceiling n_s/(n_s+1) sits below 0.95 -- the same
          # arithmetic as the small-validation warning. Measured on the
          # 2026-08-16 mech_cov_mondrian verification: with ~13-cell
          # strata (n=300, ~26 val cells/trait) MCAR coverage landed at
          # exactly the 13/14 = 0.929 ceiling. Below 19 per stratum,
          # stratifying is guaranteed to undercover, so fall back to the
          # global split score.
          if (n_near < 19L || n_far < 19L) {
            fallback <- TRUE
          } else {
            near_score <- conformal_rank_score(residuals[near], 1 - alpha)
            far_score  <- conformal_rank_score(residuals[far], 1 - alpha)
          }
        }
      }

      if (fallback) {
        near_score <- global_score
        far_score  <- global_score
        threshold  <- NA_real_
      }

      if (verbose && fallback) {
        message(sprintf(
          "Mondrian conformal fallback for trait '%s': n_near=%s, n_far=%s (floor 19)",
          tm$name,
          if (is.na(n_near)) "NA" else n_near,
          if (is.na(n_far)) "NA" else n_far
        ))
      }

      mondrian_info[[tm$name]] <- list(
        near_score = near_score,
        far_score  = far_score,
        threshold  = threshold,
        fallback   = fallback,
        n_val      = n_val,
        n_near     = n_near,
        n_far      = n_far
      )
    }
  }

  if (verbose) {
    cs_print <- round(conformal_scores[!is.na(conformal_scores)], 4)
    message(sprintf(
      "Conformal scores (latent scale, method=%s): %s. They set the width of the 95%% intervals where a gap has none of its own.",
      method,
      paste(names(cs_print), cs_print, sep = "=", collapse = ", ")
    ))
  }

  if (method == "mondrian") {
    attr(conformal_scores, "mondrian") <- mondrian_info
  }

  conformal_scores
}

# Split-conformal score: the absolute residual of rank ceiling((n + 1) * level),
# or the largest one when n is too small for that rank. The tolerance keeps
# floating-point error from moving a whole rank up by one.
conformal_rank_score <- function(residuals, level) {
  n <- length(residuals)
  sort(residuals)[min(ceiling((n + 1) * level - 1e-8), n)]
}

# Mean cophenetic distance from each target species to its `k` nearest
# OBSERVED species (excluding self). Used by the `"mondrian"` conformal
# method to condition calibration on phylogenetic sampling locality.
#
# @param D_sq        numeric matrix (n_species × n_species), squared
#                    cophenetic distances (`build_phylo_graph()$D_sq`).
# @param obs_idx     integer vector of species row/col indices treated as
#                    "observed" (the calibration donor pool) for one trait.
# @param target_idx  integer vector of species indices to compute locality
#                    for.
# @param k           integer, number of nearest observed species averaged
#                    (default 5). Uses all available when fewer than `k`.
# @return numeric vector, same length as `target_idx`; `NA_real_` for a
#   target with no eligible (non-self) observed species.
# @noRd
mondrian_locality <- function(D_sq, obs_idx, target_idx, k = 5L) {
  obs_idx    <- as.integer(obs_idx)
  target_idx <- as.integer(target_idx)
  n_t <- length(target_idx)
  out <- rep(NA_real_, n_t)
  if (n_t == 0L || length(obs_idx) == 0L) {
    return(out)
  }
  dist_sub <- sqrt(D_sq[target_idx, obs_idx, drop = FALSE])
  for (i in seq_len(n_t)) {
    d <- dist_sub[i, ]
    self_pos <- which(obs_idx == target_idx[i])
    if (length(self_pos) > 0L) {
      d <- d[-self_pos]
    }
    if (length(d) == 0L) {
      next
    }
    kk <- min(as.integer(k), length(d))
    out[i] <- mean(sort(d)[seq_len(kk)])
  }
  # Equal distances summed along different branches differ in the last digits.
  signif(out, 10)
}

# ---------------------------------------------------------------------------
# mask_heldout_with_baseline() / pigauto_refine_forward()
# ---------------------------------------------------------------------------
#
# Train/cal/predict symmetry helpers (B1 / B3, 2026-08-07).
# Held-out val/test cells must not appear as truth in the DAE input during
# training or calibration. Iterative refine at calibration must use the same
# refine_steps count that predict() will use.

#' Replace held-out latent cells with the baseline prediction.
#'
#' @param X_fill numeric matrix (n × p), NA-filled with baseline already
#' @param MU numeric matrix (n × p), baseline predictions
#' @param hold_idx integer vector of linear (column-major) indices to mask,
#'   typically `c(splits$val_idx, splits$test_idx)`. May be empty.
#' @return numeric matrix same dim as `X_fill`
#' @noRd
mask_heldout_with_baseline <- function(X_fill, MU, hold_idx) {
  out <- X_fill
  if (length(hold_idx) > 0L) {
    out[hold_idx] <- MU[hold_idx]
  }
  out
}

#' Iterative GNN forward with pinned observed cells.
#'
#' Used by gate calibration (and tests) so the delta surface matches the
#' multi-step refine path in `predict.pigauto_fit()`.
#'
#' @param blend `"learned_rs"` uses the model's sigmoid gates; `"calibrated"`
#'   uses the supplied `t_w_*` tensors (must all be non-NULL).
#' @param pin_mask logical/bool torch tensor (n × p) or NULL. When set,
#'   those cells are reset to `X_init` after every step.
#' @return list with `out` (last model output), `pred` (last blend), `delta_mat`,
#'   `fixed_mat` (matrix or NULL)
#' @noRd
# A closed gate contributes zero even when the unused neural output is NaN.
weighted_gnn_delta <- function(weight, delta) {
  weight * torch::torch_where(weight == 0, torch::torch_zeros_like(delta), delta)
}

pigauto_refine_forward <- function(
  model,
  X_init,
  t_coords,
  t_adj,
  t_obs_to_sp,
  t_D_sq,
  t_MU,
  t_covariates,
  pin_mask,
  refine_steps,
  device,
  blend = c("learned_rs", "calibrated"),
  t_w_bm = NULL,
  t_w_gnn = NULL,
  t_w_mean = NULL,
  t_mean_baseline = NULL
) {
  blend <- match.arg(blend)
  refine_steps <- as.integer(refine_steps)
  if (refine_steps < 1L) {
    stop("refine_steps must be >= 1", call. = FALSE)
  }
  if (identical(blend, "calibrated")) {
    if (
      is.null(t_w_bm) ||
        is.null(t_w_gnn) ||
        is.null(t_w_mean) ||
        is.null(t_mean_baseline)
    ) {
      stop(
        "calibrated blend requires t_w_bm, t_w_gnn, t_w_mean, ",
        "t_mean_baseline",
        call. = FALSE
      )
    }
  }

  # The column networks never read a hidden cell: one step is the fixed point.
  if (inherits(model, "ColumnNetEnsemble")) refine_steps <- 1L
  X_iter <- X_init$clone()
  out <- NULL
  pred <- NULL
  n <- X_init$size(1)
  torch::with_no_grad({
    for (step in seq_len(refine_steps)) {
      mask_ind0 <- torch::torch_zeros(c(n, 1L), device = device)
      covs0 <- make_covs_tensor(t_MU, mask_ind0, t_covariates)
      out <- model(X_iter, t_coords, covs0, t_adj, t_obs_to_sp, D_sq = t_D_sq,
                   visible = pin_mask)
      if (identical(blend, "learned_rs")) {
        pred <- (1 - out$rs) * t_MU + weighted_gnn_delta(out$rs, out$delta)
      } else {
        pred <- t_w_bm * t_MU + weighted_gnn_delta(t_w_gnn, out$delta) + t_w_mean * t_mean_baseline
      }
      if (!is.null(out$fixed_effects)) {
        pred <- pred + out$fixed_effects
      }
      if (!isTRUE(as.logical(torch::torch_isfinite(pred)$all()$item()))) {
        stop_nonfinite_output(
          device,
          "GNN refinement produced non-finite output; try a lower learning rate (`lr`).")
      }
      if (!is.null(pin_mask)) {
        X_iter <- torch::torch_where(pin_mask, X_init, pred)
      } else {
        X_iter <- pred
      }
    }
  })

  fixed_mat <- if (!is.null(out$fixed_effects)) {
    as.matrix(out$fixed_effects$cpu())
  } else {
    NULL
  }
  list(
    out = out,
    pred = pred,
    delta_mat = as.matrix(out$delta$cpu()),
    fixed_mat = fixed_mat
  )
}

#' Out-of-fold baseline means for the measured cells
#'
#' A baseline mean equals the measured value at every cell the baseline was
#' fitted to. A network trained on such means learns that the baseline is
#' already right. Here each measured cell gets the mean from
#' a baseline fitted without its fold, as for the missing cells the network has
#' to fill. Other cells keep `baseline$mu`. Works with any baseline
#' `.fit_baseline_dispatch()` makes.
#'
#' The fold goes in as test cells, never as validation cells: a baseline may
#' choose between methods by its error on validation cells. Without them an
#' ordered trait takes the method that also makes the final fills.
#'
#' With `train_on_test`, set by `impute()`, the test cells of `splits` take part
#' like any other measured cell, because they help to fill the gaps. Each is
#' predicted without its own fold. Otherwise no fit sees any test cell: with whole
#' species or clades held out, one hidden trait of a species must not help to
#' predict another.
#'
#' @param train_on_test Logical, see above.
#' @param ... Passed to `.fit_baseline_dispatch()`.
#' @return Matrix like `baseline$mu`, at row level (n_obs x p). Attribute
#'   `fold` gives the fold of each measured cell (NA elsewhere).
#' @noRd
.crossfit_baseline_mu <- function(data, tree, baseline, splits, folds = 5L,
                                  seed = NULL, train_on_test = FALSE, ...) {
  if (!is.null(seed)) {
    withr::local_preserve_seed()
    set.seed(.offset_seed(seed, 200000L))
  }
  rows <- data$obs_to_species %||% seq_len(nrow(data$X_scaled))
  # With several rows per species the joint model also gives the part of each
  # row that its own covariates and other traits explain. The fills contain it.
  at_rows <- function(b) {
    mu <- b$mu[rows, , drop = FALSE]
    if (is.null(b$row_shift)) mu else mu + b$row_shift
  }
  mu <- at_rows(baseline)
  rownames(mu) <- NULL
  se <- baseline$se[rows, , drop = FALSE]
  n <- nrow(mu)
  trait_map <- data$trait_map %||%
    lapply(seq_len(ncol(mu)), function(j) list(latent_cols = j))
  measured <- !is.na(data$X_scaled)
  unseen <- if (!train_on_test) as.integer(splits$test_idx)
  measured[unseen] <- FALSE
  fold <- .column_folds(measured, trait_map, folds)
  for (k in seq_len(folds)) {
    out <- which(fold == k)
    if (!length(out)) next
    fold_fit <- suppressMessages(.muffle_covariate_routes(.fit_baseline_dispatch(
      data, tree,
      splits = utils::modifyList(as.list(splits),
                                 list(val_idx = integer(0), test_idx = c(out, unseen))),
      predict_route = if (!is.null(data$trait_map)) baseline$predict_method_by_trait,
      seed = seed, earlier = baseline, final = FALSE,
      covariances = baseline$joint_latent[c("Sigma_phy", "Sigma_res", "step_order")], ...)))
    mu[out] <- at_rows(fold_fit)[out]
    se[out] <- fold_fit$se[rows, , drop = FALSE][out]
  }
  attr(mu, "fold") <- fold
  attr(mu, "se") <- se          # (of the fit that did not see the cell)
  mu
}

# Width of an interval for each gap of a trait that the network helps to fill:
# `q` times the SE of the joint model for that gap. `q` is the conformal
# quantile of |residual| / SE over the calibration cells, residual and SE both
# from fits without the cell. An SE below a tenth of its usual size counts as
# that much, for cells and gaps alike. NA with fewer than 20 cells.
.conformal_per_se <- function(trait_map, residual, se, cells, path) {
  out <- matrix(NA_real_, 2L, length(trait_map), dimnames = list(
    c("q", "least"), vapply(trait_map, `[[`, "", "name")))
  for (k in seq_along(trait_map)) {
    tm <- trait_map[[k]]
    if (!tm$type %in% c("continuous", "count", "ordinal", "proportion", "zi_count") ||
        !identical(unname(path[tm$name]), "two_part")) next
    j <- rev(tm$latent_cols)[1L]
    i <- which(cells[, j] & is.finite(residual[, j]) & is.finite(se[, j]) & se[, j] > 0)
    if (length(i) < 20L) next
    least <- 0.1 * stats::median(se[i, j])
    out[, k] <- c(conformal_rank_score(abs(residual[i, j]) / pmax(se[i, j], least), 0.95), least)
  }
  out
}

#' Traits sorted by name
#'
#' Random starts, folds and held-out cells follow the order of the columns. The
#' column networks work in this order, so that the order of the data does not
#' change their fills.
#'
#' @return List: `latent`, the latent columns in sorted order, and `trait_map`,
#'   sorted, with `latent_cols` counted in that order.
#' @noRd
.traits_by_name <- function(trait_map) {
  names <- vapply(trait_map, function(tm) tm$name %||% "", character(1L))
  trait_map <- trait_map[order(names, method = "radix")]
  latent <- unlist(lapply(trait_map, `[[`, "latent_cols"))
  trait_map <- lapply(trait_map, function(tm) {
    tm$latent_cols <- match(tm$latent_cols, latent)
    tm
  })
  list(latent = as.integer(latent), trait_map = trait_map)
}

#' `make_missing_splits()` with the traits sorted by name
#' @noRd
.make_splits_by_name <- function(X, trait_map, ...) {
  sorted <- .traits_by_name(trait_map)
  n <- nrow(X)
  splits <- make_missing_splits(X[, sorted$latent, drop = FALSE],
                                trait_map = sorted$trait_map, ...)
  back <- function(idx, to) {
    as.integer((to[(idx - 1L) %/% n + 1L] - 1L) * n + (idx - 1L) %% n + 1L)
  }
  traits <- order(vapply(trait_map, `[[`, character(1L), "name"), method = "radix")
  for (s in c("val_idx", "test_idx")) {
    splits[[s]] <- back(splits[[s]], sorted$latent)
    trait_s <- paste0(s, "_trait")
    splits[[trait_s]] <- back(splits[[trait_s]], traits)
  }
  splits$mask[] <- TRUE
  splits$mask[c(splits$val_idx, splits$test_idx)] <- FALSE
  splits
}

#' Folds of the measured cells
#'
#' The latent columns of a trait share a fold. The traits of one row get
#' different folds where there are enough, so that a cell is predicted while the
#' rest of its row can be read, as at a real gap.
#' @noRd
.column_folds <- function(measured, trait_map, folds) {
  n <- nrow(measured)
  fold <- matrix(NA_integer_, n, ncol(measured))
  trait_map <- trait_map[order(vapply(trait_map, function(tm) tm$name %||% "",
                                      character(1L)), method = "radix")]
  start <- sample(rep_len(seq_len(folds), n))
  shift <- vapply(seq_len(n), function(i) sample.int(length(trait_map)),
                  integer(length(trait_map)))
  shift <- matrix(shift, nrow = length(trait_map))
  for (j in seq_along(trait_map)) {
    lc <- trait_map[[j]]$latent_cols
    f <- (start + shift[j, ]) %% folds + 1L
    f[!measured[, lc[1L]]] <- NA_integer_
    fold[, lc] <- f
  }
  fold
}

#' Cells hidden in one training step
#'
#' At a gap most other traits of the row are usually measured. If every trait is
#' hidden with probability `corruption_rate`, the network rarely sees two
#' predictors together. So half of the rows hide one trait only.
#' @noRd
.column_hide <- function(n, p, trait_map, corruption_rate) {
  k <- length(trait_map)
  only <- if (k > 1L) sample.int(k, n, TRUE) * (stats::runif(n) < 0.5) else integer(n)
  hide <- matrix(FALSE, n, p)
  for (j in seq_len(k)) {
    hide[, trait_map[[j]]$latent_cols] <-
      ifelse(only > 0L, only == j, stats::runif(n) < corruption_rate)
  }
  hide
}

#' Train the column networks of each fold
#'
#' Network k never sees the cells of fold k: they are hidden from its inputs and
#' left out of its loss. Validation cells are never in the loss of any network,
#' but can be read as predictors of other cells. All networks together fill the
#' gaps, by their mean.
#'
#' `delta` holds predictions made as at a real gap, with the predicted cell
#' hidden and most of its row to read: by network k for the training cells of
#' fold k, and by the mean of the networks, fold k hidden, for the validation
#' cells of fold k. Without graph layers each trait has a small network of its own, see
#' R/network_inputs.R; "network k" is then those of fold k together. In `impute()` test cells count as training cells here: one network
#' never saw each of them, and its prediction is the one that is scored. In
#' other fits they have no fold, and no network sees them. The gate
#' compares the others with the baselines of
#' `.crossfit_baseline_mu()`. Validation cells alone are few (about 5 per trait
#' with 100 species), so a useless network could win by chance.
#'
#' @param new_model Function returning an untrained ColumnGraphNet.
#' @param t_X,t_loss Tensors of inputs and loss targets (n x p).
#' @param t_mu Out-of-fold baseline means as a tensor.
#' @param t_mu_held Tensor like `t_mu` for scoring test cells: the mean of the
#'   baseline that saw no held-out cell, at the held-out cells.
#' @param test Logical matrix (n x p), test cells that are in `fold`, or NULL.
#' @param fold Integer matrix from `.column_folds()`.
#' @param val Logical matrix (n x p), the validation cells.
#' @param measured Logical matrix (n x p), the cells with a value. A cell without
#'   one is never shown as measured, as in `predict()`: the size column of a
#'   zero-heavy count is empty where the count is 0, but has a fold.
#' @return List: `nets`, `delta` (n x p, NA outside `fold`), `scored` (n x p: at
#'   each test cell the prediction of the network not trained on it, with all
#'   held-out cells hidden, so that a hidden trait of the row cannot help) and `history`
#'   (losses averaged over the networks), `reads` (which columns each network reads, or NULL) `hidden` (width of `nets`) and `blocks`; these
#'   three are NULL for one network for all traits.
#' @noRd
.fit_column_nets <- function(new_model, t_X, t_loss, t_mu, fold, val,
                             t_mu_held = t_mu, test = NULL,
                             measured, trait_map, t_coords, t_adj, t_obs_to_sp,
                             t_D_sq, t_covariates, epochs, lr, weight_decay,
                             warmup_epochs, corruption_rate, lambda_shrink,
                             clip_norm, eval_every, device, verbose = FALSE, covariate_names = NULL, covariate_block = NULL) {
  n <- nrow(fold)
  delta_cv <- matrix(NA_real_, n, ncol(fold))
  bool <- function(x) {
    torch::torch_tensor(x, dtype = torch::torch_bool(), device = device)
  }
  no_mask <- torch::torch_zeros(c(n, 1L), device = device)
  covs <- make_covs_tensor(t_mu, no_mask, t_covariates)
  run <- function(model, visible) {
    model(t_X, t_coords, covs, t_adj, t_obs_to_sp, D_sq = t_D_sq,
          visible = visible)
  }
  ks <- sort(unique(stats::na.omit(c(fold))))
  nets <- lapply(ks, function(k) new_model())
  outside <- lapply(ks, function(k) !is.na(fold) & fold != k)
  can_hide <- lapply(outside, function(x) x & !val)
  seen_by <- lapply(outside, function(x) x & measured)
  rates <- vapply(seq_len(epochs), cosine_lr, 0, warmup = warmup_epochs, total = epochs, lr_max = lr)
  # (with graph layers one network reads all columns, as before)
  own <- if (nets[[1L]]$n_gnn_layers == 0L) {
    .own_networks(new_model, t_X, t_loss, t_mu, can_hide, seen_by, trait_map, t_covariates, empty = !measured, covariate_names = covariate_names,
                  covariate_block = covariate_block)
  }
  small <- nets
  if (!is.null(own)) { small <- own$nets; can_hide <- own$can_hide; seen_small <- own$seen } else seen_small <- seen_by
  history <- if (!length(small)) .no_losses() else .train_column_nets(
    small, t_X = t_X, t_loss = t_loss, t_mu = t_mu, t_covariates = t_covariates, can_hide = can_hide, seen = seen_small, reads_cov = own$reads_cov,
    trait_map = trait_map, t_coords = t_coords, t_adj = t_adj, t_obs_to_sp = t_obs_to_sp, t_D_sq = t_D_sq, rates = rates,
    weight_decay = weight_decay, corruption_rate = corruption_rate, lambda_shrink = lambda_shrink, clip_norm = clip_norm,
    eval_every = eval_every, device = device, verbose = verbose)
  if (!is.null(own)) nets <- own$join(ncol(fold), device)
  for (k in seq_along(ks)) {
    inside <- !is.na(fold) & fold == ks[k] & !val
    nets[[k]]$eval()
    torch::with_no_grad({
      delta_cv[inside] <- as.matrix(run(nets[[k]], bool(seen_by[[k]]))$cpu())[inside]
    })
  }
  for (k in ks) {
    inside <- val & !is.na(fold) & fold == k
    seen <- bool(!is.na(fold) & fold != k & measured)
    torch::with_no_grad({
      all_nets <- lapply(nets, function(net) as.matrix(run(net, seen)$cpu()))
    })
    delta_cv[inside] <- (Reduce(`+`, all_nets) / length(nets))[inside]
  }
  scored <- matrix(NA_real_, n, ncol(fold))
  if (any(test)) {
    covs <- make_covs_tensor(t_mu_held, no_mask, t_covariates)
    for (k in ks) {
      inside <- test & !is.na(fold) & fold == k
      if (!any(inside)) next
      seen <- bool(!is.na(fold) & fold != k & measured & !val & !test)
      torch::with_no_grad({
        scored[inside] <- as.matrix(run(nets[[match(k, ks)]], seen)$cpu())[inside]
      })
    }
  }
  list(nets = nets, delta = delta_cv, scored = scored, history = history, reads = own$table,
       hidden = if (!is.null(own)) as.integer(nets[[1L]]$enc1$weight$size(1)), blocks = if (!is.null(own)) nets[[1L]]$blocks)
}
