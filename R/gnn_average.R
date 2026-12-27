# Average of several networks (`gnn_fits` in impute() and fit_pigauto()).
# The networks differ in their random numbers only: data, held-out cells and
# baseline are the same. `args`: the arguments of fit_pigauto() with the
# baseline and the graph filled in.
#
# Returns the fit of the first network with, in `networks`, what each network
# has of its own; predict() averages their latent predictions. The gates and
# losses on top are means over the networks. Conformal scores and probability
# slopes come from the averaged predictions of the validation cells.
.fit_gnn_average <- function(args, gnn_fits) {
  seed <- args$seed
  calibrate <- args$calibrate_probabilities
  args$gnn_fits <- 1L
  args$calibrate_probabilities <- FALSE
  told <- character(0)                       # each warning once, not per network
  fits <- lapply(seq_len(gnn_fits), function(k) {
    if (args$verbose) message("Network ", k, " of ", gnn_fits)
    args["seed"] <- list(.offset_seed(seed, (k - 1) * 1e6))
    withCallingHandlers(do.call(fit_pigauto, args), warning = function(w) {
      # (curved relations: said below, from the mean weights)
      if (conditionMessage(w) %in% told || inherits(w, "pigauto_curve_warning")) {
        invokeRestart("muffleWarning")
      }
      told <<- c(told, conditionMessage(w))
    })
  })
  fit <- fits[[1L]]
  means <- c("val_rmse", "test_rmse", "calibrated_gates", "r_cal", "r_cal_bm",
             "r_cal_gnn", "r_cal_mean")
  own <- c("model_state", "model_config", "history", means)
  fit$networks <- lapply(fits, function(f) {
    f$model_config$held_out <- NULL
    f[intersect(own, names(f))]
  })
  for (s in means) {
    if (!is.null(fit[[s]])) fit[[s]] <- Reduce(`+`, lapply(fits, `[[`, s)) / gnn_fits
  }
  if (!is.null(fit$calibrated_gates)) {
    val <- held <- matrix(FALSE, nrow(fit$X_scaled), ncol(fit$X_scaled))
    held[c(fit$splits$val_idx, fit$splits$test_idx)] <- TRUE
    # The column networks also have predictions of the training cells, each by
    # a network that never saw the cell.
    if (!is.null(fit$model_config$held_out)) {
      lat <- Reduce(`+`, lapply(fits, function(f) f$model_config$held_out$pred)) / gnn_fits
      val <- fit$model_config$held_out$cells
    } else {
      lat <- stats::predict(fit, evaluation = TRUE)$imputed_latent
      val[.pigauto_calibration_val_idx(fit$splits, fit$baseline, args$predict_method)] <- TRUE
    }
    fit$conformal_scores <- compute_conformal_scores(
      trait_map = fit$trait_map, calibrated_gates = rep(0, ncol(lat)),
      mu_cal = lat, delta_cal = lat, X_truth_r = fit$X_scaled, val_mask_mat = val,
      method = fit$conformal_method, bootstrap_B = args$conformal_bootstrap_B,
      D_sq = fit$graph$D_sq, obs_mask_mat = !is.na(fit$X_scaled) & !held,
      verbose = args$verbose)
    fit$conformal_scores <- .drop_few(fit$conformal_scores, fit$X_scaled, fit$trait_map, fit$splits)
    fit["conformal_mondrian"] <- list(attr(fit$conformal_scores, "mondrian"))
    if (!is.null(fit$conformal_per_se)) {
      fit$conformal_per_se <- .conformal_per_se(
        fit$trait_map, fit$X_scaled - lat, fit$model_config$held_out$se, val, fit$baseline_full$path)
    }
  }
  if (identical(fit$model_config$network, "columns")) {
    .warn_curved(args$data, args$tree, fit$baseline_full$joint_latent$lambda, fit$r_cal_gnn)
  }
  fit$model_config$held_out <- NULL
  .pigauto_add_probability_calibration(fit, calibrate)
}

# Latent predictions of a fit with several networks, in the form of the runs of
# one network. One prediction: the mean over the networks, with the variance of
# that mean (`var`). Several draws: draw i is one of network i (then network 1
# again), so the draws carry the differences between the networks.
.gnn_average_runs <- function(object, n_imp, ...) {
  K <- length(object$networks)
  if (n_imp > 1L && n_imp < K) {
    warning("Only ", n_imp, " of the ", K, " networks are used: draw i comes from ",
            "network i. Ask for at least ", K, " draws to use them all.", call. = FALSE)
  }
  from <- rep_len(seq_len(K), if (n_imp == 1L) K else n_imp)
  runs <- lapply(seq_len(max(from)), function(k) {
    one <- object
    one$networks <- NULL
    one[names(object$networks[[k]])] <- object$networks[[k]]
    # (a call for one draw would switch the sampling off)
    stats::predict(one, n_imputations = if (n_imp == 1L) 1L else max(2L, sum(from == k)),
                   ..., .runs_only = TRUE)
  })
  rs <- Reduce(`+`, lapply(runs, `[[`, "rs")) / length(runs)
  if (n_imp == 1L) {
    lat <- lapply(runs, function(r) r$latent[[1L]])
    m <- Reduce(`+`, lat) / K
    v <- Reduce(`+`, lapply(lat, function(x) (x - m)^2)) / (K - 1)
    return(list(latent = list(m), noise = list(NULL), rs = rs, var = v / K))
  }
  at <- stats::ave(from, from, FUN = seq_along)
  pick <- function(what) Map(function(k, i) runs[[k]][[what]][[i]], from, at)
  list(latent = pick("latent"), noise = pick("noise"), rs = rs)
}
