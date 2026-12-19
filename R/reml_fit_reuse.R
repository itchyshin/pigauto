.reml_draw_source <- function(traits, tree, types, targets, log_transform, base, engine) {
  structure(list(traits = traits, tree = tree, types = types, targets = targets,
                 log_transform = log_transform, base = base, engine = engine),
            class = "pigauto_reml_draw_source")
}

.mi_choose_method <- function() {
  stop("Choose draws_method explicitly. Use 'fit_once' for prediction from an ",
       "analytic REML fit, 'reml_profile' for experimental prediction, or ",
       "'posterior' to opt into MCMC. See ?multi_impute.", call. = FALSE)
}

.multi_impute_reml_fit <- function(fit, method, m, seed, verbose) {
  source <- if (is.list(fit)) fit$reml_fit
  if (!inherits(source, "pigauto_reml_draw_source")) {
    stop("fit must come from an analytic REML impute() call in a build that saves the REML fit.", call. = FALSE)
  }
  if (identical(method, "auto")) .mi_choose_method()
  if (!is.character(method) || length(method) != 1L ||
      !method %in% c("fit_once", "reml_bootstrap", "reml_profile")) {
    stop("A stored REML fit accepts fit_once, reml_bootstrap or reml_profile.",
         call. = FALSE)
  }
  .sparse_mi(source$traits, source$tree, source$types, source$log_transform, m,
             seed, list(), verbose, method, source$targets, engine = source$engine,
             reml_base = source$base)
}
