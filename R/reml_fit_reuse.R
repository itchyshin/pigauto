.reml_draw_source <- function(traits, tree, types, targets, log_transform, base, engine) {
  structure(list(traits = traits, tree = tree, types = types, targets = targets,
                 log_transform = log_transform, base = base, engine = engine),
            class = "pigauto_reml_draw_source")
}

.mi_choose_method <- function(reason) {
  stop("Choose draws_method explicitly. Automatic Classic REML profile ", reason,
       " Use 'reml_profile' with an explicit engine for supported prediction ",
       "designs, or 'posterior' to opt into MCMC. See ?multi_impute.",
       call. = FALSE)
}

.mi_default_profile <- function(traits, tree, types, logged, targets, engine, m) {
  if (!identical(engine, "classic")) {
    .mi_choose_method("is available with Classic. Sparse Joint requires an explicit draw method.")
  }
  if (!identical(logged, FALSE)) {
    .mi_choose_method("requires log_transform = FALSE.")
  }
  if (!inherits(tree, "phylo") || !is.data.frame(traits) || ncol(traits) != 2L ||
      nrow(traits) != length(tree$tip.label) ||
      !setequal(rownames(traits), tree$tip.label) ||
      (!is.null(targets) && !setequal(targets, rownames(traits)))) {
    .mi_choose_method("requires two traits and one row for every tip of a single tree.")
  }
  input <- tryCatch(.sparse_input(traits, tree, types, targets, logged, draws = TRUE),
                    error = function(e) .mi_choose_method(conditionMessage(e)))
  if (!all(input$types == "continuous")) {
    .mi_choose_method("requires two continuous traits.")
  }
  missing <- vapply(traits, function(x) sum(is.na(x)), integer(1))
  if (sum(missing > 0L) != 1L || max(missing) / nrow(traits) > .30) {
    .mi_choose_method("requires a complete predictor and an incomplete response with at most 30% missing values.")
  }
  if (!is.numeric(m) || length(m) != 1L || !is.finite(m) ||
      m < 200L || m > .Machine$integer.max || m != floor(m)) {
    .mi_choose_method("requires an integer m of at least 200 completed datasets.")
  }
  "reml_profile"
}

.multi_impute_reml_fit <- function(fit, method, m, seed, verbose) {
  source <- if (is.list(fit)) fit$reml_fit
  if (!inherits(source, "pigauto_reml_draw_source")) {
    stop("fit must come from an analytic REML impute() call in a build that saves the REML fit.", call. = FALSE)
  }
  requested_method <- method
  if (identical(method, "auto")) {
    method <- .mi_default_profile(source$traits, source$tree, source$types,
                                  source$log_transform, source$targets, source$engine, m)
  }
  if (!is.character(method) || length(method) != 1L ||
      !method %in% c("fit_once", "reml_bootstrap", "reml_profile")) {
    stop("A stored REML fit accepts fit_once, reml_bootstrap or reml_profile.",
         call. = FALSE)
  }
  .sparse_mi(source$traits, source$tree, source$types, source$log_transform, m,
             seed, list(), verbose, method, source$targets, engine = source$engine,
             requested_method = requested_method, reml_base = source$base)
}
