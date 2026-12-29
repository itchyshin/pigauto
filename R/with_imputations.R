#' Fit a downstream model on every imputed dataset
#'
#' Apply a user-supplied model-fitting function `.f` to each of the `M`
#' complete datasets stored in an analysis-aware MI object and return the list
#' of fits. This is the documented software fitting entry for
#' [multi_impute_analysis()] and for
#' [multi_impute()] with its default draws or `draws_method = "posterior"`, and [multi_impute_trees()] with its default draws. Prediction-diagnostic
#' (`"conformal"`, `"mc_dropout"`) completions, also those of [multi_impute_trees()],
#' stop with an actionable error before any model is fitted. The workflow is
#' experimental and limited to fixed-effect coefficients and their covariance
#' matrices. Passing software eligibility checks means the package permits
#' fitting; it does not establish inferential performance across tested
#' regimes or compatibility with every downstream model.
#'
#' @section Posterior draws and congeniality:
#' The `draws_method = "posterior"` completions come from a linear-Gaussian
#' phylogenetic mixed model of the imputed traits only, on the scale where
#' they were imputed (the log scale for traits log-transformed by
#' `log_transform`). The documented software route permits fitting analyses
#' that are linear in the imputed traits on that scale and whose variables
#' are among the imputed traits or the `covariates` given to [multi_impute()]. This eligibility does not establish that an
#' analysis model is compatible with the imputation model or that inference
#' is calibrated. The test results in this section are for `draws_method = "posterior"`, not for the
#' default draws. In the October registered validation, five tested posterior
#' slope regimes failed and three were indeterminate. In a larger December
#' test with lambda estimated in the regression, four of six settings met
#' the criteria; see the
#' [December results](https://itchyshin.github.io/pigauto/articles/validation-results.html#pooled-slope-december)
#' and the
#' [registered inferential results](https://itchyshin.github.io/pigauto/articles/validation-results.html#inferential-results).
#' The route has not established support outside its measured regimes. Not
#' covered: variables from outside the imputation, nonlinear terms
#' (such as squares) or interactions among imputed traits, and analysing a
#' log-transformed trait on its raw scale. The formula passed to `.f` is not
#' checked; this is the analyst's responsibility. If the Markov chain did not
#' converge, `with_imputations()` warns. Plug-in draws from
#' `posterior_control$param_uncertainty = "none"` (validation only) are
#' refused.
#'
#' Covariates given to [multi_impute()] may also be in the regression, as linear terms. The test results above are
#' for tables without covariates. Completed data sets made from several
#' rows per species come from the joint model for rows; see "Repeated rows and covariates" in the help of
#' [multi_impute()].
#'
#' Datasets from the joint model of [multi_impute()]
#' (its default, `draws_method = "joint"`) are
#' accepted under the same conditions. They come from another method, so the
#' validation results above do not apply to them; see "Draws from one joint
#' model" in [multi_impute()]. They can hold counts, proportions and classes. A warning says when the draws of
#' the covariances are not reliable, and a message names the filled traits whose slopes came out too close to
#' zero in our simulations.
#'
#' @section Many species or many tables:
#' A fitted model holds residuals, fitted values and more for every species, so the list of fits can take more
#' memory than the completed data sets. If you need only the pooled coefficients, let `.f`
#' return a small table, with the complete-data degrees of freedom as a column, and give [pool_mi()] both:
#' \preformatted{
#' fits <- with_imputations(mi, function(d) {
#'   fit <- lm(y ~ x + z, data = d)
#'   b <- summary(fit)$coefficients
#'   data.frame(term = rownames(b), estimate = b[, 1], std.error = b[, 2],
#'              df = df.residual(fit))
#' })
#' pool_mi(fits, tidy_fun = identity, df_fun = function(x) x$df[1])
#' }
#' The result is that of `pool_mi(fits, df_fun = df.residual)` on the full fits. Without `df_fun`,
#' `pool_mi()` takes the complete-data degrees of freedom as infinite in both cases. Keep the full fits
#' while you still check the models: residuals and predictions need them, and [pool_mi()] checks the convergence of
#' `drmTMB` and `gllvmTMB` fits only when it gets the fits themselves. With small tables, check convergence
#' inside `.f` and call `stop()` when a fit fails.
#'
#' @param mi A `pigauto_analysis_mi` object returned by
#'   [multi_impute_analysis()], or a `pigauto_posterior_mi` object returned
#'   by [multi_impute()] from its joint model (the default) or with `draws_method = "posterior"` (and
#'   `param_uncertainty = "full"`, the default, or `"both"`). Legacy
#'   `pigauto_mi` objects, diagnostic completions, tree-sensitivity
#'   completions, plug-in posterior draws, and bare dataset lists are not
#'   supported fitting inputs.
#' @param .f A function of the form `function(dataset, ...)` that fits
#'   a model to one complete data.frame and returns a model object. With data sets of [multi_impute_trees()], a function
#'   that has an argument `tree` gets the tree of its data set.
#'   [pool_mi()] supplies automatic fixed-effect adapters for its documented
#'   model classes. Other classes require `coef()` and `vcov()` methods that
#'   return compatible fixed-effect quantities, or explicit extractor
#'   functions supplied to `pool_mi()`; extractability does not imply that an
#'   unlisted analysis model has passed the analysis-aware validation gate.
#' @param ... Additional arguments passed to `.f` for every imputation.
#' @param .progress Logical. Show a text progress indicator (default
#'   `TRUE` in interactive sessions).
#' @param .on_error One of `"continue"` (default) or `"stop"`. When
#'   `"continue"`, errors from `.f` are captured per imputation and the
#'   loop proceeds; a warning at the end summarises failures. When
#'   `"stop"`, the first error aborts the entire run.
#'
#' @return A list of length `M` with class `"pigauto_mi_fits"`. Each
#'   element is either a model fit or, if `.f` errored or returned `NULL` on
#'   that imputation and `.on_error = "continue"`, an object of class
#'   `"pigauto_mi_error"` containing the captured condition. [pool_mi()]
#'   filters error elements automatically.
#'
#' @seealso [multi_impute_analysis()], [pool_mi()]
#'
#' @examples
#' \donttest{
#' dat <- data.frame(y = stats::rnorm(30L), x = stats::rnorm(30L),
#'                   z = stats::rnorm(30L))
#' dat$x[seq(3L, 30L, by = 5L)] <- NA_real_
#' # Workflow example only: m = 2L is not an analysis recommendation.
#' # Choose enough imputations to make Monte Carlo error small relative to
#' # the standard errors you report.
#' mi <- multi_impute_analysis(
#'   data = dat, formula = y ~ x + z, missing = "x",
#'   model = "lm", m = 2L
#' )
#' fits <- with_imputations(mi, function(d) stats::lm(y ~ x + z, data = d))
#' pool_mi(fits)
#' }
#'
#' @export
with_imputations <- function(mi, .f, ...,
                             .progress = interactive(),
                             .on_error = c("continue", "stop")) {
  force(mi)
  .local_threads(optional = TRUE)

  .on_error <- match.arg(.on_error)

  if (!is.function(.f)) {
    stop("`.f` must be a function of one argument (a data.frame).",
         call. = FALSE)
  }

  workflow <- if (is.list(mi)) mi$mi_workflow else NULL
  if (identical(workflow, "pigauto_diagnostic_mi") ||
      inherits(mi, "pigauto_diagnostic_mi")) {
    stop("`multi_impute()` returns prediction-diagnostic completions, not ",
         "analysis-aware MI. Use `multi_impute_analysis()` before ",
         "`with_imputations()`, or the default draws of `multi_impute()`.",
         call. = FALSE)
  }
  if (identical(workflow, "pigauto_tree_sensitivity_diagnostic") ||
      inherits(mi, "pigauto_tree_sensitivity_diagnostic") ||
      (inherits(mi, "pigauto_mi_trees") && !inherits(mi, "pigauto_posterior_mi"))) {
    stop("These data sets of `multi_impute_trees()` are tree-sensitivity diagnostics, which ",
         "cannot be pooled. Use its default draws (draws_method = \"joint\").",
         call. = FALSE)
  }
  if (identical(workflow, "pigauto_posterior_plugin_diagnostic")) {
    stop(.mip_plugin_refusal(), call. = FALSE)
  }
  is_posterior <- inherits(mi, "pigauto_posterior_mi") &&
    identical(workflow, "pigauto_posterior_mi_v1")
  if (inherits(mi, "pigauto_mi") && !inherits(mi, "pigauto_analysis_mi") &&
      !is_posterior) {
    stop("Legacy `pigauto_mi` objects have no analysis-aware provenance. ",
         "Create a new object with `multi_impute_analysis()` before ",
         "`with_imputations()`.", call. = FALSE)
  }
  if (!is_posterior && (!inherits(mi, "pigauto_analysis_mi") ||
      !identical(workflow, "pigauto_analysis_mi_v1"))) {
    stop("`with_imputations()` requires an analysis-aware object from ",
         "`multi_impute_analysis()`.", call. = FALSE)
  }
  # (the Markov chain takes only continuous traits and one row per species)
  chain <- if (identical(mi$draws_method, "joint") && is.null(mi$posterior$row_model) &&
               all(vapply(mi$data$trait_map, `[[`, "", "type") == "continuous")) {
    ", or `multi_impute(draws_method = \"posterior\")`"
  }
  if (isTRUE(mi$draws_method %in% c("joint", "posterior")) && !.joint_usable(mi$posterior) &&
      !isFALSE(mi$posterior$converged)) {
    warning("These datasets do not say whether the model behind them converged ",
            "(`mi$posterior$converged` is missing), so this cannot be checked. ",
            "To be sure, run `multi_impute()` again.", call. = FALSE)
  # Issue 379, version B: draws from the joint model for all traits.
  } else if (identical(mi$draws_method, "joint") && !.joint_usable(mi$posterior)) {
    warning("The joint model behind these datasets did not converge, so pooled ",
            "estimates from them can be wrong. Try fewer traits",
            chain, ".", call. = FALSE)
  } else if (identical(mi$draws_method, "joint") && isFALSE(mi$posterior$sampling$ok)) {
    warning("The draws of the covariances behind these datasets are not reliable (see ",
            "`mi$posterior$sampling`), so standard errors of pooled estimates can ",
            "be too small. Try fewer traits", chain, ".", call. = FALSE)
  } else if (identical(mi$draws_method, "posterior") && !.joint_usable(mi$posterior)) {
    warning("The Markov chain behind these datasets did not converge (see ",
            "`mi$posterior$diagnostics`), so pooled estimates from them can be wrong. ",
            "Run `multi_impute()` again with a larger `posterior_control$n_iter`.",
            call. = FALSE)
  }
  if (identical(mi$draws_method, "joint")) {
    note <- .joint_flat_slopes(mi)
    if (length(note)) message(note)
  }
  datasets <- mi$datasets

  M <- length(datasets)
  if (M < 2L) {
    stop("`mi` contains fewer than 2 datasets; nothing to pool later.",
         call. = FALSE)
  }

  dots <- list(...)
  # (a function with an argument `tree` gets the tree on which its data set was filled)
  with_tree <- !is.null(mi$tree_index) && "tree" %in% names(formals(args(.f))) && !"tree" %in% names(dots)

  fits <- vector("list", M)
  failures <- integer(0)

  for (i in seq_len(M)) {
    if (.progress) {
      msg <- sprintf("\r  fitting imputation %d/%d", i, M)
      message(msg, appendLF = FALSE)
    }

    dataset_i <- datasets[[i]]
    call_args <- c(list(dataset_i), dots)
    if (with_tree) call_args$tree <- mi$trees[[mi$tree_index[i]]]

    result <- tryCatch(
      # (storing a NULL would drop its place in the list)
      do.call(.f, call_args) %||% stop("`.f` returned NULL, not a fitted model."),
      error = function(e) {
        structure(
          list(index = i, message = conditionMessage(e), call = conditionCall(e)),
          class = c("pigauto_mi_error", "condition")
        )
      }
    )

    if (inherits(result, "pigauto_mi_error")) {
      failures <- c(failures, i)
      if (.on_error == "stop") {
        if (.progress) message("")  # finish the progress line
        stop("`.f` failed on imputation ", i, ": ", result$message,
             call. = FALSE)
      }
    }

    fits[[i]] <- result
  }

  if (.progress) message("")  # newline after progress updates

  if (length(failures) > 0L) {
    warning(sprintf(
      "%d of %d fits failed (%s). They will be dropped by pool_mi().",
      length(failures), M,
      paste0("indices: ", paste(failures, collapse = ", "))
    ), call. = FALSE)
  }

  attr(fits, "n_fits")   <- M
  attr(fits, "n_failed") <- length(failures)
  attr(fits, "failed")   <- failures
  attr(fits, "mi_workflow") <- workflow
  for (what in c("tree_index", "n_trees", "m_per_tree")) attr(fits, what) <- mi[[what]]
  class(fits) <- c("pigauto_mi_fits", "list")
  fits
}


#' @rdname with_imputations
#' @param x A list of downstream imputation fits.
#' @section Printing:
#' Prints successful and failed fit counts and the first successful fit class. Failed elements remain in the list until pooling removes them. The `...` argument is currently unused.
#' @return The print method returns `x` invisibly.
#' @export
print.pigauto_mi_fits <- function(x, ...) {
  n <- attr(x, "n_fits") %||% length(x)
  nf <- attr(x, "n_failed") %||% 0L
  ok <- n - nf
  cat(sprintf("pigauto multi-imputation fits: %d/%d successful\n", ok, n))
  if (nf > 0L) {
    failed <- attr(x, "failed")
    cat(sprintf("  failed at indices: %s\n",
                paste(failed, collapse = ", ")))
  }
  if (ok > 0L) {
    # Show the class of the first successful fit.
    first_ok <- NULL
    for (i in seq_along(x)) {
      if (!inherits(x[[i]], "pigauto_mi_error")) {
        first_ok <- x[[i]]
        break
      }
    }
    if (!is.null(first_ok)) {
      cat(sprintf("  model class: %s\n",
                  paste(class(first_ok), collapse = " / ")))
    }
  }
  cat("\n  Pool with: pool_mi(fits)\n")
  invisible(x)
}


# Local null-coalesce so we don't require rlang at load time (rlang is
# already in Imports for .data, but this keeps the file self-contained).
`%||%` <- function(a, b) if (is.null(a)) b else a
