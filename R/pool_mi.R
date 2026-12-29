#' Pool downstream model fits across multiple imputations (Rubin's rules)
#'
#' Combine regression coefficients from `M` model fits (one per imputed
#' dataset) into a single pooled table using Rubin's rules. The pooled
#' standard errors combine within-imputation sampling variance and
#' between-imputation variance. Correct Rubin arithmetic does not make an
#' incompatible imputation model inferentially valid. To pool an analysis,
#' first use [with_imputations()] to fit one eligible downstream model to each
#' completed dataset, then pass those fits here. Start with the default draws of
#' [multi_impute()], or with the analysis-aware [multi_impute_analysis()]
#' workflow. Check those help topics
#' for input restrictions and inferential limits. This pooling function is
#' experimental and supports fixed-effect coefficients only. Variance
#' components, correlations, random-effect predictions, BLUPs/conditional
#' modes, latent loadings, and other structured parameters are unsupported.
#'
#' @param fits A list of model fits of length `M >= 2`. Automatic fixed-effect
#'   adapters are provided for \href{https://search.r-project.org/R/refmans/stats/html/lm.html}{\code{stats::lm}}, \href{https://search.r-project.org/R/refmans/stats/html/glm.html}{\code{stats::glm}}, `nlme::gls`,
#'   `nlme::lme`, `lme4::merMod`, `glmmTMB::glmmTMB`, `drmTMB`, and
#'   `gllvmTMB_multi` fits. Other classes implementing `coef()` and `vcov()`
#'   also work. The output of [with_imputations()] is accepted directly.
#'   Bayesian fits (`brms`, `MCMCglmm`) are rejected; see Details.
#'   Bare user-supplied fit lists are accepted with an explicit warning because
#'   their imputation provenance cannot be verified.
#'   pigauto workflow classes and markers are caller-controlled metadata; they
#'   do not authenticate the fits or their history. Failed `try-error` and
#'   `pigauto_mi_error` elements are removed with a warning; at least two
#'   retained fits are required. Inspect these failures before interpreting
#'   results: dropping analyses can change the imputation sample.
#' @param conf.level Confidence level for the pooled interval (default
#'   `0.95`).
#' @param coef_fun Optional function extracting a named numeric fixed-effect
#'   vector from one fit. `NULL` uses the automatic class adapter. Custom
#'   coefficient and covariance extractors can be supplied independently;
#'   callers must ensure custom extractors select fixed effects only.
#'   For recognized `drmTMB` and `gllvmTMB_multi` fits, pigauto still requires
#'   convergence code zero and a positive-definite Hessian, even when a custom
#'   extractor is supplied.
#' @param vcov_fun Optional function extracting the fixed-effect covariance
#'   matrix. `NULL` uses the automatic class adapter. Base matrices and
#'   `Matrix` objects are accepted; the selected covariance block must be
#'   square, finite, symmetric, and have non-negative diagonal entries. A matrix
#'   without row and column names is read in the order of the coefficients of
#'   its own fit.
#' @param df_fun Optional function returning the complete-data residual
#'   degrees of freedom `nu_com`. Called once on the first retained fit after
#'   failures are removed; it must return one finite positive number assumed
#'   appropriate for the common analysis. Supplying it selects the Barnard &
#'   Rubin (1999) correction for finite complete-data degrees of freedom.
#'   When `NULL` (the default), the classical Rubin (1987) formula is used.
#' @param tidy_fun Optional function returning a data.frame with unique
#'   `term`, numeric `estimate`, and non-negative finite `std.error` columns.
#'   This is an alternative to `coef_fun` and `vcov_fun`, not a supplement;
#'   combining them is an error. Callers must ensure it selects fixed effects
#'   only.
#'
#' @return A data.frame with one row per coefficient and columns:
#'   \describe{
#'     \item{`term`}{Coefficient name.}
#'     \item{`estimate`}{Pooled point estimate (`mean` across fits).}
#'     \item{`std.error`}{Pooled standard error `sqrt(T)` where
#'       `T = W + (1 + 1/M) * B`.}
#'     \item{`df`}{Pooled degrees of freedom (Barnard-Rubin if `df_fun`
#'       supplied, else classical Rubin).}
#'     \item{`statistic`}{`estimate / std.error`.}
#'     \item{`p.value`}{Two-sided p-value from a t distribution on `df`.}
#'     \item{`conf.low`, `conf.high`}{Pooled `conf.level` interval.}
#'     \item{`fmi`}{Fraction of missing information.}
#'     \item{`riv`}{Relative increase in variance due to non-response.}
#'   }
#'   The `m` attribute records the retained fit count used in all pooling
#'   calculations; it can be smaller than the supplied list.
#'
#' @details
#' Let \eqn{\hat\theta_i} be the coefficient vector from fit *i* and
#' \eqn{U_i = \mathrm{vcov}(\mathrm{fit}_i)}, for \eqn{i = 1, \ldots, M}.
#' The implementation uses the following Rubin-style pooling equations:
#' \deqn{\bar\theta = M^{-1} \sum_i \hat\theta_i}
#' \deqn{W = M^{-1} \sum_i \mathrm{diag}(U_i)}
#' \deqn{B = (M-1)^{-1} \sum_i (\hat\theta_i - \bar\theta)^2}
#' \deqn{T = W + (1 + 1/M) B}
#' with pooled standard error \eqn{\sqrt{T}}. The relative increase in
#' variance is \eqn{r = (1 + 1/M) B / W}, the classical pooled df is
#' \eqn{\nu_{\text{old}} = (M-1)(1 + 1/r)^2}, and the fraction of missing
#' information is
#' \deqn{\mathrm{fmi} = (r + 2/(\nu + 3)) / (r + 1).}
#' Here `nu` is the pooled degrees of freedom returned in `df`: the classical
#' value when `df_fun = NULL`, or the finite-complete-data adjustment below
#' when `df_fun` is supplied.
#' When `df_fun` returns finite complete-data df `nu_com`, pigauto applies a
#' finite-df adjustment motivated by Barnard and Rubin (1999). The equations
#' below specify pigauto's implementation. It uses
#' \eqn{\lambda = (1 + 1/M) B / T}, the proportion of total variance from
#' between-imputation uncertainty, which differs from the finite-df `fmi`
#' above. It combines
#' \eqn{\nu_{\text{obs}} = ((\nu_{\text{com}}+1)/(\nu_{\text{com}}+3))
#' \nu_{\text{com}} (1 - \lambda)} with `nu_old` via
#' \eqn{\nu_{\text{BR}} = 1/(1/\nu_{\text{old}} + 1/\nu_{\text{obs}})}.
#' With no between-imputation variation (`B = 0`), the classical limit is
#' `df = Inf`, `riv = 0`, and `fmi = 0`. If finite complete-data df are
#' supplied, Barnard--Rubin instead retains finite observed-data df and its
#' small-sample FMI adjustment. For a coefficient with `W = 0` and `B > 0`,
#' all total variance is between imputations: the pooled coefficient estimates
#' differ across imputed datasets, while each fit reports zero variance. This
#' implementation returns `df = M - 1` and `fmi = 1`, including when
#' `df_fun` returns a finite positive complete-data df. The observed-data df
#' term is zero in this limit, so the harmonic adjustment is skipped. When both
#' variance components are zero (`W = B = 0`), it returns `df = Inf` and
#' `fmi = 0`.
#'
#' Only fixed-effect coefficients are pooled. Random-effect
#' variances and correlations, BLUPs/conditional modes, latent loadings, and
#' other structured parameters require parameter-specific transformations and
#' are not supported by the automatic `pool_mi()` adapters. Custom extractors
#' are an expert escape hatch and cannot be inspected by pigauto; using them to
#' select unsupported structured parameters is outside the documented scope.
#' The `glmmTMB` adapter selects conditional fixed effects only. The `drmTMB`
#' adapter includes named distributional fixed-effect blocks such as regression
#' coefficients for `mu` and `sigma`; those are fixed coefficients, not
#' random-effect variance components. `drmTMB` and `gllvmTMB` need to be
#' installed and loadable only when their automatic adapters are used.
#' For either recognized backend class, pooling also requires the fit to report
#' scalar convergence code `0` and `pdHess = TRUE`; missing or invalid status
#' is rejected before coefficient extraction, including with custom extractors.
#'
#' **Supported classes.** `lm`, `glm`, `gls`, `lme`, `merMod` (lme4),
#' `glmmTMB` (conditional component), `drmTMB`, and `gllvmTMB_multi` are
#' handled automatically. Other classes are pooled through their
#' `coef()` / `vcov()` methods, or through `coef_fun` / `vcov_fun` /
#' `tidy_fun`.
#'
#' **Bayesian fits (brms, MCMCglmm) are rejected** because Rubin's rules are
#' not the right tool for posterior samples. Posterior-draw combination is a
#' separate procedure, not a blanket recommendation: use it only with an
#' eligible imputation method and a compatible downstream model, check
#' convergence for every imputation-specific fit, and give each imputed dataset
#' equal representation in the combined draws. For brms, use
#' `brms::brm_multiple(formula, data = mi$datasets)`, or
#' `brms::combine_models()` on a list of existing fits. For MCMCglmm,
#' concatenate equally represented `Sol` samples only after checking each fit.
#' Combined draws do not establish calibrated inference for pigauto. See the
#' [multiple-imputation guide](https://itchyshin.github.io/pigauto/articles/multiple-imputation.html)
#' for workflow limits and the current
#' [brms diagnostics guidance](https://paulbuerkner.com/brms/reference/brm_multiple.html).
#' No Bayesian downstream workflow is supported by the analysis-aware backend.
#'
#' The references below provide general multiple-imputation and ecological
#' context. The exact book passages for these equations and the ecological
#' review passages have not been checked against the primary full texts;
#' these citations do not validate pigauto's imputation workflows.
#'
#' @references
#' Rubin DB (1987). *Multiple Imputation for Nonresponse in Surveys.*
#' Wiley.
#'
#' Barnard J, Rubin DB (1999). "Small-sample degrees of freedom with
#' multiple imputation." *Biometrika* 86(4): 948-955.
#'
#' Nakagawa S, Freckleton RP (2008). "Missing inaction: the dangers of
#' ignoring missing data." *Trends in Ecology & Evolution* 23(11):
#' 592-596.
#'
#' Nakagawa S, Freckleton RP (2011). "Model averaging, missing data and
#' multiple imputation: a case study for behavioural ecology."
#' *Behavioral Ecology and Sociobiology* 65(1): 103-116.
#'
#' @seealso [multi_impute_analysis()], [with_imputations()]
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
#' fits <- with_imputations(mi, function(d) lm(y ~ x + z, data = d))
#' pool_mi(fits)
#' }
#'
#' @export
pool_mi <- function(fits,
                    conf.level = 0.95,
                    coef_fun   = NULL,
                    vcov_fun   = NULL,
                    df_fun     = NULL,
                    tidy_fun   = NULL) {
  force(fits)
  .local_threads(optional = TRUE)

  # ---- Validate input ----
  if (!is.list(fits)) {
    stop("`fits` must be a list of model fits.", call. = FALSE)
  }

  workflow <- attr(fits, "mi_workflow")
  unverified_bare <- FALSE
  if (identical(workflow, "pigauto_diagnostic_mi") ||
      inherits(fits, "pigauto_diagnostic_mi")) {
    stop("Prediction-diagnostic completions from `multi_impute()` cannot be ",
         "pooled. Use `multi_impute_analysis()` for the supported narrow ",
         "workflow, or the default draws of `multi_impute()`.", call. = FALSE)
  } else if (identical(workflow, "pigauto_tree_sensitivity_diagnostic") ||
             inherits(fits, "pigauto_tree_sensitivity_diagnostic") ||
             (inherits(fits, "pigauto_mi_trees") && !inherits(fits, "pigauto_posterior_mi"))) {
    stop("Tree-sensitivity diagnostics from `multi_impute_trees()` cannot be ",
         "pooled. Use its default draws (draws_method = \"joint\") and `with_imputations()`.",
         call. = FALSE)
  } else if (identical(workflow, "pigauto_posterior_plugin_diagnostic") ||
             (inherits(fits, "pigauto_posterior_mi") &&
              identical(fits$mi_workflow,
                        "pigauto_posterior_plugin_diagnostic"))) {
    stop(.mip_plugin_refusal(), call. = FALSE)
  } else if (inherits(fits, "pigauto_posterior_mi") ||
             inherits(fits, "pigauto_analysis_mi")) {
    stop("`pool_mi()` takes the list of fits returned by ",
         "`with_imputations()`, not the imputation object itself. Run ",
         "`fits <- with_imputations(mi, .f)` and then `pool_mi(fits)`.",
         call. = FALSE)
  } else if (inherits(fits, "pigauto_mi")) {
    stop("Legacy `pigauto_mi` fit lists have no analysis-aware provenance. ",
         "Refit with `multi_impute_analysis()` and `with_imputations()` ",
         "before pooling.", call. = FALSE)
  } else if (inherits(fits, "pigauto_mi_fits")) {
    if (is.null(workflow)) {
      stop("Legacy `pigauto_mi_fits` objects have no analysis-aware ",
           "provenance. Refit with `multi_impute_analysis()` and ",
           "`with_imputations()` before pooling.", call. = FALSE)
    }
    if (!(workflow %in% c("pigauto_analysis_mi_v1",
                          "pigauto_posterior_mi_v1"))) {
      stop("`fits` carries unknown multiple-imputation provenance and cannot be ",
           "pooled safely.", call. = FALSE)
    }
  } else if (identical(workflow, "pigauto_analysis_mi_v1") ||
             identical(workflow, "pigauto_posterior_mi_v1")) {
    stop("`mi_workflow = \"", workflow, "\"` is inconsistent ",
         "provenance for a fit list not created by `with_imputations()`.",
         call. = FALSE)
  } else if (is.null(workflow)) {
    unverified_bare <- TRUE
  } else {
    stop("`fits` carries unknown multiple-imputation provenance and cannot be ",
         "pooled safely.", call. = FALSE)
  }

  tree_index <- attr(fits, "tree_index")
  n_trees <- attr(fits, "n_trees")
  m_per_tree <- attr(fits, "m_per_tree")

  # Drop and warn about captured errors (from with_imputations() with
  # error handling on). These are stored as try-error objects.
  is_err <- vapply(fits, function(x) inherits(x, "try-error") ||
                     inherits(x, "pigauto_mi_error"),
                   logical(1))
  if (any(is_err)) {
    warning(sprintf("Dropping %d fit%s that failed in with_imputations().",
                    sum(is_err), if (sum(is_err) == 1L) "" else "s"),
            call. = FALSE)
    fits <- fits[!is_err]
    if (!is.null(tree_index)) {
      tree_index <- tree_index[!is_err]
      # (count what is left; NA when the trees no longer have the same number of fits)
      left <- as.integer(table(tree_index)); n_trees <- length(left)
      m_per_tree <- if (length(unique(left)) == 1L) left[1L] else NA_integer_
      if (is.na(m_per_tree)) warning("The trees no longer have the same number of fits, so they do not count equally in the pooled result.", call. = FALSE)
    }
  }

  # Known optional backends must pass convergence and Hessian checks even
  # when callers supply custom coefficient or tidy extractors.
  for (fit in fits) {
    if (inherits(fit, "drmTMB")) {
      .pool_mi_validate_backend_status(fit, "drmTMB")
    } else if (inherits(fit, "gllvmTMB_multi")) {
      .pool_mi_validate_backend_status(fit, "gllvmTMB")
    }
  }

  M <- length(fits)
  if (M < 2L) {
    stop("Need at least 2 fits to pool; got ", M, ".", call. = FALSE)
  }

  # MCMCglmm detection -- Rubin's rules don't apply cleanly to posteriors.
  if (inherits(fits[[1]], "MCMCglmm")) {
    stop(
      "pool_mi() applies Rubin's rules and is not appropriate for ",
      "MCMCglmm fits. For a Bayesian pigauto workflow, concatenate ",
      "posterior samples across imputations directly: ",
      "`coda::as.mcmc(do.call(rbind, lapply(fits, function(f) f$Sol)))`. ",
      "For the frequentist Rubin's-rules path, see ",
      "`vignette('mixed-types', package = 'pigauto')`.",
      call. = FALSE
    )
  }

  # brms detection -- Bayesian fits are pooled by concatenating draws.
  if (inherits(fits[[1]], "brmsfit")) {
    stop(
      "pool_mi() applies Rubin's rules and is not appropriate for ",
      "brmsfit objects. Bayesian fits are pooled by concatenating ",
      "posterior draws across imputations, not by Rubin's rules. Fit ",
      "all imputations in one call with ",
      "`brms::brm_multiple(formula, data = mi$datasets)`, or combine ",
      "existing fits with `brms::combine_models()`.",
      call. = FALSE
    )
  }

  if (!is.numeric(conf.level) || length(conf.level) != 1L ||
      !is.finite(conf.level) || conf.level <= 0 || conf.level >= 1) {
    stop("`conf.level` must be a single number strictly between 0 and 1.",
         call. = FALSE)
  }

  if (!is.null(tidy_fun) &&
      (!is.null(coef_fun) || !is.null(vcov_fun))) {
    stop("`tidy_fun` cannot be combined with `coef_fun` or `vcov_fun`.",
         call. = FALSE)
  }
  if (!is.null(coef_fun) && !is.function(coef_fun)) {
    stop("`coef_fun` must be a function or `NULL`.", call. = FALSE)
  }
  if (!is.null(vcov_fun) && !is.function(vcov_fun)) {
    stop("`vcov_fun` must be a function or `NULL`.", call. = FALSE)
  }
  if (!is.null(df_fun) && !is.function(df_fun)) {
    stop("`df_fun` must be a function or `NULL`.", call. = FALSE)
  }
  if (!is.null(tidy_fun) && !is.function(tidy_fun)) {
    stop("`tidy_fun` must be a function or `NULL`.", call. = FALSE)
  }

  # ---- Extract coefficients and variance-covariance ----
  if (!is.null(tidy_fun)) {
    tidy_tables <- lapply(seq_len(M), function(i) {
      .pool_mi_validate_tidy(tidy_fun(fits[[i]]), i)
    })
    coefs <- lapply(tidy_tables, function(x) {
      stats::setNames(x$estimate, x$term)
    })
  } else {
    coef_extractor <- if (is.null(coef_fun)) .pool_mi_auto_coef else coef_fun
    vcov_extractor <- if (is.null(vcov_fun)) .pool_mi_auto_vcov else vcov_fun
    coefs <- lapply(fits, coef_extractor)
  }

  # Sanity: all elements must be numeric vectors with consistent names.
  coef_classes <- vapply(coefs, function(x) {
    is.numeric(x) && length(x) > 0L && !is.null(names(x)) &&
      !anyNA(names(x)) && all(nzchar(names(x))) &&
      !anyDuplicated(names(x)) && all(is.finite(x))
  }, logical(1))
  if (!all(coef_classes)) {
    bad <- which(!coef_classes)[1L]; x <- coefs[[bad]]
    if (is.numeric(x) && length(x) && !is.null(names(x)) && !anyNA(names(x)) && any(gone <- !is.finite(x))) {
      stop("Fit ", bad, " has no finite estimate for: ", .first_names(names(x)[gone], 5L), ". That happens when a predictor follows ",
           "from others (or a class is empty). Take it out of the model, and fit all data sets again.", call. = FALSE)
    }
    stop("The coefficient extractor must return a finite, uniquely named ",
         "numeric vector for every fit.",
         call. = FALSE)
  }

  nm_ref <- names(coefs[[1]])
  nm_ok  <- vapply(coefs, function(x) setequal(names(x), nm_ref),
                   logical(1))
  if (!all(nm_ok)) {
    # Diagnostic: show which fits deviated.
    offenders <- which(!nm_ok)
    stop(
      "Coefficient names differ across fits. Rubin's rules require a ",
      "common set of terms. First offending fit: fit ", offenders[1],
      ". Missing terms: ", paste(setdiff(nm_ref, names(coefs[[offenders[1]]])),
                                  collapse = ", "),
      ". Extra terms: ", paste(setdiff(names(coefs[[offenders[1]]]), nm_ref),
                                collapse = ", "),
      call. = FALSE
    )
  }

  # M x p matrix of coefficients
  coef_mat <- do.call(rbind, lapply(coefs, function(x) unname(x[nm_ref])))
  # Each coefficient in units of its own size, and each variance in units of its
  # own (`by`: the ratio of the two). They are powers of two, so without rounding:
  # squares of very small or large numbers do not fit in a double, and next to a
  # very large coefficient a small standard error would become 0.
  unit <- function(size) { size[!(size > 0)] <- 1; 2^pmin(floor(log2(size)), 1023) }

  ratio <- function(se) {
    spread <- pmax(se / size, apply(sweep(coef_mat, 2L, size, "/"), 2L, stats::sd))
    1 / pmax(unit(spread), 2^-1000)
  }

  # Per-fit diagonal of vcov (within-imputation variance of each coef)
  vars_mat <- matrix(NA_real_, nrow = M, ncol = length(nm_ref))
  if (!is.null(tidy_fun)) {
    se_mat <- do.call(rbind, lapply(tidy_tables, function(x) {
      unname(stats::setNames(x$std.error, x$term)[nm_ref])
    }))
    size <- unit(pmax(apply(abs(coef_mat), 2L, max), apply(se_mat, 2L, max)))
    by <- ratio(apply(se_mat, 2L, max))
    vars_mat[,] <- sweep(se_mat, 2L, size / by, "/")^2
  } else {
    for (i in seq_len(M)) {
      V <- .pool_mi_validate_vcov(vcov_extractor(fits[[i]]), nm_ref, i,
                                  fit_terms = names(coefs[[i]]))
      vars_mat[i, ] <- diag(V)
    }
    size <- unit(pmax(apply(abs(coef_mat), 2L, max), sqrt(apply(vars_mat, 2L, max))))
    by <- ratio(sqrt(apply(vars_mat, 2L, max)))
    vars_mat <- sweep(sweep(vars_mat, 2L, size / by, "/"), 2L, size / by, "/")
  }

  coef_mat <- sweep(coef_mat, 2L, size, "/")

  # ---- Rubin's rules ----
  theta_bar <- colMeans(coef_mat)
  W <- colMeans(vars_mat)                         # within-imputation
  # M >= 2 was required after removing failed fits. apply(var) uses M-1.
  B <- apply(coef_mat, 2, stats::var) * by * by
  total_var <- W + (1 + 1 / M) * B                # total variance T
  se_pool   <- sqrt(total_var)

  # Relative increase in variance, including both W == 0 limits. A fully
  # deterministic quantity (W == B == 0) has no missing information; a
  # quantity with W == 0 and B > 0 has all of its uncertainty between draws.
  r <- rep(NA_real_, length(W))
  r[W > 0] <- (1 + 1 / M) * B[W > 0] / W[W > 0]
  r[W == 0 & B > 0] <- Inf
  r[W == 0 & B == 0] <- 0
  lambda <- ifelse(total_var > 0,
                   (1 + 1 / M) * B / total_var,
                   0)

  # ---- Degrees of freedom ----
  # Classical Rubin (1987): v_old = (M-1)(1 + 1/r)^2
  #   With r -> Inf (all variance between-imputation) this collapses to
  #   v_old = M - 1, which is the right limit for pure MC noise.
  v_old <- rep(Inf, length(r))
  positive_r <- is.finite(r) & r > 0
  v_old[positive_r] <- (M - 1) * (1 + 1 / r[positive_r])^2
  v_old[is.infinite(r)] <- M - 1

  # Barnard-Rubin (1999) refinement if complete-data df is available.
  if (!is.null(df_fun)) {
    nu_com <- df_fun(fits[[1]])
    if (!is.numeric(nu_com) || length(nu_com) != 1L ||
        !is.finite(nu_com) || nu_com <= 0) {
      stop("`df_fun()` must return one finite positive number.",
           call. = FALSE)
    }
    v_obs <- ((nu_com + 1) / (nu_com + 3)) * nu_com * (1 - lambda)
    v_bar <- v_old
    has_observed_df <- v_obs > 0 & total_var > 0
    v_bar[has_observed_df] <-
      1 / (1 / v_old[has_observed_df] + 1 / v_obs[has_observed_df])
  } else {
    v_bar <- v_old
  }

  # ---- Fraction of missing information and inference ----
  fmi <- rep(1, length(r))
  finite_r <- is.finite(r)
  fmi[finite_r] <-
    (r[finite_r] + 2 / (v_bar[finite_r] + 3)) / (r[finite_r] + 1)
  fmi[total_var == 0] <- 0

  t_stat <- ifelse(se_pool > 0, theta_bar / se_pool * by, NA_real_)
  # Two-sided p-value. Guard against se_pool == 0 (constant coefficient).
  p_val <- ifelse(
    se_pool > 0,
    2 * stats::pt(-abs(t_stat), df = v_bar),
    NA_real_
  )
  alpha <- 1 - conf.level
  q <- stats::qt(1 - alpha / 2, df = v_bar)
  se_pool <- se_pool / by
  conf_lo <- theta_bar - q * se_pool
  conf_hi <- theta_bar + q * se_pool
  theta_bar <- theta_bar * size; se_pool <- se_pool * size   # back to the units given
  conf_lo <- conf_lo * size; conf_hi <- conf_hi * size

  out <- data.frame(
    term      = nm_ref,
    estimate  = theta_bar,
    std.error = se_pool,
    df        = v_bar,
    statistic = t_stat,
    p.value   = p_val,
    conf.low  = conf_lo,
    conf.high = conf_hi,
    fmi       = fmi,
    riv       = r,
    stringsAsFactors = FALSE,
    row.names = NULL
  )
  attr(out, "m") <- M
  attr(out, "conf.level") <- conf.level
  if (!is.null(workflow)) attr(out, "mi_workflow") <- workflow
  if (!is.null(tree_index)) {
    attr(out, "tree_index") <- tree_index
    attr(out, "n_trees") <- n_trees
    attr(out, "m_per_tree") <- m_per_tree
  }
  class(out) <- c("pigauto_pooled", "data.frame")
  if (unverified_bare) {
    warning("pool_mi() received a bare fit list with unverified provenance; ",
            "Rubin arithmetic will run, but the imputation workflow was not ",
            "validated by pigauto.", call. = FALSE)
  }
  out
}


.pool_mi_auto_coef <- function(fit) {
  if (inherits(fit, "gllvmTMB_multi")) {
    .pool_mi_validate_backend_status(fit, "gllvmTMB")
    td <- .pool_mi_gllvm_tidy(fit)
    return(stats::setNames(td$estimate, td$term))
  }

  if (inherits(fit, "drmTMB")) {
    .pool_mi_validate_backend_status(fit, "drmTMB")
    blocks <- .pool_mi_drm_coef_blocks(fit)
    if (!is.list(blocks) || is.null(names(blocks))) {
      stop("The drmTMB fixed-effect adapter could not find named ",
           "distributional coefficient blocks.", call. = FALSE)
    }
    if (!length(blocks) || anyNA(names(blocks)) || any(!nzchar(names(blocks))) ||
        anyDuplicated(names(blocks)) || any(vapply(blocks, function(x) {
          !is.numeric(x) || !length(x) || is.null(names(x)) ||
            anyNA(names(x)) || any(!nzchar(names(x))) ||
            anyDuplicated(names(x))
        }, logical(1)))) {
      stop("The drmTMB adapter requires uniquely named fixed-effect terms ",
           "within uniquely named coefficient components.", call. = FALSE)
    }
    return(.pool_mi_drm_blocks_to_coef(blocks))
  }

  if (inherits(fit, "glmmTMB")) {
    return(glmmTMB::fixef(fit)$cond)
  }
  if (inherits(fit, "merMod")) {
    return(lme4::fixef(fit))
  }
  if (inherits(fit, "lme")) {
    return(nlme::fixef(fit))
  }

  stats::coef(fit)
}


.pool_mi_auto_vcov <- function(fit) {
  if (inherits(fit, "gllvmTMB_multi")) {
    td <- .pool_mi_gllvm_tidy(fit)
    V <- diag(td$std.error^2, nrow = nrow(td))
    dimnames(V) <- list(td$term, td$term)
    return(V)
  }
  if (inherits(fit, "glmmTMB")) {
    return(stats::vcov(fit)$cond)
  }
  stats::vcov(fit)
}


.pool_mi_gllvm_tidy <- function(fit) {
  package <- "gllvmTMB"
  namespace <- .pool_mi_require_namespace(package)
  method <- utils::getS3method(
    "tidy", "gllvmTMB_multi", optional = TRUE, envir = namespace
  )
  if (is.null(method)) {
    stop("The gllvmTMB fixed-effect adapter requires the package that created ",
         "the fit to be installed and to provide tidy.gllvmTMB_multi().",
         call. = FALSE)
  }
  .pool_mi_validate_tidy(method(fit, effects = "fixed"), "gllvmTMB")
}

.pool_mi_require_namespace <- function(package) {
  tryCatch(
    loadNamespace(package),
    error = function(e) {
      stop("The automatic ", package, " adapter requires the package that ",
           "created the fit to be installed and loadable at runtime: ",
           conditionMessage(e), call. = FALSE)
    }
  )
}

.pool_mi_drm_coef_blocks <- function(fit) {
  .pool_mi_require_namespace("drmTMB")
  stats::coef(fit)
}

.pool_mi_drm_blocks_to_coef <- function(blocks) {
  values <- unlist(blocks, use.names = FALSE)
  block_names <- rep(names(blocks), lengths(blocks))
  term_names <- unlist(lapply(blocks, names), use.names = FALSE)
  names(values) <- paste0(block_names, ":", term_names)
  values
}

.pool_mi_validate_backend_status <- function(fit, backend) {
  if (identical(backend, "drmTMB")) {
    convergence <- fit$opt$convergence
    hessian_ok <- fit$sdr$pdHess
  } else if (identical(backend, "gllvmTMB")) {
    convergence <- fit$opt$convergence
    hessian_ok <- fit$sd_report$pdHess
  } else {
    stop("Unknown optional backend: ", backend, call. = FALSE)
  }
  if (!is.numeric(convergence) || length(convergence) != 1L ||
      !is.finite(convergence) || convergence != 0) {
    stop(backend, " fit has a non-zero or invalid convergence code; refusing ",
         "to pool fixed effects from an unconverged fit.", call. = FALSE)
  }
  if (!is.logical(hessian_ok) || length(hessian_ok) != 1L ||
      is.na(hessian_ok) || !hessian_ok) {
    stop(backend, " fit does not report a positive-definite Hessian; refusing ",
         "to pool fixed effects from an invalid covariance estimate.",
         call. = FALSE)
  }
  invisible(TRUE)
}


.pool_mi_validate_tidy <- function(x, fit_index) {
  label <- paste0("fit ", fit_index)
  required <- c("term", "estimate", "std.error")
  if (!is.data.frame(x) || !all(required %in% names(x)) || nrow(x) == 0L) {
    stop("`tidy_fun()` must return a non-empty data.frame with `term`, ",
         "`estimate`, and `std.error` columns for ", label, ".",
         call. = FALSE)
  }
  if (!is.character(x$term) || anyNA(x$term) || any(!nzchar(x$term)) ||
      anyDuplicated(x$term)) {
    stop("`tidy_fun()` returned missing, empty, or duplicate terms for ",
         label, ".", call. = FALSE)
  }
  if (!is.numeric(x$estimate) || any(!is.finite(x$estimate)) ||
      !is.numeric(x$std.error) || any(!is.finite(x$std.error)) ||
      any(x$std.error < 0)) {
    stop("`tidy_fun()` must return finite numeric estimates and finite ",
         "non-negative standard errors for ", label, ".", call. = FALSE)
  }
  x[, required, drop = FALSE]
}


# terms: the order wanted. fit_terms: the order of the coefficients of this fit,
# which is the order of a covariance matrix without names.
.pool_mi_validate_vcov <- function(V, terms, fit_index, fit_terms = terms) {
  if (!is.matrix(V) && !inherits(V, "Matrix")) {
    stop("The covariance extractor must return a base matrix or Matrix ",
         "object for fit ", fit_index, ".", call. = FALSE)
  }
  V <- as.matrix(V)
  if (!is.numeric(V) || nrow(V) != ncol(V)) {
    stop("The covariance matrix must be numeric and square for fit ",
         fit_index, ".", call. = FALSE)
  }

  rn <- rownames(V)
  cn <- colnames(V)
  if (xor(is.null(rn), is.null(cn))) {
    stop("The covariance matrix must have both row and column names, or ",
         "neither, for fit ", fit_index, ".", call. = FALSE)
  }
  if (!is.null(rn)) {
    if (anyDuplicated(rn) || anyDuplicated(cn) || !setequal(rn, cn) ||
        !all(terms %in% rn)) {
      stop("Covariance row/column names do not align with coefficient ",
           "terms for fit ", fit_index, ".", call. = FALSE)
    }
    V <- V[terms, terms, drop = FALSE]
  } else if (nrow(V) != length(terms)) {
    stop("An unnamed covariance matrix must have exactly one row per ",
         "coefficient for fit ", fit_index, ".", call. = FALSE)
  } else {
    dimnames(V) <- list(fit_terms, fit_terms)
    V <- V[terms, terms, drop = FALSE]
  }

  if (any(!is.finite(V))) {
    stop("The selected covariance block contains non-finite values for fit ",
         fit_index, ".", call. = FALSE)
  }
  symmetry_error <- max(abs(V - t(V)))
  symmetry_scale <- max(1, max(abs(V)))
  if (symmetry_error > 1e-8 * symmetry_scale) {
    stop("The selected covariance block is not symmetric for fit ",
         fit_index, ".", call. = FALSE)
  }
  if (any(diag(V) < 0)) {
    stop("The covariance diagonal contains negative values for fit ",
         fit_index, ".", call. = FALSE)
  }
  V
}


#' @rdname pool_mi
#' @param x A pooled coefficient table.
#' @param digits Number of significant digits used for the displayed table.
#' @param ... Ignored. Included for compatibility with the base \code{print()}
#'   generic.
#' @section Printing:
#' Prints coefficients, retained-fit count, confidence level and an FMI-based imputation-count suggestion. That suggestion is a stability heuristic, not a validity check. The `...` argument is currently unused.
#' @return The print method returns `x` invisibly.
#' @export
print.pigauto_pooled <- function(x, digits = 4, ...) {
  M <- attr(x, "m")
  cl <- attr(x, "conf.level")
  cat(sprintf("Pooled estimates from %d multiply-imputed fits (Rubin's rules)\n",
              M))
  cat(sprintf("Confidence level: %.0f%%\n\n", 100 * cl))

  # Pretty-print with rounded numerics.
  df_show <- x
  num_cols <- vapply(df_show, is.numeric, logical(1))
  df_show[num_cols] <- lapply(df_show[num_cols], function(v) {
    # (a very small p-value as 1.2e-160, not as a row of zeros)
    ifelse(!is.na(v) & v != 0 & abs(v) < 1e-4, formatC(v, digits = max(1L, digits - 1L), format = "e"),
           formatC(v, digits = digits, format = "fg", flag = "#"))
  })
  class(df_show) <- "data.frame"
  print(df_show, row.names = FALSE)

  # Interpretation hint on fraction of missing information.
  max_fmi <- suppressWarnings(max(x$fmi, na.rm = TRUE))
  # (rule of thumb: at least 100 x fmi imputations)
  # (M is unknown when only some columns of the table were kept)
  known <- is.numeric(M) && length(M) == 1L && is.finite(M)
  if (is.finite(max_fmi) && max_fmi > 0.5 && (!known || M < ceiling(100 * max_fmi))) {
    cat(sprintf(
      if (known) "\nNote: max fmi = %.2f. Consider M >= %d imputations for stable SEs.\n" else
        "\nNote: max fmi = %.2f. At least %d imputations are advised for stable SEs.\n",
      max_fmi, ceiling(100 * max_fmi)
    ))
  }
  invisible(x)
}
