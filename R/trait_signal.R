#' Estimate phylogenetic signal separately for each measured trait
#'
#' How strongly do related species resemble each other in leaf area or growth
#' form? Fit an intercept-only model for each trait using its observed tips.
#' This diagnostic is independent of [impute()] and [multi_impute()].
#'
#' @param traits Data frame with one row per species and species names as row
#'   names. Include only the traits of interest. Species that are not on the tree are left out, with a message.
#' @param tree `phylo` tree with unique tip labels and branch lengths of zero or more, as in [impute()]. A
#'   tree without a root is read from its first node, and a branch of length zero counts as a very short one.
#' @param trait_types Named character vector of optional overrides,
#'   `"continuous"` or `"binary"`. Logical and two-level unordered factors are
#'   binary. Numeric measurements are continuous. Explicitly declare numeric
#'   0/1 indicators as binary.
#' @param log_transform Whether to take the natural log of continuous measurements. Left out, it follows
#'   the rule of [impute()]: a trait whose measured values are all positive is logged, and any other
#'   numeric trait is not (a message says so when one or a few values stop it). Set it to `TRUE`
#'   yourself to log every continuous trait; they must then be positive. `FALSE` uses the supplied
#'   scale. Whole numbers are treated like other numbers here, whereas [impute()] takes them as counts. Up to version
#'   0.14.0 the default was `FALSE`.
#' @return A data frame with the trait, number of measured species (`n_obs`),
#'   fitted scale, parameter, estimate, status and any diagnostic message.
#'   Traits with fewer than 20 observations, constant traits and failed fits
#'   return an NA estimate. Check warnings and boundary estimates before use.
#' @details
#' Install the optional phylolm package to run this diagnostic. For continuous
#' measurements, \href{https://search.r-project.org/CRAN/refmans/phylolm/html/phylolm.html}{\code{phylolm::phylolm()}} estimates Pagel's lambda by maximum
#' likelihood. Near zero indicates little phylogenetic covariance and one
#' corresponds to Brownian covariance. For binary traits,
#' \href{https://search.r-project.org/CRAN/refmans/phylolm/html/phyloglm.html}{\code{phylolm::phyloglm()}} uses penalized phylogenetic logistic regression.
#' A smaller alpha means slower loss of resemblance with evolutionary distance.
#' Alpha depends on the tree's branch-length units. Compare binary estimates
#' only on a common time scale.
#'
#' Lambda and alpha measure different quantities. Neither estimates genetic
#' heritability or replaces the lambda that [impute()] estimates for each trait. Missing
#' observations can change which clades contribute to each estimate.
#' The models use tree traversals. Runtime also depends on optimization and
#' tree shape. Try a representative subset before fitting a very large tree.
#' @seealso [check_pigauto()]; [impute()].
#' @examples
#' if (requireNamespace("phylolm", quietly = TRUE)) {
#'   set.seed(12)
#'   tree <- ape::rtree(250)
#'   x <- ape::rTraitCont(tree)
#'   plants <- data.frame(leaf_area = exp(x), herbaceous = x > median(x),
#'                        row.names = names(x))
#'   trait_signal(plants, tree)
#' }
#' @export
trait_signal <- function(traits, tree, trait_types = NULL, log_transform = TRUE) {
  # Left out, the rule of impute(): a trait is logged when its measured values are all positive.
  auto_log <- missing(log_transform)
  force(traits)
  .local_threads()
  if (!requireNamespace("phylolm", quietly = TRUE)) {
    stop("Install the phylolm package to use trait_signal().", call. = FALSE)
  }
  if (!is.data.frame(traits) || !nrow(traits) || !ncol(traits) ||
      anyNA(names(traits)) || any(!nzchar(names(traits))) || anyDuplicated(names(traits)) ||
      .row_names_info(traits) < 0L) {
    stop("Supply a data frame with species row names and unique trait names.", call. = FALSE)
  }
  if (!inherits(tree, "phylo") || anyNA(tree$tip.label) || any(!nzchar(tree$tip.label)) ||
      anyDuplicated(tree$tip.label)) {
    stop("Supply a phylo tree with unique tip labels.", call. = FALSE)
  }
  .mip_check_branches(tree)
  # phylolm stops at sister species without any branch between them (floor as in .mip_build_Qc()).
  depth <- ape::node.depth.edgelength(tree)[seq_along(tree$tip.label)]
  tree$edge.length <- pmax(tree$edge.length, 1e-9 * min(depth[depth > 0]))
  species <- .as_species_names(attr(traits, "row.names"))
  unmatched <- setdiff(species, tree$tip.label)
  if (length(unmatched) == length(species)) stop("No species of `traits` is on the tree.", call. = FALSE)
  if (length(unmatched)) {
    message("Left out, because they are not on the tree: ", length(unmatched), " of ", length(species), " species (",
            .first_names(unmatched), ").")
    traits <- traits[species %in% tree$tip.label, , drop = FALSE]
    species <- .as_species_names(attr(traits, "row.names"))
  }
  if (!is.null(trait_types) &&
      (!is.character(trait_types) || is.null(names(trait_types)) ||
       anyDuplicated(names(trait_types)) || !all(names(trait_types) %in% names(traits)) ||
       !all(trait_types %in% c("binary", "continuous")))) {
    stop("Use named trait_types with values 'continuous' or 'binary'.", call. = FALSE)
  }
  if (!is.logical(log_transform) || length(log_transform) != 1L || is.na(log_transform)) {
    stop("log_transform must be TRUE or FALSE.", call. = FALSE)
  }

  do.call(rbind, lapply(names(traits), function(nm) {
    x <- traits[[nm]]
    binary <- if (nm %in% names(trait_types)) {
      trait_types[[nm]] == "binary"
    } else {
      is.factor(x) || is.logical(x)
    }
    if (binary && is.factor(x) && !is.ordered(x) && nlevels(x) == 2L) {
      x <- as.integer(x) - 1L
    }
    if (is.object(x) || !is.null(dim(x)) || !(is.numeric(x) || (binary && is.logical(x)))) {
      stop("Use numeric measurements, logical values or two-level factors without an order for ", nm,
           " (for an ordered factor, use factor(x, ordered = FALSE))",
           call. = FALSE)
    }
    observed <- !is.na(x)
    values <- as.numeric(x[observed])
    if (any(!is.finite(values))) stop("Expected finite values for ", nm, call. = FALSE)
    if (binary && !all(values %in% 0:1)) stop("Expected 0 or 1 for ", nm, ".", .two_number_hint(values), call. = FALSE)
    logged <- !binary && log_transform
    if (logged && auto_log) {
      logged <- length(values) > 0L && all(values > 0)
      if (logged && !.is_flat(values) && .is_flat(log(values))) {   # (as preprocess_traits())
        message("Not log-transformed, because different values have the same logarithm in ",
                "double precision: ", nm, ".")
        logged <- FALSE
      } else if (!logged && !is.integer(x)) {
        note <- .log_blocked_note(nm, x[observed], species[observed], "The estimate depends on this. ")
        if (!is.null(note)) message(note)
      }
    }
    if (logged) {
      if (any(values <= 0)) stop("Log transformation needs positive values for ", nm, call. = FALSE)
      values <- log(values)
    }
    result <- data.frame(trait = nm, n_obs = length(values),
                         scale = if (binary) "binary" else if (logged) "log" else "original",
                         parameter = if (binary) "alpha" else "lambda",
                         estimate = NA_real_, status = "ok", message = "")
    if (length(values) < 20L || length(unique(values)) < 2L) {
      result$status <- if (length(values) < 20L) "too_few_tips" else "constant"
      return(result)
    }
    # (lambda has no unit; squares of very large or small numbers would not fit)
    if (!binary) { values <- values / max(abs(values)); values <- values - mean(values) }
    if (!binary && any(values != 0)) values <- values / max(abs(values))
    data <- data.frame(value = values, row.names = species[observed])
    .fit_trait_signal(data, tree, binary, result)
  }))
}

.fit_trait_signal <- function(data, tree, binary, result) {
  warnings <- character()
  fit <- tryCatch(withCallingHandlers({
    subtree <- ape::keep.tip(tree, rownames(data))
    subtree$root.edge <- 0      # (phylolm then starts at the first node, also without a root)
    inner <- subtree$edge[, 2L] > length(subtree$tip.label)
    if (!any(subtree$edge.length[inner] > 1e-8 * max(subtree$edge.length))) {
      stop("These species share no branch of the tree, so it says nothing about the signal.", call. = FALSE)
    }
    if (binary) {
      phylolm::phyloglm(value ~ 1, data, subtree, method = "logistic_MPLE")
    } else {
      phylolm::phylolm(value ~ 1, data, subtree, model = "lambda")
    }
  }, warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  }), error = identity)
  if (inherits(fit, "error")) {
    result$status <- "failed"
    result$message <- conditionMessage(fit)
    return(result)
  }
  estimate <- if (binary) fit$alpha else fit$optpar
  result$message <- paste(unique(warnings), collapse = " ")
  if (!is.finite(estimate) || (binary && fit$convergence != 0)) {
    result$status <- "failed"
    if (!nzchar(result$message)) result$message <- "No finite, converged estimate."
  } else {
    result$estimate <- unname(estimate)
    if (length(warnings)) result$status <- "warning"
    if (binary && fit$alphaWarn != 0) result$status <- "boundary"
  }
  result
}
