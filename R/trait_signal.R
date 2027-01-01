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
#'   `"continuous"`, `"binary"`, `"categorical"` (classes without an order) or `"ordinal"` (classes with an
#'   order). Logical and two-level factors are binary; factors with more levels are categorical or, if
#'   ordered, ordinal. Numeric measurements are continuous. Explicitly declare numeric
#'   0/1 indicators as binary.
#' @param log_transform Whether to take the natural log of continuous measurements. Left out, it follows
#'   the rule of [impute()]: a trait whose measured values are all positive is logged, and any other
#'   numeric trait is not (a message says so when one or a few values stop it). Set it to `TRUE`
#'   yourself to log every continuous trait; they must then be positive. `FALSE` uses the supplied
#'   scale. Whole numbers are treated like other numbers here, whereas [impute()] takes them as counts. Up to version
#'   0.14.0 the default was `FALSE`.
#' @param classes What to estimate for traits with classes: `"lambda"` (default), on the same 0 to 1 scale as
#'   for numbers, or `"alpha"`, the decay rate of `phylolm::phyloglm()` that versions up to 0.15.1 gave (an ordered trait then
#'   gives one row per step, `size >= medium`).
#' @return A data frame with the trait, number of measured species (`n_obs`),
#'   fitted scale, parameter, estimate, status and any diagnostic message.
#'   Traits with fewer than 20 observations, constant traits and failed fits
#'   return an NA estimate. Check warnings and boundary estimates before use.
#'   So do classes with fewer than 10 species (`rare_class`).
#'   For classes, `boundary` says that lambda is at 0 or 1: the data fit no value between better, often because a class is rare.
#'
#'   A trait with three or more classes without an order gives one row per class: that class against all
#'   others (`growth = herb`).
#' @details
#' **Lambda** is the share of the variance between species that follows the tree: a repeatability (intra-class
#' correlation) in which relatives take the place of repeated measurements. Near zero, relatives do not
#' resemble each other more than other species; at one, the trait follows Brownian motion on the tree.
#'
#' - Numbers, including counts: \href{https://search.r-project.org/CRAN/refmans/phylolm/html/phylolm.html}{\code{phylolm::phylolm()}}
#'   estimates it by maximum likelihood. For small counts the chance in each count is part of the variance, so lambda is
#'   lower than for what lies behind the count.
#' - Yes/no and ordered traits: a class is a cut of an unseen numeric trait (a threshold or probit model, as in [impute()]).
#'   Lambda is that of the unseen trait: the variance that follows the tree divided by the total, with the variance of the
#'   probit link in the total (Nakagawa & Schielzeth 2010). It does not depend on how common a class is, so it can be compared
#'   between traits. Classes say less than numbers, so it is less certain: a rare class or a few hundred species give only a
#'   rough value.
#' - Classes without an order: one lambda per class, that class against all others. There is no agreed single value for
#'   such a trait, and this one needs no reference class.
#'
#' `classes = "alpha"` gives the alpha of \href{https://search.r-project.org/CRAN/refmans/phylolm/html/phyloglm.html}{\code{phylolm::phyloglm()}},
#' a penalized phylogenetic logistic regression, instead. A smaller alpha means slower loss of resemblance with evolutionary
#' distance. It depends on the tree's branch-length units and cannot be compared with lambda.
#'
#' Lambda here comes from each trait alone. It is not genetic heritability and does not replace the lambda that
#' [impute()] estimates with all traits together. Missing observations can change which clades contribute to each estimate.
#' The models use tree traversals. Runtime also depends on optimization and
#' tree shape. Try a representative subset before fitting a very large tree.
#' The optional phylolm package is needed for numbers and for alpha.
#' @references Nakagawa S, Schielzeth H (2010). Repeatability for Gaussian and non-Gaussian data: a practical guide for
#'   biologists. Biological Reviews 85, 935-956. \doi{10.1111/j.1469-185X.2010.00141.x}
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
trait_signal <- function(traits, tree, trait_types = NULL, log_transform = TRUE, classes = c("lambda", "alpha")) {
  # Left out, the rule of impute(): a trait is logged when its measured values are all positive.
  auto_log <- missing(log_transform)
  force(traits); alpha <- match.arg(classes) == "alpha"
  .local_threads()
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
       !all(trait_types %in% c("binary", "continuous", "categorical", "ordinal")))) {
    stop("Use named trait_types with values 'continuous', 'binary', 'categorical' or 'ordinal'.", call. = FALSE)
  }
  if (!is.logical(log_transform) || length(log_transform) != 1L || is.na(log_transform)) {
    stop("log_transform must be TRUE or FALSE.", call. = FALSE)
  }

  # A trait with three or more classes becomes a yes/no trait for each class, except an ordered one with lambda.
  columns <- list()
  for (nm in names(traits)) {
    x <- traits[[nm]]
    type <- if (nm %in% names(trait_types)) trait_types[[nm]] else if (is.ordered(x)) "ordinal" else if (is.factor(x)) "categorical" else ""
    if (!type %in% c("categorical", "ordinal")) { columns[[nm]] <- x; next }
    if (type == "ordinal" && is.character(x)) {
      stop("Give ", nm, " as an ordered factor, so that the order of its classes is known.", call. = FALSE)
    }
    x <- droplevels(as.factor(x)); lev <- levels(x)
    trait_types <- trait_types[names(trait_types) != nm]
    new <- if (length(lev) < 3L) {
      stats::setNames(list(x == lev[length(lev)]), nm)
    } else if (type == "categorical") {
      stats::setNames(lapply(lev, function(k) x == k), paste(nm, "=", lev))
    } else if (alpha) {
      stats::setNames(lapply(seq_along(lev)[-1L], function(k) as.integer(x) >= k), paste(nm, ">=", lev[-1L]))
    } else {
      stats::setNames(list(factor(x, ordered = TRUE)), nm)
    }
    columns <- c(columns, new)
  }

  do.call(rbind, lapply(names(columns), function(nm) {
    x <- columns[[nm]]
    if (is.ordered(x) && nlevels(x) > 2L && !nm %in% names(trait_types)) {
      n <- sum(!is.na(x))
      result <- data.frame(trait = nm, n_obs = n, scale = "ordinal", parameter = "lambda",
                           estimate = NA_real_, status = "ok", message = "")
      if (n < 20L) { result$status <- "too_few_tips"; return(result) }
      return(.fit_class_signal(as.integer(x), species, tree, result))
    }
    binary <- if (nm %in% names(trait_types)) {
      trait_types[[nm]] == "binary"
    } else {
      is.factor(x) || is.logical(x)
    }
    if (binary && is.factor(x) && nlevels(x) == 2L) {
      x <- as.integer(x) - 1L
    }
    if (is.object(x) || !is.null(dim(x)) || !(is.numeric(x) || (binary && is.logical(x)))) {
      stop("Use numeric measurements, logical values or a factor for ", nm, ".", call. = FALSE)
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
                         parameter = if (binary && alpha) "alpha" else "lambda",
                         estimate = NA_real_, status = "ok", message = "")
    if (length(values) < 20L || length(unique(values)) < 2L) {
      result$status <- if (length(values) < 20L) "too_few_tips" else "constant"
      return(result)
    }
    if (binary && !alpha) return(.fit_class_signal(values + 1L, species[observed], tree, result))
    # (lambda has no unit; squares of very large or small numbers would not fit)
    if (!binary) { values <- values / max(abs(values)); values <- values - mean(values) }
    if (!binary && any(values != 0)) values <- values / max(abs(values))
    if (!requireNamespace("phylolm", quietly = TRUE)) {
      stop("Install the phylolm package to use trait_signal() for ", if (binary) "alpha." else "numbers.", call. = FALSE)
    }
    data <- data.frame(value = values, row.names = species[observed])
    .fit_trait_signal(data, tree, binary, result)
  }))
}

.fit_trait_signal <- function(data, tree, binary, result) {
  warnings <- character()
  fit <- tryCatch(withCallingHandlers({
    subtree <- ape::keep.tip(tree, rownames(data))
    subtree$root.edge <- 0      # (phylolm then starts at the first node, also without a root)
    .need_shared_branch(subtree)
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

.need_shared_branch <- function(tree) {
  inner <- tree$edge[, 2L] > length(tree$tip.label)
  if (!any(tree$edge.length[inner] > 1e-8 * max(tree$edge.length))) {
    stop("These species share no branch of the tree, so it says nothing about the signal.", call. = FALSE)
  }
}

# Lambda of the unseen numeric trait behind the classes 1, 2, ... (`k`): the model of impute() for this trait alone.
# Two classes: latent variance 1 in total, so the tree part is the share. More classes: the distance between the cuts
# matters. Relatives are alike, so species spread less around their own mean than the total variance says, and cuts
# taken from the class frequencies lie too far apart (lambda 0.42 instead of 0.60 in simulations). So each species
# enters as one row with row variance 1 (the probit link), and the distance is fitted, as for several rows per species.
.fit_class_signal <- function(k, species, tree, result) {
  ok <- !is.na(k)
  if (sum(ok) - max(tabulate(k[ok])) < 10L) {
    result$status <- "rare_class"
    result$message <- "Fewer than 10 species are outside the commonest class."
    return(result)
  }
  value <- tryCatch({
    subtree <- ape::keep.tip(tree, species[ok])
    .need_shared_branch(subtree)
    k <- k[ok][match(subtree$tip.label, species[ok])]
    L <- matrix(as.numeric(k), dimnames = list(subtree$tip.label, result$trait))
    n_class <- max(k)
    if (n_class == 2L) {
      fit <- .joint_pmm_tree(L, subtree, cuts = list(0), par_var = FALSE)
      unname(fit$lambda[1L])
    } else {
      counts <- matrix(0, length(k), n_class); counts[cbind(seq_along(k), k)] <- 1
      cuts <- stats::qnorm(cumsum(colMeans(counts))[-n_class])
      fit <- .joint_pmm_tree(L, subtree, cuts = list(cuts), par_var = FALSE, counts = list(counts), within = 1)
      fit$Sigma_phy[1L] / (fit$Sigma_phy[1L] + fit$Sigma_res[1L] + 1)
    }
  }, error = identity)
  if (is.numeric(value) && length(value) == 1L && is.finite(value)) {
    result$estimate <- value
    if (value < 1e-4 || value > 1 - 1e-4) result$status <- "boundary"
    return(result)
  }
  result$status <- "failed"
  result$message <- if (inherits(value, "error")) conditionMessage(value) else "No finite, converged estimate."
  result
}
