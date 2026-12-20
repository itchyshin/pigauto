# Internal comparison helper for the joint and separate engines.
impute_sparse <- function(traits, tree, trait_types, targets = rownames(traits),
                          method = c("separate", "joint")) {
  method <- match.arg(method)
  if (!is.data.frame(traits) || !is.character(trait_types) ||
      !length(trait_types) || is.null(names(trait_types)) ||
      !all(names(trait_types) %in% names(traits)) ||
      !all(trait_types %in% c("continuous", "binary"))) {
    stop("Declare continuous or binary trait columns by name.", call. = FALSE)
  }
  encoded <- traits
  for (nm in names(trait_types)) {
    x <- traits[[nm]]
    if (trait_types[[nm]] == "binary" && is.factor(x) && nlevels(x) == 2L) {
      encoded[[nm]] <- as.integer(x) - 1L
    } else if (!is.numeric(x) || is.object(x) ||
               (trait_types[[nm]] == "continuous" && !is.double(x))) {
      stop("Unsupported column type for ", nm, ". See ?impute.", call. = FALSE)
    }
  }
  fit <- .sparse_tree_impute_aligned(encoded, .sparse_tree_topology(tree), targets,
                                     trait_types, joint = method == "joint")
  fit$method <- method
  completed <- traits[match(targets, rownames(traits)), names(trait_types), drop = FALSE]
  rownames(completed) <- targets
  by_trait <- split(fit$predictions, fit$predictions$trait)
  for (nm in names(trait_types)) {
    p <- by_trait[[nm]]
    fill <- p$status == "imputed"
    values <- p$estimate[fill]
    if (trait_types[[nm]] == "binary") {
      values <- as.integer(values >= 0.5)
      if (is.factor(completed[[nm]])) {
        values <- levels(completed[[nm]])[values + 1L]
      }
    }
    completed[[nm]][fill] <- values
  }
  fit$completed <- completed
  fit
}

# Explicit targets use the same contract for point and posterior prediction.
.sparse_targets <- function(targets, traits, tree) {
  if (is.null(targets)) return(rownames(traits))
  if (!is.character(targets) || !length(targets) || anyNA(targets) ||
      any(!nzchar(targets)) || anyDuplicated(targets)) {
    stop("Supply distinct, nonempty species names in targets.", call. = FALSE)
  }
  absent <- setdiff(targets, tree$tip.label)
  if (length(absent)) {
    stop("Target species absent from the tree: ",
         paste(utils::head(absent, 5L), collapse = ", "), call. = FALSE)
  }
  targets
}

.sparse_input <- function(traits, tree, trait_types, targets, log_transform, draws = FALSE) {
  if (!is.data.frame(traits) || anyDuplicated(names(traits)) ||
      anyNA(names(traits)) || any(!nzchar(names(traits))) ||
      !is.logical(log_transform) || length(log_transform) != 1L || is.na(log_transform)) {
    stop("Supply a named trait data frame and TRUE or FALSE for log_transform.")
  }
  if (draws && !all(rownames(traits) %in% tree$tip.label)) {
    stop("Supply one row per species on the tree for joint draws.")
  }
  types <- vapply(traits, function(x) {
    if (is.logical(x) || (is.factor(x) && !is.ordered(x) && nlevels(x) == 2L)) {
      "binary"
    } else if (is.double(x) && !is.object(x)) "continuous" else "unsupported"
  }, "")
  if (!is.null(trait_types)) {
    if (!is.character(trait_types) || is.null(names(trait_types)) ||
        anyDuplicated(names(trait_types)) || !all(names(trait_types) %in% names(traits))) {
      stop("Supply named trait_types for columns in traits.")
    }
    types[names(trait_types)] <- trait_types
  }
  if (!all(types %in% c("continuous", "binary")) || any(vapply(traits, is.ordered, TRUE))) {
    stop("Sparse Joint supports continuous and binary traits only.")
  }
  if (length(types) < 2L || !any(types == "continuous")) {
    stop("Joint prediction needs at least two traits including a continuous trait.")
  }
  targets <- .sparse_targets(targets, traits, tree)
  x <- traits
  logged <- character()
  for (nm in names(types)) {
    v <- x[[nm]]
    if (!is.null(dim(v))) stop("Expected a trait vector in ", nm)
    if (types[nm] == "binary") {
      if (is.factor(v) && nlevels(v) == 2L) v <- as.integer(v) - 1L
      if (is.logical(v)) v <- as.integer(v)
      if (!is.numeric(v) || is.object(v) || !all(v[!is.na(v)] %in% 0:1)) {
        stop("Expected two binary states in ", nm)
      }
      x[[nm]] <- v
    } else if (!is.numeric(v) || is.object(v)) {
      stop("Expected numeric measurements in ", nm)
    }
    if (types[nm] == "continuous" && is.numeric(x[[nm]]) && !is.object(x[[nm]])) {
      if (is.integer(x[[nm]])) x[[nm]] <- as.double(x[[nm]])
      if (log_transform && all(x[[nm]] > 0, na.rm = TRUE)) {
        x[[nm]] <- log(x[[nm]])
        logged <- c(logged, nm)
      }
    }
  }
  list(x = x, types = types, targets = targets, logged = logged)
}

.impute_sparse_joint <- function(traits, tree, trait_types, targets, log_transform) {
  input <- .sparse_input(traits, tree, trait_types, targets, log_transform)
  targets <- input$targets
  types <- input$types
  logged <- input$logged
  # Keep factors in the original data for level-preserving point decoding.
  x <- input$x
  for (nm in names(types)) if (is.factor(traits[[nm]])) x[[nm]] <- traits[[nm]]
  fit <- impute_sparse(x, tree, types, targets, method = "joint")
  p <- fit$predictions
  original <- traits[match(targets, rownames(traits)), , drop = FALSE]
  for (nm in names(types)) {
    if (is.logical(traits[[nm]])) fit$completed[[nm]] <- as.logical(fit$completed[[nm]])
    if (!nm %in% logged) next
    j <- p$trait == nm
    mu <- p$estimate[j]
    v <- p$variance[j]
    obs <- original[[nm]]
    y <- exp(mu)
    y[!is.na(obs)] <- obs[!is.na(obs)]
    p$observed[j] <- obs
    p$estimate[j] <- y
    p$predictive_sd[j] <- exp(mu + v/2) * sqrt(expm1(v))
    p$variance[j] <- p$predictive_sd[j]^2
    fit$completed[[nm]] <- y
    fit$diagnostics[[nm]]$log_transform <- TRUE
  }
  ok <- p$status == "imputed"
  if (any(!is.finite(p$estimate[ok]) | !is.finite(p$variance[ok]))) {
    stop("Non-finite prediction on the original scale. Check units and transformation.")
  }
  fit$predictions <- p
  fit$imputed_mask <- matrix(ok, nrow = length(targets), ncol = ncol(traits),
                             dimnames = list(targets, names(traits)))
  fit$engine <- "sparse_joint"
  fit$reml_fit <- .reml_draw_source(traits, tree, types, targets, log_transform,
                                    fit$reml_parameters, "sparse_joint")
  fit$reml_parameters <- NULL
  fit
}
