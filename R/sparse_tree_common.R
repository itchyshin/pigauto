# A rooted Brownian tree can be factored by eliminating one child per
# branch, in reverse preorder. This is the tree form of the Schur
# complement of Pigauto's extended Henderson precision. It retains
# one scalar Gaussian site per tip and never builds a tip covariance.
.sparse_tree_topology <- function(tree) {
  if (!inherits(tree, "phylo")) {
    stop("tree must be a phylo object.", call. = FALSE)
  }
  labels <- tree$tip.label
  edge <- tree$edge
  n_tip <- length(labels)
  n_node <- n_tip + tree$Nnode
  if (!is.character(labels) || n_tip < 2L || anyNA(labels) ||
      any(!nzchar(labels)) || anyDuplicated(labels) ||
      length(n_node) != 1L || !is.finite(n_node) ||
      n_node < n_tip + 1L || n_node > .Machine$integer.max ||
      n_node != floor(n_node) ||
      !is.matrix(edge) || !is.numeric(edge) || ncol(edge) != 2L ||
      nrow(edge) != n_node - 1L || anyNA(edge) ||
      any(edge < 1L | edge > n_node | edge != floor(edge)) ||
      any(edge[, 1L] <= n_tip) || anyDuplicated(edge[, 2L])) {
    stop("tree must have distinct, named tips and a rooted edge structure.",
         call. = FALSE)
  }
  if (!is.numeric(tree$edge.length) ||
      length(tree$edge.length) != nrow(edge) ||
      any(!is.finite(tree$edge.length) | tree$edge.length < 0)) {
    stop("tree must have a finite, nonnegative length for each branch.",
         call. = FALSE)
  }

  # The only node without an incoming edge is the fixed Brownian root.
  # Check reachability by visiting each parent's outgoing edges in input
  # order. This also handles polytomies and ignores stale order attributes.
  roots <- setdiff(seq_len(n_node), edge[, 2L])
  if (length(roots) != 1L || roots != n_tip + 1L) {
    stop("tree must have one internal root numbered immediately after the tips.",
         call. = FALSE)
  }
  root <- roots
  parent <- edge[, 1L]
  child <- edge[, 2L]
  edge_count <- tabulate(parent, n_node)
  if (any(edge_count[seq.int(n_tip + 1L, n_node)] == 0L)) {
    stop("Every internal tree node must have an outgoing branch.", call. = FALSE)
  }
  end <- cumsum(edge_count)
  by_parent <- order(parent, method = "radix")
  preorder <- integer(nrow(edge))
  stack <- integer(nrow(edge))
  top <- edge_count[root]
  root_edges <- seq.int(end[root], length.out = top, by = -1L)
  stack[seq_len(top)] <- by_parent[root_edges]
  for (i in seq_along(preorder)) {
    if (top == 0L) {
      stop("tree must be connected to its root.", call. = FALSE)
    }
    branch <- stack[top]
    top <- top - 1L
    preorder[i] <- branch
    node <- child[branch]
    next_count <- edge_count[node]
    if (next_count > 0L) {
      next_edges <- seq.int(end[node], length.out = next_count, by = -1L)
      stack[top + seq_len(next_count)] <- by_parent[next_edges]
      top <- top + next_count
    }
  }

  tree$edge <- edge[preorder, , drop = FALSE]
  tree$edge.length <- tree$edge.length[preorder]
  attr(tree, "order") <- "cladewise"
  depth <- ape::node.depth.edgelength(tree)
  height <- max(depth)
  if (!is.finite(height) || height <= 0) {
    stop("tree must have positive and finite root-to-tip height.",
         call. = FALSE)
  }
  # Match the archived prototype and the posterior sampler's branch floor.
  # Tip standardization then defines the Brownian *correlation* even on
  # trees with unequal root-to-tip depths.
  if (height < 1e-6) {
    tree$edge.length <- tree$edge.length / height
    height <- 1
  }
  tree$edge.length <- pmax(tree$edge.length, 1e-6 * height)
  edge_length <- tree$edge.length
  sqrt_depth <- sqrt(ape::node.depth.edgelength(tree)[seq_len(n_tip)])
  if (any(!is.finite(sqrt_depth) | sqrt_depth <= 0)) {
    stop("Adjusted root-to-tip depths must be positive and finite.", call. = FALSE)
  }
  list(tree = tree, n_tip = n_tip, n_node = n_node, root = root,
       parent = tree$edge[, 1L], child = tree$edge[, 2L],
       sqrt_depth = sqrt_depth, edge_length = edge_length)
}

.sparse_tree_input <- function(topology, y, target_rows) {
  if (!is.numeric(y) || !is.null(dim(y)) || length(y) != topology$n_tip ||
      (!is.null(names(y)) && !identical(names(y), topology$tree$tip.label)) ||
      any(!is.na(y) & !is.finite(y))) {
    stop("y must be a numeric vector in tree tip order with finite values or NA.",
         call. = FALSE)
  }
  if (is.null(target_rows)) {
    return(as.integer(which(is.na(y))))
  }
  if (!is.numeric(target_rows) || !is.null(dim(target_rows)) ||
      anyNA(target_rows) || any(target_rows < 1L | target_rows > topology$n_tip |
                                target_rows != floor(target_rows)) ||
      anyDuplicated(target_rows)) {
    stop("target_rows must contain distinct integer tip indices.", call. = FALSE)
  }
  as.integer(target_rows)
}

# precision and rhs specify exp(-precision*x^2/2 + rhs*x) at
# each tip in raw tree coordinates. Sharing up to two RHS vectors
# allows the Gaussian fit to profile an intercept with one precision
# pass. Internal node means and marginal variances are in raw units.
.sparse_tree_condition <- function(topology, precision, rhs, phy_var,
                                   variance = TRUE) {
  n_tip <- topology$n_tip
  n_node <- topology$n_node
  rhs_cols <- ncol(rhs)
  if (length(precision) != n_tip || any(!is.finite(precision) | precision < 0) ||
      !is.numeric(rhs) || any(!is.finite(rhs)) ||
      (is.null(rhs_cols) && length(rhs) != n_tip) ||
      (!is.null(rhs_cols) && (nrow(rhs) != n_tip || !rhs_cols %in% 1:2)) ||
      length(phy_var) != 1L || !is.finite(phy_var) || phy_var < 0) {
    stop("Invalid Gaussian sites or phylogenetic variance.", call. = FALSE)
  }
  if (phy_var == 0) {
    mean <- if (is.null(rhs_cols)) numeric(n_node) else matrix(0, n_node, rhs_cols)
    return(list(mean = mean, variance = if (variance) numeric(n_node),
                log_det_ratio = 0))
  }
  parent <- topology$parent
  child <- topology$child
  edge_var <- phy_var * topology$edge_length
  branch_order <- seq_along(child)
  has_second <- identical(rhs_cols, 2L)
  subtree_prec <- c(precision, numeric(n_node - n_tip))
  subtree_rhs <- c(rhs[seq_len(n_tip)], numeric(n_node - n_tip))
  if (has_second) {
    subtree_rhs_2 <- c(rhs[n_tip + seq_len(n_tip)], numeric(n_node - n_tip))
  }
  gain <- conditional_var <- numeric(length(child))
  log_det_ratio <- 0

  # Integrate each child over its branch, accumulating its Gaussian
  # likelihood at the parent. The root is fixed at zero.
  for (i in rev(branch_order)) {
    p <- parent[i]
    c <- child[i]
    scaled_prec <- edge_var[i] * subtree_prec[c]
    gain[i] <- 1 / (1 + scaled_prec)
    conditional_var[i] <- edge_var[i] * gain[i]
    log_det_ratio <- log_det_ratio + log1p(scaled_prec)
    subtree_prec[p] <- subtree_prec[p] + gain[i] * subtree_prec[c]
    subtree_rhs[p] <- subtree_rhs[p] + gain[i] * subtree_rhs[c]
    if (has_second) {
      subtree_rhs_2[p] <- subtree_rhs_2[p] + gain[i] * subtree_rhs_2[c]
    }
  }

  # Conditional moments combine with the parent's marginal moments.
  mean <- numeric(n_node)
  var <- if (variance) numeric(n_node)
  if (has_second) mean_2 <- numeric(n_node)
  for (i in branch_order) {
    p <- parent[i]
    c <- child[i]
    mean[c] <- conditional_var[i] * subtree_rhs[c] + gain[i] * mean[p]
    if (has_second) {
      mean_2[c] <- conditional_var[i] * subtree_rhs_2[c] + gain[i] * mean_2[p]
    }
    if (variance) {
      var[c] <- conditional_var[i] + gain[i]^2 * var[p]
    }
  }
  if (!is.null(rhs_cols)) {
    mean <- if (has_second) cbind(mean, mean_2, deparse.level = 0L) else matrix(mean, ncol = 1L)
  }
  list(mean = mean, variance = var, log_det_ratio = log_det_ratio)
}

# Experimental entry point for the large-tree benchmark. A data frame
# row name is a species identifier. Binary values are explicitly coded
# 0/1, with estimate denoting the probability of state 1. Each output
# trait retains the supplied target order, including unmatched targets.
.sparse_tree_impute <- function(traits, tree, targets = NULL, trait_types) {
  topology <- .sparse_tree_topology(tree)
  if (is.null(targets)) targets <- topology$tree$tip.label
  .sparse_tree_impute_aligned(traits, topology, targets, trait_types)
}

.sparse_tree_impute_aligned <- function(traits, topology, targets, trait_types, joint = FALSE) {
  if (!is.data.frame(traits) || anyDuplicated(names(traits)) ||
      any(!nzchar(rownames(traits)))) {
    stop("traits must be a data frame with species row names and distinct columns.",
         call. = FALSE)
  }
  if (!is.character(targets) || anyNA(targets) || any(!nzchar(targets)) ||
      anyDuplicated(targets)) {
    stop("targets must be distinct, nonempty species identifiers.", call. = FALSE)
  }
  trait_names <- names(trait_types)
  if (!is.character(trait_types) || !length(trait_types) ||
      is.null(trait_names) || anyNA(trait_names) || any(!nzchar(trait_names)) ||
      anyDuplicated(trait_names) || !all(trait_names %in% names(traits)) ||
      !all(trait_types %in% c("continuous", "binary"))) {
    stop("trait_types must name trait columns and declare continuous or binary.",
         call. = FALSE)
  }

  to_input <- match(topology$tree$tip.label, rownames(traits))
  target_rows <- match(targets, topology$tree$tip.label)
  target_input <- match(targets, rownames(traits))
  in_tree <- !is.na(target_rows)
  if (joint) combined <- .sparse_joint_fit(traits, topology, to_input, trait_types)
  predictions <- diagnostics <- vector("list", length(trait_names))
  names(diagnostics) <- trait_names
  for (i in seq_along(trait_names)) {
    trait <- trait_names[i]
    type <- unname(trait_types[i])
    values <- traits[[trait]]
    if (!is.numeric(values) || !is.null(dim(values)) ||
        any(!is.na(values) & !is.finite(values))) {
      stop("Trait '", trait, "' must contain numeric values or NA.", call. = FALSE)
    }
    if (type == "binary" && any(!is.na(values) & !values %in% c(0, 1))) {
      stop("Binary trait '", trait, "' must be coded as 0 or 1.", call. = FALSE)
    }
    observed <- as.numeric(values[target_input])
    estimate <- observed
    variance <- rep(NA_real_, length(targets))
    variance[!is.na(observed)] <- 0
    state <- rep("target_not_in_tree", length(targets))
    fit <- NULL
    if (any(in_tree & is.na(observed))) {
      if (joint) {
        index <- target_rows[in_tree]
        fit <- list(rows = index, status = "ok", parameters = combined$parameters,
                    predicted = combined$predicted[index, i],
                    variance = combined$variance[index, i])
        obs <- !is.na(observed[in_tree])
        fit$predicted[obs] <- observed[in_tree][obs]
        fit$variance[obs] <- 0
      } else {
        fit_method <- if (type == "continuous") .sparse_tree_gaussian else .sparse_tree_binary
        fit <- fit_method(topology, unname(values[to_input]), target_rows[in_tree])
      }
      if (!identical(fit$rows, target_rows[in_tree])) {
        stop("The fitted trait returned mismatched target rows.", call. = FALSE)
      }
      estimate[in_tree] <- fit$predicted
      variance[in_tree] <- fit$variance
      state[in_tree] <- if (identical(fit$status, "ok")) "imputed" else fit$status
      if (any(in_tree & is.na(estimate) & state == "imputed")) {
        stop("The fitted trait reported success with missing estimates.", call. = FALSE)
      }
    }
    state[!is.na(observed)] <- "observed"
    if (!identical(estimate[!is.na(observed)], observed[!is.na(observed)])) {
      stop("The fitted trait changed an observed target value.", call. = FALSE)
    }
    predictions[[i]] <- data.frame(
      species = targets, trait = rep(trait, length(targets)),
      type = rep(type, length(targets)), observed = observed,
      estimate = estimate, variance = variance, predictive_sd = sqrt(variance),
      status = state,
      stringsAsFactors = FALSE
    )
    diagnostics[i] <- list(if (is.null(fit)) {
      list(status = "no_fit_needed", parameters = NULL)
    } else {
      list(status = fit$status, parameters = fit$parameters)
    })
  }
  out <- list(predictions = do.call(rbind, predictions), diagnostics = diagnostics)
  if (joint) out$reml_parameters <- combined$parameters
  out
}
