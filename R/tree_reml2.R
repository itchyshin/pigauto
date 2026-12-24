#' @useDynLib pigauto, .registration = TRUE
#' @importFrom Rcpp evalCpp
NULL

# Tree in the form the compiled two-covariance pass needs: edges in preorder,
# root numbered n + 1, square roots of the root-to-tip distances. Tips are
# observed on the correlation scale (state / sqrt(depth)), which is
# phylo_cor_matrix() also on trees with unequal depths.
.tree2_topology <- function(tree) {
  tree <- ape::reorder.phylo(tree, "cladewise")
  n <- length(tree$tip.label)
  if (is.null(tree$edge.length) || any(!is.finite(tree$edge.length)) ||
      any(tree$edge.length < 0) || !n %in% setdiff(tree$edge[, 1L], tree$edge[, 2L]) - 1L) {
    stop("tree must be rooted with finite, nonnegative branch lengths.", call. = FALSE)
  }
  depth <- ape::node.depth.edgelength(tree)[seq_len(n)]
  if (any(depth <= 0)) stop("Every tip needs a positive root-to-tip distance.", call. = FALSE)
  list(tree = tree, n_tip = n, parent = tree$edge[, 1L], child = tree$edge[, 2L],
       edge_length = as.numeric(tree$edge.length), sqrt_depth = sqrt(depth))
}
