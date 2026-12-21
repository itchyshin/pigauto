# Scope from the matched, two-continuous-trait prediction study on Totoro.
.auto_sparse_joint_eligible <- function(traits, tree, trait_types) {
  if (!inherits(tree, "phylo") || !is.data.frame(traits) || ncol(traits) != 2L) {
    return(FALSE)
  }
  tips <- tree$tip.label
  n <- length(tips)
  if (n < 1000L || n > 10000L || nrow(traits) != n ||
      anyNA(tips) || anyDuplicated(tips) || !setequal(rownames(traits), tips) ||
      !is.numeric(tree$edge.length) || length(tree$edge.length) != nrow(tree$edge) ||
      any(!is.finite(tree$edge.length) | tree$edge.length <= 0) ||
      !ape::is.rooted(tree) || anyDuplicated(names(traits)) || any(!nzchar(names(traits)))) {
    return(FALSE)
  }
  if (!is.null(trait_types) &&
      (!is.character(trait_types) || is.null(names(trait_types)) ||
       anyDuplicated(names(trait_types)) || !all(names(trait_types) %in% names(traits)) ||
       !isTRUE(all(trait_types == "continuous")))) {
    return(FALSE)
  }
  valid <- vapply(traits, function(x) {
    is.double(x) && !is.object(x) && is.null(dim(x)) &&
      all(is.finite(x[!is.na(x)])) && length(unique(x[!is.na(x)])) >= 2L
  }, logical(1))
  missing <- sort(vapply(traits, function(x) sum(is.na(x)), integer(1)))
  all(valid) && missing[1L] == 0L && missing[2L] > 0L && missing[2L] <= floor(0.30 * n)
}
