# Internal helpers -------------------------------------------------------

# Smallest non-zero Laplacian eigenvectors from a precomputed distance matrix.
#
# Given a cophenetic distance matrix `D`, this builds the Gaussian-kernel
# graph Laplacian and returns the (k+1) smallest eigenvectors. The first
# eigenvector (~constant, eigenvalue ~0) is dropped and the remaining `k`
# are returned as an (n x k) matrix.
#
# Uses RSpectra::eigs_sym (sparse Lanczos) when the package is available and
# n > `dense_threshold`, which is O(n * k * iters) instead of O(n^3).
# Falls back to base::eigen() for small trees or when RSpectra is absent,
# so the package works without RSpectra installed.
#
# Why the threshold is 7500 and not smaller: on highly symmetric ultrametric
# trees (e.g. those produced by ape::rcoal) the Laplacian spectrum has tight
# degenerate clusters, and Lanczos needs many iterations to separate
# eigenvalues inside those clusters. Empirically, dense eigen() is faster
# than sparse eigs_sym() on rcoal trees up to ~7500 tips, and only clearly
# wins above that. On realistic asymmetric phylogenies (variable branch
# lengths, cherries of different ages) the crossover is much earlier -- the
# AVONET BirdTree Stage2 Hackett MCC tree (9,993 tips) solves in ~40s
# sparse vs >400s dense, a 10x speedup. The conservative threshold ensures
# the sparse path is only used where it reliably wins even on worst-case
# ultrametric trees, while still unlocking the scaling path for real 10k+
# phylogenies.
spectral_features_from_D <- function(D, k, sigma_mult,
                                     dense_threshold = 7500L) {
  sigma <- stats::median(D) * sigma_mult
  A     <- exp(-(D / sigma)^2 / 2)      # (the ratio first: squares of extreme units overflow)
  diag(A) <- 0

  n <- nrow(A)
  if (k + 1L > n) {
    stop("k_eigen (", k, ") is too large for a tree with ", n, " tips. ",
         "Use at most ", n - 1L, " eigenvectors.")
  }

  L <- diag(rowSums(A)) - A

  use_rspectra <- n > dense_threshold &&
    requireNamespace("RSpectra", quietly = TRUE)

  if (use_rspectra) {
    # Direct Lanczos via `which = "SA"` (smallest algebraic). This is
    # robust on positive-semidefinite matrices with a zero eigenvalue,
    # unlike shift-and-invert with sigma near zero (which makes the
    # shifted operator nearly singular) or `which = "SM"` (which uses
    # shift-and-invert internally and suffers from the same problem).
    #
    # On highly symmetric ultrametric trees (e.g. ape::rcoal) the
    # Laplacian spectrum contains tight degenerate clusters; Lanczos
    # needs a larger Krylov subspace to resolve enough eigenvalues from
    # inside a cluster. We use `ncv = max(4*(k+1) + 1, 20)` which is
    # conservative enough to converge on rcoal trees from n = 600 to
    # n = 10,000, empirically in a few seconds.
    ncv <- as.integer(min(n, max(4L * (k + 1L) + 1L, 20L)))
    eig <- tryCatch(
      RSpectra::eigs_sym(L, k = k + 1L, which = "SA",
                         opts = list(maxitr = 10000L, tol = 1e-9,
                                     ncv = ncv)),
      warning = function(w) NULL,
      error   = function(e) NULL
    )
    if (!is.null(eig) && length(eig$values) == k + 1L) {
      ord  <- order(eig$values, decreasing = FALSE)
      vecs <- eig$vectors[, ord, drop = FALSE]
      return(vecs[, 2L:(k + 1L), drop = FALSE])
    }
    # If RSpectra failed or returned fewer eigenvalues than requested,
    # fall through to the dense path.
    warning("RSpectra::eigs_sym did not converge with k = ", k + 1L,
            " eigenvalues; falling back to dense eigen().",
            call. = FALSE)
  }

  # Dense fallback: base::eigen() is O(n^3) but rock-solid for small n
  # and is the reference implementation we test against.
  eig  <- eigen(L, symmetric = TRUE)
  ord  <- order(eig$values, decreasing = FALSE)
  vecs <- eig$vectors[, ord, drop = FALSE]
  vecs[, 2L:(k + 1L), drop = FALSE]
}

# Squared distances. With extreme branch length units (longest distance above
# 1e15 or below 1e-15) they are relative to the longest distance, because the
# squares would not fit in the single precision numbers of the network.
.squared_distances <- function(D) {
  top <- max(D)
  if (top > 0 && (top > 1e15 || top < 1e-15)) D <- D / top
  D * D
}

# Unit of the distances in the attention of the network: half the median
# distance between two species, which is about the height of the tree, so that
# trees of height 1 stay as they are. The network then gives the same result in
# every unit of the branch lengths.
.attention_unit <- function(D_sq) {
  if (is.null(D_sq)) return(1)
  u <- sqrt(stats::median(D_sq[lower.tri(D_sq)])) / 2
  if (is.finite(u) && u > 0) u else 1
}

# Symmetric-normalised Gaussian kernel adjacency + self-loops,
# computed from a precomputed cophenetic distance matrix.
adj_symnorm_from_D <- function(D, sigma_mult) {
  sigma <- stats::median(D) * sigma_mult
  A     <- exp(-(D / sigma)^2 / 2)      # (the ratio first: squares of extreme units overflow)
  diag(A) <- 1  # self-loops for stability

  # D^{-1/2} A D^{-1/2}. The outer factors are diagonal, so this is an
  # element-wise scaling: O(n^2), not two dense O(n^3) matrix products.
  v <- 1 / sqrt(rowSums(A) + 1e-8)
  unname(outer(v, v) * A)
}


# Exported function -------------------------------------------------------

#' Build a phylogenetic graph representation from a tree
#'
#' Computes a symmetric-normalised Gaussian kernel adjacency matrix and
#' Laplacian spectral node features from the cophenetic distance matrix.
#' Results are optionally cached to an \code{.rds} file.
#'
#' @details
#' The graph is built in three steps: (1) cophenetic distances between all
#' pairs of tips; (2) Gaussian kernel \eqn{A_{ij} = \exp(-d_{ij}^2 /
#' (2\sigma^2))} with \eqn{\sigma = \mathrm{median}(D) \times s} (where
#' \eqn{s} is the user-supplied \code{sigma_mult}); (3) symmetric normalisation
#' \eqn{\tilde{A} = D^{-1/2} A D^{-1/2}} with self-loops added before
#' normalisation.
#'
#' Spectral node features are the \code{k_eigen} smallest non-zero
#' eigenvectors of the unnormalised Laplacian, which encode the broad
#' cluster structure of the phylogeny.
#'
#' @section Scaling:
#' The implementation stores the dense cophenetic-distance, adjacency,
#' and Laplacian matrices, so memory use remains \eqn{O(n^2)}. For trees
#' with more than 7500 tips, \pkg{RSpectra}'s iterative Lanczos eigensolver
#' (\code{eigs_sym}) requests a partial spectrum from the dense Laplacian;
#' it reduces the eigen-decomposition work, but does not make graph storage
#' sparse. The dense \code{base::eigen()} path is used below this threshold
#' and as a fallback when \pkg{RSpectra} is unavailable or Lanczos fails.
#' Runtime depends on tree structure, hardware, and convergence. A benchmark
#' on one 9,993-tip AVONET tree is a fixture-specific result, not a general
#' timing guarantee. The cophenetic distance matrix is
#' computed once per call and reused for both the adjacency and the
#' spectral features; it is also returned in the result so that
#' downstream consumers (notably \code{\link{fit_baseline}}) can skip
#' recomputation.
#'
#' @param tree object of class \code{"phylo"}.
#' @param k_eigen positive integer or \code{"auto"}. Number of Laplacian eigenvectors
#'   to use as node features.  When \code{"auto"} (default), scales with tree
#'   size using \code{min(max(ceiling(n/20), 4), 32)}, then clamps the result
#'   to at most \code{max(n - 1, 1)} for the tree size. For example, the
#'   formula gives 5 for 100 tips, 8 for 160, 15 for 300, and 32 for 640 or
#'   more. For a one-tip tree the clamp yields one, but the eigendecomposition
#'   rank guard still stops because no non-trivial eigenvector is available.
#'   An explicit count must not exceed the number of tips minus one.
#' @param sigma_mult finite positive number. Bandwidth multiplier (call it \eqn{s}):
#'   \eqn{\sigma = \mathrm{median}(D) \times s} (default \code{0.5}).
#' @param cache_path character or \code{NULL}. Path to an \code{.rds} cache
#'   file. If the file exists, it is loaded instead of recomputing when its
#'   tree distances, tip order, \code{sigma_mult} and dimensions match;
#'   otherwise, and for files of early versions that do not store these, the
#'   graph is computed again and the file is replaced.
#'   \code{NULL} disables caching (default).
#' @return A list with:
#'   \describe{
#'     \item{adj}{Numeric matrix (n x n). Symmetric-normalised adjacency.}
#'     \item{coords}{Numeric matrix (n x k_eigen). Spectral node features.}
#'     \item{n}{Integer. Number of tips.}
#'     \item{sigma}{Numeric. Bandwidth used.}
#'     \item{D}{Numeric matrix (n x n). Cophenetic (patristic) distances
#'       between tips, row/column-ordered by \code{tree$tip.label}.
#'       Returned so downstream functions can reuse it instead of calling
#'       \code{ape::cophenetic.phylo()} again.}
#'     \item{D_sq}{Numeric matrix (n x n). Element-wise squared cophenetic
#'       distances (\code{D * D}). Used to add a learnable per-head
#'       Gaussian distance bias to attention scores. During \code{impute()}
#'       training, \code{D_sq} remains allocated while \code{D} and
#'       \code{R_phy} are cleared before model fitting.}
#'     \item{R_phy}{Numeric matrix (n x n). Phylogenetic correlation matrix
#'       \code{cov2cor(ape::vcv(tree))} (diagonal = 1). Used by
#'       \code{\link{fit_baseline}} for BM conditional imputation.}
#'   }
#' @examples
#' set.seed(1)
#' tree <- ape::rtree(30)
#' g <- build_phylo_graph(tree, k_eigen = 4)
#' dim(g$adj)    # 30 x 30
#' dim(g$coords) # 30 x 4
#' dim(g$D)      # 30 x 30
#' @importFrom ape cophenetic.phylo
#' @export
build_phylo_graph <- function(tree, k_eigen = "auto", sigma_mult = 0.5,
                               cache_path = NULL) {
  force(tree)
  .local_threads()
  if (!inherits(tree, "phylo")) stop("'tree' must be a phylo object.")
  n <- length(tree$tip.label)

  k_eigen <- .resolve_k_eigen(k_eigen, n)
  if (!is.numeric(sigma_mult) || length(sigma_mult) != 1L ||
      !is.finite(sigma_mult) || sigma_mult <= 0) {
    stop("'sigma_mult' must be a finite positive number.", call. = FALSE)
  }

  .stop_all_pairs(n)
  if (n > 10000L) {
    warning(
      "build_phylo_graph: tree has ", n, " tips. ",
      "cophenetic() requires O(n^2) memory (~",
      round(n^2 * 8 / 1e6), " MB). ",
      "Consider subsetting your tree for very large datasets."
    )
  }

  # Load from cache if available and dimensions match
  if (!is.null(cache_path) && file.exists(cache_path)) {
    cache <- readRDS(cache_path)
    # A cache of another tree of the same size gives a wrong graph.
    # ([["D"]]: without D, `$D` would give D_sq)
    tips <- rownames(cache[["D"]])
    # (caches of early versions do not show their tips, tip order or bandwidth)
    known <- !is.null(tips) && !is.null(cache$sigma)
    same_tree <- known && setequal(tips, tree$tip.label) &&
      isTRUE(all.equal(unname(cache$D), unname(.all_pairs_distance(tree)[tips, tips])))
    # adj and coords follow the tip order, and the bandwidth sigma_mult.
    same_order <- identical(tips, tree$tip.label)
    same_sigma <- same_tree &&
      isTRUE(all.equal(cache$sigma, stats::median(cache$D) * sigma_mult))
    if (!known) {
      message("Cache of an older version, without its tip order or bandwidth -- recomputing.")
    } else if (!same_tree) {
      message("Cache made from another tree -- recomputing.")
    } else if (!same_order) {
      message("Cache made with another tip order -- recomputing.")
    } else if (!same_sigma) {
      message("Cache made with another sigma_mult -- recomputing.")
    } else if (isTRUE(nrow(cache$adj) == n) &&
               isTRUE(ncol(cache$coords) == k_eigen)) {
      # Older caches may lack these; downstream code relies on them.
      if (is.null(cache$D_sq)) {
        cache$D_sq <- .squared_distances(cache$D)
      }
      # (depends on the root too, which the distances do not show)
      cache$R_phy <- phylo_cor_matrix(tree)
      return(cache)
    }
    if (same_tree && same_order && same_sigma) {
      message("Cache dimensions mismatch -- recomputing.")
    }
  }

  # Compute the cophenetic distance matrix exactly once and reuse it for
  # the adjacency, the spectral features, and sigma. The previous
  # implementation computed cophenetic() three times inside this function
  # and a fourth time inside fit_baseline(); caching D here collapses all
  # four calls into one.
  D <- .all_pairs_distance(tree)

  # Phylogenetic correlation matrix: R = cov2cor(vcv(tree)).

  # Used by fit_baseline() for the internal BM imputation.
  # Cached here alongside D to avoid a second O(n^2) computation.
  R_phy <- phylo_cor_matrix(tree)

  adj    <- adj_symnorm_from_D(D, sigma_mult)
  coords <- spectral_features_from_D(D, k_eigen, sigma_mult)
  sigma  <- stats::median(D) * sigma_mult

  # Squared cophenetic distances: used by GraphTransformerBlock for the
  # learnable per-head Gaussian bandwidth (B2 rate-aware attention).
  # D_sq is NOT freed in impute.R's cleanup block because the transformer
  # needs it during training.  Only D (and R_phy) are freed there.
  D_sq <- .squared_distances(D)

  result <- list(adj = adj, coords = coords, n = n, sigma = sigma,
                 D = D, D_sq = D_sq, R_phy = R_phy)

  if (!is.null(cache_path)) {
    saveRDS(result, cache_path)
  }

  result
}

# The number of eigenvectors for a tree of n tips; "auto" scales with its size.
.resolve_k_eigen <- function(k_eigen, n) {
  if (identical(k_eigen, "auto") || identical(k_eigen, "Auto")) {
    k_eigen <- as.integer(min(max(ceiling(n / 20), 4L), 32L))
    # Need k+1 eigenvectors, so k <= n-1. The floor of 4 is too large
    # for 3- and 4-tip trees.
    k_eigen <- as.integer(min(k_eigen, max(n - 1L, 1L)))
  }
  k_eigen <- .check_positive_integer(k_eigen, "k_eigen")
  if (k_eigen >= n) {
    stop("k_eigen (", k_eigen, ") is too large for a tree with ", n, " tips. ",
         "Use at most ", n - 1L, " eigenvectors.", call. = FALSE)
  }
  k_eigen
}
