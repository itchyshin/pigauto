# Does distance to the nearest measured relatives tell which 95% intervals fail?
# One call: Rscript sim_flag.R <pkg_lib_or_srcdir> <out_dir> <seed_start> <seed_end>
# Each seed = one dataset per (mechanism x lambda) cell. gnn = FALSE throughout.
args <- commandArgs(TRUE)
src <- args[1]; out <- args[2]; s0 <- as.integer(args[3]); s1 <- as.integer(args[4])
Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1")
if (dir.exists(file.path(src, "R"))) pkgload::load_all(src, quiet = TRUE) else library(pigauto, lib.loc = src)
suppressPackageStartupMessages(library(ape))
dir.create(out, showWarnings = FALSE, recursive = TRUE)
n <- 300L; p <- 3L; frac <- 0.30

sim_traits <- function(tree, lambda) {
  V <- vcv(tree); V <- V / max(diag(V))        # height 1
  Vl <- V * lambda; diag(Vl) <- diag(V)         # Pagel's lambda
  L <- chol(Vl + diag(1e-8, nrow(V)))
  X <- sapply(seq_len(p), function(j) as.numeric(t(L) %*% rnorm(nrow(V))))
  X <- X + matrix(rnorm(length(X), sd = 0.02), nrow(X))  # tiny noise
  df <- as.data.frame(X); names(df) <- paste0("t", seq_len(p)); rownames(df) <- tree$tip.label
  df
}
mask_random <- function(n) sample(n, round(frac * n))
# helper: tips under each internal node
tips_under <- function(tree) {
  ntip <- Ntip(tree); pp <- prop.part(tree)  # list of tip index vectors, one per internal node (incl. root)
  pp
}
mask_clade <- function(tree) {
  ntip <- Ntip(tree); target <- round(frac * ntip)
  pp <- tips_under(tree); sz <- lengths(pp)
  cand <- which(sz >= 5 & sz <= 40)
  gone <- integer()
  tries <- 0
  while (length(gone) < target && tries < 200) {
    tries <- tries + 1
    k <- cand[sample.int(length(cand), 1)]
    new <- setdiff(pp[[k]], gone)
    if (length(gone) + length(new) > target * 1.25) next
    gone <- c(gone, new)
  }
  gone
}
nearest_k <- function(Dm, obs, tgt, k = 5L) {
  # mean distance of each tgt to its k nearest OBSERVED species (self excluded)
  vapply(tgt, function(i) {
    d <- Dm[i, obs]; d <- d[obs != i]; mean(sort(d)[seq_len(min(k, length(d)))])
  }, 0)
}

rows <- list()
for (seed in s0:s1) for (mech in c("random", "clade")) for (lam in c(0.5, 1)) {
  set.seed(seed * 10 + (mech == "clade") * 2 + (lam == 1))
  tree <- rcoal(n); tree$tip.label <- paste0("sp", seq_len(n))
  tree$edge.length <- tree$edge.length / max(node.depth.edgelength(tree))
  truth <- sim_traits(tree, lam)
  dat <- truth
  Dm <- cophenetic(tree)   # tip-to-tip distance; height 1 => max 2
  miss <- vector("list", p)
  for (j in seq_len(p)) {
    m <- if (mech == "random") mask_random(n) else mask_clade(tree)
    miss[[j]] <- m; dat[m, j] <- NA
  }
  res <- try(impute(dat, tree, gnn = FALSE, verbose = FALSE, seed = seed), silent = TRUE)
  if (inherits(res, "try-error")) { message("fail seed ", seed, " ", mech, " ", lam); next }
  pr <- res$prediction
  for (j in seq_len(p)) {
    nm <- names(dat)[j]; m <- miss[[j]]; obs <- setdiff(seq_len(n), m)
    lo <- pr$conformal_lower[m, nm]; hi <- pr$conformal_upper[m, nm]
    d5 <- nearest_k(Dm, obs, m, 5L); d1 <- nearest_k(Dm, obs, m, 1L)
    # reference: leave-one-out distance of each MEASURED species to its 5 nearest other measured species
    ref5 <- nearest_k(Dm, obs, obs, 5L)
    rows[[length(rows) + 1L]] <- data.frame(
      seed = seed, mech = mech, lambda = lam, trait = nm, sp = m,
      truth = truth[m, j], fill = pr$imputed[m, nm], lo = lo, hi = hi,
      d5 = d5, d1 = d1,
      q5 = vapply(d5, function(x) mean(ref5 <= x), 0),   # share of measured species at least as close as this cell
      n_miss = length(m))
  }
}
d <- do.call(rbind, rows)
saveRDS(d, file.path(out, sprintf("cells_%d_%d.rds", s0, s1)))
cat("done", s0, s1, nrow(d), "cells\n")
