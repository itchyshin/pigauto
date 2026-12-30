# Times multi_impute_trees() for one data set and one number of threads.
# Usage: Rscript run.R <birds|mixed> <threads> <out.rds> [number of trees]
# birds: avonet300 with 20% of the trait cells blanked, the 50 trees of trees300.
# mixed: 2,000 simulated species, 2 numbers, 1 yes/no, 1 trait of 3 classes, 20% blank, 20 trees
#        (one topology, node ages raised to a power between 0.8 and 1.2).
a <- commandArgs(TRUE); what <- a[1]; threads <- as.integer(a[2]); out <- a[3]
suppressPackageStartupMessages(library(pigauto))
options(pigauto.max_threads = 8L)

blank <- function(d, share = 0.2) {
  for (j in seq_along(d)) d[[j]][sample(nrow(d), round(share * nrow(d)))] <- NA
  d
}
set.seed(1)
if (what == "birds") {
  data(avonet300, trees300)
  traits <- avonet300[, setdiff(names(avonet300), "Species_Key")]
  rownames(traits) <- avonet300$Species_Key
  traits <- blank(traits)
  trees <- trees300
} else {
  n <- 2000L
  tree <- ape::rcoal(n)
  age <- function(tree) {          # the tree with every node age raised to the power g
    depth <- ape::node.depth.edgelength(tree); h <- max(depth) - depth
    function(g) { new <- (h / max(h))^g; tree$edge.length <- new[tree$edge[, 1]] - new[tree$edge[, 2]]; tree }
  }
  at <- age(tree)
  trees <- lapply(stats::runif(20L, 0.8, 1.2), at)
  L <- t(chol(cov2cor(ape::vcv(tree)) + diag(1e-8, n)))[tree$tip.label, ]
  z <- L %*% matrix(rnorm(n * 2L), n) ; e <- function() rnorm(n, sd = 0.5)
  traits <- data.frame(x = z[, 1] + e(), y = 0.6 * z[, 1] + 0.8 * z[, 2] + e(),
                       b = factor(ifelse(z[, 1] + e() > 0, "yes", "no")),
                       k = cut(z[, 2] + e(), c(-Inf, -0.4, 0.4, Inf), labels = c("a", "b", "c")),
                       row.names = tree$tip.label)
  traits$k <- factor(as.character(traits$k))
  traits <- blank(traits)
}
if (length(a) > 3L) trees <- trees[seq_len(as.integer(a[4]))]
stopifnot(!isNamespaceLoaded("torch"))
time <- system.time(
  mi <- suppressWarnings(suppressMessages(
    multi_impute_trees(traits, trees, seed = 1L, threads = threads, log_transform = what == "birds", verbose = FALSE)))
)[["elapsed"]]
stopifnot(!isNamespaceLoaded("torch"))
mi$posterior$by_tree <- lapply(mi$posterior$by_tree, function(p) p[names(p) != "wall_s"])   # clock times
saveRDS(mi, out)
cat(sprintf("RESULT %s threads=%d trees=%d datasets=%d seconds=%.1f\n", what, threads, mi$n_trees, mi$m, time))
