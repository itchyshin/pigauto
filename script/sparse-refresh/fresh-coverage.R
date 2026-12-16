# Run with the experimental package installed: Rscript fresh-coverage.R output.csv
# Run from a checkout with the experimental package installed.
library(pigauto)
ns <- asNamespace("pigauto")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L, "refresh_every" %in% names(formals(ns$tree_draws_cpp)))
n <- 750L
warm <- 1200L
keep <- 12000L
parameters <- c("lambda", "location_1", "location_2", "var_1", "cor_2_1", "var_2")

run_panel <- function(replication, missing_fraction) {
  set.seed(70100L + replication)
  tree <- ape::rtree(n)
  top <- ns$.sparse_tree_topology(tree)
  correlation <- stats::cov2cor(ape::vcv(top$tree)[tree$tip.label, tree$tip.label])
  latent <- t(chol(.9 * correlation + .1 * diag(n))) %*%
    matrix(rnorm(2L * n), n) %*% chol(matrix(c(1, .55, .55, 1), 2L))
  x <- latent[, 1L]
  held <- sample.int(n, floor(missing_fraction * n))
  x[held] <- NA_real_
  truth <- latent[held, 1L]
  largest <- rank(-truth, ties.method = "first") <= ceiling(.05 * length(held))
  binary <- as.numeric(latent[, 2L] > 0)
  binary[sample.int(n, floor(.15 * n))] <- NA_real_
  y <- cbind(as.numeric(scale(x)), binary)
  do.call(rbind, lapply(3L, function(refresh) {
    times <- numeric(4)
    draws <- vector("list", 4L)
    traces <- array(NA_real_, c(keep, length(parameters), 4L))
    for (chain in seq_len(4L)) {
      set.seed(8200L + 10L * replication + chain)
      times[chain] <- system.time({
        fit <- ns$tree_draws_cpp(y, 0:1, top$parent, top$child, top$edge_length,
                                 top$sqrt_depth, warm, keep, 1L, seq.int(10L, keep, by = 10L),
                                 c(.15, .4, .65, .9)[chain], refresh)
      })[["elapsed"]]
      stopifnot(all(is.finite(fit$trace)))
      traces[, , chain] <- fit$trace
      draws[[chain]] <- vapply(fit$draws, function(z) z[held, 1L], numeric(length(held)))
    }
    ess <- vapply(seq_along(parameters), function(j) ns$.mip_ess_bulk(traces[, j, ]), 0.0)
    rhat <- vapply(seq_along(parameters), function(j) ns$.mip_rhat(traces[, j, ]), 0.0)
    z <- do.call(cbind, draws) * sd(x, na.rm = TRUE) + mean(x, na.rm = TRUE)
    stopifnot(length(held) == 600L, sum(largest) == 30L, ncol(z) == 4800L,
              all(is.finite(z)), all(is.finite(ess)), all(is.finite(rhat)))
    limits <- t(apply(z, 1L, quantile, probs = c(.025, .975), names = FALSE))
    data.frame(panel = replication, refresh, species = tree$tip.label[held],
               truth, largest, lower = limits[, 1L], upper = limits[, 2L],
               min_ess = min(ess), max_rhat = max(rhat),
               passed = all(ess > 400 & rhat < 1.05), seconds = sum(times))
  }))
}

result <- do.call(rbind, lapply(101:106, run_panel, missing_fraction = .8))
stopifnot(nrow(result) == 3600L)
write.csv(result, args[1L], row.names = FALSE)
