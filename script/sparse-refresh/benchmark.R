# Rscript script/sparse-refresh/benchmark.R output.csv
# Run from a checkout with the experimental package installed.
library(pigauto)
ns <- asNamespace("pigauto")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L, "refresh_every" %in% names(formals(ns$tree_draws_cpp)))
n <- 750L
warm <- 600L
keep <- 2400L
parameters <- c("lambda", "location_1", "location_2", "var_1", "cor_2_1", "var_2")

run_panel <- function(replication, missing_fraction) {
  set.seed(70100L + replication)
  tree <- ape::rtree(n)
  top <- ns$.sparse_tree_topology(tree)
  correlation <- stats::cov2cor(ape::vcv(top$tree)[tree$tip.label, tree$tip.label])
  latent <- t(chol(.9 * correlation + .1 * diag(n))) %*%
    matrix(rnorm(2L * n), n) %*% chol(matrix(c(1, .55, .55, 1), 2L))
  x <- latent[, 1L]
  x[sample.int(n, floor(missing_fraction * n))] <- NA_real_
  binary <- as.numeric(latent[, 2L] > 0)
  binary[sample.int(n, floor(.15 * n))] <- NA_real_
  y <- cbind(as.numeric(scale(x)), binary)
  do.call(rbind, lapply(c(0L, 3L), function(refresh) {
    times <- numeric(4)
    traces <- array(NA_real_, c(keep, length(parameters), 4L))
    for (chain in seq_len(4L)) {
      set.seed(8200L + 10L * replication + chain)
      times[chain] <- system.time({
        fit <- ns$tree_draws_cpp(y, 0:1, top$parent, top$child, top$edge_length,
                                 top$sqrt_depth, warm, keep, 1L, integer(),
                                 c(.15, .4, .65, .9)[chain], refresh)
      })[["elapsed"]]
      stopifnot(all(is.finite(fit$trace)))
      traces[, , chain] <- fit$trace
    }
    do.call(rbind, lapply(seq_along(parameters), function(j) {
      trace <- traces[, j, ]
      ess <- ns$.mip_ess_bulk(trace)
      data.frame(replication, missing_fraction, refresh, parameter = parameters[j],
                 rhat = ns$.mip_rhat(trace), ess, seconds = sum(times),
                 ess_per_second = ess / sum(times), posterior_mean = mean(trace))
    }))
  }))
}

design <- expand.grid(replication = 1:3, missing_fraction = c(.4, .8))
result <- do.call(rbind, lapply(seq_len(nrow(design)), function(i) {
  run_panel(design$replication[i], design$missing_fraction[i])
}))
write.csv(result, args[1L], row.names = FALSE)
print(subset(result, parameter == "cor_2_1"), row.names = FALSE)
