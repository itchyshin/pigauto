# How strong must a curve be before the network helps? One trait, one covariate, one row per species, 30% of the values hidden.
# share: how much of the variation of the trait comes from the curve. Rscript weaker-curves.R <out.rds> <tables per setting> <cores>
a <- commandArgs(TRUE); suppressMessages(library(pigauto)); options(pigauto.device = "cpu"); torch::torch_set_num_threads(1)
shapes <- list(peak = function(x) exp(-x^2), U = function(x) x^2)
one <- function(shape, share, n, i) {
  set.seed(7e5 + i); tr <- ape::rcoal(n); L <- t(chol(ape::vcv(tr, corr = TRUE) + diag(1e-9, n))); x <- rnorm(n)
  y <- sqrt(share) * drop(scale(shapes[[shape]](x))) + sqrt(1 - share) * (sqrt(.7) * drop(L %*% rnorm(n)) + sqrt(.3) * rnorm(n))
  h <- sample.int(n, round(.3 * n)); d <- data.frame(y = y, row.names = tr$tip.label); d$y[h] <- NA
  f <- function(...) { r <- suppressWarnings(suppressMessages(impute(d, tr, covariates = data.frame(x = x), log_transform = FALSE, seed = i, threads = 1L, verbose = FALSE, ...)))
    p <- completed_data(r)$y[h]; id <- tr$tip.label[h]
    c(sqrt(mean((p - y[h])^2)), mean(y[h] >= r$prediction$interval_lower[id, "y"] & y[h] <= r$prediction$interval_upper[id, "y"]), if (length(r$fit$r_cal_gnn)) r$fit$r_cal_gnn[["y"]] else 0) }
  o <- f(); g <- f(gnn = TRUE); data.frame(shape, share, n, i, off = o[1], on = g[1], cover_off = o[2], cover_on = g[2], gate = g[3])
}
J <- expand.grid(shape = names(shapes), share = c(.05, .1, .2, .4), n = c(100, 300, 1000), i = seq_len(as.integer(a[2])), stringsAsFactors = FALSE)
R <- parallel::mclapply(seq_len(nrow(J)), function(k) tryCatch(do.call(one, J[k, ]), error = conditionMessage), mc.cores = as.integer(a[3]), mc.preschedule = FALSE)
bad <- !vapply(R, is.data.frame, NA); cat("tables", nrow(J), "failed", sum(bad), "\n"); if (any(bad)) print(R[bad][[1]]); R <- do.call(rbind, R[!bad]); saveRDS(R, a[1])
s <- aggregate(cbind(off, on, cover_off, cover_on, weight = gate > 0, worse = on > 1.01 * off) ~ n + shape + share, R, mean); s$lower <- 100 * (1 - s$on / s$off); print(s, digits = 3)
