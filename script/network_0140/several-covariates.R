# Five covariates, one trait, one row per species: how does the network do with curves, interactions and weak
# phylogenetic signal? After the simulations of April 2026 (useful/phase1_lambda_sweep_verdict.md), with the present network.
# Rscript several-covariates.R <out.rds> <tables per setting> <cores>
a <- commandArgs(TRUE); suppressMessages(library(pigauto)); options(pigauto.device = "cpu"); torch::torch_set_num_threads(1)
shapes <- list(straight = function(z) z[, 1] + .5 * z[, 2] + .5 * z[, 3], curves = function(z) exp(-z[, 1]^2) + .5 * tanh(2 * z[, 2]) + .3 * abs(z[, 3]),
  interaction = function(z) z[, 1] * z[, 2] + .5 * z[, 3] * z[, 4], both = function(z) sin(2 * z[, 1]) * exp(.3 * z[, 2]) + .5 * tanh(z[, 3]))
one <- function(shape, lambda, n, i) {
  set.seed(5e5 + i); tr <- ape::rcoal(n); L <- t(chol(ape::vcv(tr, corr = TRUE) + diag(1e-9, n))); z <- matrix(rnorm(5 * n), n, dimnames = list(NULL, paste0("x", 1:5)))
  y <- .85 * drop(scale(shapes[[shape]](z))) + .53 * (sqrt(lambda) * drop(L %*% rnorm(n)) + sqrt(1 - lambda) * rnorm(n))
  h <- sample.int(n, round(.3 * n)); d <- data.frame(y = y, row.names = tr$tip.label); d$y[h] <- NA; x <- as.data.frame(z)
  wide <- cbind(x, setNames(as.data.frame(z^2), paste0("q", 1:5)), as.data.frame(model.matrix(~ .^2 - 1, x)[, 6:15]))
  f <- function(x, ...) { tt <- system.time(r <- suppressWarnings(suppressMessages(impute(d, tr, covariates = x, log_transform = FALSE, seed = i, threads = 1L, verbose = FALSE, ...))))[[3]]
    p <- completed_data(r)$y[h]; lo <- r$prediction$interval_lower[tr$tip.label[h], "y"]; up <- r$prediction$interval_upper[tr$tip.label[h], "y"]
    c(sqrt(mean((p - y[h])^2)), mean(y[h] >= lo & y[h] <= up), tt, if (length(r$fit$r_cal_gnn)) r$fit$r_cal_gnn[["y"]] else 0) }
  o <- f(x); g <- f(x, gnn = TRUE); s <- f(wide); k <- cbind(y = d$y, wide)
  data.frame(shape, lambda, n, i, off = o[1], on = g[1], squares = s[1], regression = sqrt(mean((predict(lm(y ~ ., k), k[h, ]) - y[h])^2)),
    cover_off = o[2], cover_on = g[2], cover_squares = s[2], gate = g[4], sec_off = o[3], sec_on = g[3])
}
J <- expand.grid(shape = names(shapes), lambda = c(0, .3, .8), n = c(300, 1000), i = seq_len(as.integer(a[2])), stringsAsFactors = FALSE)
R <- parallel::mclapply(seq_len(nrow(J)), function(k) tryCatch(do.call(one, J[k, ]), error = conditionMessage), mc.cores = as.integer(a[3]), mc.preschedule = FALSE)
bad <- !vapply(R, is.data.frame, NA); cat("tables", nrow(J), "failed", sum(bad), "\n"); if (any(bad)) print(R[bad][[1]]); R <- do.call(rbind, R[!bad]); saveRDS(R, a[1])
options(width = 200); print(aggregate(cbind(off, on, squares, regression, cover_off, cover_on, cover_squares, gate, sec_on) ~ n + shape + lambda, R, mean), digits = 3)
