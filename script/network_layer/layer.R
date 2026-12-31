# Does the graph layer (a transformer across species) earn its place with several rows per species?
# Rscript layer.R <first table> <last table> <cores> <out.rds>. RULE, fixed before the run:
# drop the layer from the default if, without it, (a) the error is on average not more than 1% higher over all kinds with a curve,
# (b) it is not clearly higher (by more than 3% with |t| > 2) in more than one kind and size, and (c) intervals hold within 2 points of
# those with it. Keep it if (a) or (b) fails.
a <- commandArgs(TRUE); reps <- as.integer(a[1]):as.integer(a[2]); cores <- as.integer(a[3]); out <- a[4]
suppressMessages(library(pigauto)); options(pigauto.device = Sys.getenv("DEV", "cpu")); if (cores > 1) torch::torch_set_num_threads(1)
std <- function(v) (v - mean(v)) / sd(v)
tree_trait <- function(L, lambda) { n <- nrow(L); drop(sqrt(lambda) * L %*% rnorm(n) + sqrt(1 - lambda) * rnorm(n)) }
one <- function(shape, n, gaps, i) {
  set.seed(7e5 + 10 * i + (n > 100)); tr <- ape::rcoal(n); tr$tip.label <- paste0("s", seq_len(n)); L <- t(chol(ape::vcv(tr, corr = TRUE) + diag(1e-9, n)))
  sp <- rep(seq_len(n), each = 5L); N <- length(sp); x <- rnorm(N); o <- tree_trait(L, .9)[sp]; X <- data.frame(x = x)
  f <- switch(shape, hump = std(exp(-x^2)), U = std(x^2), straight = x,
    optimum = std(exp(-(x - o)^2)),                       # the best x differs among species and follows the tree
    slope = std(x * o),                                   # a straight line whose slope follows the tree
    five = { for (v in 2:5) X[[paste0("x", v)]] <- rnorm(N); std(exp(-x^2) * (1 + X$x2)) },
    trait = std(x^2))                                     # the curve is in another trait, which has gaps too
  y <- .85 * f + .53 * (sqrt(.6) * tree_trait(L, .7)[sp] + sqrt(.4) * rnorm(N))
  h <- if (gaps == "scattered") sample.int(N, round(.3 * N)) else which(sp %in% sample.int(n, round(.3 * n)))
  d <- data.frame(y = y); if (shape == "trait") { d$x <- x; d$x[sample.int(N, round(.15 * N))] <- NA }
  d$y[h] <- NA; d$species <- tr$tip.label[sp]
  arg <- list(d, tree = tr, species_col = "species", log_transform = FALSE, seed = i, threads = 1L, verbose = FALSE); if (shape != "trait") arg$covariates <- X
  run <- function(arm, ...) {
    tt <- system.time(r <- suppressWarnings(suppressMessages(do.call(impute, c(arg, list(...))))))[[3]]
    p <- completed_data(r)$y[h]; lo <- as.data.frame(r$prediction$interval_lower)$y; up <- as.data.frame(r$prediction$interval_upper)$y
    if (length(lo) == N) { k <- r$data$input_row_order; if (!is.null(k)) { lo[k] <- lo; up[k] <- up } } else lo <- up <- rep(NA, N)
    data.frame(arm, rmse = sqrt(mean((p - y[h])^2)), cover = mean(y[h] >= lo[h] & y[h] <= up[h]), width = median(up[h] - lo[h]),
      gate = if (is.null(r$fit$r_cal_gnn)) NA else r$fit$r_cal_gnn[["y"]], layers = r$fit$model_config$n_gnn_layers %||% NA, sec = tt)
  }
  `%||%` <- function(a, b) if (is.null(a)) b else a
  cbind(shape, n, gaps, i, rbind(run("default"), run("layer", gnn = TRUE), run("no layer", gnn = TRUE, n_gnn_layers = 0L)))
}
J <- expand.grid(shape = c("hump", "U", "straight", "optimum", "slope", "five", "trait"), n = c(100, 300), gaps = c("scattered", "species"), i = reps, stringsAsFactors = FALSE)
R <- parallel::mclapply(seq_len(nrow(J)), function(k) tryCatch(do.call(one, J[k, ]), error = function(e) paste("ERROR", paste(J[k, ], collapse = " "), conditionMessage(e))), mc.cores = cores, mc.preschedule = FALSE)
bad <- vapply(R, is.character, NA); if (any(bad)) print(unique(unlist(R[bad]))); R <- do.call(rbind, R[!bad]); saveRDS(R, out)
cat("tables", nrow(J), "failed", sum(bad), "\n"); print(aggregate(cbind(rmse, cover, gate, layers, sec) ~ arm + shape + gaps + n, R, mean, na.action = na.pass), digits = 3)
