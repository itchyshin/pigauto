# The neural network of pigauto 0.14.0 against the default, on what the website listed as not tested:
# other curves, more than 1,000 species, covariates, several rows per species, and the average of 5 networks.
# Rscript network.R <part> <first table> <last table> <cores> <out.rds>
a <- commandArgs(TRUE); part <- a[1]; reps <- as.integer(a[2]):as.integer(a[3]); cores <- as.integer(a[4]); out <- a[5]
suppressMessages(library(pigauto)); stopifnot(packageVersion("pigauto") == "0.14.0"); options(pigauto.device = "cpu")
if (cores > 1) torch::torch_set_num_threads(1)

std <- function(v) (v - mean(v)) / sd(v)
shapes <- list(U = function(x) (x^2 - 1) / sqrt(2), S = function(x) std(tanh(2.5 * x)), exp = function(x) std(exp(x)),
               straight = function(x) x, hump = function(x) std(exp(-x^2)))
tree_trait <- function(L, lambda) { n <- nrow(L); drop(sqrt(lambda) * L %*% rnorm(n) + sqrt(1 - lambda) * rnorm(n)) }
clade_rows <- function(tr, share) {                   # whole groups of relatives, up to about `share` of the species
  st <- ape::subtrees(tr); n <- ape::Ntip(tr); sz <- vapply(st, ape::Ntip, 1L)
  ok <- which(sz >= max(4, .03 * n) & sz <= .15 * n); h <- integer(0)
  for (k in ok[sample.int(length(ok))]) { if (length(h) >= share * n) break; h <- union(h, match(st[[k]]$tip.label, tr$tip.label)) }
  h
}

# one table: y depends on x (a trait or a covariate) through `shape`; 72% of the variance of y comes from the curve
one <- function(kind, n, shape, gaps, fits, i) {
  set.seed(1e5 + i); tr <- ape::rcoal(n); tr$tip.label <- paste0("s", seq_len(n))
  L <- t(chol(ape::vcv(tr, corr = TRUE) + diag(1e-9, n))); f <- shapes[[shape]]
  if (kind == "rows") {                               # 5 rows per species, x varies among rows
    sp <- rep(seq_len(n), each = 5L); x <- rnorm(5L * n)
    y <- .85 * f(x) + .53 * (sqrt(.6) * tree_trait(L, .7)[sp] + sqrt(.4) * rnorm(5L * n))
  } else { sp <- seq_len(n); x <- if (kind == "covariate") rnorm(n) else tree_trait(L, .7)
    y <- .85 * f(x) + .53 * tree_trait(L, .7) }
  N <- length(y)
  h <- switch(gaps, scattered = sample.int(N, round(.3 * N)), species = which(sp %in% sample.int(n, round(.3 * n))),
              clade = which(sp %in% clade_rows(tr, .2)), dependent = order(x + rnorm(N, 0, .7), decreasing = TRUE)[seq_len(round(.3 * N))])
  d <- data.frame(y = y); if (kind == "trait") d$x <- x
  d$y[h] <- NA; arg <- list(tree = tr, log_transform = FALSE, seed = i, threads = 1L, verbose = FALSE)
  if (kind == "rows") { d$species <- tr$tip.label[sp]; arg$species_col <- "species" } else rownames(d) <- tr$tip.label
  if (kind != "trait") arg$covariates <- data.frame(x = x)
  run <- function(...) {
    tt <- system.time(r <- suppressWarnings(suppressMessages(do.call(impute, c(list(d), arg, list(...))))))[[3]]
    p <- completed_data(r)$y[h]; lo <- as.data.frame(r$prediction$interval_lower)$y; up <- as.data.frame(r$prediction$interval_upper)$y
    if (length(lo) == N) { if (!is.null(r$data$input_row_order) && kind == "rows") { k <- r$data$input_row_order; lo[k] <- lo; up[k] <- up } } else lo <- up <- rep(NA, N)
    c(rmse = sqrt(mean((p - y[h])^2)), shift = mean(p - y[h]), cover = mean(y[h] >= lo[h] & y[h] <= up[h]), width = median(up[h] - lo[h]),
      gate = if (is.null(r$fit$r_cal_gnn)) NA else r$fit$r_cal_gnn[["y"]], sec = tt)
  }
  off <- run(); on <- run(gnn = TRUE); res <- rbind(data.frame(net = 0L, t(off)), data.frame(net = 1L, t(on)))
  if (fits > 1L) res <- rbind(res, data.frame(net = fits, t(run(gnn = TRUE, gnn_fits = fits))))
  cbind(part, kind, n, shape, gaps, i, hidden = length(h), sd_y = sd(y), res)
}

G <- function(...) expand.grid(..., stringsAsFactors = FALSE)
J <- switch(part,
  curves    = G(kind = "trait", n = 300, shape = c("S", "exp", "hump"), gaps = c("scattered", "clade", "dependent"), fits = 1L),
  large     = G(kind = "trait", n = 3000, shape = c("U", "straight"), gaps = c("scattered", "clade"), fits = 1L),
  huge      = G(kind = "trait", n = 10000, shape = "U", gaps = c("scattered", "clade"), fits = 1L),
  covariate = G(kind = "covariate", n = 300, shape = c("hump", "U", "straight"), gaps = c("scattered", "clade"), fits = 1L),
  rows      = G(kind = "rows", n = 100, shape = c("hump", "U", "straight"), gaps = c("scattered", "species"), fits = 1L),
  average   = G(kind = "trait", n = c(100, 300), shape = "U", gaps = c("scattered", "dependent"), fits = 5L))
J <- merge(J, data.frame(i = reps)); J <- J[order(J$i), ]
R <- parallel::mclapply(seq_len(nrow(J)), function(k) tryCatch(do.call(one, J[k, ]),
  error = function(e) paste("ERROR", paste(J[k, ], collapse = " "), conditionMessage(e))), mc.cores = cores, mc.preschedule = FALSE)
bad <- vapply(R, is.character, NA); if (any(bad)) print(unlist(R[bad])); R <- do.call(rbind, R[!bad]); saveRDS(R, out)
cat("tables", nrow(J), "failed", sum(bad), "\n"); print(aggregate(cbind(rmse, shift, cover, gate, sec) ~ net + shape + gaps + n, R, mean, na.action = na.pass), digits = 3)
