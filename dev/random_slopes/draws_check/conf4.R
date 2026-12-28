# Rscript run.R <cell> <rep> <outdir> [need]
Sys.setenv(OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1)
a <- commandArgs(TRUE); cell <- as.integer(a[1]); rep <- as.integer(a[2]); out <- a[3]; long <- length(a) > 3
file <- file.path(out, sprintf("c%02d_r%04d.rds", cell, rep)); if (file.exists(file)) quit()
suppressMessages(library(pigauto)); source("sim.R")
P <- asNamespace("pigauto"); s <- make(cell, rep); g <- s$g; K <- g$K; m <- 20L
quiet <- function(x) suppressWarnings(suppressMessages(x))
ask <- P$.rt_ask(if (g$slope) "x", "within", if (g$G) "grp", s$cv)
data <- quiet(preprocess_traits(s$df, s$tree, species_col = "species", log_transform = FALSE, covariates = P$.rt_covariates(s$cv, ask)))
data <- P$.rt_mark(data, ask, rows = TRUE); d <- quiet(P$.rt_data(data, s$tree))
o <- data$input_row_order; pos <- match(seq_len(nrow(s$df)), o); if (is.null(o)) { o <- pos <- seq_len(nrow(s$df)) }
w <- s$w[o]; Yt <- s$Y[o, , drop = FALSE]; u <- vapply(data$trait_map, function(t) t$sd, 0); mn <- vapply(data$trait_map, function(t) t$mean, 0)
col <- 1L + which.max(abs(cor(d$X[, -1, drop = FALSE], w))); by <- unname(coef(lm(w ~ d$X[, col]))[2]); p <- ncol(d$X)
t0 <- proc.time()[[3]]; f <- P$.rm_fit(d); tfit <- proc.time()[[3]] - t0
low <- lower.tri(diag(K)); nm <- function(a, n) paste0(a, seq_len(n))
look <- function(th) {                       # quantities on the scale of the data
  M <- f$pr$mats(th); b <- P$.rm_pass(d, M, 2L)$b[(seq_len(K) - 1L) * p + col] * u / by; T <- M$SP + M$SS; if (isTRUE(d$single)) T <- M$SP + M$W
  i <- seq_len(K); L <- T[i, i, drop = FALSE]
  c(setNames(b, nm("b", K)), setNames(diag(L) * u^2, nm("lev", K)), if (!isTRUE(d$single)) setNames(diag(M$W) * u^2, nm("row", K)),
    if (d$slopes) setNames(diag(T)[K + i] * u^2 / by^2, nm("slope", K)), if (K > 1) c(setNames(cov2cor(L)[low], nm("rlev", sum(low))), if (!isTRUE(d$single)) setNames(cov2cor(M$W)[low], nm("rrow", sum(low)))))
}
tl <- s$truth; truth <- c(setNames(rep(tl$b, K), nm("b", K)), setNames(rep(if (isTRUE(d$single)) 1.5 else 1, K), nm("lev", K)), if (!isTRUE(d$single)) setNames(rep(.5, K), nm("row", K)),
  if (d$slopes) setNames(rep(tl$slope, K), nm("slope", K)), if (K > 1) c(setNames(if (isTRUE(d$single)) cov2cor(tl$C_lev + tl$W)[low] else tl$C_lev[low], nm("rlev", sum(low))), if (!isTRUE(d$single)) setNames(rep(.4, sum(low)), nm("rrow", sum(low)))))
ana <- function(Y1) { e <- P$.rm_data(Y1, d$X, d$sp, s$tree, if (d$slopes) d$z, if (d$G) d$grp); e$single <- d$single; e$thin <- d$thin[1]; h <- P$.rm_fit(e); c(h$b[col], h$Vb[col, col]) }
fills <- function(TH) {
  Z <- lapply(seq_len(m), function(i) P$.rm_complete(d, TH[i, ], f$pr)); E <- vapply(Z, function(z) ana(z[, 1, drop = FALSE]), numeric(2)); q <- mean(E[1, ]); B <- var(E[1, ]); T <- mean(E[2, ]) + B * (1 + 1 / m)
  gap <- is.na(d$Y); A <- vapply(Z, function(z) z[gap], numeric(sum(gap))); tr <- sweep(sweep(Yt, 2, mn), 2, u, `/`)[gap]; r <- (tr - rowMeans(A)) / sqrt(apply(A, 1, var) * (1 + 1 / m))
  df <- (m - 1) * (1 + mean(E[2, ]) / (B * (1 + 1 / m)))^2
  c(est = q * u[[1]] / by, se = sqrt(T) * u[[1]] / abs(by), cov = unname(abs(q * u[[1]] / by - tl$b) < qt(.975, df) * sqrt(T) * u[[1]] / abs(by)), gap = mean(abs(r) < qt(.975, m - 1)))
}
one <- function(name, TH, time, info) {
  if (is.null(TH)) return(list(name = name, time = time, info = info))
  I <- round(seq(1, nrow(TH), length.out = min(nrow(TH), 800))); Q <- vapply(I, function(i) look(TH[i, ]), truth)
  list(name = name, time = time, info = info, mean = rowMeans(Q), sd = apply(Q, 1, sd), q = apply(Q, 1, quantile, c(.025, .5, .975)), fill = fills(TH[round(seq(1, nrow(TH), length.out = m + 2))[1 + 1:m], ]))
}
chain <- function(name, seed, need = 200L) { set.seed(seed); t0 <- proc.time()[[3]]; ch <- P$.rm_chains(d, f, need = need); t <- proc.time()[[3]] - t0
  one(name, if (isTRUE(ch$ok) || long) do.call(rbind, ch$par), t, list(ok = ch$ok, rhat = max(ch$rhat, ch$rest$rhat), ess = min(ch$ess, ch$rest$ess))) }
prof <- function(name, seed) { set.seed(seed); t0 <- proc.time()[[3]]; r <- P$.rm_draws(d, f, keep = 400L); t <- proc.time()[[3]] - t0; one(name, do.call(rbind, r$par), t, list(ok = r$ok, way = r$way, ess = min(r$ess))) }
res <- list(cell = cell, rep = rep, g = g, truth = truth, n_par = length(f$par), tfit = tfit, rows = nrow(d$Y), full = tryCatch({ r <- ana(sweep(sweep(Yt[, 1, drop = FALSE], 2, mn[1]), 2, u[1], `/`)); c(est = r[1] * u[[1]] / by, se = sqrt(r[2]) * u[[1]] / abs(by)) }, error = function(e) NULL),
  run = list(prof("profile", 3)))
res$run <- Filter(Negate(is.null), res$run)
if (long) res$run <- c(res$run, list(chain("gold", 5, need = 3000L)))
dir.create(out, FALSE, TRUE); saveRDS(res, file)
