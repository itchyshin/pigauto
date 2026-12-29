a <- commandArgs(TRUE); lib <- a[1]; sampler <- a[2]; id <- as.integer(a[3]); nw <- as.integer(a[4]); end <- as.numeric(a[5]); reps <- as.integer(a[6]); ns <- as.integer(strsplit(a[7], ",")[[1]]); out <- a[8]
base <- path.expand("~/hsq_work/pigauto-recovery-tests-20261224"); .libPaths(c(file.path(base, "lib", lib), .libPaths()))
suppressMessages({library(pigauto, lib.loc = file.path(base, "lib", lib)); library(ape)})
options(pigauto.row_sampler = sampler)
S <- expand.grid(p = c(1L, 3L, 5L), K = c(2L, 3L), n = ns)
sim <- function(n, K, p, rep) {
  set.seed(100000 * rep + n * 97 + K * 7 + p)
  tr <- rcoal(n); tr$edge.length <- tr$edge.length / max(node.depth.edgelength(tr))
  sp <- tr$tip.label; C <- vcv(tr)[sp, sp]; N <- 3L * n; s <- rep(seq_len(n), each = 3L)
  mv <- function(m, Sg) matrix(rnorm(m * ncol(Sg)), m) %*% chol(Sg)
  cs <- function(v, r) { R <- matrix(r, K, K); diag(R) <- 1; R * v }
  U <- t(chol(C)) %*% mv(n, cs(0.6, 0.5)); V <- mv(n, cs(0.3, 0.3)); E <- mv(N, cs(0.5, 0.4))
  A <- matrix(rnorm(n * p, 0, 0.7), n); W <- matrix(rnorm(N * p), N); X <- A[s, , drop = FALSE] + W
  Bw <- matrix(rnorm(p * K, 0, 0.2), p); Bb <- matrix(rnorm(p * K, 0, 0.2), p); Bw[1, ] <- Bb[1, ] <- 0.3
  Y <- W %*% Bw + (A %*% Bb + U + V)[s, , drop = FALSE] + E
  miss <- matrix(FALSE, N, K); miss[sample.int(N * K, round(0.2 * N * K))] <- TRUE
  full <- data.frame(species = sp[s], Y); names(full) <- c("species", paste0("t", 1:K))
  d <- full; for (k in 1:K) d[miss[, k], k + 1L] <- NA
  x <- as.data.frame(X); names(x) <- paste0("x", 1:p)
  list(tree = tr, d = d, full = full, x = x, miss = miss, truth = 0.3, s = s)
}
slope <- function(y, X, s) {                 # within-species slope of covariate 1
  y <- y - ave(y, s); X <- apply(X, 2, function(v) v - ave(v, s)); X <- as.matrix(X)
  ok <- !is.na(y); q <- qr(X[ok, , drop = FALSE]); b <- qr.coef(q, y[ok]); df <- sum(ok) - length(unique(s)) - ncol(X)
  v <- sum((y[ok] - X[ok, , drop = FALSE] %*% b)^2) / df * chol2inv(qr.R(q))[1, 1]
  c(b = unname(b[1]), v = v, df = df)
}
one <- function(j, rep) {
  g <- S[j, ]; z <- sim(g$n, g$K, g$p, rep); warns <- character(0); err <- ""
  t0 <- proc.time()[3]
  mi <- tryCatch(withCallingHandlers(
    multi_impute(z$d, z$tree, m = 20L, species_col = "species", covariates = z$x, seed = rep, verbose = FALSE, log_transform = FALSE),
    warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") },
    message = function(m) invokeRestart("muffleMessage")), error = function(e) { err <<- conditionMessage(e); NULL })
  r <- data.frame(lib = lib, sampler = sampler, n = g$n, K = g$K, p = g$p, rep = rep, sec = unname(proc.time()[3] - t0),
    err = substr(gsub("[\t\n]", " ", err), 1, 200), warn = substr(gsub("[\t\n]", " ", paste(unique(warns), collapse = " | ")), 1, 250),
    way = NA, cells = NA, cover = NA, width = NA, est = NA, se = NA, hit = NA, f_est = NA, f_hit = NA, method = NA)
  f <- slope(z$full$t1, z$x, z$s); r$f_est <- f["b"]; r$f_hit <- abs(f["b"] - z$truth) <= qt(.975, f["df"]) * sqrt(f["v"])
  if (!is.null(mi)) {
    ci <- mi$posterior$cell_interval; tn <- match(ci$trait, names(z$full)); tv <- as.matrix(z$full)[cbind(ci$row, tn)]
    tv <- as.numeric(tv); hid <- z$miss[cbind(ci$row, tn - 1L)]
    r$cells <- sum(hid); r$cover <- mean((tv >= ci$lower & tv <= ci$upper)[hid]); r$width <- mean((ci$upper - ci$lower)[hid])
    w <- mi$posterior$row_model$sampling$way; r$way <- if (is.null(w)) paste0("chains", mi$posterior$row_model$sampling$chains) else w
    r$method <- mi$draws_method
    Q <- vapply(mi$datasets, function(d) slope(d$t1, z$x, z$s), numeric(3))
    M <- ncol(Q); U <- mean(Q["v", ]); B <- var(Q["b", ]); Tt <- U + (1 + 1 / M) * B; lam <- (1 + 1 / M) * B / Tt
    nu <- Q["df", 1] + 0; nold <- (M - 1) / max(lam, 1e-12)^2; nobs <- (nu + 1) / (nu + 3) * nu * (1 - lam); df <- nold * nobs / (nold + nobs)
    r$est <- mean(Q["b", ]); r$se <- sqrt(Tt); r$hit <- abs(r$est - z$truth) <= qt(.975, df) * r$se
    stopifnot(max(abs(as.matrix(mi$datasets[[1]][names(z$full)[-1]])[!z$miss] - as.matrix(z$full[-1])[!z$miss])) < 1e-6)
  }
  write.table(r, file.path(out, sprintf("%s_%s_%03d.tsv", lib, sampler, id)), append = TRUE, sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)
}
task <- 0L
for (rep in seq_len(reps)) for (j in seq_len(nrow(S))) {
  task <- task + 1L; if ((task - 1L) %% nw != id - 1L) next
  if (as.numeric(Sys.time()) > end) quit("no")
  tryCatch(one(j, rep), error = function(e) cat(lib, sampler, j, rep, conditionMessage(e), "\n", file = stderr()))
}
