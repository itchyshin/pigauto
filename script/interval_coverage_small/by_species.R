suppressMessages({library(pigauto); library(parallel)})
lam <- c(.9, .15); r <- .5
one <- function(i, n, draws = FALSE) tryCatch({
  set.seed(1e5 * n %% 9973 + i)
  tr <- ape::rcoal(n); C <- cov2cor(ape::vcv(tr))
  A <- outer(sqrt(lam), sqrt(lam)) * matrix(c(1, r, r, 1), 2); E <- outer(sqrt(1 - lam), sqrt(1 - lam)) * matrix(c(1, r, r, 1), 2)
  V <- kronecker(A, C) + kronecker(E, diag(n))
  y <- drop(crossprod(chol(V), rnorm(2 * n))); m <- runif(2 * n) < .25
  d <- data.frame(a = y[1:n], b = y[n + 1:n], row.names = tr$tip.label); g <- d; g[matrix(m, n)] <- NA
  W <- V[m, !m] %*% solve(V[!m, !m]); mu <- drop(W %*% y[!m]); se <- sqrt(diag(V[m, m] - W %*% V[!m, m]))
  p <- suppressWarnings(suppressMessages(impute(g, tr, log_transform = FALSE, missing_frac = 0, seed = i, verbose = FALSE)))$prediction
  lo <- as.matrix(p$interval_lower[rownames(d), c("a", "b")])[m]; hi <- as.matrix(p$interval_upper[rownames(d), c("a", "b")])[m]
  out <- data.frame(n = n, i = i, exact = abs(y[m] - mu) < 1.96 * se, pig = y[m] > lo & y[m] < hi, width = (hi - lo) / (3.92 * se), mi = NA)
  if (draws) {
    M <- suppressWarnings(suppressMessages(multi_impute(g, tr, m = 100L, log_transform = FALSE, seed = i, verbose = FALSE)))
    D <- sapply(M$datasets, function(x) as.matrix(x[rownames(d), c("a", "b")])[m])
    s <- apply(D, 1, sd) * sqrt(1.01); k <- rowMeans(D); out$mi <- abs(y[m] - k) < 1.96 * s
  }
  out }, error = function(e) data.frame(n = n, i = i, exact = NA, pig = NA, width = NA, mi = NA))
t0 <- proc.time()[[3]]
for (s in list(list(64, 1500, TRUE), list(128, 1500, FALSE), list(256, 1000, FALSE), list(512, 500, FALSE))) {
  x <- do.call(rbind, mclapply(seq_len(s[[2]]), one, n = s[[1]], draws = s[[3]], mc.cores = 40, mc.preschedule = FALSE))
  bad <- length(unique(x$i[is.na(x$pig)])); x <- x[!is.na(x$pig), ]
  f <- function(v) { a <- tapply(x[[v]], x$i, sum); k <- tapply(x[[v]], x$i, length); q <- sum(a) / sum(k); se <- sqrt(sum((a - q * k)^2)) / sum(k); sprintf("%.2f (se %.2f)", 100 * q, 100 * se) }
  cat("n", s[[1]], "failed", bad, "| exact", f("exact"), "| pigauto", f("pig"), "| multi_impute", if (s[[3]]) f("mi") else "-", "| rel width", round(mean(x$width), 3), "| min", round((proc.time()[[3]] - t0) / 60, 1), "\n")
}
