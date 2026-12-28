# EP evidence against direct integration (importance sampling with the GHK
# sampler), and its slope against differences. Usage: Rscript ep_exact.R <lib> <out> <cores>
a <- commandArgs(TRUE); lib <- a[1]; suppressMessages(library(pigauto, lib.loc = lib)); library(parallel)
fit_of <- getFromNamespace(".joint_pmm_tree", "pigauto")

# log of the integral over flat means of N(measured) * P(threshold cells in their intervals)
exact <- function(Y, lo, hi, thr, P, Q, R, N = 2e5) {
  n <- nrow(Y); K <- ncol(Y); V <- kronecker(P, R) + kronecker(Q, diag(n))
  tr <- rep(seq_len(K), each = n); u <- which(!is.na(lo)); m <- which(!is.na(as.vector(Y)) & !thr[tr])
  base <- 0; cm <- rep(0, length(u)); C <- V[u, u, drop = FALSE]
  if (length(m)) {
    X <- outer(tr[m], unique(tr[m]), `==`) + 0; Vi <- solve(V[m, m]); G <- solve(t(X) %*% Vi %*% X); y <- Y[m]
    b <- G %*% t(X) %*% Vi %*% y; e <- y - X %*% b
    base <- -0.5 * (determinant(V[m, m])$modulus - determinant(G)$modulus + sum(e * (Vi %*% e)) + (length(m) - ncol(X)) * log(2 * pi))
    B <- V[u, m, drop = FALSE] %*% Vi; cm <- drop(B %*% e); D <- B %*% X
    C <- C - B %*% V[m, u, drop = FALSE] + D %*% G %*% t(D)
  }
  tt <- unique(tr[u]); at <- match(tr[u], tt); q <- length(tt); L <- t(chol((C + t(C)) / 2))
  run <- function(N, c0, S) {
    Sr <- chol(S); z <- matrix(rnorm(N * q), N); df <- 5; w <- rchisq(N, df) / df
    mu <- sweep((z / sqrt(w)) %*% Sr, 2, c0, `+`)
    ld <- lgamma((df + q) / 2) - lgamma(df / 2) - q / 2 * log(df * pi) - sum(log(diag(Sr))) - (df + q) / 2 * log1p(rowSums(z^2) / w / df)
    lw <- -ld; E <- matrix(0, N, length(u))
    for (i in seq_along(u)) {
      s <- mu[, at[i]] + cm[i] + (if (i > 1) drop(E[, seq_len(i - 1), drop = FALSE] %*% L[i, seq_len(i - 1)]) else 0)
      lo1 <- (lo[u[i]] - s) / L[i, i]; hi1 <- (hi[u[i]] - s) / L[i, i]
      fl <- lo1 > 0; x <- ifelse(fl, -hi1, lo1); y <- ifelse(fl, -lo1, hi1)
      px <- pnorm(x); py <- pnorm(y); p <- pmax(py - px, 1e-300)
      e <- qnorm(px + runif(N) * p); e <- pmin(pmax(e, pmax(x, -37)), pmin(y, 37)); E[, i] <- ifelse(fl, -e, e); lw <- lw + log(p)
    }
    list(mu = mu, lw = lw)
  }
  c0 <- rep(0, q); S <- diag(1.5, q)
  for (i in 1:3) {
    r <- run(2e4, c0, S); w <- exp((r$lw - max(r$lw)) / (4 - i)); w <- w / sum(w)
    c0 <- colSums(w * r$mu); S <- 1.3 * crossprod(sweep(r$mu, 2, c0) * sqrt(w)) + diag(1e-6, q)
  }
  l <- vapply(1:8, function(i) { r <- run(N / 8, c0, S)$lw; max(r) + log(mean(exp(r - max(r)))) }, 0)
  c(base + max(l) + log(mean(exp(l - max(l)))), sd(l) / sqrt(8))
}

table_of <- function(n, type, seed) {
  set.seed(seed); tree <- ape::rcoal(n); tree$tip.label <- paste0("s", 1:n); R <- cov2cor(ape::vcv(tree))
  K <- c(bin = 1, ord = 1, binbin = 2, binord = 2, bincont = 2, class3 = 3)[[type]]
  repeat {
    A <- t(chol(R + diag(1e-9, n))) %*% matrix(rnorm(n * K), n)
    Z <- sqrt(.6) * A + sqrt(.4) * matrix(rnorm(n * K), n)
    if (K == 2) Z[, 2] <- .5 * Z[, 1] + sqrt(.75) * Z[, 2]
    cut1 <- function(z) as.integer(z > 0) + 1; cut2 <- function(z) findInterval(z, c(-.6, .6)) + 1
    L <- switch(type, bin = cbind(cut1(Z)), ord = cbind(cut2(Z)), binbin = apply(Z, 2, cut1),
                binord = cbind(cut1(Z[, 1]), cut2(Z[, 2])), bincont = cbind(cut1(Z[, 1]), Z[, 2]),
                class3 = 1 + diag(3)[max.col(Z), ])
    cuts <- switch(type, bin = list(0), ord = list(c(-.6, .6)), binbin = list(0, 0), binord = list(0, c(-.6, .6)),
                   bincont = list(0, NULL), class3 = list(0, 0, 0))
    if (type %in% c("binbin", "bincont", "binord")) L[2, 1] <- NA
    ok <- all(vapply(1:K, function(j) is.null(cuts[[j]]) || min(tabulate(L[, j], length(cuts[[j]]) + 1)) >= 2, NA))
    if (ok) break
  }
  dimnames(L) <- list(tree$tip.label, letters[1:K]); list(L = L, cuts = cuts, tree = tree, R = R, K = K)
}
job <- function(n, type, seed) {
  s <- table_of(n, type, seed); K <- s$K
  f <- fit_of(s$L, s$tree, cuts = s$cuts, prior_group = if (type == "class3") c(1, 1, 1))
  if (is.null(f)) return(NULL)
  en <- f$engine; o <- en$ord; Y <- en$Y; Y[, en$thr] <- NA; lo <- hi <- matrix(NA_real_, n, K)
  for (j in which(en$thr)) { ct <- c(-Inf, s$cuts[[j]], Inf); lo[, j] <- ct[s$L[o, j]]; hi[, j] <- ct[s$L[o, j] + 1] }
  R <- s$R[en$top$tree$tip.label, en$top$tree$tip.label]
  low <- lower.tri(diag(K), diag = TRUE); dg <- which(diag(K)[low] == 1)
  par_of <- function(S) { v <- t(chol(S))[low]; v[dg] <- log(v[dg]); v }
  lam <- c(.01, .2, .5, .8, .99); rho <- if (K == 1) 0 else if (K == 2) c(-.95, -.5, 0, .5, .95) else c(-.49, -.25, 0, .5)
  g <- expand.grid(lam = lam, rp = rho, re = rho)
  if (K > 1) g <- g[g$rp == g$re | (abs(g$rp) == .5 & g$re == -g$rp) | (g$rp == 0 & abs(g$re) == .5), ]
  res <- lapply(seq_len(nrow(g)), function(i) {
    C <- function(r) { M <- matrix(r, K, K); diag(M) <- 1; M }
    P <- g$lam[i] * C(g$rp[i]); Q <- (1 - g$lam[i]) * C(g$re[i]); p <- c(par_of(P), par_of(Q))
    n0 <- en$ep$passes(); e <- en$ep$evidence(p, 1e-6); n1 <- en$ep$passes()
    if (is.null(e)) return(data.frame(g[i, ], ep = NA, exact = NA, mcse = NA, slope = NA, passes = n1 - n0))
    x <- exact(Y, lo, hi, en$thr, P, Q, R)
    q <- p + 0.03 * seq_along(p) / length(p)               # (slope of the whole objective)
    h <- 1e-4; sc <- en$ep$score(q, NULL)$g
    num <- vapply(seq_along(q), function(j) { d <- h * (seq_along(q) == j); (en$ep$score(q + d, NULL)$f - en$ep$score(q - d, NULL)$f) / (2 * h) }, 0)
    data.frame(g[i, ], ep = -e$nll, exact = x[1], mcse = x[2], slope = max(abs(sc - num) / (1 + abs(num))), passes = n1 - n0)
  })
  cbind(n = n, type = type, seed = seed, do.call(rbind, res))
}
if (a[3] == "smoke") { t0 <- Sys.time(); print(job(8, "bin", 1), digits = 5); print(job(8, "binbin", 1), digits = 5); print(Sys.time() - t0); quit() }
g <- expand.grid(seed = 1:3, n = c(6, 9, 12), type = c("bin", "ord", "binbin", "binord", "bincont", "class3"), stringsAsFactors = FALSE)
r <- mclapply(seq_len(nrow(g)), function(i) tryCatch(job(g$n[i], g$type[i], g$seed[i]), error = function(e) conditionMessage(e)), mc.cores = as.integer(a[3]), mc.preschedule = FALSE)
print(Filter(is.character, r)); saveRDS(do.call(rbind, Filter(is.data.frame, r)), a[2])
