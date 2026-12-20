# Prototype comparison of fixes for capped discrete probabilities.
# Run from the repository root: Rscript script/probability-cap/compare.R <seeds>
# No package code is changed; every candidate is built from outside.
suppressMessages(devtools::load_all(quiet = TRUE))

clamp <- function(p) pmin(pmax(p, 0.01), 0.99)

make <- function(seed, dgp, n = 300L) {
  set.seed(seed)
  tree <- ape::rphylo(n, birth = 1, death = 0)
  tree$tip.label <- paste0("s", seq_len(n))
  R <- stats::cov2cor(ape::vcv(tree))[tree$tip.label, tree$tip.label]
  draw <- function() drop(crossprod(chol(R), stats::rnorm(n)))
  liab <- draw()
  if (dgp == "low_signal") liab <- sqrt(0.3) * liab + sqrt(0.7) * stats::rnorm(n)
  rho <- if (dgp == "uncorrelated") 0 else 0.7
  x <- rho * liab + sqrt(1 - rho^2) * draw()
  y <- as.integer(liab > if (dgp == "rare") 1 else 0)
  if (dgp == "clade") {
    y <- as.integer(stats::cutree(stats::as.hclust(tree), k = 2)[tree$tip.label] == 1)
  }
  miss <- sample(n, 60L)
  df <- data.frame(y = factor(y, levels = 0:1), x = x,
                   row.names = tree$tip.label)
  df$y[miss] <- NA
  list(tree = tree, R = R, df = df, y = y, x = x, miss = miss)
}

fit_p <- function(df, tree, seed, ...) {
  res <- suppressMessages(suppressWarnings(
    impute(df, tree, gnn = FALSE, seed = seed, verbose = FALSE, ...)))
  p <- res$prediction$probabilities$y
  stats::setNames(as.numeric(p), rownames(res$prediction$imputed))[rownames(df)]
}

# One slope on the logit scale, fitted on observed cells hidden for the purpose.
recalibrate <- function(d, p, seed) {
  val <- sample(setdiff(seq_along(d$y), d$miss), 48L)
  df <- d$df
  df$y[val] <- NA
  q <- stats::qlogis(clamp(fit_p(df, d$tree, seed)[val]))
  loss <- function(b) -mean(stats::dbinom(d$y[val], 1, clamp(stats::plogis(b * q)),
                                          log = TRUE))
  b <- stats::optimize(loss, c(0.2, 20))$minimum
  clamp(stats::plogis(b * stats::qlogis(clamp(p))))
}

# Reference: a threshold model sampled properly. y = 1 when L > 0,
# L = a + b x + e, e ~ N(0, lambda R + (1 - lambda) I).
gibbs <- function(d, iter = 1500L, burn = 500L) {
  o <- setdiff(seq_along(d$y), d$miss); m <- d$miss
  X <- cbind(1, as.numeric(scale(d$x)))
  lams <- c(0.1, 0.3, 0.5, 0.7, 0.85, 0.95, 0.999)
  pre <- lapply(lams, function(l) {
    V <- l * d$R + (1 - l) * diag(nrow(d$R))
    Q <- chol2inv(chol(V[o, o]))
    B <- V[m, o] %*% Q
    list(Q = Q, B = B, s = sqrt(pmax(diag(V[m, m]) - rowSums(B * V[m, o]), 1e-8)),
         ld = as.numeric(determinant(V[o, o])$modulus))
  })
  Xo <- X[o, ]; lo <- ifelse(d$y[o] == 1, 0, -Inf); hi <- ifelse(d$y[o] == 1, Inf, 0)
  L <- ifelse(d$y[o] == 1, 0.8, -0.8); beta <- c(0, 0); k <- length(lams)
  keep <- numeric(length(m))
  for (it in seq_len(iter)) {
    P <- pre[[k]]; mu <- drop(Xo %*% beta)
    e <- L - mu; Qe <- drop(P$Q %*% e)
    for (i in seq_along(o)) {
      s <- 1 / sqrt(P$Q[i, i]); cm <- L[i] - Qe[i] / P$Q[i, i]
      a <- stats::pnorm((lo[i] - cm) / s); b <- stats::pnorm((hi[i] - cm) / s)
      z <- stats::qnorm(min(max(stats::runif(1, a, max(a, b)), 1e-12), 1 - 1e-12))
      new <- cm + s * z
      Qe <- Qe + P$Q[, i] * (new - L[i]); L[i] <- new
    }
    XtQ <- crossprod(Xo, P$Q)
    C <- solve(XtQ %*% Xo + diag(0.1, 2))
    beta <- drop(C %*% (XtQ %*% L) + t(chol(C)) %*% stats::rnorm(2))
    r <- L - drop(Xo %*% beta)
    ll <- vapply(pre, function(z) -0.5 * (z$ld + sum(r * (z$Q %*% r))), 0)
    k <- sample.int(length(lams), 1L, prob = exp(ll - max(ll)))
    if (it > burn) {
      P <- pre[[k]]
      cm <- drop(X[m, ] %*% beta) + drop(P$B %*% (L - drop(Xo %*% beta)))
      keep <- keep + stats::pnorm(cm / P$s)
    }
  }
  clamp(keep / (iter - burn))
}

one <- function(seed, dgp) {
  d <- make(seed, dgp); m <- d$miss
  now <- fit_p(d$df, d$tree, seed)
  P <- list(
    current    = now[m],
    em5        = fit_p(d$df, d$tree, seed, em_iterations = 5L)[m],
    em5_offdiag = fit_p(d$df, d$tree, seed, em_iterations = 5L, em_offdiag = TRUE)[m],
    label_prop = fit_p(d$df["y"], d$tree, seed)[m],
    recalibrated = recalibrate(d, now[m], seed),
    built_in = fit_p(d$df, d$tree, seed, calibrate_probabilities = TRUE)[m],
    sampled_threshold = gibbs(d))
  t <- d$y[m]
  do.call(rbind, lapply(names(P), function(k) {
    p <- as.numeric(P[[k]])
    data.frame(seed, dgp, method = k, brier = mean((p - t)^2),
               logloss = -mean(stats::dbinom(t, 1, clamp(p), log = TRUE)),
               prev = mean(d$y), acc = mean((p > 0.5) == t), conf = mean(pmax(p, 1 - p)),
               lo = min(p), hi = max(p))
  }))
}

seeds <- seq_len(as.integer(commandArgs(TRUE)[1]))
dgps <- c("bm", "uncorrelated", "low_signal", "rare", "clade")
out <- list()
for (s in seeds) for (g in dgps) {
  out[[length(out) + 1L]] <- tryCatch(one(s, g), error = function(e) {
    message("FAILED seed ", s, " ", g, ": ", conditionMessage(e)); NULL })
  utils::write.csv(do.call(rbind, out), "script/probability-cap/results-built-in.csv",
                   row.names = FALSE)
}
r <- do.call(rbind, out)
a <- stats::aggregate(cbind(brier, logloss, acc, conf, prev) ~ method + dgp, r, mean)
for (g in dgps) {
  cat("\n==", g, "\n")
  print(format(a[a$dgp == g, -2], digits = 3), row.names = FALSE)
}
