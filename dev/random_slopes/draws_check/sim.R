# settings and one simulated table
g0 <- function(S, n, K, slope = FALSE, v = 0, tree = 1, G = 0, lam = c(.2, .5, .8, .5, .9), kind = "") data.frame(S, n, K, slope, v, tree, G, kind)
settings <- rbind(g0(200, 3, 2), g0(50, 3, 2), g0(200, 1.3, 3, kind = "thin"), g0(100, 4, 4), g0(200, 3, 5),
  g0(50, 3, 1, TRUE, .2, 1), g0(200, 8, 1, TRUE, .2, 0), g0(200, 5, 2, TRUE, .2, .5), g0(50, 8, 2, TRUE, .2, .5), g0(200, 3, 1, TRUE, 0),
  g0(100, 5, 2, G = 10), g0(100, 1, 2, kind = "single"), g0(100, 4, 3), g0(1000, 3, 3), g0(200, 5, 3, TRUE, .2, .5))
make <- function(cell, rep) {
  g <- settings[cell, ]; set.seed(1e5 * cell + rep); S <- g$S; K <- g$K
  tree <- ape::rcoal(S); tree <- ape::rphylo(S, 1, 0); tree$edge.length <- tree$edge.length / max(ape::node.depth.edgelength(tree)); tree$tip.label <- sprintf("s%03d", 1:S)
  cR <- t(chol(ape::vcv(tree))); lam <- rep_len(c(.2, .8, .5, .5, .9), K)
  C <- function(r) { M <- matrix(r, K, K); diag(M) <- 1; M }
  mv <- function(n, V) matrix(rnorm(n * K), n) %*% chol(V + diag(1e-12, K))
  lev <- cR %*% mv(S, C(.6) * tcrossprod(sqrt(lam))) + mv(S, C(.2) * tcrossprod(sqrt(1 - lam)))
  slp <- if (g$v > 0) cR %*% mv(S, C(.5) * g$v * g$tree) + mv(S, C(.5) * g$v * (1 - g$tree)) else matrix(0, S, K)
  ni <- if (g$n == 1) rep(1L, S) else if (g$n < 2) sample(1:2, S, TRUE, c(.7, .3)) else pmin(1 + rpois(S, g$n - 1), 20)
  sp <- rep(1:S, ni); N <- length(sp); xb <- rnorm(S, 0, .7); w <- rnorm(N); if (g$n > 1) w <- w - ave(w, sp); x <- xb[sp] + w
  W <- .5 * C(.4); b <- .4; grp <- if (g$G) sample(g$G, N, TRUE); ge <- if (g$G) mv(g$G, .1 * C(.3)) else 0
  Y <- b * w - .3 * xb[sp] + slp[sp, , drop = FALSE] * w + lev[sp, , drop = FALSE] + mv(N, W) + (if (g$G) ge[grp, , drop = FALSE] else 0)
  colnames(Y) <- paste0("y", 1:K); Z <- Y
  for (k in 1:K) { p <- if (k == 1 && K > 1) plogis(-1.1 + scale(Y[, 2])[, 1]) else .25; Z[runif(N) < p, k] <- NA }
  if (K > 1) { all <- rowSums(!is.na(Z)) == 0; Z[all, 2] <- Y[all, 2] }
  cv <- data.frame(x = x); if (g$n == 1) cv <- data.frame(x = xb[sp] ); if (g$G) cv$grp <- paste0("g", grp)
  list(g = g, tree = tree, df = data.frame(species = tree$tip.label[sp], Z), cv = cv, w = if (g$n == 1) xb[sp] else w, Y = Y,
       truth = list(b = if (g$n == 1) -.3 else b, lev = 1, W = W, slope = g$v, C_lev = .6 * tcrossprod(sqrt(lam)) + .2 * tcrossprod(sqrt(1 - lam))))
}
