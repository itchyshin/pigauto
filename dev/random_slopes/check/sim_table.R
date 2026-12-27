# One table in the units of a user: species, traits y1..yK, covariates year, size, src.
sim_table <- function(S = 200, K = 1, rows = 5, vP = 0, vS = 0, vL = c(.4, .3), G = 0, vG = .1, beta = .5, raw = FALSE,
                      miss = .25, dep = FALSE, seed = 1) {
  set.seed(seed); tree <- ape::rphylo(S, 1, 0); tree$tip.label <- paste0("sp", seq_len(S))
  R <- stats::cov2cor(ape::vcv(tree)); LR <- t(chol(R + diag(1e-10, S)))
  CK <- matrix(.6, K, K); diag(CK) <- 1; rt <- function(v) if (v > 0) chol(v * CK) else matrix(0, K, K)
  n01 <- function(n) matrix(rnorm(n * K), n)
  zP <- cbind(LR %*% n01(S)); zS <- n01(S); r <- .3                                # correlation of level and slope
  aP <- zP %*% rt(vL[1]); aS <- zS %*% rt(vL[2]); mix <- function(z, v, tree) (r * z + sqrt(1 - r^2) * (if (tree) LR %*% n01(S) else n01(S))) %*% rt(v)
  b <- mix(zP, vP, TRUE) + mix(zS, vS, FALSE)
  ni <- pmax(1L, rpois(S, rows)); sp <- rep(seq_len(S), ni); n <- length(sp)
  xm <- rnorm(S, 0, if (raw) .7 else 0.5); x <- xm[sp] + rnorm(n); xb <- ave(x, sp); w <- x - xb; size <- rnorm(S)
  z <- if (raw) x - mean(x) else w; grp <- if (G) sample(rep_len(seq_len(G), n)) else rep(1L, n)
  g <- if (G) matrix(rnorm(G * K, 0, sqrt(vG)), G) else matrix(0, 1, K)
  E <- n01(n) %*% chol(.5 * CK)
  Y <- .3 * xb + beta * w + .2 * size[sp] + (aP + aS)[sp, ] + b[sp, ] * z + g[grp, ] + E
  colnames(Y) <- paste0("y", seq_len(K)); full <- data.frame(species = tree$tip.label[sp], Y)
  gap <- matrix(runif(n * K) < miss, n)
  if (dep) { gap[, 2] <- runif(n) < miss / 2; gap[, 1] <- !gap[, 2] & runif(n) < plogis(-1.2 + 1.2 * Y[, 2]) }
  Y[gap] <- NA; o <- sample(n)
  cov <- data.frame(species = full$species, year = x, size = size[sp], src = paste0("g", grp))
  list(traits = data.frame(species = full$species, Y)[o, , drop = FALSE] |> `rownames<-`(NULL), full = `rownames<-`(full[o, , drop = FALSE], NULL),
       cov = `rownames<-`(cov[o, ], NULL), tree = tree, xb = xb[o], w = w[o], b = b, beta = beta)
}
