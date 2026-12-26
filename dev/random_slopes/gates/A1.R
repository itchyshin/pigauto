# Prototype = dense restricted likelihood (with and without a tree part, 1 and 2 traits, species with 0 and 1 row) and = lme4 (REML) for non-tree slopes.
suppressMessages({library(ape); library(lme4)}); Rcpp::sourceCpp("slope_pass.cpp"); source("proto.R"); set.seed(1)
S <- 25; tree <- rphylo(S, 1, 0); tree$edge.length <- tree$edge.length / max(node.depth.edgelength(tree)); R <- vcv(tree)
n <- c(0, 1, 1, sample(2:6, S - 3, TRUE)); sp <- rep(1:S, n); z <- rnorm(length(sp)); X <- cbind(1, z, rnorm(S)[sp]); bad <- 0
dense <- function(Y, SP, SS, W) { K <- ncol(Y); o <- which(!is.na(Y)); r <- (o - 1) %% nrow(Y) + 1; k <- (o - 1) %/% nrow(Y) + 1; N <- length(o)
  G <- SP %x% R + SS %x% diag(S); Z <- matrix(0, N, 2 * K * S); Z[cbind(1:N, (k - 1) * S + sp[r])] <- 1; Z[cbind(1:N, (K + k - 1) * S + sp[r])] <- z[r]
  V <- Z %*% G %*% t(Z) + W[k, k] * outer(r, r, "=="); XX <- matrix(0, N, 3 * K); for (i in 1:N) XX[i, (k[i] - 1) * 3 + 1:3] <- X[r[i], ]
  Vi <- solve(V); A <- t(XX) %*% Vi %*% XX; b <- solve(A, t(XX) %*% Vi %*% Y[o]); e <- Y[o] - XX %*% b; -.5 * (determinant(V)$modulus + determinant(A)$modulus + t(e) %*% Vi %*% e) }
for (K in 1:2) for (tr in 0:1) { m <- function() crossprod(matrix(rnorm(4 * K^2), 2 * K)) / 4; SP <- tr * m(); SS <- m(); W <- crossprod(matrix(rnorm(K^2), K)) + diag(K)
  Y <- matrix(rnorm(length(sp) * K), ncol = K); if (K == 2) Y[sample(length(Y), 15)] <- NA
  a <- gp_at(gp_data(Y, X, z, sp, S, tree), SP, SS, W)$ll; b <- as.numeric(dense(Y, SP, SS, W)); cat(K, tr, a, b, "\n"); bad <- max(bad, abs(a - b)) }
sp <- rep(1:60, each = 5); t2 <- rphylo(60, 1, 0); z <- rnorm(300); u <- matrix(rnorm(120), 60) * .6; y <- .5 * z + u[sp, 1] + u[sp, 2] * z + rnorm(300)
f <- lmer(y ~ z + (1 + z | sp)); g <- gp_fit(gp_data(y, cbind(1, z), z, sp, 60, t2), tree = FALSE)
ds <- abs(fixef(f)[2] - g$b[2]); dv <- abs(VarCorr(f)$sp[2, 2] - g$SS[2, 2]); cat("dense max diff", bad, "| lme4 slope diff", ds, "variance diff", dv, "\n")
if (bad < 1e-4 && ds < 1e-3 && dv < 1e-3) cat("A1 PASS\n") else { cat("A1 FAIL\n"); quit(status = 1) }
