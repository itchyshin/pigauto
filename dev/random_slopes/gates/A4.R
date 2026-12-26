# A random group effect crossed with species is exact in the same pass: group columns next to the fixed effects, with a ridge 1/s2g.
suppressMessages(library(ape)); Rcpp::sourceCpp("slope_pass.cpp"); source("proto.R"); set.seed(2)
S <- 30; G <- 8; tree <- rphylo(S, 1, 0); tree$edge.length <- tree$edge.length / max(node.depth.edgelength(tree)); R <- vcv(tree); sp <- sort(sample(S, 150, TRUE)); n <- length(sp)
z <- rnorm(n); g <- sample(G, n, TRUE); X <- cbind(1, z); Zg <- diag(G)[g, ]; y <- rnorm(n); SP <- crossprod(matrix(rnorm(4), 2)); SS <- crossprod(matrix(rnorm(4), 2)); s2 <- .7; s2g <- .3
d <- gp_data(y, cbind(X, Zg), z, sp, S, tree); f <- gp_info(d, matrix(s2)); e <- d$edges; q <- ncol(f$Q); r <- slope_pass(f$Lam, f$H, SP, SS, e$parent, e$child, e$len, 0L, rep(0, q)); V <- f$Q - r$Q
cg <- 2 + 1:G; diag(V)[cg] <- diag(V)[cg] + 1 / s2g; i <- 1:(q - 1); b <- solve(V[i, i], V[i, q]); a <- -.5 * (f$lw + r$ld + determinant(V[i, i])$modulus + G * log(s2g) + V[q, q] - sum(b * V[i, q]))
B <- cbind(diag(S)[sp, ], z * diag(S)[sp, ]); O <- B %*% (SP %x% R + SS %x% diag(S)) %*% t(B) + diag(s2, n) + s2g * tcrossprod(Zg); Oi <- solve(O); A <- t(X) %*% Oi %*% X; bb <- solve(A, t(X) %*% Oi %*% y); u <- y - X %*% bb
k <- -.5 * (determinant(O)$modulus + determinant(A)$modulus + t(u) %*% Oi %*% u); cc <- s2g * t(Zg) %*% Oi %*% u
err <- c(loglik = abs(a - k), beta = max(abs(b[1:2] - bb)), group = max(abs(b[cg] - cc))); print(err); if (max(err) < 1e-8) cat("A4 PASS\n") else { cat("A4 FAIL\n"); quit(status = 1) }
