pkgload::load_all(".", quiet=TRUE)
set.seed(2)
tr <- ape::rtree(30); top <- .sparse_tree_topology(tr); tl<-top$tree$tip.label
R <- cov2cor(ape::vcv(top$tree))[tl,tl]
y <- rbinom(30,1,.5); y[c(3,9,15)] <- NA
b <- 0.3; pv <- 1.7
m <- .sparse_tree_binary_mode(top, y, b, pv, TRUE)
o <- which(!is.na(y)); s <- 2*y[o]-1
C <- pv*R
# dense Newton on u (latent effect at tips)
u <- rep(0,30)
for(i in 1:200){ site <- .sparse_tree_probit_site(b+u[o], s)
  g <- numeric(30); w <- numeric(30); g[o] <- site$gradient; w[o] <- site$weight
  Q <- solve(C)+diag(w); u <- solve(Q, g + w*u) }
cat("mode diff", max(abs(m$latent_mean-(b+u))), "\n")
site <- .sparse_tree_probit_site(b+u[o], s); w <- numeric(30); w[o]<-site$weight
ll <- sum(site$log_probability) - 0.5*sum(u*solve(C,u)) - 0.5*as.numeric(determinant(diag(30)+C%*%diag(w))$modulus)
cat("ll", m$log_likelihood, ll, "\n")
V <- solve(solve(C)+diag(w)); cat("var diff", max(abs(m$latent_variance-diag(V))),"\n")
