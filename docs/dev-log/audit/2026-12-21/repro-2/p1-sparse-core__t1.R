pkgload::load_all(".", quiet=TRUE)
set.seed(1)
tr <- ape::rtree(30); tr$edge.length[3] <- 0   # nonultrametric, zero branch
tr <- ape::di2multi(tr, tol=1e-12)               # polytomy
top <- .sparse_tree_topology(tr)
tl <- top$tree$tip.label
R <- cov2cor(ape::vcv(top$tree))[tl,tl]
y <- rnorm(30); y[c(2,7,11,20)] <- NA
for (lam in c(0, .3, .9)) {
  K <- lam*R; diag(K) <- 1
  o <- !is.na(y); m <- which(!o)
  Ki <- solve(K[o,o]); one <- rep(1,sum(o))
  mu <- sum(Ki%*%y[o])/sum(Ki); 
  sig <- sum(drop(t(y[o]-mu)%*%Ki%*%(y[o]-mu)))/(sum(o)-1)
  pr <- mu + K[m,o]%*%Ki%*%(y[o]-mu)
  # GLS-intercept-uncertainty variance
  ic <- 1 - K[m,o]%*%Ki%*%one
  v <- sig*(diag(K[m,m]) - rowSums((K[m,o]%*%Ki)*K[m,o]) + drop(ic^2)/sum(Ki))
  f <- .sparse_tree_gaussian_at(top, y, m, lam)
  cat(lam, max(abs(f$predicted-pr)), max(abs(f$variance-v)), f$total_var-sig, "\n")
}
