suppressMessages(pkgload::load_all(".", quiet = TRUE))
set.seed(3); tr <- ape::rtree(25); R <- phylo_cor_matrix(tr)
y <- rnorm(25); y[c(3,7,11,20,22)] <- NA; names(y) <- tr$tip.label
vr <- pigauto:::bm_variance_reduction(y, R)
# brute-force: total posterior variance over miss cells now minus after observing k (value-free)
postvar <- function(obs, miss, sigma2, nug=1e-6) {
  Roo <- R[obs,obs]+diag(nug,length(obs)); Rmo <- R[miss,obs,drop=FALSE]
  sigma2*(1 - rowSums((Rmo %*% solve(Roo)) * Rmo))
}
obs <- which(!is.na(y)); miss <- which(is.na(y))
Roo <- R[obs,obs]+diag(1e-6,length(obs)); ones <- rep(1,length(obs))
mu <- sum(solve(Roo,y[obs]))/sum(solve(Roo,ones)); e <- y[obs]-mu
s2 <- as.numeric(crossprod(e, solve(Roo,e)))/(length(obs)-1)
cur <- sum(postvar(obs, miss, s2))
bf <- sapply(seq_along(miss), function(k) { o2 <- c(obs, miss[k]); m2 <- miss[-k]; cur - sum(postvar(o2, m2, s2)) })
print(max(abs(bf - vr)))
