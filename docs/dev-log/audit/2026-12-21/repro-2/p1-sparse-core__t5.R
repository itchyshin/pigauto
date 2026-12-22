pkgload::load_all(".", quiet=TRUE)
set.seed(3)
st <- ape::stree(12, "star"); st$edge.length <- rep(1, 12)
top <- .sparse_tree_topology(st)
y <- rnorm(12); y[2:3] <- NA
r <- .sparse_tree_gaussian(top, y); print(r$status)
# unary root (root has one child)
tr <- ape::rtree(10); tr2 <- tr
n <- 10; root <- n+1; newroot <- max(tr$edge)+1
tr2$edge[tr2$edge==root] <- root  # keep
# build unary root: add node as new root-only parent
e <- tr$edge; e[e>n] <- e[e>n]+1; e <- rbind(c(n+1, n+2), e); tr2$edge <- e; tr2$edge.length <- c(0.5, tr$edge.length); tr2$Nnode <- tr$Nnode+1
top2 <- .sparse_tree_topology(tr2)
tl <- top2$tree$tip.label
R <- cov2cor(ape::vcv(top2$tree))[tl,tl]
y <- rnorm(10); y[c(2,5)] <- NA
lam <- .4; K <- lam*R; diag(K) <- 1; o <- !is.na(y); Ki <- solve(K[o,o]); mu <- sum(Ki%*%y[o])/sum(Ki)
pr <- mu + K[!o,o]%*%Ki%*%(y[o]-mu)
f <- .sparse_tree_gaussian_at(top2, y, which(!o), lam)
print(max(abs(f$predicted-pr)))
