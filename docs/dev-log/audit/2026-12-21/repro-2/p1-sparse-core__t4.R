pkgload::load_all(".", quiet=TRUE)
set.seed(5); n <- 40
tr <- ape::rtree(n); tl <- tr$tip.label
x <- as.numeric(ape::rTraitCont(tr)); x <- x[match(tl, names(ape::rTraitCont(tr)))]
x <- as.numeric(ape::rTraitCont(tr))
b <- as.numeric(x + rnorm(n) > 0); z <- 0.6*x + rnorm(n)
df <- data.frame(x=x, z=z, b=b, row.names=tl)
df$x[c(1,5,9)] <- NA; df$b[c(2,6,10,14)] <- NA; df$z[3] <- NA
tt <- c(x="continuous", z="continuous", b="binary")
for (m in c("separate","joint")) {
  a <- suppressWarnings(impute_sparse(df, tr, tt, method=m))
  p <- df[sample(n),]
  b2 <- suppressWarnings(impute_sparse(p, tr, tt, targets=tl, method=m))
  pa <- a$predictions; pb <- b2$predictions
  k <- merge(pa, pb, by=c("species","trait"))
  cat(m, "rowperm diff:", max(abs(k$estimate.x-k$estimate.y), na.rm=TRUE), " NA:", sum(is.na(k$estimate.x)!=is.na(k$estimate.y)), "\n")
  print(table(pa$status, pa$trait))
}
