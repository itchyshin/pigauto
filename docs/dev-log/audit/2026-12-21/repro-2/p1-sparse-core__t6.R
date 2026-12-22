pkgload::load_all(".", quiet=TRUE)
t0 <- Sys.time(); errs <- character(); ok <- 0
for (seed in 1:200) {
  if (difftime(Sys.time(), t0, units="secs") > 70) break
  set.seed(1000+seed); n <- 30
  tr <- ape::rtree(n); tl <- tr$tip.label
  x1 <- if (seed%%3==0) rnorm(n) else as.numeric(ape::rTraitCont(tr))
  x2 <- switch(seed%%4+1, rnorm(n), x1+rnorm(n,sd=.001), as.numeric(ape::rTraitCont(tr)), x1*0+as.numeric(ape::rTraitCont(tr,sigma=.3))+rnorm(n,sd=.3))
  df <- data.frame(a=x1,b=x2,row.names=tl); df$a[sample(n,5)] <- NA
  top <- .sparse_tree_topology(tr)
  r <- tryCatch({suppressWarnings(.sparse_joint_fit(df, top, match(top$tree$tip.label, rownames(df)), c(a="continuous",b="continuous"))); "ok"}, error=function(e) conditionMessage(e))
  if (r=="ok") ok <- ok+1 else errs <- c(errs, paste(seed, r))
}
cat("ok", ok, "\n"); print(errs)
