pkgload::load_all(".", quiet=TRUE)
n <- 40
res <- character()
for (seed in 1:40) {
  set.seed(seed)
  tr <- ape::rtree(n); tl <- tr$tip.label
  mode <- seed %% 4
  x1 <- if (mode==0) rnorm(n) else as.numeric(ape::rTraitCont(tr))[match(tl, tr$tip.label)]
  x2 <- if (mode==1) rnorm(n) else 0.5*x1 + rnorm(n, sd=ifelse(mode==2,.01,1))
  tr_df <- data.frame(a=x1, b=x2, row.names=tl)
  tr_df$a[sample(n,6)] <- NA
  top <- .sparse_tree_topology(tr)
  out <- tryCatch({ f <- suppressWarnings(.sparse_joint_fit(tr_df, top, match(top$tree$tip.label, rownames(tr_df)), c(a="continuous", b="continuous")))
    sprintf("ok lam=%.3f", f$parameters$lambda)}, error=function(e) paste("ERR", conditionMessage(e)))
  res <- c(res, paste(seed, mode, out))
}
print(res)
