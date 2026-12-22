# M1-2: fit_mvn_bm_inhouse() aligns R by name (R[spp,spp]) but the Henderson/exact
# paths index tips by POSITION in tree$tip.label; rows of L in another order
# silently give wrong predictions (no check). Reachable only if a caller passes
# non-tree-ordered rownames (all current in-package callers pass tree order).
pkgload::load_all(".", quiet=TRUE)
set.seed(2); n <- 40
tr <- ape::rcoal(n); tr$tip.label <- paste0("t",1:n)
Y <- cbind(a=as.numeric(ape::rTraitCont(tr,"BM")), b=as.numeric(ape::rTraitCont(tr,"BM")))
rownames(Y) <- tr$tip.label
L <- Y; L[sample(length(L), 20)] <- NA
perm <- sample(n)
for (pm in c("exact","per_column")) {
  f1 <- suppressWarnings(fit_mvn_bm_inhouse(L, tree=tr, predict_method=pm))
  f2 <- suppressWarnings(fit_mvn_bm_inhouse(L[perm,], tree=tr, predict_method=pm))
  cat(pm, ": max |pred(tree order) - pred(permuted rows, matched by name)| =",
      signif(max(abs(f1$anc_recon - f2$anc_recon[rownames(L),])),3), "\n")
}
