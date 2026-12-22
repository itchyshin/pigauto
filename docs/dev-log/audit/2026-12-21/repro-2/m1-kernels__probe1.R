pkgload::load_all(".", quiet=TRUE)
set.seed(1); n<-40
tr <- ape::rcoal(n); tr$tip.label <- paste0("t",1:n)
Y <- sapply(1:3, function(k) as.numeric(ape::rTraitCont(tr, "BM", sigma=1)))
rownames(Y) <- tr$tip.label; colnames(Y)<-c("a","b","c")
Y[,"a"] <- Y[,"a"]+5   # nonzero root
Lm <- Y; Lm[sample(n,10),1] <- NA; Lm[sample(n,10),2] <- NA
R <- phylo_cor_matrix(tr)
# univariate dense vs henderson per-column
d <- bm_impute_col(Lm[,1], R, nugget=1e-8)
H <- build_henderson_S_inv(tr)
h <- henderson_bm_predict(Lm[,1], H, cor_scale=TRUE)
m <- is.na(Lm[,1])
print(cbind(dense=d$mu[m], hend=h$mu[m])[1:5,])
print(cbind(dense=d$se[m], hend=h$se[m])[1:5,])
# edge cases
for (lam in c("fixed_1","estimate")) for (pm in c("exact","per_column")) {
  L2 <- Lm; L2[,3] <- NA; L2[c(1,2,3),3] <- Y[1:3,3]
  r <- tryCatch(suppressWarnings(fit_mvn_bm_inhouse(L2, tree=tr, lambda=lam, predict_method=pm)), error=function(e) conditionMessage(e))
  cat(lam, pm, if (is.character(r)) r else paste("ok", paste(round(range(r$anc_recon),2),collapse=","), "var", paste(round(range(r$anc_var),3),collapse=",")), "\n")
}
