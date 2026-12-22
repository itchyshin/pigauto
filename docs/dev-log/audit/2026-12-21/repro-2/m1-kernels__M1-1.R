# M1-1: per-column joint path (henderson_bm_predict) SE uses var(y_obs), not the
# REML sigma2 of bm_impute_col; SE is understated vs the dense kernel.
pkgload::load_all(".", quiet=TRUE)
ratio <- c(); zd <- c(); zh <- c()
for (s in 1:40) {
  set.seed(s); n <- 40
  tr <- ape::rcoal(n); tr$tip.label <- paste0("t",1:n)
  y <- as.numeric(ape::rTraitCont(tr,"BM",sigma=1)); names(y) <- tr$tip.label
  truth <- y; ymis <- y; miss <- sample(n, 10); ymis[miss] <- NA
  R <- phylo_cor_matrix(tr); H <- build_henderson_S_inv(tr)
  d <- bm_impute_col(ymis, R, nugget=1e-8)
  h <- henderson_bm_predict(ymis, H, cor_scale=TRUE)
  ratio <- c(ratio, mean(h$se[miss]/d$se[miss]))
  zd <- c(zd, (truth[miss]-d$mu[miss])/d$se[miss])
  zh <- c(zh, (truth[miss]-h$mu[miss])/h$se[miss])
}
cat("mean se ratio henderson/dense:", round(mean(ratio),3), "\n")
cat("sd of z (should be ~1): dense", round(sd(zd),2), " henderson", round(sd(zh),2), "\n")
