# Verify M1-1: henderson_bm_predict default sigma2 = var(y_obs) vs bm_impute_col REML sigma2.
pkgload::load_all(".", quiet = TRUE)
ratio <- c(); s2r <- c(); unitr <- c(); zd <- c(); zh <- c()
for (s in 501:535) {
  set.seed(s); n <- 36
  tr <- ape::rtree(n); tr$tip.label <- paste0("sp", 1:n)
  y <- as.numeric(ape::rTraitCont(tr, "BM", sigma = 0.7, root.value = 2))
  names(y) <- tr$tip.label
  miss <- sample(n, 9); ym <- y; ym[miss] <- NA
  R <- phylo_cor_matrix(tr); H <- build_henderson_S_inv(tr)
  d  <- bm_impute_col(ym, R, nugget = 1e-8)
  # same centring the solver uses, so the mean is comparable
  mu0 <- .mvn_gls_mean_at_lambda(ym, R, 1, nugget = 1e-8)
  h  <- henderson_bm_predict(ym - mu0, H, cor_scale = TRUE); h$mu <- h$mu + mu0
  # henderson with REML sigma2 supplied explicitly
  o <- !is.na(ym); Ro <- R[o, o]; e <- ym[o] - mu0
  s2_reml <- as.numeric(crossprod(e, solve(Ro, e))) / (sum(o) - 1)
  h2 <- henderson_bm_predict(ym - mu0, H, sigma2 = s2_reml, cor_scale = TRUE)
  ratio <- c(ratio, mean(h$se[miss] / d$se[miss]))
  unitr <- c(unitr, mean(h2$se[miss] / d$se[miss]))
  s2r   <- c(s2r, var(ym[o]) / s2_reml)
  zd <- c(zd, (y[miss] - d$mu[miss]) / d$se[miss])
  zh <- c(zh, (y[miss] - h$mu[miss]) / h$se[miss])
}
cat(sprintf("SE ratio henderson(default)/dense: mean %.3f  range [%.3f, %.3f]\n", mean(ratio), min(ratio), max(ratio)))
cat(sprintf("SE ratio henderson(REML sigma2)/dense: mean %.4f\n", mean(unitr)))
cat(sprintf("var(y_obs)/sigma2_REML: mean %.3f\n", mean(s2r)))
cat(sprintf("SD of z: dense %.2f  henderson-default %.2f   cov95 dense %.2f henderson %.2f\n",
            sd(zd), sd(zh), mean(abs(zd) < 1.96), mean(abs(zh) < 1.96)))
# Joint path, K = 2, per_column vs exact
zp <- c(); ze <- c()
for (s in 601:625) {
  set.seed(s); n <- 36
  tr <- ape::rtree(n); tr$tip.label <- paste0("sp", 1:n)
  Y <- cbind(a = ape::rTraitCont(tr, "BM"), b = ape::rTraitCont(tr, "BM"))
  rownames(Y) <- tr$tip.label
  M <- Y; M[sample(length(M), 18)] <- NA
  mi <- is.na(M)
  fp <- suppressMessages(suppressWarnings(fit_mvn_bm_inhouse(M, tree = tr, predict_method = "per_column")))
  fe <- suppressMessages(suppressWarnings(fit_mvn_bm_inhouse(M, tree = tr, predict_method = "exact")))
  get <- function(f) list(mu = as.matrix(f$anc_recon)[tr$tip.label, ], v = as.matrix(f$anc_var)[tr$tip.label, ])
  gp <- get(fp); ge <- get(fe)
  zp <- c(zp, ((Y - gp$mu) / sqrt(gp$v))[mi]); ze <- c(ze, ((Y - ge$mu) / sqrt(ge$v))[mi])
}
cat(sprintf("fit_mvn_bm_inhouse K=2: z SD per_column %.2f, exact %.2f; cov95 per_column %.2f exact %.2f\n",
            sd(zp), sd(ze), mean(abs(zp) < 1.96), mean(abs(ze) < 1.96)))
