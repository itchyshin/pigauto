# M1-1 under DEFAULT fit_baseline(predict_method = "auto"): which route, and SE vs dense REML kernel.
pkgload::load_all(".", quiet = TRUE)
set.seed(3141); n <- 200
tr <- ape::rcoal(n); tr$tip.label <- paste0("r", 1:n)
z <- ape::rTraitCont(tr, "BM")
df <- data.frame(p = z + rnorm(n, 0, 0.3), q = 0.7 * z + ape::rTraitCont(tr, "BM"), row.names = tr$tip.label)
pd <- preprocess_traits(df, tr)
sp <- make_missing_splits(pd$X_scaled, missing_frac = 0.5, val_frac = 0.5, seed = 8, trait_map = pd$trait_map)
b <- suppressMessages(fit_baseline(pd, tr, splits = sp, seed = 1L))
cat("auto routes:", paste(names(b$predict_method_by_trait), b$predict_method_by_trait, collapse = ", "), "\n")
X <- pd$X_scaled; X[sp$val_idx] <- NA; X[sp$test_idx] <- NA
R <- phylo_cor_matrix(tr)[rownames(X), rownames(X)]
for (j in 1:2) {
  m <- is.na(X[, j]); d <- bm_impute_col(X[, j], R, nugget = 1e-8)
  o <- !m; Ro <- R[o, o]; one <- rep(1, sum(o)); y <- X[o, j]
  mh <- sum(solve(Ro, y)) / sum(solve(Ro, one)); s2 <- as.numeric(crossprod(y - mh, solve(Ro, y - mh))) / (sum(o) - 1)
  cat(sprintf("trait %s: mean SE auto-route / dense REML = %.3f ; var(y_obs)/REML sigma2 = %.3f\n",
      colnames(X)[j], mean(b$se[m, j] / d$se[m]), var(y) / s2))
}
