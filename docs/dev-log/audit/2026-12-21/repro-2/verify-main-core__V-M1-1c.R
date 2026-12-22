# M1-1 at the exported fit_baseline() entry: continuous trait, K=2 joint, per_column route.
pkgload::load_all(".", quiet = TRUE)
set.seed(4242); n <- 40
tr <- ape::rcoal(n); tr$tip.label <- paste0("s", 1:n)
df <- data.frame(x1 = ape::rTraitCont(tr, "BM"), x2 = ape::rTraitCont(tr, "BM"),
                 row.names = tr$tip.label)
df$x1[sample(n, 10)] <- NA; df$x2[sample(n, 10)] <- NA
pd <- preprocess_traits(df, tr)
bp <- suppressMessages(fit_baseline(pd, tr, predict_method = "per_column"))
be <- suppressMessages(fit_baseline(pd, tr, predict_method = "exact"))
R <- phylo_cor_matrix(tr)[rownames(pd$X_scaled), rownames(pd$X_scaled)]
for (j in 1:2) {
  y <- pd$X_scaled[, j]; m <- is.na(y)
  d <- bm_impute_col(y, R, nugget = 1e-8)
  cat(sprintf("trait %d: mean SE per_column/dense %.3f   exact/dense %.3f\n", j,
              mean(bp$se[m, j] / d$se[m]), mean(be$se[m, j] / d$se[m])))
}
