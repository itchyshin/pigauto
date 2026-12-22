# Is the fit_baseline mismatch the Henderson-by-position mechanism? K=1 (dense, by-name) vs K=2.
pkgload::load_all(".", quiet = TRUE)
set.seed(777); n <- 34
tr <- ape::rcoal(n); tr$tip.label <- paste0("g", 1:n)
Y <- cbind(u = ape::rTraitCont(tr, "BM"), v = ape::rTraitCont(tr, "BM")); rownames(Y) <- tr$tip.label
Y[sample(length(Y), 14)] <- NA
tr2 <- ape::read.tree(text = ape::write.tree(ape::rotate(tr, n + 1)))
for (cols in list("u", c("u", "v"))) {
  df <- as.data.frame(Y[, cols, drop = FALSE]); pd <- preprocess_traits(df, tr)
  for (pm in c("exact", "per_column")) {
    b1 <- suppressMessages(fit_baseline(pd, tr,  predict_method = pm))
    b2 <- suppressMessages(fit_baseline(pd, tr2, predict_method = pm))
    cat(sprintf("K=%d %-10s max|dmu| = %.3f  max|dse| = %.3f\n", length(cols), pm,
                max(abs(b1$mu - b2$mu)), max(abs(b1$se - b2$se))))
  }
}
