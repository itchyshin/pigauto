suppressMessages(pkgload::load_all(".", quiet = TRUE))
set.seed(1); tree <- ape::rtree(30); df <- simulate_mixed_traits(tree)[, c("cont1","cont2","binary_trait")]
df$cont1[1:4] <- NA; df$binary_trait[5:7] <- NA
for (g in c(FALSE, TRUE)) {
  res <- tryCatch(impute(df, tree, epochs = 3L, verbose = FALSE, gnn = g, seed = 1), error=function(e) {message("ERR ", conditionMessage(e)); NULL})
  if (is.null(res)) next
  p <- tempfile(); suppressMessages(save_pigauto(res$fit, p)); f2 <- load_pigauto(p)
  a <- predict(res$fit); b <- predict(f2)
  cat("gnn =", g, " imputed equal:", isTRUE(all.equal(a$imputed, b$imputed)), " se equal:", isTRUE(all.equal(a$se, b$se)),
      " identical fields:", paste(setdiff(names(res$fit), names(f2)), collapse=","), "\n")
}
