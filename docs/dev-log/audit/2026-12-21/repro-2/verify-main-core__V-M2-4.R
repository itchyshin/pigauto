# M2-4: ordinal upper-tail cancellation in estep_liability_ordinal.
pkgload::load_all(".", quiet = TRUE)
th <- seq_len(10) - 0.5                     # K = 11 levels
for (k in c(8, 9, 10, 11)) {
  r <- estep_liability_ordinal(k, th, mu_prior = 0, sd_prior = 1)
  cat(sprintf("K=11 class %2d: mean %-12.4g var %.4g\n", k, r$mean, r$var))
}
set.seed(31337); n <- 38
tr <- ape::rtree(n); tr$tip.label <- paste0("q", 1:n)
z <- as.numeric(ape::rTraitCont(tr, "BM", sigma = 1.5))
cls <- cut(rank(z), breaks = 11, labels = FALSE)          # 11 roughly equal classes
df <- data.frame(ord = factor(cls, levels = 1:11, ordered = TRUE),
                 mass = as.numeric(ape::rTraitCont(tr, "BM")), row.names = tr$tip.label)
df$ord[sample(n, 6)] <- NA; df$mass[sample(n, 6)] <- NA
pd <- preprocess_traits(df, tr)
sp <- make_missing_splits(pd$X_scaled, missing_frac = 0.2, trait_map = pd$trait_map, seed = 5)
r <- tryCatch(suppressMessages(fit_baseline(pd, tr, splits = sp)), error = function(e) e)
cat("fit_baseline(default args):", if (inherits(r, "error")) paste("ERROR:", conditionMessage(r)) else "ok", "\n")
r2 <- tryCatch(suppressMessages(fit_baseline(pd, tr)), error = function(e) e)
cat("fit_baseline(splits = NULL):", if (inherits(r2, "error")) paste("ERROR:", conditionMessage(r2)) else "ok", "\n")
t0 <- Sys.time()
r3 <- tryCatch(suppressMessages(suppressWarnings(impute(df, tr, epochs = 5L, verbose = FALSE))), error = function(e) e)
cat("impute(df, tr, epochs = 5):", if (inherits(r3, "error")) paste("ERROR:", conditionMessage(r3)) else "ok",
    sprintf("(%.1fs)\n", as.numeric(Sys.time() - t0, units = "secs")))
