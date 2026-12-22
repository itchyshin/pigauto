# Verify M5-2: PMM donor distances use observed values (predict() passes observed cells through),
# so match_observed = "pmm" reduces to "snap to the K nearest observed values".
suppressMessages(pkgload::load_all(".", quiet = TRUE))
set.seed(77); tr <- ape::rcoal(36)
lat <- ape::rTraitCont(tr, sigma = 0.7)
Y <- data.frame(n = as.integer(rpois(36, exp(1.5 + lat))), w = lat + rnorm(36, 0, 0.2))
rownames(Y) <- tr$tip.label
miss <- c(4, 11, 20, 29); Y$n[miss] <- NA
res <- suppressWarnings(suppressMessages(impute(Y, tr, gnn = FALSE, verbose = FALSE, seed = 3L, missing_frac = 0)))
p0 <- predict(res$fit, match_observed = "none")
sp <- rownames(p0$imputed); yo <- Y[sp, "n"]; obs <- which(!is.na(yo)); mis <- which(is.na(yo))
cat("max |prediction - observed| at observed cells:", max(abs(as.numeric(p0$imputed$n[obs]) - yo[obs])), "\n")
p1 <- predict(res$fit, match_observed = "pmm", pmm_K = 1L)
snap <- sapply(as.numeric(p0$imputed$n[mis]), function(v) yo[obs][order(abs(yo[obs] - v))[1]])
cat("point prediction at missing:", as.numeric(p0$imputed$n[mis]), "\n")
cat("PMM (K=1) at missing      :", as.numeric(p1$imputed$n[mis]), "\n")
cat("nearest observed VALUE    :", snap, "\n")
cat("PMM == snap-to-nearest-observed-value:", identical(as.numeric(p1$imputed$n[mis]), as.numeric(snap)), "\n")
