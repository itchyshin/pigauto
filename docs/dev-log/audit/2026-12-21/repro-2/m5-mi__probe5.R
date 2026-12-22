suppressMessages(pkgload::load_all(".", quiet = TRUE))
set.seed(4); tr <- ape::rtree(40)
Y <- data.frame(a = exp(ape::rTraitCont(tr)), b = ape::rTraitCont(tr)); rownames(Y) <- tr$tip.label
Y$a[c(2,9,17,25)] <- NA
res <- suppressWarnings(suppressMessages(impute(Y, tr, gnn = FALSE, verbose = FALSE, seed = 1L)))
p0 <- predict(res$fit, match_observed = "none")
obs <- which(!is.na(Y$a))
cat("max |imputed - observed| at observed cells (a):", max(abs(p0$imputed$a[obs] - Y$a[obs])), "\n")
p1 <- predict(res$fit, match_observed = "pmm", pmm_K = 3L)
cat("pmm imputed at missing:", p1$imputed$a[c(2,9,17,25)], " none:", p0$imputed$a[c(2,9,17,25)], "\n")
cat("pmm donors are observed values:", all(p1$imputed$a[c(2,9,17,25)] %in% Y$a), "\n")
