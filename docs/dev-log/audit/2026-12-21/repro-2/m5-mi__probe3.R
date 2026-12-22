suppressMessages(pkgload::load_all(".", quiet = TRUE))
set.seed(3); tr <- ape::rtree(36)
Y <- data.frame(a = exp(ape::rTraitCont(tr)), b = ape::rTraitCont(tr)); rownames(Y) <- tr$tip.label
Y <- Y[-c(2,5), ]                       # two tree tips have no row
Y <- Y[sample(nrow(Y)), ]               # shuffled
Y$a[c(1,7)] <- NA; Y$b[c(3)] <- NA
pc <- list(n_chains = 2L, n_iter = 80L, burnin = 40L, keep_draws = 20L, auto_extend = FALSE)
mi <- suppressWarnings(suppressMessages(multi_impute(Y, tr, m = 4L, draws_method = "posterior", verbose = FALSE, posterior_control = pc, seed = 1L)))
ci <- mi$posterior$cell_interval; print(ci)
miss <- which(is.na(Y), arr.ind = TRUE); print(miss)
d <- mi$datasets[[1]]
print(rownames(d)[1:3]); print(identical(rownames(d), rownames(Y)))
for (r in seq_len(nrow(ci))) { v <- d[[ci$trait[r]]][ci$row[r]]; cat(ci$trait[r], ci$row[r], "draw1 =", v, " median =", ci$median[r], "\n") }
cat("observed unchanged:", all(mapply(function(k) all(d[[k]][!is.na(Y[[k]])] == Y[[k]][!is.na(Y[[k]])]), c("a","b"))), "\n")
print(mi$se[is.na(Y$a) | is.na(Y$b), ])
print(sum(mi$imputed_mask)); print(dim(mi$imputed_mask))
