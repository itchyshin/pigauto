# Every planned run exists or is counted as failed: at most 5% per method AND setting; every planned MCMC setting has effective size >= 200 (median).
x <- readRDS("results/all.rds"); p <- readRDS("results/plan.rds"); m <- merge(p, transform(x[c("cell", "rep", "method")], got = TRUE), all.x = TRUE); m$failed <- is.na(m$got)
r <- aggregate(failed ~ method, m, mean); w <- aggregate(failed ~ method + cell, m, mean); r$worst_setting <- tapply(w$failed, w$method, max)[r$method]; r$comparable <- r$worst_setting <= .05; print(r); print(w[w$failed > .05, ])
e <- aggregate(ess ~ cell, x[x$method == "mcmc", ], median); low <- union(e$cell[e$ess < 200], setdiff(p$cell[p$method == "mcmc"], e$cell)); cat("mcmc settings missing or with effective size < 200:", low, "\n")
x2 <- x[x$method %in% c("proto", "common"), ]; cat("fits that did not converge:", sum(x2$conv != 0), "of", nrow(x2), "\n")
if (all(r$comparable) && !length(low)) cat("A2 PASS\n") else { cat("A2 FAIL\n"); quit(status = 1) }
