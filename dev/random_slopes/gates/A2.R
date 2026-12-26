# All planned files exist; at most 5% failures per method; effective size of the MCMC slope variance at least 200 (median per setting).
# plan.rds: one row per cell, rep, method that was launched.
x <- readRDS("results/all.rds"); p <- readRDS("results/plan.rds"); m <- merge(p, transform(x[c("cell", "rep", "method")], got = TRUE), all.x = TRUE)
r <- aggregate(is.na(got) ~ method, m, mean, na.action = na.pass); names(r)[2] <- "failed"; r$comparable <- r$failed <= .05; print(r)
e <- aggregate(ess ~ cell, x[x$method == "mcmc", ], median); low <- e$cell[e$ess < 200]; cat("mcmc settings with effective size < 200:", low, "\n")
saveRDS(list(failed = r, low_ess = low), "results/A2.rds")
if (all(r$comparable) && !length(low)) cat("A2 PASS\n") else { cat("A2 FAIL\n"); quit(status = 1) }
