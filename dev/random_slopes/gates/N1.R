# Does the network capture species slopes? Rule fixed before any result (plan, gate N1).
# gain = (error of one common slope - error of method) / (error of one common slope - error of the lme4 random-slope model), measured species.
x <- readRDS("results/all.rds"); x <- x[x$S == 200 & abs(x$vP + x$vS - .2) < 1e-9 & x$kind %in% c("main", "both", "rho0"), ]
a <- aggregate(cbind(fslope_rmse_old, const_rmse_old, fslope, tslope_mean) ~ cell + method, x, mean); mx <- a[a$method == "lmer", ]; ok <- TRUE
for (g in c("gnn", "jointgnn")) { b <- merge(a[a$method == g, ], mx, by = "cell"); b$gain <- (b$const_rmse_old.x - b$fslope_rmse_old.x) / (b$const_rmse_old.x - b$fslope_rmse_old.y)
  b$mean_ratio <- b$fslope.x / b$tslope_mean.x; cat(g, "\n"); print(round(b[c("cell", "gain", "mean_ratio")], 2)); if (g == "gnn") ok <- all(b$gain >= .5 & abs(b$mean_ratio - 1) <= .1) }
if (ok) cat("N1 PASS (network captures slopes)\n") else { cat("N1 FAIL (network does not capture slopes)\n"); quit(status = 1) }
