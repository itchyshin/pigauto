# Does the network capture species slopes? Limits fixed before any result (plan, gate N1); same tables for all methods compared.
# gain = (error of one common slope - error of method) / (error of one common slope - error of the lme4 random-slope model), measured species.
# gnn_split (network given w and xb apart, like the mixed models) was added after review, before its results; it is judged by the same limits.
x <- readRDS("results/all.rds"); source("settings.R"); f <- function(d) d$S == 200 & abs(d$vP + d$vS - .2) < 1e-9 & d$kind %in% c("main", "both", "rho0"); want <- settings$cell[f(settings)]; x <- x[f(x), ]; pass <- c()
for (g in c("gnn", "gnn_split", "jointgnn")) { b <- merge(x[x$method == g, ], x[x$method == "lmer", ], by = c("cell", "rep")); if (!setequal(b$cell, want)) { cat(g, ": settings missing\n"); pass[g] <- FALSE; next }
  a <- aggregate(cbind(net = b$fslope_rmse_old.x, one = b$const_rmse_old.x, mix = b$fslope_rmse_old.y, slope = b$fslope.x, true = b$tslope_mean.x), b["cell"], mean); a$gain <- (a$one - a$net) / (a$one - a$mix); a$ratio <- a$slope / a$true
  cat(g, "\n"); print(round(a, 2)); pass[g] <- all(a$gain >= .5 & abs(a$ratio - 1) <= .1) }
print(pass); if (isTRUE(pass[["gnn"]]) || isTRUE(pass[["gnn_split"]])) cat("N1 PASS (network captures slopes)\n") else { cat("N1 FAIL (network does not capture slopes)\n"); quit(status = 1) }
