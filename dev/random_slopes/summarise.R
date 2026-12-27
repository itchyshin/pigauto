# All tables of the design come from here. Rscript summarise.R -> results/summary.csv, results/tables.md
x <- readRDS("results/all.rds"); v <- x$vP + x$vS; m <- function(z) if (all(is.na(z))) NA else mean(z, na.rm = TRUE); options(width = 250)
x$b_err <- x$b - .5; x$v_err <- x$v_tot - ifelse(x$method == "lmer", x$vP * (1 - x$rbar) + x$vS, v)   # a model without a tree estimates the variance among the species present
x$v_err[x$method == "bace"] <- NA; x$rho_err <- x$rho_hat - x$rho_true
num <- c("rmse_old", "rmse_new", "rmse_far", "cov_old", "cov_new", "cov_far", "width_old", "fslope", "fslope_rmse_old", "fslope_rmse_new", "const_rmse_old", "const_rmse_new", "b", "b_err", "b_se", "b_cov", "v_tot", "v_err", "v_P", "v_S", "v_cov", "rho_err", "ess", "gate", "secs")
k <- c("cell", "kind", "S", "n", "vP", "vS", "lam", "rho", "method"); s <- aggregate(x[num], x[k], m)
s$b_sd <- aggregate(x$b, x[k], sd)$x; s$b_mcse <- s$b_sd / sqrt(s$reps <- aggregate(x$rep, x[k], length)$x); s <- s[order(s$cell, s$method), ]
s$b_se_ratio <- s$b_se / s$b_sd; write.csv(s, "results/summary.csv", row.names = FALSE); out <- file("results/tables.md", "w")
tab <- function(title, d) { writeLines(c("", paste("##", title), "", paste("|", paste(names(d), collapse = " | "), "|"), paste0("|", strrep("---|", ncol(d))), apply(d, 1, function(r) paste("|", paste(trimws(r), collapse = " | "), "|"))), out) }
grp <- function(d) ifelse(d$kind != "main", paste0(d$kind, " S=", d$S, " n=", d$n, " vP=", d$vP, " vS=", d$vS), paste0("lam=", d$lam, " ", ifelse(d$vP + d$vS == 0, "common", ifelse(d$vP > 0, "tree", "non-tree")), " v=", d$vP + d$vS, " S=", d$S, " n=", d$n))
s$group <- grp(s); wide <- function(col, ms, dg = 3, rows = TRUE) { d <- s[s$method %in% ms & rows, ]; a <- tapply(d[[col]], list(factor(d$group, unique(s$group)), factor(d$method, ms)), m); a <- a[rowSums(!is.na(a)) > 0, , drop = FALSE]; data.frame(setting = rownames(a), formatC(a, digits = dg, format = "f"), check.names = FALSE) }
fill <- c("default", "gnn", "gnn_split", "joint", "joint_conf", "jointgnn", "common", "lmer", "proto", "mcmc", "bace")
tab("Error of fills, measured species", wide("rmse_old", fill)); tab("Error of fills, unmeasured species", wide("rmse_new", fill)); tab("Error of fills far from the species mean of x", wide("rmse_far", fill))
tab("Coverage of 95% intervals, measured species", wide("cov_old", fill)); tab("Coverage of 95% intervals, unmeasured species", wide("cov_new", fill))
tab("Error of species slopes in fills, measured species", cbind(wide("fslope_rmse_old", setdiff(fill, "bace")), one_common_slope = formatC(tapply(s$const_rmse_old, factor(s$group, unique(s$group)), m), digits = 3, format = "f")))
est <- c("joint", "common", "lmer", "proto", "mcmc", "full", "rows", "mi_slopes", "mi_common")
tab("Common slope, bias (truth 0.5)", wide("b_err", est)); tab("Common slope, coverage", wide("b_cov", est)); tab("Common slope, mean SE / SD of estimates", wide("b_se_ratio", est, 2)); tab("Slope variance, bias", wide("v_err", est[-(1:2)])); tab("Level-slope correlation, bias", wide("rho_err", c("lmer", "proto")))
tab("Seconds per table", wide("secs", c(fill, "mi_slopes"), 1)); close(out); cat(nrow(s), "rows\n")
