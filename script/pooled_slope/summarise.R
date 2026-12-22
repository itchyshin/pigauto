#!/usr/bin/env Rscript
# Summarise run_cell.R output. Usage: summarise.R <results dir> <cells file> <out prefix>
# <cells file> holds "task setting rep" lines, so missing results are counted.
a <- commandArgs(TRUE)
want <- read.table(a[[2L]], col.names = c("task", "setting", "rep"), stringsAsFactors = FALSE)
f <- file.path(a[[1L]], sprintf("%s_rep_%05d.rds", want$setting, want$rep))
have <- file.exists(f) & !is.na(file.size(f)) & file.size(f) > 0
cat("empty result files:", sum(file.exists(f) & !have), "\n")
cells <- lapply(f[have], readRDS)
cat(sprintf("datasets expected %d, present %d; sampler not converged %d\n", nrow(want), sum(have),
            sum(!vapply(cells, `[[`, TRUE, "converged"))))
res <- do.call(rbind, lapply(cells, `[[`, "results"))
comp <- res[res$method == "complete", c("setting", "rep", "analysis", "estimate")]
names(comp)[4L] <- "complete"
res <- merge(res, comp)
out <- do.call(rbind, lapply(split(res, res[c("setting", "method", "analysis")], drop = TRUE), function(d) {
  n <- nrow(d); s <- sd(d$estimate); e <- d$estimate - d$complete
  data.frame(d[1L, c("setting", "method", "analysis")], n = n, mean = mean(d$estimate),
    bias = mean(d$estimate) - 0.7, bias_pct = 100 * (mean(d$estimate) / 0.7 - 1),
    bias_sd = (mean(d$estimate) - 0.7) / s,
    vs_complete = mean(e), vs_complete_se = sd(e) / sqrt(n),
    coverage = mean(d$lower <= 0.7 & d$upper >= 0.7), se_ratio = mean(d$se) / s,
    lambda_hat = mean(d$lambda_hat))
}))
write.csv(out, paste0(a[[3L]], "summary.csv"), row.names = FALSE)
write.csv(res, gzfile(paste0(a[[3L]], "results.csv.gz")), row.names = FALSE)
options(width = 200); print(format(out, digits = 3), row.names = FALSE)

# Paired contrasts for the bias study, in "difference from the complete data".
gap <- function(st, me, an) {
  d <- res[res$setting == st & res$method == me & res$analysis == an, ]
  setNames(d$estimate - d$complete, d$rep)
}
for (n in c(300, 1000)) for (an in c("fixed", "estimated")) {
  one <- paste0("bias_", n, "_1"); nine <- paste0("bias_", n, "_09")
  if (!all(c(one, nine) %in% res$setting)) next
  show <- function(label, x, y) {
    k <- intersect(names(x), names(y)); z <- x[k] - y[k]
    cat(sprintf("n %4d lambda %-9s %-32s %+.4f (MCSE %.4f)\n", n, an, label, mean(z), sd(z) / sqrt(length(z))))
  }
  p1 <- gap(one, "posterior", an)
  show("true parameters minus posterior", gap(one, "known", an), p1)
  show("lambda 0.9 minus lambda 1", gap(nine, "posterior", an), p1)
}
SE <- do.call(rbind, lapply(cells, function(z) data.frame(setting = z$setting,
  Se_xx = z$Sigma_E[1, 1], Se_yy = z$Sigma_E[2, 2],
  Se_cor = z$Sigma_E[1, 2] / sqrt(z$Sigma_E[1, 1] * z$Sigma_E[2, 2]),
  Sp_slope = z$Sigma_P[1, 2] / z$Sigma_P[1, 1], minutes = z$t_total / 60)))
cat("\nPosterior means of the parameters, and minutes per dataset\n")
print(aggregate(. ~ setting, SE, function(v) signif(mean(v), 3)))
cat("total processor hours", round(sum(SE$minutes) / 60, 1), "\n")
chk <- do.call(rbind, lapply(cells, function(z) if (!is.null(z$check)) cbind(setting = z$setting, rep = z$rep, z$check)))
if (!is.null(chk)) {
  write.csv(chk, paste0(a[[3L]], "check.csv"), row.names = FALSE)
  cat(sprintf("corPagel check: %d tables, %d gls errors, largest slope gap %.2g, largest SE gap %.2g\n",
    nrow(chk), sum(is.na(chk$d_slope)), max(abs(chk$d_slope), na.rm = TRUE), max(abs(chk$d_se), na.rm = TRUE)))
  cat(sprintf("free lambda: largest lambda gap %.2g, largest slope gap %.2g, gls lambda above 1 in %d\n",
    max(abs(chk$lambda_gls - chk$lambda_fast), na.rm = TRUE), max(abs(chk$d_slope_free), na.rm = TRUE),
    sum(chk$lambda_gls > 1, na.rm = TRUE)))
}
