# Rule fixed BEFORE looking at half B (chosen on half A with rule_A.R):
#  flag a filled value if q5 >= Q, where q5 = share of MEASURED species whose own mean distance to
#  their 5 nearest other measured species is <= this value's mean distance to its 5 nearest measured species.
#  Q = smallest of {0.5, 0.75, 0.9, 0.95, 0.99} at which flagged-cell coverage in half A, equal-weighted
#  over the four scenarios, is <= 0.85.  -> Q = 0.90 (A: 0.847; Q = 0.75 gave 0.871).
set.seed(1)
d <- readRDS("all_cells.rds"); d$cov <- d$truth >= d$lo & d$truth <= d$hi
Q <- 0.90; d$flag <- d$q5 >= Q
d$half <- ifelse(d$seed %% 2 == 0, "A", "B"); d$sc <- paste0(d$mech, ", lambda ", d$lambda)
auc <- function(score, y) { r <- rank(score); n1 <- sum(y); n0 <- sum(!y); (sum(r[y]) - n1*(n1+1)/2)/(n1*n0) }
# per dataset counts
g <- aggregate(cbind(nF = flag, covF = cov & flag, nU = !flag, covU = cov & !flag, nAll = 1, miss = !cov, missF = !cov & flag) ~ half + sc + seed, d, sum)
bs <- function(z, B = 2000) {
  est <- function(w) c(cF = sum(w$covF)/sum(w$nF), cU = sum(w$covU)/sum(w$nU))
  v <- replicate(B, est(z[sample.int(nrow(z), replace = TRUE), ]))
  rbind(est(z), apply(v, 1, quantile, c(.025, .975), na.rm = TRUE))
}
res <- list()
for (h in c("A","B")) for (s in sort(unique(g$sc))) {
  z <- g[g$half == h & g$sc == s, ]; b <- bs(z)
  x <- d[d$half == h & d$sc == s, ]
  res[[length(res)+1]] <- data.frame(half = h, scenario = s, datasets = nrow(z), cells = sum(z$nAll),
    overall_cov = round(sum(z$covF + z$covU)/sum(z$nAll), 3), share_flagged = round(sum(z$nF)/sum(z$nAll), 3),
    cov_flagged = round(b[1,1], 3), ci_flagged = sprintf("%.3f-%.3f", b[2,1], b[3,1]),
    cov_unflagged = round(b[1,2], 3), ci_unflagged = sprintf("%.3f-%.3f", b[2,2], b[3,2]),
    misses_in_flagged = round(sum(z$missF)/sum(z$miss), 3), auc_distance = round(auc(x$d5, !x$cov), 3))
}
res <- do.call(rbind, res); print(res, row.names = FALSE); write.csv(res, "summary_by_scenario.csv", row.names = FALSE)
for (h in c("A","B")) { r <- res[res$half == h, ]; cat(h, "equal-weight flagged coverage", round(mean(r$cov_flagged), 3), " unflagged", round(mean(r$cov_unflagged), 3), "\n") }
