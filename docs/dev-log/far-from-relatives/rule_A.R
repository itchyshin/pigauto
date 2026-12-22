d <- readRDS("all_cells.rds"); d$cov <- d$truth >= d$lo & d$truth <= d$hi
A <- d[d$seed %% 2 == 0, ]
A$sc <- paste(A$mech, A$lambda)
for (q in c(.5,.75,.9,.95,.99)) {
  f <- A$q5 >= q
  per <- sapply(split(seq_len(nrow(A)), A$sc), function(i) c(flag = mean(f[i]), cov_flag = mean(A$cov[i][f[i]]), cov_unflag = mean(A$cov[i][!f[i]]),
        miss_caught = sum(!A$cov[i] & f[i]) / sum(!A$cov[i])))
  cat("q =", q, " equal-weight flagged coverage:", round(mean(per["cov_flag", ]), 3), "\n"); print(round(per, 3))
}
