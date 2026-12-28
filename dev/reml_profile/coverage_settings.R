# The grid, with a fixed number for every setting (the seeds depend on it).
g <- expand.grid(gaps = c("random", "by_x1"), lam = c("0.5", "mixed"), pattern = c("E", "U", "S", "0"),
                 K = c(3, 5, 4, 2), n = c(60, 100, 300), stringsAsFactors = FALSE)
g <- cbind(id = seq_len(nrow(g)), g[, c("n", "K", "pattern", "lam", "gaps")])
write.csv(g, "rev/remlq/settings.csv", row.names = FALSE)
