# Gates C1, C3, C4 and C5 from the final simulation: Rscript BUILD.R <summary file>. Limits as set in the plan, before any result.
x <- readRDS(commandArgs(TRUE)[1]); s <- function(i) x[x$set %in% i, ]; r <- list()
pool <- function(z) all(z$cov_pool >= 93 & z$cov_pool >= z$cov_full - 1.5)
r["C1 common slope, pooled"] <- pool(s(1)); r["C4 species slopes, pooled"] <- pool(s(2:6)); r["C4b species slopes, interval from draws at least 93%"] <- all(s(2:6)$cov_draws >= 93)
r["C3 slope variance within 10%"] <- all(abs(s(2:7)$sv / .2 - 1) <= .1); r["C3 slope variance at most 0.01 when 0"] <- s(9)$sv <= .01; r["C3 fills cover 93 to 97%"] <- all(x$fill[1:7] >= 93 & x$fill[1:7] <= 97)
r["C5 group variance within 15%"] <- abs(s(7)$group / .1 - 1) <= .15; r["C5 slope within 5%, one group far off"] <- abs(s(8)$b_draws / .5 - 1) <= .05
r["at most 5% of tables fail"] <- all(x$failed / (x$n + x$failed) <= .05)
for (n in names(r)) cat(if (r[[n]]) "PASS " else "MISS ", n, "\n"); if (!all(unlist(r))) quit(status = 1)
