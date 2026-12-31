a <- commandArgs(TRUE); r <- rbind(readRDS(a[1]), readRDS(a[2])); options(width = 200)
b <- r[r$method == "default", c("setting", "i", "trait", "rmse", "cover")]; names(b)[4:5] <- c("base", "base_cover"); r <- merge(r[r$method != "default", ], b)
r$cut <- 100 * (1 - r$rmse / r$base); r$first <- ifelse(r$trait == "y1", "y1", ifelse(r$kind == "curved", "curved", "other"))
f <- function(d) with(d, data.frame(cut = mean(cut), se = sd(tapply(cut, i, mean)) / sqrt(length(unique(i))), worse = 100 * mean(cut < -1), open = 100 * mean(gate > 0), cover = 100 * mean(cover), base_cover = 100 * mean(base_cover), sec = mean(sec), n_tab = length(unique(i))))
k <- split(r, r[c("method", "x_gaps", "n", "p", "others", "first")], drop = TRUE)
o <- do.call(rbind, lapply(k, function(d) cbind(d[1, c("first", "others", "n", "p", "x_gaps", "method")], f(d)))); o <- o[order(o$first != "y1", o$first, o$others, o$n, o$p, o$x_gaps, o$method), ]
print(o, digits = 2, row.names = FALSE)
y <- r[r$trait == "y1", ]; w <- merge(y[y$method == "new", c("setting", "n", "p", "others", "x_gaps", "i", "rmse")], y[y$method == "old", c("setting", "i", "rmse")], by = c("setting", "i"))
cat("\nnew against old, y1 (positive = new better)\n"); w$d <- 100 * (1 - w$rmse.x / w$rmse.y); print(aggregate(d ~ n + p + others + x_gaps, w, function(v) round(c(mean = mean(v), se = sd(v) / sqrt(length(v)), worst = min(v)), 2)))
