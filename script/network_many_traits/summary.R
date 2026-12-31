# Rscript summary.R study1.rds : the error of every method against the default, on the same tables
r <- readRDS(commandArgs(TRUE)[1]); keep <- c("setting", "n", "p", "others", "x_gaps")
r$group <- ifelse(r$trait == "y1", "first curved trait", ifelse(r$kind == "curved", "other curved traits", ifelse(r$kind == "x", "x", r$kind)))
key <- c(keep, "i", "trait", "group"); base <- r[r$method == "default", c(key, "rmse", "cover")]; names(base)[9:10] <- c("base", "base_cover")
m <- merge(r[r$method != "default", ], base, by = key)
# one number per table first (tables are independent, traits in a table are not)
t1 <- aggregate(cbind(cut = 100 * (1 - m$rmse / m$base), rmse = m$rmse, base = m$base, worse = 100 * (m$rmse > 1.01 * m$base), open = 100 * (m$gate > 0), cover = 100 * m$cover, base_cover = 100 * m$base_cover),
                m[c(keep, "method", "group", "i")], mean, na.action = na.pass)
f <- function(v) c(mean = mean(v), se = sd(v) / sqrt(length(v)))
s <- aggregate(t1$cut, t1[c(keep, "method", "group")], f); s <- cbind(s[-ncol(s)], cut = s$x[, 1], se = s$x[, 2])
s <- merge(s, aggregate(t1[c("rmse", "base", "worse", "open", "cover", "base_cover")], t1[c(keep, "method", "group")], mean, na.action = na.pass))
s$tables <- aggregate(t1$cut, t1[c(keep, "method", "group")], length)$x[1]
s <- s[order(s$group, !s$x_gaps, s$others, s$n, s$p, s$method), ]; saveRDS(s, "summary.rds")
for (g in unique(s$group)) { cat("\n#####", g, "\n"); print(s[s$group == g, c("n", "p", "others", "x_gaps", "method", "cut", "se", "base", "rmse", "worse", "open", "cover", "base_cover")], digits = 2, row.names = FALSE) }
# does the network on all columns lose against the network on two columns?
w <- r[r$trait == "y1" & grepl("^network", r$method), ]; two <- w[w$method == "network, two columns", c("setting", "i", "rmse")]; names(two)[3] <- "two"
w <- merge(w[w$method != "network, two columns", ], two); w$d <- 100 * (w$rmse / w$two - 1); cat("\n##### first curved trait: error above that of the network on two columns (%)\n")
z <- aggregate(w$d, w[c(keep, "method")], f); print(cbind(z[-ncol(z)], round(z$x, 1)), row.names = FALSE)
cat("\n##### by shape, first curved trait, network\n"); q <- m[m$trait == "y1" & m$method == "network", ]; print(round(100 * tapply(1 - q$rmse / q$base, list(paste(q$others, q$x_gaps, q$n, q$p), q$form), mean), 0))
cat("\n##### seconds per fit\n"); u <- r[r$trait == "y1", ]; print(round(tapply(u$sec, list(paste(u$n, u$p), u$method), mean), 1)); cat("most memory (GB):", max(r$peak_gb), "\n")
