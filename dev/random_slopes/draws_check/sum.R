options(width = 250)
h <- c("lib","sampler","n","K","p","rep","sec","err","warn","way","cells","cover","width","est","se","hit","f_est","f_hit","method")
d <- do.call(rbind, lapply(list.files("main", "tsv$", full.names = TRUE), read.delim, header = FALSE, col.names = h, quote = "", colClasses = c(err = "character", warn = "character")))
cat("rows", nrow(d), " dup", sum(duplicated(d[c("lib","sampler","n","K","p","rep")])), "\n")
mcse <- function(x) { x <- x[!is.na(x)]; sd(x) / sqrt(length(x)) }
tab <- function(d) do.call(rbind, lapply(split(d, d[c("sampler","lib","p","K","n")], drop = TRUE), function(g) data.frame(
  lib = g$lib[1], sampler = g$sampler[1], n = g$n[1], K = g$K[1], p = g$p[1], tables = nrow(g), errors = sum(g$err != ""), warned = sum(g$warn != ""),
  cell = mean(g$cover, na.rm = TRUE), se_c = mcse(g$cover), width = mean(g$width, na.rm = TRUE),
  slope = mean(g$hit, na.rm = TRUE), se_s = mcse(as.numeric(g$hit)), bias = mean(g$est, na.rm = TRUE) - 0.3, meanSE = mean(g$se, na.rm = TRUE), SD = sd(g$est, na.rm = TRUE),
  full = mean(g$f_hit), sec = mean(g$sec), sec95 = unname(quantile(g$sec, .95)), secmax = max(g$sec))))
t1 <- tab(d); num <- sapply(t1, is.double); t1[num] <- lapply(t1[num], round, 3)
print(t1[order(t1$sampler, t1$lib, t1$n, t1$K, t1$p), ], row.names = FALSE)
cat("\nways\n"); print(with(d, table(paste(lib, sampler, "n", n, "K", K), way, useNA = "ifany")))
cat("\nmethod\n"); print(table(d$method, useNA = "ifany"))
cat("\nerrors\n"); print(table(d$lib, d$sampler, d$err != "")); e <- d[d$err != "", ]; if (nrow(e)) print(table(substr(e$err, 1, 120), paste(e$lib, e$sampler)))
cat("\nwarnings\n"); w <- d[d$warn != "", ]; if (nrow(w)) print(table(substr(w$warn, 1, 120), paste(w$lib, w$sampler)))
k <- c("n","K","p","rep"); a <- d[d$lib == "fast15", ]; b <- d[d$lib == "fast16" & d$sampler == "reml", ]; ch <- d[d$sampler == "chains", ]
m <- merge(a, b, by = k, suffixes = c(".15", ".16"))
cat("\npaired fast15 vs fast16: tables", nrow(m), "\n")
diff <- abs(m$width.15 - m$width.16) > 1e-8 | abs(m$se.15 - m$se.16) > 1e-8 | abs(m$est.15 - m$est.16) > 1e-8
cat("tables that differ:", sum(diff, na.rm = TRUE), "; error in 16 only:", sum(m$err.15 == "" & m$err.16 != ""), "; error in 15 only:", sum(m$err.15 != "" & m$err.16 == ""), "\n")
print(table(paste("n", m$n, "K", m$K, "p", m$p)[which(diff)]))
if (any(diff, na.rm = TRUE)) { x <- m[which(diff), ]; print(colMeans(x[c("cover.15","cover.16","width.15","width.16","se.15","se.16","hit.15","hit.16","sec.15","sec.16")])); print(table(x$way.15, x$way.16))
  cat("width ratio 16/15 quantiles\n"); print(quantile(x$width.16 / x$width.15)) }
mc <- merge(ch[ch$err == "", ], b, by = k, suffixes = c(".ch", ".rm"))
cat("\npaired chains vs reml (fast16): tables", nrow(mc), "\n")
r <- do.call(rbind, lapply(split(mc, mc[c("K","n")]), function(g) data.frame(n = g$n[1], K = g$K[1], tables = nrow(g), cell.ch = mean(g$cover.ch), cell.rm = mean(g$cover.rm), d_se = mcse(g$cover.rm - g$cover.ch), width.ratio = mean(g$width.rm / g$width.ch), slope.ch = mean(g$hit.ch), slope.rm = mean(g$hit.rm), se.ch = mean(g$se.ch), se.rm = mean(g$se.rm), sec.ch = mean(g$sec.ch), sec.rm = mean(g$sec.rm))))
print(format(r, digits = 3), row.names = FALSE)
# narrow draws: width against the chains on the same table
q <- mc$width.rm / mc$width.ch; cat("\nwidth reml/chains quantiles\n"); print(round(quantile(q, c(0, .001, .01, .1, .5, .9, .99, 1)), 3))

cat("\nTables where fast16 differs from fast15, against the chains on the same table (reps with a chains run)\n")
x <- merge(m[which(diff), ], ch[ch$err == "", c(k, "cover", "width", "se", "hit", "sec")], by = k)
tt <- function(x) data.frame(tables = nrow(x), cover.15 = mean(x$cover.15), cover.16 = mean(x$cover.16), cover.ch = mean(x$cover), w15_ch = mean(x$width.15 / x$width), w16_ch = mean(x$width.16 / x$width), se15_ch = mean(x$se.15 / x$se), se16_ch = mean(x$se.16 / x$se), hit.15 = mean(x$hit.15), hit.16 = mean(x$hit.16), hit.ch = mean(x$hit))
print(format(do.call(rbind, c(list(all = tt(x)), lapply(split(x, paste("n", x$n, "p", x$p)), tt))), digits = 3))
cat("same, tables that do not differ (12 species, 3 traits)\n"); y <- merge(m[which(!diff & m$n == 12 & m$K == 3), ], ch[ch$err == "", c(k, "cover", "width", "se", "hit", "sec")], by = k); print(format(tt(y), digits = 3))
