# Rscript verdict.R <outdir> [first block to use]
# Applies the rules of README.md to every setting and trait type.
a <- commandArgs(TRUE)
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)))
source(file.path(here, "settings.R"))
d <- do.call(rbind, lapply(list.files(a[1], "\\.csv$", full.names = TRUE), read.csv))
d <- d[d$block >= if (length(a) > 1) as.integer(a[2]) else 1, ]
cat("failed fits:\n"); print(table(d$method[d$metric == "failed"]))
d <- d[d$metric != "failed", ]
m <- aggregate(value ~ id + seed + type + metric + method, d, mean)
w <- reshape(m, idvar = c("id", "seed", "type", "metric"), timevar = "method", direction = "wide")
names(w) <- sub("value.", "", names(w), fixed = TRUE)
se <- function(v) sd(v, na.rm = TRUE) / sqrt(sum(!is.na(v)))
judge <- function(over, clear) if (!isTRUE(over)) "pass" else if (isTRUE(clear)) "fail" else "unclear"
rules <- lapply(split(w, list(w$id, w$type, w$metric), drop = TRUE), function(z) {
  s <- panel_settings[z$id[1], ]
  z <- z[!is.na(z$B) & !is.na(z$old), ]
  if (nrow(z) < 2) return(NULL)
  B <- mean(z$B); old <- mean(z$old); ex <- if (is.null(z$exact)) NA else mean(z$exact, na.rm = TRUE)
  v <- switch(z$metric[1],
    error = { dif <- z$B - z$old; judge(mean(dif) > 0.02 * old, mean(dif) > 2 * se(dif)) },
    shift = if (z$type[1] == "zi_count") NA else {
              lim <- max(0.05, abs(ex), na.rm = TRUE)
              judge(abs(B) > lim, abs(B) - lim > 2 * se(z$B)) },
    cover_se = if (s$gap == "clade") NA else
      judge(B < 0.93 || B > 0.97, max(0.93 - B, B - 0.97) > 2 * se(z$B)),
    NA)
  data.frame(s, type = z$type[1], metric = z$metric[1], sets = nrow(z), B = B, old = old, exact = ex,
             se = if (z$metric[1] == "error") se(z$B - z$old) else se(z$B), verdict = v)
})
r <- do.call(rbind, rules)
write.csv(r, file.path(a[1], "..", "verdict.csv"), row.names = FALSE)
options(width = 200)
print(table(paste(r$part, r$metric), r$verdict))
bad <- r[r$verdict %in% c("fail", "unclear"), setdiff(names(r), "id")]
print(format(bad[order(bad$part, bad$metric, bad$verdict), ], digits = 2), row.names = FALSE)
