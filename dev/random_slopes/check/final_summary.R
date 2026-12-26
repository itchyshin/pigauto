# Rscript final_summary.R <folder>: one row per setting, for the gates
f <- list.files(commandArgs(TRUE)[1], "rds$", full.names = TRUE); x <- lapply(f, readRDS)
key <- vapply(x, function(r) r$set, 0); bad <- !vapply(x, function(r) is.null(r$error), NA)
se95 <- function(p, n) round(100 * sqrt(p * (1 - p) / n), 1)
out <- do.call(rbind, lapply(sort(unique(key)), function(s) { r <- x[key == s & !bad]; n <- length(r)
  g <- function(h) unlist(lapply(r, function(o) { v <- h(o); if (length(v)) unname(v) else NA }))
  cov <- function(b, se) 100 * mean(abs(b - .5) < 1.96 * se, na.rm = TRUE); m <- function(v) mean(v, na.rm = TRUE)
  data.frame(set = s, n = n, failed = sum(key == s & bad), b_pool = m(g(function(o) o$pool["b"])), cov_pool = cov(g(function(o) o$pool["b"]), g(function(o) o$pool["se"])),
    cov_full = cov(g(function(o) o$full[1]), sqrt(g(function(o) o$full[2]))), cov_meas = cov(g(function(o) o$meas[1]), sqrt(g(function(o) o$meas[2]))),
    b_draws = m(g(function(o) o$slopes$slope[1])), cov_draws = 100 * m(g(function(o) o$slopes$lower[1] < .5 & o$slopes$upper[1] > .5)),
    sv = m(g(function(o) o$slopes$variance[1])), sv_tree = m(g(function(o) o$slopes$variance_tree[1])), sv_pool = m(g(function(o) o$pool["sv"])), sv_full = m(g(function(o) o$full["sv"])),
    fill = 100 * m(g(function(o) o$cover_fill)), group = m(g(function(o) o$groups$variance[1])), sec = m(g(function(o) o$sec2))) }))
print(format(out, digits = 3), row.names = FALSE); print(table(substr(vapply(x[bad], function(r) paste(r$set, r$error), ""), 1, 110)))
saveRDS(out, file.path(commandArgs(TRUE)[1], "summary.rdata"))
