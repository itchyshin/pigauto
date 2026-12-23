#!/usr/bin/env Rscript
# Judge the full test (step 4). Written and committed before any result existed.
# Usage, from the package root: judge.R <results dir> <cells file> <out prefix>
#
# Rule: October's (script/validation_20261018/evaluate.R), with its own interval
# functions. For each criterion the whole 95% range must lie inside the limits
# to pass, and wholly outside to fail; anything else is undecided.
#   coverage of the true slope (0.7)     0.925 to 0.975
#   mean SE / SD of the estimates        0.9 to 1.1
#   bias / SD of the estimates           -0.1 to 0.1
# Datasets: every one must be present. Datasets whose sampler did not converge
# are kept, counted and reported; above 2% in a setting, it is undecided.
# Main result: method "posterior", analysis "estimated".
a <- commandArgs(TRUE)
for (e in as.list(parse("script/validation_20261018/evaluate.R", keep.source = FALSE))) {
  if (is.call(e) && identical(e[[1L]], as.name("<-")) &&
      as.character(e[[2L]])[1L] %in% c(".validation_binom_ci", ".validation_joint_boot")) eval(e)
}
want <- read.table(a[[2L]], col.names = c("task", "setting", "rep"), stringsAsFactors = FALSE)
f <- file.path(a[[1L]], sprintf("%s_rep_%05d.rds", want$setting, want$rep))
size <- file.size(f)
cells <- lapply(which(!is.na(size) & size > 0), function(i) {
  z <- tryCatch(readRDS(f[i]), error = function(e) NULL)
  ok <- is.list(z) && identical(z$setting, want$setting[i]) && identical(as.integer(z$rep), want$rep[i]) &&
    is.data.frame(z$results) && all(z$results$setting == z$setting) && all(z$results$rep == z$rep) &&
    is.logical(z$converged) && length(z$converged) == 1L && !is.na(z$converged) &&
    is.character(z$sha) && length(z$sha) == 1L
  if (isTRUE(ok)) z else NULL
})
cells <- cells[!vapply(cells, is.null, TRUE)]
cat(sprintf("datasets expected %d, usable %d; code %s\n", nrow(want), length(cells),
            paste(unique(vapply(cells, `[[`, "", "sha")), collapse = ", ")))
if (!length(cells)) stop("no usable result files")
shas <- unique(vapply(cells, `[[`, "", "sha"))
if (length(shas) > 1L) stop("results come from more than one code version: ", paste(shas, collapse = ", "))
conv <- data.frame(setting = vapply(cells, `[[`, "", "setting"),
                   bad = !vapply(cells, `[[`, TRUE, "converged"))
res <- do.call(rbind, lapply(cells, `[[`, "results"))
stopifnot(!anyDuplicated(res[c("setting", "rep", "method", "analysis")]))
comp <- res[res$method == "complete", c("setting", "rep", "analysis", "estimate")]
names(comp)[4L] <- "complete"
res <- merge(res, comp)
n_want <- table(want$setting)
out <- do.call(rbind, lapply(split(res, res[c("setting", "method", "analysis")], drop = TRUE), function(d) {
  s <- d$setting[1L]; n <- nrow(d); sdv <- stats::sd(d$estimate); gap <- d$estimate - d$complete
  k <- sum(d$lower <= 0.7 & d$upper >= 0.7)
  cv <- .validation_binom_ci(k, n)
  b <- .validation_joint_boot(d$estimate, d$se, rep(0.7, n), paste(s, d$method[1L], d$analysis[1L], sep = "/"))
  lim <- list(c(cv[["lo"]], cv[["hi"]], 0.925, 0.975), c(b[["ratio_lo"]], b[["ratio_hi"]], 0.9, 1.1),
              c(b[["norm_lo"]], b[["norm_hi"]], -0.1, 0.1))
  one <- vapply(lim, function(z) if (anyNA(z)) "undecided" else if (z[2L] < z[3L] || z[1L] > z[4L]) "fail"
                else if (z[1L] >= z[3L] && z[2L] <= z[4L]) "pass" else "undecided", "")
  bad <- mean(conv$bad[conv$setting == s])
  verdict <- if (n < n_want[[s]] || bad > 0.02) "undecided" else if (any(one == "fail")) "fail"
             else if (all(one == "pass")) "pass" else "undecided"
  data.frame(setting = s, method = d$method[1L], analysis = d$analysis[1L], n = n,
    not_converged = sum(conv$bad[conv$setting == s]), coverage = k / n, cov_lo = cv[["lo"]], cov_hi = cv[["hi"]],
    se_ratio = mean(d$se) / sdv, ratio_lo = b[["ratio_lo"]], ratio_hi = b[["ratio_hi"]],
    bias = mean(d$estimate) - 0.7, bias_pct = 100 * (mean(d$estimate) / 0.7 - 1),
    bias_sd = (mean(d$estimate) - 0.7) / sdv, bias_lo = b[["norm_lo"]], bias_hi = b[["norm_hi"]],
    vs_complete = mean(gap), vs_complete_mcse = stats::sd(gap) / sqrt(n),
    coverage_is = one[1L], se_is = one[2L], bias_is = one[3L], verdict = verdict)
}))
# every setting must have the main rows; a missing one is undecided, not absent
for (s in names(n_want)) for (m in c("posterior", "complete")) if (!any(out$setting == s & out$method == m & out$analysis == "estimated")) {
  r <- out[1L, ]; r[] <- NA; r$setting <- s; r$method <- m; r$analysis <- "estimated"; r$n <- 0L; r$verdict <- "undecided"
  out <- rbind(out, r)
}
out <- out[order(out$method != "posterior", out$analysis != "estimated", out$setting), ]
utils::write.csv(out, paste0(a[[3L]], "verdicts.csv"), row.names = FALSE)
utils::write.csv(res, gzfile(paste0(a[[3L]], "results.csv.gz")), row.names = FALSE)
options(width = 230)
print(format(out[c("setting", "method", "analysis", "n", "not_converged", "coverage", "cov_lo", "cov_hi", "se_ratio",
  "ratio_lo", "ratio_hi", "bias_pct", "bias_sd", "bias_lo", "bias_hi", "verdict")], digits = 3), row.names = FALSE)
