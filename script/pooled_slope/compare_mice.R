#!/usr/bin/env Rscript
# mice on the bias study's own datasets, paired with the saved pigauto results.
# Usage, from the package root:
#   compare_mice.R <bias results dir> <out csv> <settings, comma separated> [max reps]
#
# Every filled table gets the same regression as pigauto's (lambda estimated,
# or fixed at 1) and the same pooling. mice versions, 50 tables, 10 iterations:
#   mice_norm   Bayesian linear regression on the other trait, no tree
#   mice_pmm    mice's default for numeric columns, no tree
#   mice_tree   mice_norm plus the first 10 eigenvectors of the tree's
#               correlation matrix as complete predictors
# These data were already analysed in the bias study; none is from the full test.
a <- commandArgs(TRUE)
Sys.setenv(PS_SOURCE_ONLY = "1", OPENBLAS_NUM_THREADS = "1")
out_csv <- a[[2L]]; which_set <- strsplit(a[[3L]], ",")[[1L]]
max_rep <- if (length(a) > 3L) as.integer(a[[4L]]) else Inf
for (e in as.list(parse("script/pooled_slope/run_cell.R", keep.source = FALSE))[-(1:2)]) {
  if (!(is.call(e) && identical(e[[1L]], as.name("if")))) {
    if (!grepl("^(setting_id|rep_i|outdir) *<-", deparse(e)[1L])) eval(e)
  }
}
fill <- function(d, method, seed, extra = NULL) {
  dat <- if (is.null(extra)) d else cbind(d, extra)
  meth <- stats::setNames(rep("", ncol(dat)), names(dat)); meth[c("x", "y")] <- method
  imp <- mice::mice(dat, m = M, maxit = 10, method = meth, seed = seed, printFlag = FALSE)
  lapply(seq_len(M), function(i) mice::complete(imp, i)[c("x", "y")])
}
out <- NULL
for (st in which_set) {
  f <- list.files(a[[1L]], paste0("^", st, "_rep_"), full.names = TRUE)
  f <- f[file.size(f) > 0]; f <- f[seq_len(min(length(f), max_rep))]
  s <- settings[settings$setting == st, ]
  for (p in f) {
    z <- readRDS(p); cell <- simulate_setting(s, z$rep); fitter <- make_fitter(cell$R)
    comp <- analyse(list(cell$truth), "complete", fitter)
    old <- z$results[z$results$method == "complete", ]
    stopifnot(cell$seed == z$seed, max(abs(comp$estimate - old$estimate)) < 1e-5)
    ev <- eigen(cell$R, symmetric = TRUE)$vectors[, 1:10]
    ev <- as.data.frame(scale(ev)); names(ev) <- paste0("e", 1:10)
    t0 <- proc.time()[["elapsed"]]
    r <- rbind(analyse(fill(cell$df, "norm", cell$seed), "mice_norm", fitter),
               analyse(fill(cell$df, "pmm", cell$seed), "mice_pmm", fitter),
               analyse(fill(cell$df, "norm", cell$seed, ev), "mice_tree", fitter))
    out <- rbind(out, cbind(z$results, sec = NA),
                 cbind(setting = st, rep = z$rep, r, sec = proc.time()[["elapsed"]] - t0))
  }
  cat(st, length(f), "datasets\n")
}
utils::write.csv(out, if (grepl("gz$", out_csv)) gzfile(out_csv) else out_csv, row.names = FALSE)
