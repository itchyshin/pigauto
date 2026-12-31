# Related traits with gaps beside covariates with curves: the filter before (`old`) and after (`new`) it also tests where a trait is missing.
# Rscript gaps.R out cores from to n kinds arms   (gaps.rds: b.rds 70 201 240 100,300,1000 theirs,gapcurve,gapmany,gapnull,gapline,ratio,driver,driverweak old,new)
# `final19` is the package at commit 60e52c8a, and `new_inputs.R` is R/network_inputs.R of the next commit.
a <- commandArgs(TRUE); B <- path.expand("~/hsq_work/pigauto-recovery-tests-20261224")
.libPaths(c(file.path(B, "lib/final19"), .libPaths())); suppressMessages(library(pigauto)); source("tables.R")
options(pigauto.device = "cpu"); ns <- asNamespace("pigauto")
old <- list(.useful_columns = ns$.useful_columns, .more_columns = ns$.more_columns)
e <- new.env(parent = ns); sys.source("new_inputs.R", e)
new <- list(.useful_columns = e$.useful_columns, .more_columns = e$.more_columns); for (k in names(new)) environment(new[[k]]) <- ns
all <- old; all$.useful_columns <- function(Y, X, seen, of, skip, ...) { u <- rep(TRUE, max(of)); u[skip] <- FALSE; u }
use <- function(v) for (k in names(v)) utils::assignInNamespace(k, v[[k]], "pigauto")
jobs <- expand.grid(i = seq(as.integer(a[3]), as.integer(a[4])), n = as.integer(strsplit(a[5], ",")[[1]]), kind = strsplit(a[6], ",")[[1]], stringsAsFactors = FALSE)
arms <- strsplit(a[7], ",")[[1]]
one <- function(q) { j <- jobs[q, ]; s <- make(j$kind, j$n, j$i); torch::torch_set_num_threads(1)
  do.call(rbind, lapply(arms, function(arm) {
    if (arm != "off") use(list(old = old, new = new, all = all)[[arm]])
    args <- list(s$d, s$tree, seed = j$i, threads = 1L, verbose = FALSE, gnn = arm != "off"); if (!is.null(s$x)) args$covariates <- s$x
    if (!s$type %in% c("log", "count")) args$log_transform <- FALSE
    sec <- system.time(r <- suppressWarnings(suppressMessages(do.call(impute, args))))[[3]]
    h <- s$hide; id <- rownames(s$d)[h]; p <- completed_data(r)$y[h]; lo <- r$prediction$interval_lower; up <- r$prediction$interval_upper
    nr <- r$fit$model_config$net_reads; reads <- if (is.null(nr) || arm == "off") "" else { m <- colMeans(matrix(nr[, "y", ], dim(nr)[1])); paste0(dimnames(nr)[[3]], ":", round(m, 1), collapse = " ") }
    data.frame(j, arm, err = sqrt(mean((p - s$truth[h])^2)), cover = mean(s$truth[h] >= lo[id, "y"] & s$truth[h] <= up[id, "y"]), gate = max(r$fit$r_cal_gnn[grepl("^y", names(r$fit$r_cal_gnn))], 0), sec, reads)
  })) }
res <- parallel::mclapply(sample(nrow(jobs)), function(q) tryCatch(one(q), error = function(err) data.frame(jobs[q, ], arm = "FAILED", err = NA, cover = NA, gate = NA, sec = NA, reads = conditionMessage(err))), mc.cores = as.integer(a[2]), mc.preschedule = FALSE)
saveRDS(do.call(rbind, res), a[1]); cat("DONE", a[1], sum(sapply(res, is.data.frame)), "of", nrow(jobs), "\n")
