# Rescore the 15 zero-inflated count and composition settings of October 2026.
#
# The October runner scored `predict(fit)`, in which hidden values had been put
# back into the model, so the final pigauto scores were perfect and not valid.
# Here the same 3,000 jobs (same seeds, data and gaps) are scored with
# `predict(fit, evaluation = TRUE)`. Nothing else in the runner changes.
# The package is the current checkout, not version 0.11.0.
#
# Rscript script/validation_20261018/rescore_zi_composition.R <out.csv> <workers> [reps]
args <- commandArgs(TRUE)
out <- args[[1L]]; workers <- as.integer(args[[2L]])
reps <- if (length(args) > 2L) as.integer(args[[3L]]) else 200L
dir <- "script/validation_20261018"
suppressMessages(pkgload::load_all(".", quiet = TRUE, helpers = FALSE))
env <- new.env(parent = globalenv())
code <- readLines(file.path(dir, "runners.R"))
old <- "  prediction <- stats::predict(fit, return_se = !composition, n_imputations = 1L)"
stopifnot(sum(code == old) == 1L)
code[code == old] <- "  prediction <- stats::predict(fit, evaluation = TRUE, return_se = !composition)"
eval(parse(text = code), envir = env)
jobs <- read.csv(gzfile("docs/dev-log/validation-20261018/receipts/jobs.csv.gz"))
jobs <- jobs[jobs$slice %in% c("zi_count", "multi_proportion") & jobs$rep <= reps, ]
one <- function(i) {
  job <- jobs[i, ]
  tryCatch(suppressWarnings(suppressMessages(
    env$.vr_family(job, ".", job$slice == "multi_proportion")$results)),
    error = function(e) env$.vr_row(job, "error", "error", "failed",
                                    failure_reason = conditionMessage(e)))
}
raw <- do.call(rbind, parallel::mclapply(seq_len(nrow(jobs)), one, mc.cores = workers,
                                         mc.preschedule = FALSE))
cat("jobs", nrow(jobs), "returned", length(unique(raw$job_id)),
    "failed rows", sum(raw$status != "ok"), "\n")
ok <- raw[raw$status == "ok", ]
s <- aggregate(estimate ~ scenario_id + method + estimand, ok,
               function(v) c(n = length(v), mean = mean(v), mcse = sd(v) / sqrt(length(v))))
s <- cbind(s[1:3], as.data.frame(s$estimate))
s$pigauto_version <- as.character(utils::packageVersion("pigauto"))
write.csv(s, out, row.names = FALSE)
