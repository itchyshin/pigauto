# Are the results for every number of threads identical to the one for 1 thread?  Rscript same.R <outdir>
d <- commandArgs(TRUE)[1]
for (what in c("birds", "mixed")) {
  one <- readRDS(file.path(d, paste0(what, "-1.rds")))
  for (k in c(2, 4, 8)) {
    f <- file.path(d, paste0(what, "-", k, ".rds"))
    if (file.exists(f)) cat(what, "threads", k, "identical to 1:", identical(readRDS(f), one), "\n")
  }
}
