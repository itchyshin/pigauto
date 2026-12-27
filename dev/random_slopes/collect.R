# raw/*.rds -> results/all.rds (files of the first run lack the columns added after the review)
l <- lapply(list.files("raw", full.names = TRUE), readRDS); n <- unique(unlist(lapply(l, names))); saveRDS(do.call(rbind, lapply(l, function(d) { d[setdiff(n, names(d))] <- NA; d[n] })), "results/all.rds"); cat(length(l), "files\n")
