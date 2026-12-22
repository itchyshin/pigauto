# M1-3: roxygen for bm_impute_col_with_cov says ridge default 0.05; code default is 0.0
pkgload::load_all(".", quiet=TRUE)
cat("ridge default in code:", formals(bm_impute_col_with_cov)$ridge, "\n")
cat(grep("0.05", readLines("R/bm_internal.R"), value=TRUE), sep="\n")
