#!/bin/sh
# on Totoro: sh test.sh row-model row-table ...
cd ~/hsq_work/pigauto-slopes || exit 1; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NOT_CRAN=true
for f in "$@"; do Rscript -e '.libPaths(c(path.expand("~/hsq_work/pigauto-slopes/newlib"), path.expand("~/hsq_work/pigauto-slopes/lib"), .libPaths())); library(testthat); library(pigauto); setwd("pkg/tests/testthat"); test_file(paste0("test-", commandArgs(TRUE), ".R"), package = "pigauto", load_package = "installed", reporter = "check")' "$f" 2>&1 | tail -60; done
