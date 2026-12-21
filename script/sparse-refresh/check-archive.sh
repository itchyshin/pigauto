#!/usr/bin/env bash
set -euo pipefail

source_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
scratch=$(mktemp -d)
trap 'rm -rf "$scratch"' EXIT
mkdir "$scratch/library"
cd "$scratch"
R CMD build --no-build-vignettes --no-manual "$source_dir"
R CMD INSTALL --library="$scratch/library" pigauto_*.tar.gz

Rscript --vanilla - "$scratch/library" "$source_dir" <<'RSCRIPT'
args <- commandArgs(trailingOnly = TRUE)
library(pigauto, lib.loc = args[1])
loaded_path <- getNamespaceInfo(asNamespace("pigauto"), "path")
expected_path <- file.path(args[1], "pigauto")
version <- read.dcf(file.path(args[2], "DESCRIPTION"), fields = "Version")[1, 1]
stopifnot(identical(normalizePath(loaded_path), normalizePath(expected_path)),
          identical(as.character(getNamespaceVersion("pigauto")), unname(version)))
testthat::test_file(
  file.path(args[2], "tests/testthat/test-sparse-lambda.R"),
  stop_on_failure = TRUE
)
testthat::test_file(
  file.path(args[2], "tests/testthat/test-sparse-refresh.R"),
  stop_on_failure = TRUE
)
testthat::test_file(
  file.path(args[2], "tests/testthat/test-sparse-bootstrap.R"),
  stop_on_failure = TRUE
)
testthat::test_file(
  file.path(args[2], "tests/testthat/test-sparse-methods.R"),
  stop_on_failure = TRUE
)
testthat::test_file(
  file.path(args[2], "tests/testthat/test-sparse-profile.R"),
  stop_on_failure = TRUE
)
testthat::test_file(
  file.path(args[2], "tests/testthat/test-sparse-profile-general.R"),
  stop_on_failure = TRUE
)
testthat::test_file(
  file.path(args[2], "tests/testthat/test-shared-imputation-contract.R"),
  stop_on_failure = TRUE
)
testthat::test_file(
  file.path(args[2], "tests/testthat/test-reml-fit-reuse.R"),
  stop_on_failure = TRUE
)
testthat::test_file(
  file.path(args[2], "tests/testthat/test-draws-auto.R"),
  stop_on_failure = TRUE
)
testthat::test_file(
  file.path(args[2], "tests/testthat/test-profile-classic.R"),
  stop_on_failure = TRUE
)
testthat::test_file(
  file.path(args[2], "tests/testthat/test-impute-auto.R"),
  stop_on_failure = TRUE
)
RSCRIPT
