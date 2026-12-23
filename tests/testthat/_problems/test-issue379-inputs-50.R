# Extracted from test-issue379-inputs.R:50

# prequel ----------------------------------------------------------------------
i379_data <- function(n = 12L, seed = 379L) {
  withr::local_seed(seed)
  tree <- ape::rcoal(n)
  tree$tip.label <- paste0("Genus_sp", seq_len(n))
  sp <- tree$tip.label
  list(tree = tree, sp = sp, temp = as.numeric(seq_len(n)),
       traits = data.frame(y = c(NA, stats::rnorm(n - 1L)), row.names = sp),
       by_col = data.frame(species = sp, y = c(NA, stats::rnorm(n - 1L))))
}
i379_pd <- function(x, tree, ...) {
  suppressWarnings(suppressMessages(preprocess_traits(x, tree, ...)))
}
i379_temp <- function(pd) {
  as.numeric(pd$covariates[, "temp"] * pd$cov_sds[["temp"]] +
               pd$cov_means[["temp"]])
}
i379_check <- function(x, tree, ...) {
  suppressWarnings(suppressMessages(check_pigauto(x, tree, ...)))
}

# test -------------------------------------------------------------------------
d <- i379_data()
source <- data.frame(temp = rev(d$temp))
covs <- source[rev(seq_along(d$temp)), , drop = FALSE]
expect_warning(
    pd <- i379_pd(d$by_col, d$tree, species_col = "species", covariates = covs),
    "not in increasing order")
