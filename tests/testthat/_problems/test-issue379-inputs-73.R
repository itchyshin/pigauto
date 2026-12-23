# Extracted from test-issue379-inputs.R:73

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
long <- d$by_col[rep(seq_along(d$sp), each = 2), ]
rownames(long) <- NULL
covs <- data.frame(temp = rep(d$temp, each = 2))
run <- function(covs) i379_pd(long, d$tree, species_col = "species",
                                covariates = covs)
expect_no_warning(run(covs))
rownames(covs) <- make.unique(long$species)
expect_no_warning(run(covs))
spelt <- covs
rownames(spelt) <- paste0("x", rownames(covs))
expect_warning(run(spelt), "do not match `traits`")
expect_warning(run(covs[rev(seq_len(nrow(covs))), , drop = FALSE]),
                 "do not match `traits`")
