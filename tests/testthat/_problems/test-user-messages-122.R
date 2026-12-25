# Extracted from test-user-messages.R:122

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "pigauto", path = "..")
attach(test_env, warn.conflicts = FALSE)

# prequel ----------------------------------------------------------------------
msg_tree <- function(n = 12L) {
  set.seed(1)
  ape::rcoal(n, tip.label = paste0("sp", seq_len(n)))
}

# test -------------------------------------------------------------------------
tree <- msg_tree(30L)
set.seed(4)
traits <- data.frame(sp = rep(tree$tip.label, 2), size = stats::rnorm(60))
traits$size[1:3] <- NA
shown <- function(traits) {
    res <- suppressMessages(suppressWarnings(
      impute(traits, tree, species_col = "sp", seed = 3L, verbose = FALSE)))
    paste(capture.output(print(res)), collapse = "\n")
  }
expect_match(shown(traits), "Rows    : 60", fixed = TRUE)
expect_false(grepl("Rows    :", shown(traits[1:30, ]), fixed = TRUE))
mi <- suppressMessages(suppressWarnings(multi_impute(
    traits, tree, species_col = "sp", m = 2L, draws_method = "conformal",
    seed = 3L, verbose = FALSE)))
expect_match(paste(capture.output(print(mi)), collapse = "\n"), "Rows     : 60", fixed = TRUE)
