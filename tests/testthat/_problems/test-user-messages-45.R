# Extracted from test-user-messages.R:45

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
set.seed(2)
traits <- data.frame(size = stats::rnorm(30), row.names = tree$tip.label)
traits$size[1:3] <- NA
msg <- capture_messages(suppressWarnings(
    impute(traits, tree, gnn = FALSE, seed = 3L, verbose = TRUE)))
msg <- paste(msg, collapse = "")
expect_match(msg, "Calibrated gates:", fixed = TRUE)
expect_match(msg, "no neural network was trained", fixed = TRUE)
expect_false(grepl("zero weight", msg, fixed = TRUE))
expect_false(grepl("size=0", msg, fixed = TRUE))
