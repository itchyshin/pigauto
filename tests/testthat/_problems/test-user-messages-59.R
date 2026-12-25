# Extracted from test-user-messages.R:59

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
tm <- list(type = "binary", latent_cols = 1L, name = "binary")
truth <- matrix(rep(c(0, 1), 10), ncol = 1)
mu <- matrix(ifelse(truth == 1, 2, -2), ncol = 1)
say <- function(fixed_cal) {
    paste(capture_messages(calibrate_gates(
      list(tm), mu, -mu, truth, matrix(TRUE, 20, 1), gate_grid = c(0, 0.5, 1),
      gate_cap = 1, seed = 23, verbose = TRUE, fixed_cal = fixed_cal)),
      collapse = "")
  }
plain <- say(NULL)
expect_match(plain, "A gate is the weight of the neural network", fixed = TRUE)
