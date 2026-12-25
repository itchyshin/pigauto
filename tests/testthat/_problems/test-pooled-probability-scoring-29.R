# Extracted from test-pooled-probability-scoring.R:29

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "pigauto", path = "..")
attach(test_env, warn.conflicts = FALSE)

# test -------------------------------------------------------------------------
ids <- c("s1", "s2")
map <- list(
    binary = list(name = "binary", type = "binary", latent_cols = 1L,
                  levels = c("no", "yes")),
    category = list(name = "category", type = "categorical", latent_cols = 2:4,
                    levels = letters[1:3])
  )
runs <- lapply(seq_len(3), function(i) {
    values <- c(c(1, 1, -3)[i], c(3, 3, -10)[i], 0, 0)
    matrix(rep(values, each = 2), 2, dimnames = list(ids, c("binary", letters[1:3])))
  })
decoded <- lapply(runs, decode_from_latent, trait_map = map, species_names = ids)
pooled <- pool_imputations(decoded, runs, map)
truth <- matrix(rep(c(1, 1, 0, 0), each = 2), 2, dimnames = dimnames(runs[[1]]))
idx <- seq_len(length(truth))
pred <- structure(list(imputed_latent = pooled$latent_mean,
                         probabilities = pooled$probabilities, trait_map = map,
                         evaluation_safe_idx = idx), class = "pigauto_pred")
splits <- list(val_idx = integer(), test_idx = idx)
wide <- evaluate_imputation(pred, truth, splits)
expect_equal(wide$accuracy, c(1, 1))
expect_equal(wide$brier[wide$trait == "binary"],
               mean((pooled$probabilities$binary - 1)^2))
long <- eval_test_cells(pred$imputed_latent, pred, truth,
                          (idx - 1L) %% 2L + 1L, ceiling(idx / 2),
                          map, 2L, "pigauto")
expect_equal(long$value[long$metric == "accuracy"], c(1, 1))
