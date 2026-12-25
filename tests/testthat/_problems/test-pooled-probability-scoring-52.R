# Extracted from test-pooled-probability-scoring.R:52

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "pigauto", path = "..")
attach(test_env, warn.conflicts = FALSE)

# test -------------------------------------------------------------------------
ids <- c("s1", "s2")
map <- list(diet = list(name = "diet", type = "multi_proportion",
                          latent_cols = 1:3, n_latent = 3L, levels = letters[1:3],
                          mean = rep(0, 3), sd = rep(1, 3)))
runs <- lapply(c(3, 3, -10), function(a)
    matrix(rep(c(a, 0, 0), each = 2), 2, dimnames = list(ids, letters[1:3])))
decoded <- lapply(runs, decode_from_latent, trait_map = map, species_names = ids)
pooled <- pool_imputations(decoded, runs, map)
truth <- matrix(rep(c(2, -1, -1), each = 2), 2, dimnames = dimnames(runs[[1]]))
pred <- structure(list(imputed_latent = pooled$latent_mean,
                         probabilities = pooled$probabilities, trait_map = map),
                    class = "pigauto_pred")
score <- evaluate_imputation(pred, truth, list(val_idx = integer(), test_idx = 1:6))
true_share <- exp(truth) / rowSums(exp(truth))
expect_equal(score$accuracy, 1)
expect_equal(score$simplex_mae, mean(abs(as.matrix(pooled$imputed) - true_share)))
