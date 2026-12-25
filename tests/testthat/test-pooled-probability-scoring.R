test_that("pooled discrete predictions are scored on returned probabilities", {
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

  matrix_only <- evaluate_imputation(pred$imputed_latent, truth, splits,
                                     trait_map = map)
  expect_equal(matrix_only$accuracy, c(0, 0))
})

test_that("a pooled composition is scored on the returned composition", {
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
})
