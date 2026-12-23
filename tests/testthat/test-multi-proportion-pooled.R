# With n_imputations > 1, pool_imputations() had no multi_proportion branch, so
# pred$probabilities had no composition entry and pred$imputed had no component
# columns.  impute() then left the missing components NA in $completed.  The
# pooled composition is now the mean of the decoded draws (the same rule as the
# categorical probabilities), so it is non-negative and sums to 1.

make_pooled_comp <- function(n = 34L, seed = 404L) {
  set.seed(seed)
  tree <- ape::rtree(n)
  P <- matrix(rgamma(n * 4, 2), n)
  P <- P / rowSums(P)
  df <- data.frame(x = rnorm(n), p1 = P[, 1], p2 = P[, 2], p3 = P[, 3],
                   p4 = P[, 4], row.names = tree$tip.label)
  df$p2[5] <- NA
  df[9, c("p1", "p3")] <- NA
  df[12, c("p1", "p2", "p3", "p4")] <- NA
  list(tree = tree, df = df, cols = c("p1", "p2", "p3", "p4"))
}

expect_pooled_composition <- function(r, inp, M) {
  pred <- r$prediction
  expect_equal(pred$n_imputations, M)
  # the composition is returned, as it is for n_imputations = 1
  expect_true("comp" %in% names(pred$probabilities))
  pm <- pred$probabilities$comp
  expect_equal(dim(pm), c(nrow(inp$df), 4L))
  expect_equal(colnames(pm), inp$cols)
  expect_equal(rownames(pm), rownames(pred$imputed))
  expect_true(all(pm >= 0))
  expect_equal(unname(rowSums(pm)), rep(1, nrow(pm)), tolerance = 1e-8)
  # component columns are in pred$imputed and match the matrix
  expect_true(all(inp$cols %in% names(pred$imputed)))
  expect_equal(as.matrix(pred$imputed[, inp$cols]), pm, ignore_attr = TRUE)
  # pooled value is the mean of the decoded draws
  draws <- lapply(pred$imputed_datasets, function(d) as.matrix(d[, inp$cols]))
  expect_length(draws, M)
  expect_equal(unname(pm), unname(Reduce("+", draws) / M), tolerance = 1e-12)
  # the completed table is filled and each row sums to 1
  comp <- r$completed[, inp$cols]
  expect_false(anyNA(comp))
  expect_equal(unname(rowSums(comp)), rep(1, nrow(comp)), tolerance = 1e-8)
  measured <- !is.na(as.matrix(inp$df[, inp$cols]))
  expect_identical(as.matrix(comp)[measured], as.matrix(inp$df[, inp$cols])[measured])
  expect_identical(unname(r$imputed_mask[, inp$cols]),
                   unname(!measured))
}

test_that("pooled predictions keep the composition (gnn = FALSE)", {
  skip_if_no_libtorch()
  inp <- make_pooled_comp()
  r <- suppressWarnings(
    impute(inp$df, inp$tree, multi_proportion_groups = list(comp = inp$cols),
           gnn = FALSE, verbose = FALSE, seed = 8L, n_imputations = 3L))
  expect_pooled_composition(r, inp, 3L)
})

test_that("pooled predictions keep the composition (few-epoch network)", {
  skip_if_no_libtorch()
  inp <- make_pooled_comp()
  r <- suppressWarnings(
    impute(inp$df, inp$tree, multi_proportion_groups = list(comp = inp$cols),
           gnn = TRUE, epochs = 5L, verbose = FALSE, seed = 8L, n_imputations = 3L))
  expect_pooled_composition(r, inp, 3L)
})

test_that("pooling a composition leaves the other traits unchanged", {
  skip_if_no_libtorch()
  inp <- make_pooled_comp()
  r <- suppressWarnings(
    impute(inp$df, inp$tree, multi_proportion_groups = list(comp = inp$cols),
           gnn = FALSE, verbose = FALSE, seed = 8L, n_imputations = 3L))
  draws <- r$prediction$imputed_datasets
  # untransformed continuous traits are mean-pooled
  expect_equal(r$prediction$imputed$x,
               rowMeans(sapply(draws, function(d) d$x)), tolerance = 1e-12)
  # the single-run composition path is untouched
  r1 <- suppressWarnings(
    impute(inp$df, inp$tree, multi_proportion_groups = list(comp = inp$cols),
           gnn = FALSE, verbose = FALSE, seed = 8L, n_imputations = 1L))
  expect_true("comp" %in% names(r1$prediction$probabilities))
  expect_equal(unname(rowSums(r1$prediction$probabilities$comp)),
               rep(1, nrow(inp$df)), tolerance = 1e-8)
})
