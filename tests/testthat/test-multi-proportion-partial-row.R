# preprocess_traits() uses a multi_proportion row only when every component is
# present, so a partly missing row is predicted as a whole.  Completion keeps
# the observed components and rescales the predicted missing ones to fill the
# remainder.  Before the fix the raw predictions were pasted beside the
# observed components and row sums ranged from 0.93 to 1.08.

make_partial_comp <- function(n = 34L, seed = 404L) {
  set.seed(seed)
  tree <- ape::rtree(n)
  P <- matrix(rgamma(n * 4, 2), n)
  P <- P / rowSums(P)
  df <- data.frame(x = rnorm(n), p1 = P[, 1], p2 = P[, 2], p3 = P[, 3],
                   p4 = P[, 4], row.names = tree$tip.label)
  df$p2[5] <- NA                          # one of four missing
  df[9, c("p1", "p3")] <- NA              # two of four missing
  df[12, c("p1", "p2", "p3", "p4")] <- NA # fully missing
  list(tree = tree, df = df, cols = c("p1", "p2", "p3", "p4"))
}

expect_compositions_ok <- function(df, completed, cols) {
  expect_equal(unname(rowSums(completed[, cols])), rep(1, nrow(df)),
               tolerance = 1e-8)
  # every measured component is returned unchanged, in partly missing rows too
  measured <- !is.na(as.matrix(df[, cols]))
  expect_identical(as.matrix(completed[, cols])[measured],
                   as.matrix(df[, cols])[measured])
  expect_true(all(as.matrix(completed[, cols]) >= 0))
}

test_that("impute() returns a composition that sums to 1 for partly missing rows", {
  skip_if_no_libtorch()
  inp <- make_partial_comp()
  r <- suppressWarnings(
    impute(inp$df, inp$tree,
           multi_proportion_groups = list(comp = inp$cols),
           gnn = FALSE, verbose = FALSE, seed = 8L))
  expect_compositions_ok(inp$df, r$completed, inp$cols)
  # only the missing cells are marked as imputed
  expect_identical(unname(r$imputed_mask[, inp$cols]),
                   unname(is.na(as.matrix(inp$df[, inp$cols]))))
  # one missing component is fixed by the others; two keep the model's ratio
  expect_equal(r$completed$p2[5], 1 - sum(inp$df[5, c("p1", "p3", "p4")]))
  pred <- r$prediction$imputed
  sp <- rownames(inp$df)[9]
  expect_equal(r$completed[sp, "p1"] / r$completed[sp, "p3"],
               pred[sp, "p1"] / pred[sp, "p3"])
})

test_that("multi_impute() datasets sum to 1 for partly missing rows", {
  skip_if_no_libtorch()
  inp <- make_partial_comp()
  for (dm in c("conformal", "mc_dropout")) {
    mi <- suppressMessages(suppressWarnings(
      multi_impute(inp$df, inp$tree, m = 3L,
                   multi_proportion_groups = list(comp = inp$cols),
                   gnn = FALSE, verbose = FALSE, seed = 4L,
                   draws_method = dm)))
    for (d in mi$datasets) {
      expect_compositions_ok(inp$df, d, inp$cols)
    }
  }
})
