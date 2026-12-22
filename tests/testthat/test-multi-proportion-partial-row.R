# A multi_proportion row that is partly missing is encoded as missing as a
# whole by preprocess_traits() (a composition is used only when every
# component is present).  Completion must follow the same rule: the whole
# composition comes from the model, so the completed row sums to 1.  Before
# the fix only the NA components were overwritten and the observed ones were
# kept, which mixed two compositions (row sums of 0.93 to 1.08).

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
  list(tree = tree, df = df, partial = c(5L, 9L), cols = c("p1", "p2", "p3", "p4"))
}

expect_compositions_ok <- function(df, completed, cols, partial) {
  rs <- rowSums(completed[, cols])
  expect_true(all(abs(rs - 1) < 1e-8))
  # rows with every component observed are returned unchanged
  full <- stats::complete.cases(df[, cols])
  expect_identical(completed[full, cols], df[full, cols])
  # the partly observed rows were replaced as a whole composition
  expect_true(all(is.finite(as.matrix(completed[partial, cols]))))
}

test_that("impute() returns a composition that sums to 1 for partly missing rows", {
  skip_if_no_libtorch()
  inp <- make_partial_comp()
  r <- suppressWarnings(
    impute(inp$df, inp$tree,
           multi_proportion_groups = list(comp = inp$cols),
           gnn = FALSE, verbose = FALSE, seed = 8L))
  expect_compositions_ok(inp$df, r$completed, inp$cols, inp$partial)
  # the mask says which cells came from the model: the whole composition
  expect_true(all(r$imputed_mask[c(inp$partial, 12L), inp$cols]))
  expect_false(any(r$imputed_mask[-c(inp$partial, 12L), inp$cols]))
  # the replaced rows equal the model's predicted composition
  pred <- r$prediction$imputed
  expect_equal(as.matrix(r$completed[inp$partial, inp$cols]),
               as.matrix(pred[inp$partial, inp$cols]),
               ignore_attr = TRUE, tolerance = 1e-8)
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
      expect_compositions_ok(inp$df, d, inp$cols, inp$partial)
    }
  }
})
