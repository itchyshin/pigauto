# A 0/1 column declared trait_types = c(b = "binary") is decoded to a factor
# with levels "0" and "1".  build_completed() must map that prediction back
# to the input column's own class and values: double 0/1 stays double 0/1,
# integer 0/1 stays integer 0/1, logical stays logical, factor stays factor.
# Before the fix a double column received the factor codes (1/2) and an
# integer column stopped with "'round' not meaningful for factors".

make_binary_input <- function(kind, n = 36L, seed = 77L) {
  set.seed(seed)
  tree <- ape::rtree(n)
  b01 <- rbinom(n, 1, 0.4)
  b <- switch(kind,
    double  = as.numeric(b01),
    integer = as.integer(b01),
    logical = as.logical(b01),
    factor  = factor(b01, levels = c(0, 1), labels = c("no", "yes")))
  df <- data.frame(x = rnorm(n), b = b, row.names = tree$tip.label)
  df$x[2:4] <- NA
  df$b[c(5, 11:16)] <- NA
  list(tree = tree, df = df)
}

expect_completion_ok <- function(df, completed, mask, kind) {
  obs <- !is.na(df$b)
  # class of the column is preserved
  expect_identical(class(completed$b), class(df$b))
  # observed cells are returned unchanged
  expect_identical(completed$b[obs], df$b[obs])
  # every missing cell is filled with a legal value
  expect_false(anyNA(completed$b[mask]))
  legal <- switch(kind,
    double  = c(0, 1),
    integer = c(0L, 1L),
    logical = c(FALSE, TRUE),
    factor  = levels(df$b))
  expect_true(all(completed$b[mask] %in% legal))
}

test_that("impute() completes a binary column of each input class correctly", {
  skip_if_no_libtorch()
  for (kind in c("double", "integer", "logical", "factor")) {
    inp <- make_binary_input(kind)
    r <- suppressWarnings(
      impute(inp$df, inp$tree, trait_types = c(b = "binary"),
             gnn = FALSE, verbose = FALSE, seed = 3L))
    mask <- r$imputed_mask[, "b"]
    expect_completion_ok(inp$df, r$completed, mask, kind)
    # the completed value is the predicted class, not its factor code
    pred <- as.character(r$prediction$imputed[rownames(inp$df)[mask], "b"])
    got <- r$completed$b[mask]
    got_chr <- if (kind == "factor") {
      as.character(got)
    } else if (kind == "logical") {
      ifelse(got, "TRUE", "FALSE")
    } else {
      as.character(as.integer(got))
    }
    want <- if (kind == "factor") {
      pred                       # a factor is predicted by its labels
    } else if (kind == "logical") {
      ifelse(pred %in% c("1", "TRUE"), "TRUE", "FALSE")
    } else {
      pred
    }
    expect_identical(got_chr, want, info = kind)
  }
})

test_that("multi_impute() completes numeric 0/1 binary columns correctly", {
  skip_if_no_libtorch()
  for (kind in c("double", "integer", "logical", "factor")) {
    for (dm in c("conformal", "mc_dropout")) {
      inp <- make_binary_input(kind)
      mi <- suppressMessages(suppressWarnings(
        multi_impute(inp$df, inp$tree, m = 3L,
                     trait_types = c(b = "binary"), gnn = FALSE,
                     verbose = FALSE, seed = 4L, draws_method = dm)))
      mask <- is.na(inp$df$b)
      for (d in mi$datasets) {
        expect_completion_ok(inp$df, d, mask, kind)
      }
    }
  }
})
