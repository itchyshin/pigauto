test_that("Sparse Joint returns completed data in requested species order", {
  set.seed(751)
  tree <- ape::rtree(40)
  x <- data.frame(size = rnorm(39), state = rep(c(TRUE, FALSE), length.out = 39),
                  row.names = rev(tree$tip.label[-40]))
  x$size[1] <- NA_real_
  point <- function(ids = NULL) {
    impute(x, tree, engine = "sparse_joint", targets = ids)
  }
  multiple <- function(ids = NULL) {
    suppressWarnings(multi_impute(
      x, tree, engine = "sparse_joint", draws_method = "posterior",
      m = 4L, seed = 7L, verbose = FALSE,
      posterior_control = list(targets = ids, n_iter = 30L, burnin = 10L)
    ))
  }

  for (ids in list(character(), 1L, "", NA_character_, rep(rownames(x)[1], 2))) {
    expect_error(point(ids), "distinct, nonempty")
    expect_error(multiple(ids), "distinct, nonempty")
  }
  expect_error(point("outside"), "absent from the tree: outside")
  expect_error(multiple("outside"), "absent from the tree: outside")

  full <- point()
  expect_identical(completed_data(full), full$completed)
  expect_identical(rownames(completed_data(full)), rownames(x))
  expect_identical(rownames(multiple()$pooled_point), rownames(x))
  expect_error(completed_data(list(completed = x)), "pigauto_result")

  ids <- tree$tip.label[c(40, 17, 3)]
  result <- completed_data(point(ids))
  expect_identical(rownames(result), ids)
  expect_identical(result[2:3, ], x[ids[2:3], ])
  expect_false(anyNA(result))
  mi <- multiple(ids)
  for (draw in mi$datasets) {
    expect_identical(rownames(draw), ids)
    expect_identical(draw[2:3, ], x[ids[2:3], ])
    expect_false(anyNA(draw))
  }
})

test_that("Sparse Joint point defaults keep unmatched input rows visible", {
  set.seed(752)
  tree <- ape::rtree(40)
  x <- data.frame(size = rnorm(40), state = rep(c(TRUE, FALSE), 20),
                  row.names = c(tree$tip.label[-40], "outside"))
  x$size[40] <- NA_real_
  fit <- impute(x, tree, engine = "sparse_joint")
  expect_identical(rownames(completed_data(fit)), rownames(x))
  expect_true(is.na(completed_data(fit)$size[40]))
  expect_identical(fit$predictions$status[40], "target_not_in_tree")
  expect_error(multi_impute(x, tree, engine = "sparse_joint", draws_method = "posterior"),
               "one row per species on the tree")
})
