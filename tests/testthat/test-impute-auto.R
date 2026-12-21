test_that("auto routes a large continuous design to analytic Sparse Joint", {
  set.seed(227)
  tree <- ape::rtree(1000)
  x <- ape::rTraitCont(tree)[tree$tip.label]
  residual <- ape::rTraitCont(tree)[tree$tip.label]
  d <- data.frame(x = x, y = 0.55 * x + residual, row.names = tree$tip.label)
  held <- sample(tree$tip.label, 300)
  d[held, "y"] <- NA_real_
  d <- d[rev(tree$tip.label), ]
  fit <- impute(d, tree, engine = "auto", log_transform = FALSE, verbose = FALSE)
  explicit <- impute(d, tree, engine = "sparse_joint", log_transform = FALSE,
                     verbose = FALSE)
  expect_identical(fit$requested_engine, "auto")
  expect_identical(fit$engine, "sparse_joint")
  expect_identical(fit$draws_method, "fit_once")
  expect_identical(fit$completed, explicit$completed)
  expect_identical(fit$predictions, explicit$predictions)
  expect_setequal(fit$predictions$species[fit$predictions$status == "imputed"], held)
  expect_true(all(is.finite(fit$completed[held, "y"])))
  observed <- setdiff(tree$tip.label, held)
  expect_identical(fit$completed[observed, ], d[observed, ])
  expect_identical(fit$completed[rownames(d), "x"], d$x)

  expect_false(.auto_sparse_joint_eligible(transform(d, x = as.integer(x)), tree, NULL))
  expect_false(.auto_sparse_joint_eligible(d[-1L, ], tree, NULL))
  expect_false(.auto_sparse_joint_eligible(d, tree, c(x = "count")))
  two_incomplete <- d
  two_incomplete$x[1L] <- NA_real_
  expect_false(.auto_sparse_joint_eligible(two_incomplete, tree, NULL))
  too_missing <- d
  too_missing$y[which(!is.na(too_missing$y))[1L]] <- NA_real_
  expect_false(.auto_sparse_joint_eligible(too_missing, tree, NULL))
})

test_that("auto keeps Classic on small inputs without changing either default", {
  set.seed(400)
  tree <- ape::rtree(200)
  d <- data.frame(x = rnorm(200), y = rnorm(200), row.names = tree$tip.label)
  d$y[1:8] <- NA_real_
  args <- list(traits = d, tree = tree, log_transform = FALSE,
               seed = 13, verbose = FALSE)
  default <- do.call(impute, args)
  classic <- do.call(impute, c(args, engine = "classic"))
  automatic <- do.call(impute, c(args, engine = "auto"))
  expect_identical(default$completed, classic$completed)
  expect_identical(automatic$completed, classic$completed)
  expect_identical(automatic$engine, "classic")
  expect_identical(automatic$requested_engine, "auto")
  expect_error(do.call(impute, c(args, engine = "auto", draws_method = "reml_profile")),
               "explicit engine")
})
