test_that("unknown arguments stop before any fit starts", {
  set.seed(1)
  tree <- ape::rtree(20)
  d <- data.frame(x = c(NA, rnorm(19)), row.names = tree$tip.label)
  fitted <- FALSE
  local_mocked_bindings(preprocess_traits = function(...) { fitted <<- TRUE; stop("a fit started") })
  expect_error(impute(d, tree, engine = "sparse_joint", targets = "t1"), "no argument `engine`, `targets`.*leave them out")
  expect_error(multi_impute(d, tree, engine = "sparse_joint"), "no argument `engine`.*leave them out")
  expect_error(multi_impute_trees(d, list(tree, tree), engine = "x", draws_method = "mc_dropout"), "no argument `engine`")
  expect_error(impute(d, tree, thread = 1), "no argument `thread`")
  err <- expect_error(impute(d, tree, bogus = 1), "impute\\(\\) has no argument `bogus`\\.")
  expect_no_match(conditionMessage(err), "engine")
  expect_false(fitted)
})

test_that("arguments of the inner functions, also shortened, still pass", {
  expect_silent(.check_dots(c("hidden_dim", "network", ""), "impute", fit_pigauto))
  expect_silent(.check_dots("hidden", "impute", fit_pigauto))
  expect_silent(.check_dots(NULL, "impute", fit_pigauto))
  expect_silent(.check_dots("trait_model", "multi_impute", impute, fit_pigauto))
})
