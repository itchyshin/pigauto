compare_data <- function(n = 60) withr::with_seed(11, {
  tree <- ape::rcoal(n)
  x <- stats::rnorm(n)
  list(tree = tree, x = data.frame(x = x, row.names = tree$tip.label),
       d = data.frame(a = x^2 + stats::rnorm(n, sd = 0.1), f = factor(ifelse(x > 0, "yes", "no")), row.names = tree$tip.label))
})

test_that("wrong arguments stop before any fit", {
  g <- compare_data()
  expect_error(compare_network(g$d, g$tree, gnn = TRUE), "Leave out 'gnn'")
  expect_error(compare_network(g$d, g$tree, multi_proportion_groups = list(p = "a")), "compositions")
  expect_error(compare_network(g$d, g$tree, share = 0.9), "'share'")
  expect_error(compare_network(g$d, g$tree, times = 1.5), "'times'")
  expect_error(compare_network(as.matrix(1:3), g$tree), "data frame")
})

test_that("only measured values are hidden, in the pattern asked for", {
  g <- compare_data()
  g$d$a[1:10] <- NA
  sp <- rownames(g$d)
  h <- withr::with_seed(1, .hide_known(g$d, sp, g$tree, "cells", 0.2))
  expect_length(h$a, 10L)
  expect_length(h$f, 12L)
  expect_false(anyNA(g$d$a[h$a]))
  h <- withr::with_seed(1, .hide_known(g$d, sp, g$tree, "species", 0.2))
  expect_length(h$f, 12L)
  expect_setequal(h$a, setdiff(h$f, 1:10))
  h <- withr::with_seed(1, .hide_known(g$d, sp, g$tree, "clades", 0.2))
  expect_gte(length(h$f), 12L)
  expect_lte(length(h$f), 18L)
  # hidden groups are clades: far fewer groups than species
  gone <- sp[h$f]
  closest <- apply(ape::cophenetic.phylo(g$tree)[gone, ] + diag(NA, 60)[match(gone, sp), ], 1, function(v) names(which.min(v)))
  expect_gt(mean(closest %in% gone), 0.7)
  rows <- rep(sp, each = 2)
  h <- withr::with_seed(1, .hide_known(g$d[rep(1:60, each = 2), ], rows, g$tree, "species", 0.2))
  expect_true(all(table(rows[h$f]) == 2))
})

test_that("errors are on the scale of the model", {
  num <- list(type = "continuous", log_transform = TRUE)
  y <- c(1, 10, 100)
  expect_equal(.fill_error(y, y, num), 0)
  expect_equal(.fill_error(y * 10, y, num), 1)
  expect_equal(.fill_error(factor(c("a", "b")), factor(c("a", "a")), list(type = "binary")), 0.5)
})

test_that("the advice follows the rule on the help page", {
  expect_identical(.network_advice(-5, 0.8), "use the network")
  expect_identical(.network_advice(-20, 0.6), "too close to call")
  expect_identical(.network_advice(-3, 1), "too close to call")
  expect_identical(.network_advice(-1.9, 1), "leave it off")
  expect_identical(.network_advice(0, 0), "leave it off")
})

test_that("the network wins on a curve, and the result can be repeated", {
  skip_if_not_installed("torch")
  skip_if_not(torch::torch_is_installed())
  withr::local_options(pigauto.device = "cpu")
  g <- compare_data(150)
  run <- function() suppressMessages(suppressWarnings(compare_network(g$d["a"], g$tree, covariates = g$x, times = 2L, log_transform = FALSE, verbose = FALSE)))
  set.seed(5)
  r <- run()
  after <- stats::runif(1)
  set.seed(5)
  expect_identical(after, stats::runif(1))
  expect_s3_class(r, "pigauto_comparison")
  expect_identical(r$trait, "a")
  expect_equal(r$hidden, 30)
  expect_lt(r$error_on, 0.7 * r$error_off)
  expect_identical(r$advice, "use the network")
  expect_equal(nrow(attr(r, "rounds")), 2L)
  expect_identical(run(), r)
  g$d$few <- NA_real_
  g$d$few[1:8] <- stats::rnorm(8)
  expect_message(suppressWarnings(compare_network(g$d[c("a", "few")], g$tree, times = 1L, epochs = 20L, verbose = FALSE)), "Not compared.*few")
  expect_output(print(r), "Turn the network on \\(gnn = TRUE\\) for: a")
})
