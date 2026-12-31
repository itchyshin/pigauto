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
  h <- withr::with_seed(1, .hide_known(g$d, sp, g$tree, "cell", 0.2))
  expect_length(h$a, 10L)
  expect_length(h$f, 12L)
  expect_false(anyNA(g$d$a[h$a]))
  h <- withr::with_seed(1, .hide_known(g$d, sp, g$tree, "species", 0.2))
  expect_length(h$f, 12L)
  expect_setequal(h$a, setdiff(h$f, 1:10))
  h <- withr::with_seed(1, .hide_known(g$d, sp, g$tree, "clade", 0.2))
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
  expect_equal(.fill_error(y, y, num, y), 0)
  expect_equal(.fill_error(y * 10, y, num, y), 1)
  # The spread is that of all measured values, not of the few hidden ones, which can be close relatives.
  all <- c(1, 10, 100, 1000, 10000)
  expect_equal(.fill_error(y[1:2] * 10, y[1:2], num, all), log(10) / stats::sd(log(all)))
  # A zero among all values: no logs, although the values that were left allowed them.
  expect_equal(.fill_error(c(1, 2), c(0, 2), num, c(0, 2, 4)), sqrt(0.5) / 2)
  expect_equal(.fill_error(factor(c("a", "b")), factor(c("a", "a")), list(type = "binary"), factor(c("a", "b"))), 0.5)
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
  expect_output(print(r[c("trait", "change")]), "trait +change")
  expect_output(print(r[0, ]))
  r$change <- Inf
  expect_output(print(r), "worse")
})

test_that("rows outside the tree, a constant trait and a hidden negative value do not stop it", {
  skip_if_not_installed("torch")
  skip_if_not(torch::torch_is_installed())
  withr::local_options(pigauto.device = "cpu")
  g <- compare_data()
  extra <- g$d[1:10, ]; rownames(extra) <- paste0("extra", 1:10)
  d <- rbind(g$d, extra)
  h <- withr::with_seed(1, .hide_known(d, rownames(d), g$tree, "cell", 0.5))
  expect_false(any(unlist(h) > 60))
  d$same <- 5
  d$neg <- exp(d$a); d$neg[3] <- -0.5
  d$int <- as.integer(round(5 * exp(d$a / 2))); d$int[3] <- -1L
  d$rare <- c("b", rep("a", 69))
  r <- NULL
  expect_message(r <- suppressWarnings(compare_network(d, g$tree, times = 4L, epochs = 20L, share = 0.4, trait_types = c(rare = "binary"), verbose = FALSE)), "all values are the same.*same")
  expect_setequal(r$trait, c("a", "f", "neg", "int", "rare"))
  expect_true(all(is.finite(r$error_off)) && all(is.finite(r$error_on)))
  expect_false(attr(r, "other_model"))
})

test_that("species with number names are hidden too", {
  g <- compare_data()
  g$tree$tip.label <- sprintf("%.0f", 1e5 * 1:60)
  d <- data.frame(id = 1e5 * 1:60, a = g$d$a)
  expect_true("1e+05" %in% as.character(d$id))
  seen <- NULL
  testthat::local_mocked_bindings(.hide_known = function(traits, species, ...) { seen <<- species; stop("enough") })
  expect_error(compare_network(d, g$tree, species_col = "id", verbose = FALSE), "enough")
  expect_identical(seen, g$tree$tip.label)
})

test_that("the result says when gnn = TRUE also changes the model under the network", {
  skip_if_not_installed("torch")
  skip_if_not(torch::torch_is_installed())
  withr::local_options(pigauto.device = "cpu")
  g <- compare_data(40)
  d <- g$d[rep(1:40, each = 2), ]
  d <- data.frame(species = rep(rownames(g$d), each = 2), a = d$a + stats::rnorm(80, sd = 0.1), f = d$f)
  r <- suppressMessages(suppressWarnings(compare_network(d, g$tree, species_col = "species", times = 1L, epochs = 20L, verbose = FALSE)))
  expect_true(attr(r, "other_model"))
  expect_output(print(r), "also changes the model under the network")
  r <- suppressMessages(suppressWarnings(compare_network(d, g$tree, species_col = "species", times = 1L, epochs = 20L, trait_model = "older", verbose = FALSE)))
  expect_false(attr(r, "other_model"))
  r <- suppressMessages(suppressWarnings(compare_network(d[c("species", "a")], g$tree, species_col = "species", times = 1L, epochs = 20L, verbose = FALSE)))
  expect_false(attr(r, "other_model"))
})

test_that("a trait measured in one group only, and one without spread on the model's scale, are left out by name", {
  skip_if_not_installed("torch")
  skip_if_not(torch::torch_is_installed())
  withr::local_options(pigauto.device = "cpu")
  g <- compare_data()
  g$d$f <- NULL
  near <- ape::cophenetic.phylo(g$tree)[1, ]
  g$d$sparse <- NA_real_
  g$d[names(sort(near))[1:6], "sparse"] <- c(1.2, 2.3, 1.7, 0.4, 0.9, 2.8)
  g$d$p <- rep(c(0, 0.0005), c(40, 20))
  r <- NULL
  expect_message(r <- suppressWarnings(compare_network(g$d, g$tree, holdout = "clade", share = 0.4, times = 5L, epochs = 20L,
                                                       trait_types = c(p = "proportion"), verbose = FALSE)), "Not compared.*p")
  expect_true("a" %in% r$trait)
  expect_false("p" %in% r$trait)
  expect_true(all(is.finite(r$error_off)))
  expect_error(compare_network(g$d["a"], g$tree, share = 0.005, verbose = FALSE), "Nothing was hidden")
  names <- rownames(g$d); names[1:3] <- paste0("x", 1:3)
  d <- data.frame(id = names, a = g$d$a)
  expect_message(try(compare_network(d, g$tree, species_col = "id", share = 0.005), silent = TRUE), "3 of 60 rows have a species that is not in the tree")
})
