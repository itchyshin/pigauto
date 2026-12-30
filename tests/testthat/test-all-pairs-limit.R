test_that("steps that need all pairs of species stop before they take the memory; the default needs none", {
  withr::local_options(pigauto.max_all_pairs = 50L)
  set.seed(1)
  tree <- ape::rcoal(60); tree$tip.label <- paste0("s", 1:60)
  d <- data.frame(a = rnorm(60), b = rnorm(60), row.names = tree$tip.label)
  d$a[1:10] <- NA; d$b[8:20] <- NA
  fill <- suppressMessages(suppressWarnings(impute(d, tree, verbose = FALSE)))
  expect_false(anyNA(fill$completed))
  mi <- suppressMessages(suppressWarnings(multi_impute(d, tree, m = 2L, verbose = FALSE)))
  expect_length(mi$datasets, 2L)
  expect_error(build_phylo_graph(tree), "all pairs of 60 species")
  # (nor does the older model for numbers)
  old <- suppressMessages(suppressWarnings(impute(d, tree, trait_model = "older", verbose = FALSE)))
  expect_false(anyNA(old$completed))
  expect_error(suppressMessages(suppressWarnings(
    impute(d, tree, network = "legacy", gnn = TRUE, verbose = FALSE))), "all pairs of 60 species")
})

test_that("no distance table is made before the stop, whatever needs it", {
  set.seed(2)
  tree <- ape::rcoal(60); tree$tip.label <- paste0("s", 1:60)
  d <- data.frame(a = rnorm(60), b = factor(sample(c("n", "y"), 60, TRUE)), row.names = tree$tip.label)
  d$a[1:10] <- NA; d$b[8:20] <- NA
  quiet <- function(e) suppressMessages(suppressWarnings(e))
  fill <- quiet(impute(d, tree, verbose = FALSE, log_transform = FALSE))
  withr::local_options(pigauto.max_all_pairs = 50L)
  made <- 0L
  real <- ape::cophenetic.phylo
  testthat::local_mocked_bindings(cophenetic.phylo = function(x) { made <<- made + 1L; real(x) }, .package = "ape")
  stops <- function(e) expect_error(quiet(e), "all pairs of 60 species")
  one <- d; one$b[!is.na(one$b)] <- "y"
  stops(impute(one["b"], tree, verbose = FALSE))                               # one class, no other trait
  p <- matrix(rexp(180), 60); p <- p / rowSums(p); colnames(p) <- c("p1", "p2", "p3")
  whole <- cbind(d, p); whole[30:35, 3:5] <- NA                                # a composition is in the joint model: no table
  expect_no_error(quiet(impute(whole, tree, multi_proportion_groups = list(p = colnames(p)), verbose = FALSE)))
  expect_no_error(quiet(suggest_next_observation(fill)))                       # scored along the tree: no table
  older <- fill; older$fit$baseline_full$joint_model <- "fallback"             # the older formulas
  stops(suggest_next_observation(older, types = "binary"))
  stops(far_from_relatives(fill))
  expect_identical(made, 0L)
})

test_that("only one function makes distances between all species", {
  ns <- asNamespace("pigauto")
  uses <- Filter(function(f) is.function(get(f, ns)) && any(c("cophenetic", "cophenetic.phylo") %in% all.names(body(get(f, ns)))), ls(ns, all.names = TRUE))
  expect_identical(uses, ".all_pairs_distance")
})

test_that("only one function makes the shared branch lengths of all species", {
  ns <- asNamespace("pigauto")
  uses <- Filter(function(f) is.function(get(f, ns)) && "vcv" %in% all.names(body(get(f, ns))), ls(ns, all.names = TRUE))
  expect_identical(uses, "phylo_cor_matrix")
})

test_that("a trait with two different values is filled by the older model without a table", {
  set.seed(3)
  tree <- ape::rcoal(60); tree$tip.label <- paste0("s", 1:60)
  d <- data.frame(a = rnorm(60), b = NA_real_, row.names = tree$tip.label)
  d$a[1:10] <- NA; d$b[c(4, 20)] <- c(1, 3)
  withr::local_options(pigauto.max_all_pairs = 50L)
  r <- suppressMessages(suppressWarnings(impute(d, tree, trait_model = "older", verbose = FALSE)))
  expect_false(anyNA(r$completed))
})

test_that("functions that look at a finished result name themselves and give no advice on the model", {
  set.seed(1); tree <- ape::rcoal(40)
  withr::local_options(pigauto.max_all_pairs = 30L)
  said <- tryCatch(.all_pairs_distance(tree, "far_from_relatives()"), error = conditionMessage)
  expect_match(said, "^far_from_relatives\\(\\) needs a table of all pairs of 40 species")
  expect_match(said, "filled values do not depend on it"); expect_no_match(said, "gnn|composition")
})
