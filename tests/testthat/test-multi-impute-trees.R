skip_if_no_libtorch()

# P1-11: multi_impute_trees() now accepts draws_method = c("mc_dropout",
# "conformal") (default "mc_dropout", back compat). Tests use tiny trees,
# epochs = 5L, m_per_tree = 2L, T = 2 to keep runtime low.

# ---- Helpers ----------------------------------------------------------------

make_trees_test_data <- function(n = 40L, miss_frac = 0.15, seed = 321L) {
  set.seed(seed)
  tree1 <- ape::rtree(n)
  tree2 <- ape::rtree(n)
  sp    <- tree1$tip.label
  df <- data.frame(
    row.names = sp,
    tr1 = abs(stats::rnorm(n)) + 0.5,
    tr2 = abs(stats::rnorm(n)) + 0.5
  )
  n_cells   <- n * 2L
  n_missing <- max(1L, round(n_cells * miss_frac))
  idx <- sample.int(n_cells, n_missing)
  m   <- as.matrix(df)
  m[idx] <- NA
  df <- as.data.frame(m)
  rownames(df) <- sp

  trees <- list(tree1, tree2)
  class(trees) <- "multiPhylo"
  list(trees = trees, df = df)
}

quick_mit <- function(draws_method = "mc_dropout", share_gnn = TRUE,
                      m_per_tree = 2L, seed = 5L) {
  td <- make_trees_test_data(seed = seed)
  mi <- multi_impute_trees(
    traits       = td$df,
    trees        = td$trees,
    m_per_tree   = m_per_tree,
    draws_method = draws_method,
    share_gnn    = share_gnn,
    epochs       = 5L,
    missing_frac = 0.25,
    verbose      = FALSE,
    seed         = seed
  )
  list(mi = mi, td = td)
}

# ---- 1. draws_method = "mc_dropout" (the default until 0.13.0) -------------

test_that("draws_method = 'mc_dropout' gives predictions on each tree", {
  setup <- quick_mit(seed = 11L)
  mi <- setup$mi

  expect_s3_class(mi, "pigauto_mi_trees")
  expect_identical(mi$draws_method, "mc_dropout")
  expect_equal(mi$m, 4L)
  expect_equal(mi$n_trees, 2L)
  expect_equal(mi$m_per_tree, 2L)
  expect_equal(length(mi$datasets), 4L)
  for (d in mi$datasets) {
    expect_equal(dim(d), dim(setup$td$df))
  }
})

# ---- 2. draws_method = "conformal" (share_gnn = TRUE, the default path) ----

test_that("draws_method = 'conformal' returns m datasets per tree, correct shape, non-identical draws (share_gnn = TRUE)", {
  setup <- quick_mit(draws_method = "conformal", share_gnn = TRUE, seed = 12L)
  mi <- setup$mi
  td <- setup$td

  expect_s3_class(mi, "pigauto_mi_trees")
  expect_identical(mi$draws_method, "conformal")
  expect_equal(mi$m, 4L)
  expect_equal(length(mi$datasets), 4L)
  for (d in mi$datasets) {
    expect_equal(dim(d), dim(td$df))
    expect_named(d, names(td$df))
  }
  expect_equal(mi$tree_index, c(1L, 1L, 2L, 2L))

  # Non-identical draws within the same tree (k=1 vs k=2 for tree 1).
  d1 <- mi$datasets[[1]]
  d2 <- mi$datasets[[2]]
  imputed_rows <- which(is.na(td$df$tr1))
  expect_gt(length(imputed_rows), 0L)
  expect_false(isTRUE(all.equal(
    d1$tr1[imputed_rows], d2$tr1[imputed_rows]
  )))

  # Observed cells preserved identically across all draws.
  obs_rows <- which(!is.na(td$df$tr1))
  expect_equal(d1$tr1[obs_rows], td$df$tr1[obs_rows])
  expect_equal(d2$tr1[obs_rows], td$df$tr1[obs_rows])
})

# ---- 3. draws_method = "conformal" (share_gnn = FALSE, per-tree impute()) --

test_that("draws_method = 'conformal' returns m datasets per tree, correct shape, non-identical draws (share_gnn = FALSE)", {
  setup <- quick_mit(draws_method = "conformal", share_gnn = FALSE, seed = 13L)
  mi <- setup$mi
  td <- setup$td

  expect_s3_class(mi, "pigauto_mi_trees")
  expect_identical(mi$draws_method, "conformal")
  expect_equal(mi$m, 4L)
  expect_equal(length(mi$datasets), 4L)
  for (d in mi$datasets) {
    expect_equal(dim(d), dim(td$df))
  }

  d1 <- mi$datasets[[1]]
  d2 <- mi$datasets[[2]]
  imputed_rows <- which(is.na(td$df$tr1))
  expect_gt(length(imputed_rows), 0L)
  expect_false(isTRUE(all.equal(
    d1$tr1[imputed_rows], d2$tr1[imputed_rows]
  )))
})

# ---- 4. print() reports the correct draws_method label ----------------------

test_that("print.pigauto_mi_trees reports the draws_method actually used", {
  setup <- quick_mit(draws_method = "conformal", share_gnn = TRUE, seed = 14L)
  out <- capture.output(print(setup$mi))
  expect_true(any(grepl("conformal method; trait-specific sampling", out, fixed = TRUE)))
  expect_true(any(grepl("2 dataset(s)", out, fixed = TRUE)))
  expect_true(any(grepl("Access datasets:", out, fixed = TRUE)))
})

test_that("shared-path progress text reflects whether the GNN is enabled", {
  td <- make_trees_test_data(n = 20L, miss_frac = 0.15, seed = 15L)
  out <- suppressWarnings(capture.output(multi_impute_trees(
      traits = td$df,
      trees = td$trees,
      m_per_tree = 1L,
      share_gnn = TRUE,
      gnn = FALSE,
      verbose = TRUE,
      seed = 15L, draws_method = "mc_dropout"
    )))

  expect_true(any(grepl("GNN disabled; fitting the reference-tree baseline only", out, fixed = TRUE)))
  expect_false(any(grepl("Training GNN once", out, fixed = TRUE)))
})

test_that("shared reference checks tip sets before fitting", {
  tree <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);")
  shrunk <- ape::drop.tip(tree, "d")
  traits <- data.frame(value = c(1, 2, NA, 4), row.names = tree$tip.label)

  expect_error(multi_impute_trees(traits, list(tree, shrunk), reference_tree = tree, draws_method = "mc_dropout"),
               "trees\\[\\[2\\]\\].*Missing tips include: d")
  expect_error(multi_impute_trees(traits, list(tree, tree), reference_tree = shrunk, draws_method = "mc_dropout"),
               "reference_tree.*Missing tips include: d")
})

test_that("shared reference predictions are invariant to tip numbering", {
  set.seed(178)
  tree <- ape::rtree(35)
  permutation <- rev(seq_along(tree$tip.label))
  reordered <- tree
  reordered$tip.label <- tree$tip.label[permutation]
  tip_edges <- reordered$edge[, 2L] <= length(permutation)
  reordered$edge[tip_edges, 2L] <- match(reordered$edge[tip_edges, 2L], permutation)

  traits <- data.frame(mass = rnorm(35), wing = rnorm(35), row.names = tree$tip.label)
  traits$mass[1:3] <- NA_real_
  traits <- traits[sample(rownames(traits)), ]
  fit <- suppressWarnings(multi_impute_trees(
    traits, list(tree, reordered), reference_tree = tree, share_gnn = TRUE,
    gnn = FALSE, log_transform = FALSE, missing_frac = 0, verbose = FALSE, seed = 5L, draws_method = "mc_dropout"
  ))
  expect_identical(rownames(fit$datasets[[2L]]), rownames(traits))
  expect_equal(fit$datasets[[1L]], fit$datasets[[2L]], tolerance = 1e-6)
})

# ---- The default: multi_impute() on each tree ------------------------------

test_that("the default is multi_impute() on each tree, and can be pooled with the tree of each data set", {
  skip_if_not_installed("nlme")
  set.seed(5); n <- 40L; a <- ape::rcoal(n); b <- a; b$edge.length <- b$edge.length * runif(length(b$edge.length), 0.6, 1.4)
  b <- ape::rotate(b, n + 1L); trees <- list(a, b, a)
  z <- function() as.numeric(ape::rTraitCont(a)[a$tip.label])
  d <- data.frame(x = z(), k = factor(LETTERS[max.col(cbind(z(), z(), z()))]), yes = z() > 0, row.names = a$tip.label)
  d$y <- 0.5 * d$x + z(); whole <- d
  for (v in names(d)) d[[v]][sample(n, 8L)] <- NA
  quiet <- function(e) suppressWarnings(suppressMessages(e))
  mi <- quiet(multi_impute_trees(d, trees, m_per_tree = 1L, log_transform = FALSE, seed = 4L, verbose = FALSE))
  expect_identical(mi$draws_method, "joint"); expect_identical(mi$tree_index, 1:3); expect_length(mi$datasets, 3L)
  # tree 2: the same as multi_impute() on that tree
  one <- quiet(multi_impute(d, b, m = 2L, log_transform = FALSE, seed = 5L, verbose = FALSE))
  expect_equal(mi$datasets[[2L]], one$datasets[[1L]])
  for (q in c(mi$datasets, list(mi$pooled_point))) {
    expect_false(anyNA(q)); expect_identical(q[!is.na(d$x), "x"], d$x[!is.na(d$x)]); expect_identical(levels(q$k), levels(d$k)); expect_type(q$yes, "logical")
  }
  used <- list()
  fits <- with_imputations(mi, function(d, tree) { used <<- c(used, list(tree)); lm(y ~ x, d) }, .progress = FALSE)
  expect_identical(used, trees)
  p <- pool_mi(fits)
  expect_true(all(is.finite(p$std.error))); expect_identical(attr(p, "tree_index"), 1:3); expect_identical(attr(p, "n_trees"), 3L)
  # (a tree given by the user stays, and a function without the argument gets none)
  with_imputations(mi, function(d, tree) { expect_identical(tree, "mine"); lm(y ~ x, d) }, tree = "mine", .progress = FALSE)
  expect_s3_class(with_imputations(mi, function(d) lm(y ~ x, d), .progress = FALSE), "pigauto_mi_fits")
  expect_output(print(mi), "one joint model on each tree")
  expect_message(suppressWarnings(multi_impute_trees(d, trees[1:2], m_per_tree = 1L, share_gnn = TRUE, log_transform = FALSE, seed = 4L, verbose = FALSE)),
                 "Not used with draws_method = \"joint\".*share_gnn")
  # predictions on each tree still cannot be pooled
  old <- quiet(multi_impute_trees(d, trees[1:2], draws_method = "mc_dropout", share_gnn = FALSE, log_transform = FALSE, seed = 4L, verbose = FALSE))
  expect_error(with_imputations(old, function(d) lm(y ~ x, d)), "cannot be pooled")
})

test_that("50 data sets are the default: 50 trees of a longer sample, or several data sets for each of a few trees", {
  set.seed(1); tree <- ape::rcoal(12L); d <- data.frame(x = rnorm(12L), y = rnorm(12L), row.names = tree$tip.label); d$x[1:3] <- NA
  got <- NULL
  local_mocked_bindings(.run_joint_trees = function(args, trees, m_per_tree, ...) got <<- c(length(trees), m_per_tree, trees[[1L]]$no, trees[[length(trees)]]$no))
  many <- lapply(1:200, function(i) { tree$no <- i; tree })
  expect_message(multi_impute_trees(d, many), "Used 50 of the 200 trees"); expect_equal(got, c(50, 1, 1, 200))
  suppressMessages(multi_impute_trees(d, many, n_trees = 120L)); expect_equal(got[1:2], c(120, 1))
  expect_message(multi_impute_trees(d, many[1:3]), "Only 3 trees"); expect_equal(got[1:2], c(3, 17))
  suppressMessages(multi_impute_trees(d, many[1:3], m_per_tree = 2L)); expect_equal(got[1:2], c(3, 2))
  expect_error(suppressMessages(multi_impute_trees(d, many, n_trees = 1L)), "2 or more")
})

test_that("a tree without the species that have gaps keeps the gaps, and what the fits say is passed on", {
  set.seed(8); tree <- ape::rcoal(20L); d <- data.frame(x = rnorm(20L), y = rnorm(20L), row.names = tree$tip.label)
  d$x[1L] <- NA; small <- ape::drop.tip(tree, rownames(d)[1L]); quiet <- function(e) suppressWarnings(suppressMessages(e))
  expect_message(suppressWarnings(mi <- multi_impute_trees(d, list(small, tree), m_per_tree = 2L, log_transform = FALSE, seed = 1L, verbose = FALSE)),
                 "not in tree 1, so the gaps stay in the data sets of that tree")
  expect_identical(mi$tree_index, c(1L, 1L, 2L, 2L)); expect_equal(mi$datasets[[1L]], d); expect_false(anyNA(mi$datasets[[3L]]))
  expect_equal(mi$pooled_point$x[1L], mean(c(mi$datasets[[3L]]$x[1L], mi$datasets[[4L]]$x[1L])))
  expect_error(quiet(multi_impute_trees(d, list(small, small), verbose = FALSE)), "no missing cells")
  # one fit that did not converge (its draws settled), and one that does not say whether its draws are good
  real <- multi_impute; t <- 0L
  local_mocked_bindings(multi_impute = function(...) { t <<- t + 1L; r <- real(...); r$posterior$row_model <- list(1); r$posterior$converged <- t != 2L
                                                       r$posterior$sampling$ok <- if (t == 3L) NA else TRUE; r })
  mi <- quiet(multi_impute_trees(d, list(tree, tree, tree), m_per_tree = 1L, log_transform = FALSE, seed = 1L, verbose = FALSE))
  expect_false(mi$posterior$converged); expect_true(is.na(mi$posterior$sampling$ok)); expect_identical(mi$posterior$not_converged, 2L)
  expect_length(mi$posterior$bad_trees, 0L); expect_output(print(mi), "best fit did not fully converge on tree 2")
})

test_that("pool_mi() counts the trees whose fits are left", {
  set.seed(9); tree <- ape::rcoal(20L); d <- data.frame(x = rnorm(20L), y = rnorm(20L), row.names = tree$tip.label); d$x[1:4] <- NA
  mi <- suppressWarnings(suppressMessages(multi_impute_trees(d, list(tree, tree, tree), m_per_tree = 2L, log_transform = FALSE, seed = 1L, verbose = FALSE)))
  drop <- function(bad) { i <- 0L; fits <- suppressWarnings(with_imputations(mi, function(d) { i <<- i + 1L; if (i %in% bad) stop("no"); lm(y ~ x, d) }, .progress = FALSE)); pool_mi(fits) }
  p <- suppressWarnings(drop(3:4)); expect_identical(attr(p, "tree_index"), c(1L, 1L, 3L, 3L)); expect_identical(attr(p, "n_trees"), 2L); expect_identical(attr(p, "m_per_tree"), 2L)
  expect_warning(expect_warning(p <- drop(3L), "Dropping 1 fit"), "do not count equally"); expect_identical(attr(p, "m_per_tree"), NA_integer_)
})
