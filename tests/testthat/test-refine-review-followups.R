# Follow-ups from the independent review of the 0.12.0.9000 fixes.

test_that("fit_pigauto() aligns the graph with the data when tree tips are reordered", {
  skip_if_no_libtorch()
  set.seed(31)
  tree <- ape::rcoal(34)
  tree2 <- ape::read.tree(text = ape::write.tree(
    ape::rotateConstr(tree, rev(tree$tip.label))))
  expect_false(identical(tree$tip.label, tree2$tip.label))
  x <- as.numeric(ape::rTraitCont(tree)[tree$tip.label])
  df <- data.frame(x = x, y = x + rnorm(34, sd = 0.2), row.names = tree$tip.label)
  df$x[1:5] <- NA
  pd <- preprocess_traits(df, tree)
  sp <- make_missing_splits(pd$X_scaled, seed = 1, trait_map = pd$trait_map)
  fit <- function(tr, graph = build_phylo_graph(tr, k_eigen = "auto")) suppressMessages(suppressWarnings(
    fit_pigauto(pd, tr, splits = sp, graph = graph, gnn = FALSE,
                verbose = FALSE, seed = 2)))
  a <- fit(tree)$graph
  own <- fit(tree2)$graph
  supplied <- fit(tree2, graph = build_phylo_graph(tree2, k_eigen = "auto"))$graph
  # A graph already in data order must stay as it is, whatever `tree` says.
  cache <- withr::local_tempfile(fileext = ".rds")
  build_phylo_graph(tree, k_eigen = "auto", cache_path = cache)
  from_data_tree <- fit(tree2, graph = build_phylo_graph(tree, k_eigen = "auto"))$graph
  from_cache <- fit(tree2, graph = build_phylo_graph(
    tree2, k_eigen = "auto", cache_path = cache))$graph
  for (g in list(own, supplied, from_data_tree, from_cache)) {
    expect_equal(unname(as.matrix(g$adj)), unname(as.matrix(a$adj)), tolerance = 1e-6)
    expect_equal(unname(as.matrix(g$D_sq)), unname(as.matrix(a$D_sq)), tolerance = 1e-6)
    expect_equal(unname(tcrossprod(as.matrix(g$coords))),
                 unname(tcrossprod(as.matrix(a$coords))), tolerance = 1e-5)
  }
  # The same holds when only the phylogenetic correlation still carries names.
  slim <- build_phylo_graph(tree, k_eigen = "auto")
  slim$D <- NULL
  slim$D_sq <- NULL
  expect_equal(unname(as.matrix(fit(tree2, graph = slim)$graph$adj)),
               unname(as.matrix(a$adj)), tolerance = 1e-6)
})

test_that("zi_count warns on the number of non-zero validation cells", {
  tm <- list(list(name = "z", type = "zi_count", latent_cols = 1:2,
                  mean = 0, sd = 1))
  n <- 32L
  truth <- cbind(as.numeric(seq_len(n) <= 9L), NA_real_)
  truth[seq_len(9L), 2L] <- seq(-1, 1, length.out = 9L)
  mu <- cbind(rep(0, n), rep(0, n))
  run <- function(truth) capture_warnings(pigauto:::calibrate_gates(
    trait_map = tm, mu_cal = mu, delta_cal = mu, X_truth_r = truth,
    val_mask_mat = matrix(TRUE, n, 2L), seed = 1L,
    gate_grid = seq(0, 0.8, by = 0.1), gate_cap = 0.8,
    latent_names = c("z_gate", "z_mag")))
  w <- run(truth)
  expect_true(any(grepl("cannot be guaranteed.*z \\(n=9\\)", w)))
  none <- truth; none[, 1L] <- 0; none[, 2L] <- NA
  expect_true(any(grepl("cannot be guaranteed.*z \\(n=0\\)", run(none))))
})

test_that("partly observed compositions are validated like complete ones", {
  set.seed(8)
  tree <- ape::rtree(30)
  P <- matrix(rgamma(90, 2), 30); P <- P / rowSums(P)
  df <- data.frame(a = P[, 1], b = P[, 2], c = P[, 3], row.names = tree$tip.label)
  prep <- function(d) preprocess_traits(d, tree,
    multi_proportion_groups = list(g = c("a", "b", "c")))
  ok <- df; ok$a[2] <- NA
  expect_no_error(prep(ok))
  pct <- ok; pct$b[2] <- 40; pct$c[2] <- 30
  expect_error(prep(pct), "more than 1")
  neg <- ok; neg$b[2] <- -0.2
  expect_error(prep(neg), "negative")
})
