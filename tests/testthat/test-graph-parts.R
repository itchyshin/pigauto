# The tables of all pairs of species: each is made only where something reads it,
# and leaving out the others changes no number.
quiet <- function(e) suppressMessages(suppressWarnings(e))

graph_data <- function(rows = 1L, n = 40L) {
  set.seed(4)
  tree <- ape::rtree(n); tree$tip.label <- paste0("s", seq_len(n))
  z <- drop(t(chol(ape::vcv(tree, corr = TRUE))) %*% stats::rnorm(n))
  sp <- rep(tree$tip.label, each = rows)
  d <- data.frame(sp = sp, a = rep(z, each = rows) + stats::rnorm(n * rows, 0, 0.3),
                  b = rep(-z, each = rows) + stats::rnorm(n * rows, 0, 0.5))
  d$a[sample(nrow(d), nrow(d) %/% 5)] <- NA; d$b[sample(nrow(d), nrow(d) %/% 5)] <- NA
  if (rows == 1L) {rownames(d) <- d$sp; d$sp <- NULL}
  pd <- quiet(preprocess_traits(d, tree, species_col = if (rows > 1L) "sp"))
  list(d = d, tree = tree, pd = pd,
       splits = make_missing_splits(pd$X_scaled, seed = 1, trait_map = pd$trait_map))
}
fit_of <- function(s, ...) quiet(fit_pigauto(s$pd, s$tree, splits = s$splits, gnn = TRUE, epochs = 6L,
                                             seed = 2, verbose = FALSE, ...))
parts <- function(fit) as.character(intersect(c("adj", "coords", "D", "D_sq", "R_phy"), names(fit$graph)))

test_that("the parts that each network needs", {
  need <- function(network, layers = 0L, conformal = "split", blocks = TRUE, drop = 0.1)
    .graph_needs(network, layers, conformal, blocks, drop)
  expect_null(need("columns"))
  expect_identical(need("columns", 1L), "D_sq")
  expect_identical(need("columns", conformal = "mondrian"), "D_sq")
  expect_identical(need("legacy", 2L), c("D_sq", "coords", "adj"))
  expect_identical(need("legacy", 2L, drop = 0), c("D_sq", "coords"))
  expect_identical(need("legacy", 2L, blocks = FALSE, drop = 0), c("D_sq", "coords", "adj"))
  expect_null(.graph_needs_early(list(), FALSE))
  expect_identical(.graph_needs_early(list(), TRUE), "D_sq")
  expect_identical(.graph_needs_early(list(network = "legacy"), FALSE), c("D_sq", "coords", "adj"))
  expect_identical(.graph_needs_early(list(netw = "legacy", 3), FALSE), c("D_sq", "coords", "adj"))
})

test_that("the parts are those of build_phylo_graph()", {
  s <- graph_data()
  whole <- build_phylo_graph(s$tree, k_eigen = 4L)
  for (p in c("adj", "coords", "D", "D_sq", "R_phy")) {
    expect_identical(.graph_parts(s$tree, p, 4L)[[p]], whole[[p]])
  }
  expect_null(.graph_parts(s$tree, character(0), 4L))
})

test_that("a graph that lost its adjacency gets it back with its own bandwidth", {
  s <- graph_data()
  whole <- build_phylo_graph(s$tree, k_eigen = 4L, sigma_mult = 1)
  back <- .network_graph(whole[c("coords", "D_sq", "n", "sigma")], s$tree, s$tree$tip.label, c("D_sq", "coords", "adj"), 4L)
  expect_equal(back$adj, whole$adj, tolerance = 1e-12)
  expect_equal(back$sigma, whole$sigma)
})

test_that("cross_validate() without a network takes a tree with few species", {
  set.seed(2); tree <- ape::rtree(8)
  d <- data.frame(a = stats::rnorm(8), b = stats::rnorm(8), row.names = tree$tip.label)
  r <- quiet(cross_validate(quiet(preprocess_traits(d, tree)), tree, k = 3L, seeds = 1L, verbose = FALSE))
  expect_s3_class(r, "pigauto_cv")
})

test_that("the column network without graph layers needs no table of all pairs", {
  skip_if_not_installed("torch"); skip_if_not(torch::torch_is_installed())
  s <- graph_data()
  withr::local_options(pigauto.max_all_pairs = 10L)
  r <- quiet(impute(s$d, s$tree, gnn = TRUE, epochs = 6L, seed = 1, verbose = FALSE))
  expect_false(anyNA(r$completed))
  expect_null(r$fit$graph)
  # The networks that need one stop before the first fit.
  stops <- function(...) expect_error(quiet(impute(s$d, s$tree, gnn = TRUE, epochs = 6L, verbose = FALSE, ...)), "all pairs of 40")
  testthat::local_mocked_bindings(.fit_baseline_dispatch = function(...) stop("a model was fitted"))
  stops(network = "legacy"); stops(n_gnn_layers = 1L); stops(conformal_method = "mondrian", interval_method = "conformal")
})

test_that("fits keep only what they read, and a whole graph that is supplied gives the same", {
  skip_if_not_installed("torch"); skip_if_not(torch::torch_is_installed())
  same <- function(s, kept, ...) {
    one <- fit_of(s, ..., k_eigen = 5L)
    two <- fit_of(s, ..., graph = build_phylo_graph(s$tree, k_eigen = 5L))
    expect_setequal(parts(one), kept); expect_setequal(parts(two), kept)
    expect_identical(predict(one)$imputed_latent, predict(two)$imputed_latent)
    # A fit saved by an earlier version holds all parts.
    old <- one
    old$graph <- c(build_phylo_graph(s$tree, k_eigen = 5L), one$graph["attention_unit"])
    old$graph <- old$graph[!vapply(old$graph, is.null, TRUE)]
    expect_identical(predict(one)$imputed_latent, predict(old)$imputed_latent)
  }
  one <- graph_data(); several <- graph_data(rows = 2L)
  same(one, character(0))
  same(one, "D_sq", n_gnn_layers = 1L)
  same(several, "D_sq")                               # adjacency, eigenvectors and R missing at once
  same(one, c("D_sq", "coords"), network = "legacy")
  same(several, c("D_sq", "coords"), network = "legacy")
  same(several, c("D_sq", "coords"), network = "legacy", edge_dropout = 0)
  same(one, c("D_sq", "coords", "adj"), network = "legacy", use_transformer_blocks = FALSE)
})

test_that("the older network reads the adjacency for the count of random numbers only", {
  skip_if_not_installed("torch"); skip_if_not(torch::torch_is_installed())
  s <- graph_data()
  whole <- build_phylo_graph(s$tree, k_eigen = 5L)
  other <- whole; other$adj[] <- stats::runif(length(other$adj))
  a <- predict(fit_of(s, network = "legacy", graph = whole))$imputed_latent
  expect_identical(predict(fit_of(s, network = "legacy", graph = other))$imputed_latent, a)
  # Without edge dropout no random numbers are drawn, so it can go altogether.
  none <- whole[c("coords", "D_sq", "n", "sigma")]
  expect_identical(predict(fit_of(s, network = "legacy", graph = none, edge_dropout = 0))$imputed_latent,
                   predict(fit_of(s, network = "legacy", graph = whole, edge_dropout = 0))$imputed_latent)
})

test_that("a graph of an early version, without squared distances, is used as it is", {
  skip_if_not_installed("torch"); skip_if_not(torch::torch_is_installed())
  s <- graph_data()
  early <- build_phylo_graph(s$tree, k_eigen = 5L)[c("adj", "coords", "n")]
  f <- fit_of(s, network = "legacy", graph = early)
  expect_setequal(parts(f), c("adj", "coords"))
  expect_false(anyNA(predict(f)$imputed_latent))
})

test_that("the older model makes distances only for label propagation, once for all its fits", {
  s <- graph_data()
  d <- s$d; d$k <- factor(ifelse(is.na(d$a), "u", ifelse(d$a > 0, "v", "w"))); d$k[c(3, 9, 21)] <- NA
  made <- 0L
  real <- .all_pairs_distance
  testthat::local_mocked_bindings(.all_pairs_distance = function(...) {made <<- made + 1L; real(...)})
  quiet(impute(s$d, s$tree, trait_model = "older", seed = 1, verbose = FALSE))
  expect_identical(made, 0L)
  # The late fallback: every class-by-class fit fails, and label propagation takes over.
  testthat::local_mocked_bindings(fit_ovr_categorical_fits = function(...) matrix(NA_real_, 40, 3))
  r <- quiet(impute(d, s$tree, trait_model = "older", seed = 1, verbose = FALSE))
  expect_identical(made, 1L)
  expect_false(anyNA(r$completed$k))
})
