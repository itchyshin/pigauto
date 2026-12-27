# Input checks: read_traits(), read_tree(), preprocess_traits(), the graph cache,
# make_missing_splits(), suggest_next_observation() and the GBIF pull.

test_that("ordered_cols from a CSV file orders numbers as numbers", {
  f <- tempfile(fileext = ".csv")
  write.csv(data.frame(species = paste0("s", 1:12), score = 1:12,
                       code = c("b", "a", "c")), f, row.names = FALSE)
  out <- read_traits(f, ordered_cols = c("score", "code"))
  expect_identical(levels(out$score), as.character(1:12))
  expect_identical(levels(out$code), c("a", "b", "c"))
  # text with a blank, decimals and labels such as 01
  write.csv(data.frame(species = c("a", "b", "c", "d"),
                       score = c("10", "02", "", "1.5")), f, row.names = FALSE)
  out <- suppressWarnings(read_traits(f, ordered_cols = "score",
                                      na.strings = c("", "NA")))
  expect_identical(levels(out$score), c("1.5", "02", "10"))
  # a factor keeps its order
  df <- data.frame(species = c("a", "b"),
                   x = factor(c("10", "2"), levels = c("10", "2")))
  expect_identical(levels(read_traits(df, ordered_cols = "x")$x), c("10", "2"))
})

test_that("make_missing_splits() stops on mechanism_args it does not use", {
  X <- matrix(rnorm(40), 20)
  expect_error(make_missing_splits(X, mechanism = "MNAR",
                                   mechanism_args = list(betta = 3)),
               "betta.*Allowed: beta")
  expect_error(make_missing_splits(X, mechanism = "MAR_trait",
                                   mechanism_args = list(driver = 2, beta = 1)),
               "driver.*Allowed: driver_col, beta")
  expect_error(make_missing_splits(X, mechanism_args = list(beta = 1)),
               "takes no arguments")
  expect_error(make_missing_splits(X, mechanism = "MNAR",
                                   mechanism_args = list(3)), "unnamed")
  expect_length(make_missing_splits(X, mechanism = "MNAR",
                                    mechanism_args = list(beta = 1))$val_idx, 2L)
})

test_that("preprocess_traits() says when log_cols names a trait it cannot log", {
  set.seed(1)
  tree <- ape::rtree(10)
  df <- data.frame(n = 1:10, z = exp(rnorm(10)) + 0.5, row.names = tree$tip.label)
  expect_warning(suppressMessages(preprocess_traits(df, tree, log_cols = "n")),
                 "log_cols.*no effect on: n")
  expect_no_warning(suppressMessages(preprocess_traits(df, tree, log_cols = "z")))
})

test_that("preprocess_traits() stops on repeated tree tip labels", {
  set.seed(1)
  tree <- ape::rtree(6)
  tree$tip.label <- c("a", "a", "b", "c", "d", "e")
  one <- data.frame(x = rnorm(5), row.names = c("a", "b", "c", "d", "e"))
  expect_error(preprocess_traits(one, tree), "tip labels must be unique.*a")
  many <- data.frame(species = rep(c("a", "b", "c", "d", "e"), each = 2),
                     x = rnorm(10))
  expect_error(preprocess_traits(many, tree, species_col = "species"),
               "tip labels must be unique")
})

test_that("read_tree() reports why a Newick file cannot be read", {
  f <- tempfile(fileext = ".tre")
  writeLines("((a,b),c));", f)
  newick <- tryCatch(ape::read.tree(f), error = conditionMessage)
  msg <- tryCatch(read_tree(f), error = conditionMessage)
  expect_match(msg, "Could not read tree file as Newick or NEXUS")
  expect_match(msg, newick, fixed = TRUE)
  for (text in list("hello", character(0))) {
    writeLines(text, f)
    msg <- tryCatch(suppressWarnings(read_tree(f)), error = conditionMessage)
    expect_match(msg, "Could not read tree file")
    expect_no_match(msg, "argument of length 0")
  }
})

test_that("build_phylo_graph() does not reuse a cache of another tip order", {
  set.seed(1)
  tree <- ape::rtree(12)
  cache <- tempfile(fileext = ".rds")
  build_phylo_graph(tree, k_eigen = 3, cache_path = cache)
  expect_no_message(build_phylo_graph(tree, k_eigen = 3, cache_path = cache))
  turned <- tree
  turned$tip.label <- tree$tip.label[12:1]
  turned$edge[turned$edge[, 2] <= 12, 2] <- 13L - turned$edge[turned$edge[, 2] <= 12, 2]
  expect_message(g <- build_phylo_graph(turned, k_eigen = 3, cache_path = cache),
                 "another tip order")
  fresh <- build_phylo_graph(turned, k_eigen = 3)
  expect_identical(rownames(g$D), turned$tip.label)
  expect_equal(g$adj, fresh$adj)
  expect_message(g <- build_phylo_graph(turned, k_eigen = 3, sigma_mult = 2,
                                        cache_path = cache), "another sigma_mult")
  expect_equal(g$adj, build_phylo_graph(turned, k_eigen = 3, sigma_mult = 2)$adj)
})

test_that("suggest_next_observation() leaves out tree tips with no row", {
  set.seed(3)
  tree <- ape::rcoal(30)
  here <- tree$tip.label[1:14]
  df <- data.frame(
    x = rnorm(14),
    b = factor(rep(c("n", "y"), 7)),
    k = factor(rep(c("p", "q", "r", "p", "q", "r", "p"), 2)),
    z = as.integer(rep(c(0, 3, 0, 5, 2, 0, 7), 2)),
    u = runif(14, 0.2, 0.4), v = runif(14, 0.2, 0.4),
    row.names = here)
  df$w <- 1 - df$u - df$v
  df[2, c("x", "b", "k", "z", "u", "v", "w")] <- NA
  df$x[5] <- NA
  pd <- suppressMessages(preprocess_traits(
    df, tree, trait_types = c(z = "zi_count"),
    multi_proportion_groups = list(comp = c("u", "v", "w"))))
  res <- structure(list(data = pd, tree = tree,
                        fit = list(graph = list(R_phy = cov2cor(ape::vcv(tree))))),
                   class = "pigauto_result")
  cells <- suggest_next_observation(res, top_n = 1000)
  expect_setequal(cells$species, here[c(2, 5)])
  expect_identical(nrow(cells), 6L)
  sp <- suggest_next_observation(res, top_n = 1000, by = "species")
  expect_setequal(sp$species, here[c(2, 5)])
  one <- suppressMessages(
    suggest_next_observation(res, top_n = 1000, method = "one_at_a_time"))
  expect_setequal(one$species, here[c(2, 5)])

  # the scores are those of the tree cut to the species in the table
  R <- cov2cor(ape::vcv(tree))
  y <- pd$X_scaled[, "x"]
  keep <- tree$tip.label %in% here
  full <- pigauto:::bm_variance_reduction(y, R[pd$species_names, pd$species_names],
                                          target = keep)
  cut <- pigauto:::bm_variance_reduction(y[keep], R[here, here][pd$species_names[keep],
                                                               pd$species_names[keep]])
  expect_equal(unname(full), unname(cut))

  # a tip given a row with no values is a candidate again
  more <- df[c(seq_len(14), NA), ]
  rownames(more) <- c(here, tree$tip.label[20])
  pd2 <- suppressMessages(preprocess_traits(
    more, tree, trait_types = c(z = "zi_count"),
    multi_proportion_groups = list(comp = c("u", "v", "w"))))
  res$data <- pd2
  expect_true(tree$tip.label[20] %in%
                suggest_next_observation(res, top_n = 1000)$species)
})

test_that("GBIF pull: no records or an empty later page are not failures", {
  skip_if_not_installed("rgbif")
  calls <- integer(0)
  testthat::local_mocked_bindings(
    name_backbone = function(...) list(usageKey = 1L, matchType = "EXACT"),
    # rgbif gives data = NULL when a request finds nothing
    occ_search = function(..., start) {
      calls <<- c(calls, start)
      list(meta = list(), data = if (start == 0L && records > 0L) {
        data.frame(decimalLatitude = rep(10, records),
                   decimalLongitude = rep(20, records))
      })
    },
    .package = "rgbif")
  pull <- function() {
    pull_gbif_centroids("A b", sleep_ms = 0L, verbose = FALSE)
  }
  records <- 0L
  expect_identical(pull()$n_occurrences, 0L)
  records <- 50L
  calls <- integer(0)
  out <- pull()
  expect_identical(out$n_occurrences, 50L)
  expect_identical(out$centroid_lat, 10)
  expect_identical(calls, c(0L, 300L))   # the second page is empty
  records <- 300L
  calls <- integer(0)
  expect_identical(pull()$n_occurrences, 300L)
  expect_identical(calls, c(0L, 300L))
})
