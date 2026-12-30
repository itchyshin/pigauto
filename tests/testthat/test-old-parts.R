# Parts that go in the next version: each gives one warning of one form in a session,
# and none without being asked for.

new_session <- function(env = parent.frame()) {
  said <- getFromNamespace(".said", "pigauto")
  before <- mget(ls(said), envir = said)
  rm(list = ls(said), envir = said)
  withr::defer(list2env(before, envir = said), envir = env)
}
old_warnings <- function(expr) {
  got <- character()
  withCallingHandlers(expr,
    deprecatedWarning = function(w) {
      got <<- c(got, conditionMessage(w))
      invokeRestart("muffleWarning")
    },
    warning = function(w) invokeRestart("muffleWarning"),
    message = function(m) invokeRestart("muffleMessage"))
  got
}
old_data <- function(n = 30L) {
  set.seed(5)
  tree <- ape::rcoal(n)
  x <- as.numeric(ape::rTraitCont(tree))
  df <- data.frame(a = x, b = x + stats::rnorm(n, sd = 0.5), row.names = tree$tip.label)
  df$a[1:4] <- NA
  list(tree = tree, df = df, pd = preprocess_traits(df, tree, log_transform = FALSE),
       trees = list(tree, ape::rcoal(n, tip.label = tree$tip.label)))
}
common <- " is deprecated and will be removed in the next version\\. Use .+\\."

test_that("each old part warns once, in the common form", {
  d <- old_data()
  imp <- function(...) impute(d$df, d$tree, seed = 1, verbose = FALSE, ...)
  mi <- function(...) multi_impute(d$df, d$tree, m = 2L, seed = 1, verbose = FALSE, ...)
  mit <- function(...) multi_impute_trees(d$df, d$trees, seed = 1, verbose = FALSE, ...)
  fit <- imp()$fit
  items <- list(
    "plot_history_gg()" = function() try(plot_history_gg(fit), silent = TRUE),   # (no network: no history)
    "mask_missing()" = function() mask_missing(matrix(c(1, NA), 1)),
    "simulate_non_bm()" = function() simulate_non_bm(d$tree, n_traits = 2, scenario = "OU", seed = 1),
    "simulate_benchmark()" = function() simulate_benchmark(n_species = 20L, n_traits = 2L, scenarios = "BM",
                                                          n_reps = 1L, seed = 1, gnn = FALSE, verbose = FALSE),
    "compare_methods()" = function() compare_methods(d$pd, d$tree, seeds = 1L, gnn = FALSE, verbose = FALSE),
    "multi_impute_analysis()" = function() {
      a <- data.frame(y = stats::rnorm(30), x = c(NA, stats::rnorm(29)))
      multi_impute_analysis(a, y ~ x, missing = "x", model = "lm", m = 2L, seed = 1)
    },
    "build_phylo_graph()" = function() build_phylo_graph(d$tree, k_eigen = 4),
    "`n_imputations` above 1" = function() imp(n_imputations = 2L),
    "`n_imputations` above 1" = function() predict(fit, n_imputations = 2L),
    "`pool_method`" = function() imp(pool_method = "mean"),
    "`match_observed`" = function() imp(match_observed = "pmm"),
    "`pmm_K`" = function() predict(fit, pmm_K = 3L),
    "`safety_floor = TRUE`" = function() imp(safety_floor = TRUE),
    "`safety_floor = TRUE`" = function() fit_pigauto(d$pd, d$tree, safety_floor = TRUE, verbose = FALSE),
    "`phylo_signal_gate`" = function() imp(phylo_signal_gate = TRUE),
    "`phylo_signal_threshold`" = function() imp(phylo_signal_threshold = 0.3),
    "`phylo_signal_method`" = function() fit_pigauto(d$pd, d$tree, phylo_signal_method = "blomberg_k",
                                                     verbose = FALSE),
    "`draws_method = \"mc_dropout\"`" = function() mi(draws_method = "mc_dropout"),
    "`draws_method = \"mc_dropout\"`" = function() mit(draws_method = "mc_dropout"),
    "`draws_method = \"conformal\"`" = function() mi(draws_method = "conformal"),
    "`draws_method = \"conformal\"`" = function() mit(draws_method = "conformal"),
    "`missing_frac` in multi_impute() and multi_impute_trees()" = function() mi(missing_frac = 0.2),
    "`epochs` in multi_impute() and multi_impute_trees()" = function() mit(epochs = 3L),
    "`share_gnn` in multi_impute() and multi_impute_trees()" = function() mit(share_gnn = FALSE),
    "`reference_tree` in multi_impute() and multi_impute_trees()" = function() mit(reference_tree = d$tree)
  )
  for (i in seq_along(items)) {
    local({
      new_session()
      what <- names(items)[i]
      first <- old_warnings(items[[i]]())
      mine <- first[startsWith(first, paste0(what, " is deprecated"))]
      expect_length(mine, 1L)
      expect_true(all(grepl(common, first)), label = paste(what, "has the common form"))
      expect_length(old_warnings(items[[i]]()), 0L)
    })
  }
})

test_that("a setting that impute() passes on is reported once, and pigauto's own use not at all", {
  d <- old_data()
  new_session()
  got <- old_warnings(impute(d$df, d$tree, safety_floor = TRUE, n_imputations = 2L, seed = 1, verbose = FALSE))
  expect_length(got, 2L)
  new_session()
  # these draws call impute() with several imputations themselves
  for (got in list(old_warnings(multi_impute(d$df, d$tree, m = 2L, draws_method = "mc_dropout", verbose = FALSE)),
                   old_warnings(multi_impute_trees(d$df, d$trees, m_per_tree = 2L,
                                                   draws_method = "mc_dropout", verbose = FALSE)))) {
    expect_false(any(grepl("n_imputations", got)))
  }
})

test_that("the defaults give no deprecation warning", {
  d <- old_data()
  new_session()
  expect_length(old_warnings({
    res <- impute(d$df, d$tree, seed = 1, verbose = FALSE)
    predict(res$fit)
    fit_pigauto(d$pd, d$tree, verbose = FALSE, seed = 1)
    multi_impute(d$df, d$tree, m = 2L, seed = 1, verbose = FALSE)
    multi_impute_trees(d$df, d$trees, seed = 1, verbose = FALSE)
    cross_validate(d$pd, d$tree, k = 3L, seeds = 1L, verbose = FALSE)
  }), 0L)
})

test_that("the limits have the names interval_, and the old names are copies", {
  d <- old_data()
  cv <- cross_validate(d$pd, d$tree, k = 3L, seeds = 1L, verbose = FALSE)
  expect_s3_class(cv$interval_coverage, "data.frame")
  expect_identical(cv$conformal_coverage, cv$interval_coverage)
  mi <- suppressMessages(multi_impute(d$df, d$tree, m = 2L, draws_method = "mc_dropout", verbose = FALSE))
  expect_false(is.null(mi$interval_lower))
  expect_identical(mi$conformal_lower, mi$interval_lower)
  expect_identical(mi$conformal_upper, mi$interval_upper)
})

test_that("multi_impute() warns about old settings that its default draws do not use, once for each", {
  new_session(); d <- old_data()
  ask <- function(...) old_warnings(multi_impute(d$df, d$tree, m = 2, seed = 1, verbose = FALSE, ...))
  got <- ask(safety_floor = TRUE, pmm_K = 3L, conformal_method = "bootstrap", conformal_split_val = TRUE,
             interval_method = "conformal", network = "legacy")
  for (nm in c("safety_floor", "pmm_K", "conformal_method", "conformal_split_val", "interval_method", "network")) {
    expect_length(grep(paste0("^`", nm, ".*", common), got), 1L)
  }
  expect_length(ask(conformal_method = "bootstrap"), 0L)
  new_session()
  expect_length(ask(), 0L)
  expect_length(ask(interval_method = "auto", safety_floor = FALSE, pmm_K = NULL), 0L)
})
