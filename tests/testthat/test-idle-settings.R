fresh <- function() {
  said <- getFromNamespace(".said", "pigauto")
  rm(list = ls(said, all.names = TRUE), envir = said)
}

idle_data <- function() {
  set.seed(1)
  tree <- ape::rcoal(30)
  df <- data.frame(a = as.numeric(ape::rTraitCont(tree)), b = stats::rnorm(30), row.names = tree$tip.label)
  df$a[1:4] <- NA
  list(tree = tree, df = df, data = preprocess_traits(df, tree))
}

test_that("a name in predict_route that is no trait is ignored", {
  fresh()
  d <- idle_data()
  expect_warning(fit <- fit_baseline(d$data, d$tree, predict_route = c(zzz = "per_column")), "zzz")
  expect_equal(fit$mu, fit_baseline(d$data, d$tree)$mu)
})

test_that("settings of fit_baseline() and fit_pigauto() without an effect give one warning", {
  fresh()
  d <- idle_data()
  expect_warning(fit_baseline(d$data, d$tree, model = "OU"), "Brownian", class = "deprecatedWarning")
  expect_no_warning(fit_baseline(d$data, d$tree, model = "OU"))
  expect_warning(fit_pigauto(d$data, d$tree, em_offdiag = TRUE, verbose = FALSE), "em_iterations",
                 class = "deprecatedWarning")
})

test_that("settings of the older network give one warning with the present one", {
  skip_if_not_installed("torch")
  skip_if_not(torch::torch_is_installed())
  fresh()
  d <- idle_data()
  run <- function(...) {
    warned <- character()
    withCallingHandlers(
      impute(d$df, d$tree, gnn = TRUE, epochs = 2L, verbose = FALSE, seed = 1, ...),
      deprecatedWarning = function(w) {
        warned <<- c(warned, conditionMessage(w))
        invokeRestart("muffleWarning")
      }, warning = function(w) invokeRestart("muffleWarning"))
    warned
  }
  expect_length(run(), 0L)
  said <- run(refine_steps = 2L)      # (stored: expect_match() evaluates its argument twice)
  expect_match(said, "`refine_steps` is deprecated.*It has no effect")
  expect_length(run(patience = 3L), 0L)
})
