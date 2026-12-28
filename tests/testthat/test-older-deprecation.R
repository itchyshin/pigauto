# The older model is deprecated: one warning in a session when the user asks for it
# or for a setting that selects it, none when pigauto falls back to it.

fresh_warning <- function(env = parent.frame()) {
  said <- getFromNamespace(".said", "pigauto")
  rm(list = intersect("older_deprecated", ls(said)), envir = said)
  withr::defer(assign("older_deprecated", TRUE, envir = said), envir = env)
  withr::local_options(pigauto.joint_model = NULL, pigauto.mar_shift = NULL, .local_envir = env)
}
deprecations <- function(expr) {
  got <- character()
  notes <- character()
  value <- withCallingHandlers(expr,
    deprecatedWarning = function(w) {
      got <<- c(got, conditionMessage(w)); invokeRestart("muffleWarning")
    },
    warning = function(w) invokeRestart("muffleWarning"),
    message = function(m) {
      notes <<- c(notes, conditionMessage(m)); invokeRestart("muffleMessage")
    })
  list(value = value, w = got, m = notes)
}
dep_data <- function(n = 40L) {
  set.seed(11)
  tree <- ape::rcoal(n)
  x <- ape::rTraitCont(tree)
  d <- data.frame(a = x, b = x + stats::rnorm(n, sd = 0.5), row.names = tree$tip.label)
  d$b[1:6] <- NA
  list(tree = tree, d = d)
}

test_that("trait_model = \"older\" warns once in a session", {
  fresh_warning()
  g <- dep_data()
  r <- deprecations(impute(g$d, g$tree, trait_model = "older", seed = 1, verbose = FALSE))
  expect_length(r$w, 1L)
  expect_match(r$w, "trait_model = \"older\"", fixed = TRUE)
  expect_match(r$w, "removed in the next version")
  r <- deprecations(impute(g$d, g$tree, trait_model = "older", seed = 1, verbose = FALSE))
  expect_length(r$w, 0L)
})

test_that("a setting of the older model warns, and the first call says nothing else about it", {
  fresh_warning()
  g <- dep_data()
  r <- deprecations(impute(g$d, g$tree, lambda_mode = "fixed_1", seed = 1, verbose = FALSE))
  expect_length(r$w, 1L)
  expect_match(r$w, "lambda_mode = \"fixed_1\"", fixed = TRUE)
  expect_length(grep("setting of the older model", r$m), 0L)
  r <- deprecations(impute(g$d, g$tree, lambda_mode = "fixed_1", seed = 1, verbose = FALSE))
  expect_length(r$w, 0L)
  expect_length(grep("setting of the older model", r$m), 1L)
})

test_that("fit_baseline() warns for the options and for a setting", {
  g <- dep_data()
  pd <- preprocess_traits(g$d, g$tree)
  for (case in list(list(pigauto.joint_model = "shared"), list(pigauto.mar_shift = FALSE))) {
    local({
      fresh_warning()
      withr::local_options(case)
      r <- deprecations(fit_baseline(pd, g$tree))
      expect_length(r$w, 1L)
      expect_match(r$w, paste0("options(", names(case)), fixed = TRUE)
      expect_length(grep("mar_shift) is no longer needed", r$m), 0L)
    })
  }
  fresh_warning()
  r <- deprecations(fit_baseline(pd, g$tree, predict_method = "per_column"))
  expect_length(r$w, 1L)
})

test_that("the default and pigauto's own fallback give no deprecation warning", {
  fresh_warning()
  g <- dep_data()
  r <- deprecations(impute(g$d, g$tree, seed = 1, verbose = FALSE))
  expect_length(r$w, 0L)
  testthat::local_mocked_bindings(.fit_baseline_latent = function(...) NULL, .package = "pigauto")
  r <- deprecations(impute(g$d, g$tree, seed = 1, verbose = FALSE))
  expect_identical(r$value$fit$baseline_full$joint_model, "fallback")
  expect_length(r$w, 0L)
})

test_that("a supplied joint baseline with trait_model = \"older\" gives no deprecation warning", {
  fresh_warning()
  g <- dep_data()
  pd <- preprocess_traits(g$d, g$tree)
  base <- suppressMessages(fit_baseline(pd, g$tree))
  got <- character()
  withCallingHandlers(
    fit_pigauto(pd, g$tree, baseline = base, trait_model = "older", gnn = FALSE,
                seed = 1, verbose = FALSE),
    warning = function(w) { got <<- c(got, conditionMessage(w)); invokeRestart("muffleWarning") },
    message = function(m) invokeRestart("muffleMessage"))
  expect_length(grep("selected here by", got), 0L)
  expect_match(got, "is not used.*\\(deprecated\\)", all = FALSE)
  # The one warning of the session is still there for a call that runs the older model.
  r <- deprecations(fit_baseline(pd, g$tree, trait_model = "older"))
  expect_length(r$w, 1L)
})

test_that("multi_impute() with the joint draws gives one warning about trait_model", {
  fresh_warning()
  g <- dep_data()
  got <- character()
  withCallingHandlers(multi_impute(g$d, g$tree, m = 2L, trait_model = "older", seed = 1, verbose = FALSE),
    warning = function(w) { got <<- c(got, conditionMessage(w)); invokeRestart("muffleWarning") },
    message = function(m) invokeRestart("muffleMessage"))
  expect_length(grep("older model", got), 1L)
  expect_match(got, "will be removed", all = FALSE)
})
