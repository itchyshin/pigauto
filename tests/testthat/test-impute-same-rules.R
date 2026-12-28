# impute() and multi_impute() use one model. Where they cannot, they say so.

same_data <- function(n = 50L) {
  set.seed(11)
  tree <- ape::rcoal(n)
  x <- ape::rTraitCont(tree)
  d <- data.frame(a = x, b = x + stats::rnorm(n, sd = 0.5), row.names = tree$tip.label)
  d$b[1:6] <- NA
  list(tree = tree, d = d, x = x)
}
# Each test starts as a new session: nothing has been said yet.
new_session <- function(env = parent.frame()) {
  said <- getFromNamespace(".said", "pigauto")
  rm(list = ls(said), envir = said)
  withr::defer(assign("older_deprecated", TRUE, envir = said), envir = env)
  withr::local_options(pigauto.joint_model = NULL, pigauto.mar_shift = NULL, .local_envir = env)
}
heard <- function(expr) {
  w <- m <- character(); cls <- list()
  value <- withCallingHandlers(expr,
    warning = function(e) { w <<- c(w, conditionMessage(e)); cls[[length(cls) + 1L]] <<- class(e)
                            invokeRestart("muffleWarning") },
    message = function(e) { m <<- c(m, conditionMessage(e)); invokeRestart("muffleMessage") })
  list(value = value, w = w, cls = cls, m = m)
}
draw <- function(g, ...) heard(multi_impute(g$d, g$tree, m = 2L, seed = 1, verbose = FALSE, ...))
other_model <- "another model than impute\\(\\)'s fill"

test_that("multi_impute() warns once, in every call, when impute() would use the older model", {
  new_session()
  g <- same_data()
  plain <- draw(g)
  expect_length(grep(other_model, plain$w), 0L)
  cases <- list(
    list(args = list(lambda_mode = "fixed_1"), by = "lambda_mode = \"fixed_1\""),
    list(args = list(em_iterations = 1L), by = "em_iterations = 1"),
    list(args = list(joint_refine_iter = 1L), by = "joint_refine_iter = 1"),
    list(args = list(predict_method = "per_column"), by = "predict_method = \"per_column\""),
    list(args = list(trait_model = "older"), by = "trait_model = \"older\""),
    list(options = list(pigauto.joint_model = "shared"), by = "options(pigauto.joint_model = \"shared\")"),
    list(options = list(pigauto.mar_shift = FALSE), by = "options(pigauto.mar_shift = FALSE)"))
  for (case in c(cases, cases[1L])) {   # (the first one again: not once in a session)
    r <- local({
      if (length(case$options)) withr::local_options(case$options)
      do.call(draw, c(list(g), case$args))
    })
    expect_length(r$w, 1L)
    expect_match(r$w, other_model)
    expect_match(r$w, case$by, fixed = TRUE)
    expect_match(r$w, "deprecated")
    expect_true("deprecatedWarning" %in% r$cls[[1L]])
    # the draws are those of the joint model: the same values
    expect_identical(r$value$datasets, plain$value$datasets)
  }
})

test_that("multi_impute() does not warn for settings that change nothing in impute()", {
  new_session()
  g <- same_data()
  for (args in list(list(trait_model = "joint"), list(predict_method = "exact"),
                    list(discrete_lambda = "fixed_1"), list(multi_obs_aggregation = "soft"),
                    list(em_iterations = 0L))) {
    expect_length(do.call(draw, c(list(g), args))$w, 0L)
  }
  withr::local_options(pigauto.joint_model = "shared")
  expect_length(draw(g, trait_model = "joint")$w, 0L)
})

test_that("options(pigauto.mar_shift): TRUE is not needed, FALSE still selects the older model", {
  new_session()
  g <- same_data()
  run <- function() heard(impute(g$d, g$tree, seed = 1, verbose = FALSE))
  plain <- run()
  withr::local_options(pigauto.mar_shift = TRUE)
  on <- run()
  expect_length(grep("mar_shift = TRUE) is no longer needed", on$m, fixed = TRUE), 1L)
  expect_identical(on$value$completed, plain$value$completed)
  new_session()
  withr::local_options(pigauto.mar_shift = FALSE)
  off <- run()
  expect_length(grep("no longer needed", c(off$m, off$w)), 0L)
  expect_match(off$w, "deprecated", all = FALSE)
  expect_false(identical(off$value$completed, plain$value$completed))
})

no_mi <- "multi_impute\\(\\) makes no completed data sets"

test_that("impute() says it when a trait has too few values for multi_impute()", {
  new_session()
  g <- same_data()
  g$d$k <- NA_real_
  g$d$k[1:2] <- c(1, 2)
  r <- heard(impute(g$d, g$tree, seed = 1, verbose = FALSE))
  expect_length(grep(no_mi, r$m), 1L)
  expect_length(grep("Not in the joint model", r$m), 1L)
  note <- grep(no_mi, r$m, value = TRUE)
  expect_match(note, "Not in the joint model.*older model, one trait at a time: 'k'")
  expect_match(note, "'k' has fewer than 3 measured values")
  expect_error(multi_impute(g$d, g$tree, m = 2L, seed = 1, verbose = FALSE), "fewer than 3 measured")
})

test_that("impute() says it for several rows per species with a yes/no trait", {
  new_session()
  g <- same_data(40L)
  n <- 40L
  set.seed(3)
  long <- data.frame(species = rep(g$tree$tip.label, each = 3L),
                     a = rep(g$x, each = 3L) + stats::rnorm(3L * n, sd = 0.3),
                     k = factor(sample(c("u", "v"), 3L * n, TRUE)))
  long$k[1:12] <- NA
  r <- heard(impute(long, g$tree, species_col = "species", seed = 1, verbose = FALSE))
  note <- grep(no_mi, r$m, value = TRUE)
  expect_length(note, 1L)
  expect_match(note, "one value per species")
  expect_match(note, "'k'")
  expect_error(multi_impute(long, g$tree, species_col = "species", m = 2L, seed = 1, verbose = FALSE),
               "with several rows per species")
})

test_that("impute() says nothing about multi_impute() when it takes the table", {
  new_session()
  g <- same_data()
  g$d$k <- factor(rep(c("u", "v"), 25L))
  g$d$k[1:5] <- NA
  r <- heard(impute(g$d, g$tree, seed = 1, verbose = FALSE))
  expect_length(grep(no_mi, r$m), 0L)
  g <- same_data()
  long <- data.frame(species = rep(g$tree$tip.label, each = 2L),
                     a = rep(g$x, each = 2L) + stats::rnorm(100L, sd = 0.3))
  long$a[1:8] <- NA
  r <- heard(impute(long, g$tree, species_col = "species", seed = 1, verbose = FALSE))
  expect_length(grep(no_mi, r$m), 0L)
})
