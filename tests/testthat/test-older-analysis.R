# Older problems in the analysis route (audit of December 2026).

offset_data <- function(n = 40) {
  set.seed(1)
  d <- data.frame(x = rnorm(n), z = rnorm(n), w = rnorm(n))
  d$y <- 1 + d$x + 0.5 * d$z + d$w + rnorm(n)
  d$b <- as.numeric(d$y > 1)
  d$g <- rep(1:8, length.out = n)
  d$x[seq(3, n, by = 4)] <- NA_real_
  d
}

test_that("multi_impute_analysis() refuses offset() and says what to do", {
  d <- offset_data()
  run <- function(f, model) {
    multi_impute_analysis(d, f, missing = "x", model = model, m = 2, seed = 1)
  }
  expect_error(run(y ~ x + z + offset(w), "lm"), "offset.*auxiliary")
  expect_error(run(y ~ x + z + offset(d$w), "lm"), "offset.*auxiliary")
  expect_error(run(b ~ x + z + offset(w), "glm"), "offset.*cannot use")
  skip_if_not_installed("lme4")
  expect_error(run(y ~ x + z + offset(w) + (1 | g), "lmer"), "offset.*auxiliary")
})

test_that("the advice for an offset runs", {
  d <- offset_data()
  d$y_adj <- d$y - d$w
  d$y <- d$b <- NULL
  mi <- multi_impute_analysis(d[c("y_adj", "x", "z", "w")], y_adj ~ x + z,
                              missing = "x", model = "lm", auxiliary = "w",
                              m = 2, seed = 1)
  expect_s3_class(mi, "pigauto_analysis_mi")
})

posterior_mi <- function(converged) {
  d <- data.frame(y = c(1, 3, 2, 5), x = c(1, 2, 3, 4))
  structure(list(datasets = list(d, d), draws_method = "posterior",
                 mi_workflow = "pigauto_posterior_mi_v1",
                 posterior = list(converged = converged)),
            class = c("pigauto_posterior_mi", "pigauto_mi", "list"))
}

test_that("with_imputations() warns for a Markov chain that did not converge", {
  fit <- function(d) stats::lm(y ~ x, data = d)
  expect_warning(with_imputations(posterior_mi(FALSE), fit, .progress = FALSE),
                 "did not converge")
  expect_silent(with_imputations(posterior_mi(TRUE), fit, .progress = FALSE))
})

test_that("a .f that returns NULL keeps its place and counts as a failure", {
  d <- offset_data()
  mi <- multi_impute_analysis(d[c("y", "x", "z")], y ~ x + z, missing = "x",
                              model = "lm", m = 4, seed = 1)
  i <- 0
  fit <- function(d) {
    i <<- i + 1
    if (i == 4) NULL else stats::lm(y ~ x + z, data = d)
  }
  expect_warning(fits <- with_imputations(mi, fit, .progress = FALSE),
                 "1 of 4 fits failed")
  expect_length(fits, 4)
  expect_identical(attr(fits, "failed"), 4L)
  expect_match(fits[[4]]$message, "returned NULL")
  expect_warning(pooled <- pool_mi(fits), "Dropping 1 fit")
  expect_identical(attr(pooled, "m"), 3L)
  i <- 3
  expect_error(with_imputations(mi, fit, .progress = FALSE, .on_error = "stop"),
               "returned NULL")
})

test_that("print() of a pooled table suggests 100 x fmi imputations", {
  shown <- function(fmi, m) {
    x <- structure(data.frame(term = "x", fmi = fmi), m = m, conf.level = 0.95,
                   class = c("pigauto_pooled", "data.frame"))
    paste(utils::capture.output(print(x)), collapse = "\n")
  }
  expect_match(shown(0.6, 5L), "Consider M >= 60 ")
  expect_match(shown(0.99, 5L), "Consider M >= 99 ")
  expect_no_match(shown(0.6, 100L), "Consider M")
  expect_no_match(shown(0.4, 5L), "Consider M")
})
