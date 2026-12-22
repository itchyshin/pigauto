# A supplied seed must make the imputations reproducible without changing the
# caller's random-number stream (issue #316 pattern; see test-rng-preservation.R).

make_rng_mi_data <- function(n = 80L) {
  withr::with_seed(1301L, {
    data <- data.frame(
      y = stats::rnorm(n), x = stats::rnorm(n), z = stats::rnorm(n),
      group = factor(rep(seq_len(8L), length.out = n))
    )
  })
  data$x[seq(4L, n, by = 5L)] <- NA_real_
  data
}

expect_seed_scoped <- function(run) {
  set.seed(5)
  before <- .Random.seed
  first <- run(7L)
  expect_identical(.Random.seed, before)

  set.seed(456)
  before <- .Random.seed
  second <- run(7L)
  expect_identical(.Random.seed, before)
  expect_identical(first$datasets, second$datasets)

  invisible(run(NULL))
  expect_false(identical(.Random.seed, before))

  rm(".Random.seed", envir = .GlobalEnv)
  invisible(run(7L))
  expect_false(exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
}

test_that("multi_impute_analysis(model = 'lm') scopes an explicit seed", {
  withr::local_preserve_seed()
  data <- make_rng_mi_data()
  expect_seed_scoped(function(seed) multi_impute_analysis(
    data, y ~ x + z, "x", model = "lm", m = 3L, seed = seed
  ))
})

test_that("multi_impute_analysis(model = 'glm') scopes an explicit seed", {
  skip_if_not_installed("smcfcs")
  withr::local_preserve_seed()
  data <- make_rng_mi_data()
  data$binary <- as.integer(data$y > stats::median(data$y))
  expect_seed_scoped(function(seed) suppressWarnings(multi_impute_analysis(
    data, binary ~ x + z, "x", model = "glm", m = 2L, seed = seed,
    control = list(numit = 2L, rjlimit = 10000L)
  )))
})

test_that("multi_impute_analysis(model = 'lmer') scopes an explicit seed", {
  skip_if_not_installed("lme4")
  skip_if_not_installed("jomo")
  withr::local_preserve_seed()
  data <- make_rng_mi_data()
  expect_seed_scoped(function(seed) suppressWarnings(multi_impute_analysis(
    data, y ~ x + z + (1 | group), "x", model = "lmer", m = 2L, seed = seed
  )))
})
