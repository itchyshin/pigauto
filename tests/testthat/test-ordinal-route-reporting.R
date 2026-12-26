ordinal_reporting_fit <- function(seed, missing_frac = .25) {
  set.seed(seed)
  n <- 160L
  tree <- ape::rcoal(n)
  values <- t(chol(cov2cor(ape::vcv(tree)))) %*% matrix(rnorm(n * 3L), n, 3L)
  liability <- .75 * values[, 1L] + values[, 3L]
  traits <- data.frame(
    x = values[, 1L], x2 = .6 * values[, 1L] + .8 * values[, 2L],
    o = cut(liability, c(-Inf, quantile(liability, c(1/3, 2/3)), Inf),
            labels = c("low", "middle", "high"), ordered_result = TRUE),
    row.names = tree$tip.label
  )
  traits$o[sample.int(n, 40L)] <- NA
  traits$x[sample.int(n, 25L)] <- NA
  suppressMessages(suppressWarnings(impute(
    traits, tree, seed = seed, log_transform = FALSE, gnn = FALSE,
    missing_frac = missing_frac, verbose = FALSE
  )))
}

test_that("ordinal route reporting follows the two actual prediction calls", {
  withr::local_options(pigauto.joint_model = "shared")   # about the older model
  fit <- ordinal_reporting_fit(32L)
  expect_identical(fit$ordinal_routes, data.frame(
    trait = "o", scored_route = "per_column_bm",
    prediction_route = "threshold_joint"
  ))
  expect_identical(fit$prediction$ordinal_baseline_routes,
                   c(o = "threshold_joint"))
  scored <- suppressWarnings(predict(fit$fit, evaluation = TRUE))
  expect_identical(scored$ordinal_baseline_routes, c(o = "per_column_bm"))
  output <- capture.output(print(fit))
  expect_true(any(grepl("Ordinal baseline routes", output, fixed = TRUE)))
  expect_true(any(grepl("per_column_bm +threshold_joint", output)))
})

test_that("matching and unscored ordinal routes are reported separately", {
  withr::local_options(pigauto.joint_model = "shared")   # about the older model
  matching <- ordinal_reporting_fit(31L)
  expect_identical(matching$ordinal_routes$scored_route, "threshold_joint")
  expect_identical(matching$ordinal_routes$prediction_route, "threshold_joint")

  unscored <- ordinal_reporting_fit(32L, missing_frac = 0)
  expect_identical(unscored$ordinal_routes$scored_route, NA_character_)
  expect_identical(unscored$ordinal_routes$prediction_route, "threshold_joint")
  expect_true(any(grepl("not scored", capture.output(print(unscored)), fixed = TRUE)))

  legacy <- matching
  legacy$ordinal_routes <- NULL
  legacy$prediction$ordinal_baseline_routes <- NULL
  expect_false(any(grepl("Ordinal baseline routes", capture.output(print(legacy)))))
  expect_identical(legacy$completed, matching$completed)
})

test_that("other traits' scores do not mark an ordinal trait as scored", {
  withr::local_options(pigauto.joint_model = "shared")   # about the older model
  evaluate_all <- evaluate_imputation
  local_mocked_bindings(
    evaluate_imputation = function(...) {
      scored <- evaluate_all(...)
      scored[scored$trait != "o", , drop = FALSE]
    }
  )
  fit <- ordinal_reporting_fit(32L)
  expect_gt(nrow(fit$evaluation), 0L)
  expect_identical(fit$ordinal_routes$scored_route, NA_character_)
  expect_identical(fit$ordinal_routes$prediction_route, "threshold_joint")
})
