test_that("finite covariates that overflow scaling get a useful error", {
  tree <- ape::read.tree(text = paste0(
    "(((a:1,b:1):1,(c:1,d:1):1):1,",
    "((e:1,f:1):1,(g:1,h:1):1):1);"
  ))
  traits <- data.frame(x = as.numeric(seq_len(8)), row.names = tree$tip.label)
  extreme_mean <- data.frame(huge = c(1.7e308, rep(-1.7e308, 7)),
                             row.names = tree$tip.label)
  extreme_sd <- data.frame(huge = c(1e200, -1e200, rep(0, 6)),
                           row.names = tree$tip.label)
  expect_true(all(is.finite(extreme_mean$huge)))
  expect_true(all(is.finite(extreme_sd$huge)))
  expect_error(preprocess_traits(traits, tree, covariates = extreme_mean),
               "(?i)huge.*rescal")
  # very large, but its mean and SD are finite numbers
  expect_true(all(is.finite(preprocess_traits(traits, tree, covariates = extreme_sd)$covariates)))
})

test_that("ordinary and constant numeric covariate encodings are unchanged", {
  tree <- ape::read.tree(text = paste0(
    "(((a:1,b:1):1,(c:1,d:1):1):1,",
    "((e:1,f:1):1,(g:1,h:1):1):1);"
  ))
  traits <- data.frame(x = as.numeric(seq_len(8)), row.names = tree$tip.label)
  cov <- data.frame(z = seq_len(8), constant = rep(5, 8),
                    group = factor(rep(c("a", "b"), 4)),
                    row.names = tree$tip.label)
  expect_warning(result <- preprocess_traits(traits, tree, covariates = cov),
                 "Not used.*constant")
  expect_s3_class(result, "pigauto_data")
  expect_equal(unname(result$covariates[, "z"]), (seq_len(8) - 4.5) / sqrt(6))
  expect_equal(unname(result$covariates[, "constant"]), rep(0, 8))
  expect_equal(unname(result$cov_means[c("z", "constant")]), c(4.5, 5))
  expect_equal(unname(result$cov_sds[c("z", "constant")]), c(sqrt(6), 1))
  expect_equal(unname(result$covariates[, "z"] * result$cov_sds[["z"]] +
                        result$cov_means[["z"]]), as.numeric(seq_len(8)))
  expect_equal(unname(result$covariates[, "group.a"]), rep(c(1, 0), 4))
  expect_equal(unname(result$covariates[, "group.b"]), rep(c(0, 1), 4))
  expect_true(all(is.finite(result$covariates)))
})

test_that("a covariate is scaled whatever its units", {
  tree <- ape::read.tree(text = "((a:1,b:1):1,c:2);")
  traits <- data.frame(x = c(1, 2, 3), row.names = tree$tip.label)
  for (k in c(1, 1e-13, 1e-170, 1e-300, 1e100)) {
    cov <- data.frame(v = k * c(-1, 0, 1), row.names = tree$tip.label)
    result <- preprocess_traits(traits, tree, covariates = cov)
    expect_equal(unname(result$covariates[, "v"]), c(-1, 0, 1))
    expect_equal(result$cov_sds[["v"]] / k, 1)
  }
})

test_that("a covariate that is constant up to rounding is left out, and named", {
  tree <- ape::read.tree(text = "((a:1,b:1):1,c:2);")
  traits <- data.frame(x = c(1, 2, 3), row.names = tree$tip.label)
  cov <- data.frame(big = 1e8 * c(0.1 + 0.2, 0.3, 0.3), one = "yes", v = 1:3,
                    row.names = tree$tip.label)
  expect_warning(result <- preprocess_traits(traits, tree, covariates = cov),
                 "Not used.*same value.*big, one\\.")
  expect_identical(unname(result$covariates[, "big"]), c(0, 0, 0))
  expect_no_warning(preprocess_traits(traits, tree, covariates = cov["v"]))
})

test_that("a measurement is scaled whatever its units", {
  tree <- ape::read.tree(text = "((a:1,b:1):1,c:2);")
  scaled <- function(x) {
    pd <- preprocess_traits(data.frame(x = x, row.names = tree$tip.label), tree,
                            log_transform = FALSE)
    unname(pd$X_scaled[, "x"])
  }
  for (k in c(1, 1e-170, 1e-300)) expect_equal(scaled(k * c(-1, 0, 1)), c(-1, 0, 1))
  # constant up to rounding
  expect_lt(max(abs(scaled(c(0.1 + 0.2, 0.3, 0.3)))), 1e-12)
})
