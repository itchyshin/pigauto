test_that("trait signal agrees with separate fits on each observed tip set", {
  skip_if_not_installed("phylolm")
  set.seed(234)
  tree <- ape::rtree(100)
  x <- data.frame(area = exp(rnorm(100)), herb = factor(rbinom(100, 1, .4)),
                  row.names = tree$tip.label)
  x$area[1:3] <- NA
  x$herb[5:9] <- NA
  out <- trait_signal(x[100:1, ], tree, log_transform = TRUE)
  expect_equal(out$n_obs, c(97, 95))
  expect_equal(out$parameter, c("lambda", "alpha"))
  expect_equal(out$scale, c("log", "binary"))
  obs <- na.omit(x["area"])
  continuous <- suppressWarnings(phylolm::phylolm(
    log(area) ~ 1, obs, ape::keep.tip(tree, rownames(obs)), model = "lambda"))
  obs <- na.omit(x["herb"])
  binary <- suppressWarnings(phylolm::phyloglm(
    as.integer(herb) - 1 ~ 1, obs, ape::keep.tip(tree, rownames(obs)),
    method = "logistic_MPLE"))
  expect_equal(out$estimate, unname(c(continuous$optpar, binary$alpha)), tolerance = 1e-6)
  expect_equal(trait_signal(transform(x, herb = herb == "1"), tree,
                            log_transform = TRUE)$estimate, out$estimate)
})

test_that("trait signal reports sparse and constant traits without fabricating estimates", {
  skip_if_not_installed("phylolm")
  tree <- ape::rtree(30)
  x <- data.frame(a = rep(2, 30), b = c(TRUE, FALSE, rep(NA, 28)),
                  row.names = tree$tip.label)
  out <- trait_signal(x, tree)
  expect_equal(out$status, c("constant", "too_few_tips"))
  expect_true(all(is.na(out$estimate)))
  x$a[1] <- Inf
  expect_error(trait_signal(x, tree), "finite")
  x$a[1] <- -1
  expect_error(trait_signal(x, tree, log_transform = TRUE), "positive")
  expect_error(trait_signal(x, tree, trait_types = c(a = "binary")), "0 or 1")
  expect_error(trait_signal(x, tree, trait_types = c(q = "continuous")), "trait_types")
  rownames(x)[1] <- "unmatched"
  expect_error(trait_signal(x, tree), "unmatched")
})

test_that("Brownian log area has strong signal and numeric binary overrides work", {
  skip_if_not_installed("phylolm")
  set.seed(12)
  tree <- ape::rtree(250)
  x <- ape::rTraitCont(tree)
  plants <- data.frame(area = exp(x), herb = x > median(x), row.names = names(x))
  out <- trait_signal(plants, tree, log_transform = TRUE)
  expect_gt(out$estimate[1], 0.8)
  expect_true(is.finite(out$estimate[2]) && out$estimate[2] > 0)
  plants$herb <- as.integer(plants$herb)
  expect_equal(trait_signal(plants, tree, c(herb = "binary"), TRUE), out)
})

test_that("trait signal logs by the rule of impute() when log_transform is left out", {
  skip_if_not_installed("phylolm")
  set.seed(3)
  tree <- ape::rtree(60)
  x <- data.frame(mass = exp(rnorm(60)), centred = rnorm(60), row.names = tree$tip.label)
  out <- suppressWarnings(trait_signal(x, tree))
  expect_equal(out$scale, c("log", "original"))
  expect_equal(out$estimate[1], suppressWarnings(trait_signal(x["mass"], tree, log_transform = TRUE))$estimate)
  expect_equal(out$estimate[2], suppressWarnings(trait_signal(x["centred"], tree, log_transform = FALSE))$estimate)
  expect_error(trait_signal(x, tree, log_transform = TRUE), "positive")
  x$mass[1] <- 0
  expect_message(out <- suppressWarnings(trait_signal(x["mass"], tree)), "not log-transformed because 1 of")
  expect_equal(out$scale, "original")
})
