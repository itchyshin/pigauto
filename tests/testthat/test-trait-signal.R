test_that("trait signal agrees with separate fits on each observed tip set", {
  skip_if_not_installed("phylolm")
  set.seed(234)
  tree <- ape::rtree(100)
  x <- data.frame(area = exp(rnorm(100)), herb = factor(rbinom(100, 1, .4)),
                  row.names = tree$tip.label)
  x$area[1:3] <- NA
  x$herb[5:9] <- NA
  out <- trait_signal(x[100:1, ], tree, log_transform = TRUE, classes = "alpha")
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
                            log_transform = TRUE, classes = "alpha")$estimate, out$estimate)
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
  rownames(x) <- paste0("other", 1:30)
  expect_error(trait_signal(x, tree), "No species")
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

test_that("trait signal takes the trees and tables that impute() takes (#419)", {
  skip_if_not_installed("phylolm")
  set.seed(1)
  tree <- ape::rcoal(120)
  y <- ape::rTraitCont(tree) + rnorm(120, 0, 0.1)
  x <- data.frame(y = y, row.names = tree$tip.label)
  signal <- function(x, tree) suppressWarnings(trait_signal(x, tree, log_transform = FALSE))
  # The likelihood of lambda from the whole covariance matrix.
  exact <- function(x, tree) {
    V <- ape::vcv(tree)[rownames(x), rownames(x)]
    minus <- function(l) {
      M <- l * V; diag(M) <- diag(V)
      L <- t(chol(M)); o <- forwardsolve(L, cbind(1, x$y))
      nrow(x) * log(mean(stats::lm.fit(o[, 1, drop = FALSE], o[, 2])$residuals^2)) / 2 + sum(log(diag(L)))
    }
    stats::optimize(minus, c(0, 1), tol = 1e-7)$minimum
  }
  # Sister species without any branch between them, and inner branches of length zero.
  zero <- tree
  tips <- which(zero$edge[, 2] <= 120)
  zero$edge.length[c(tips[1:30], setdiff(seq_len(nrow(zero$edge)), tips)[5:20])] <- 0
  expect_equal(signal(x, zero)$estimate, exact(x, zero), tolerance = 1e-4)
  loose <- ape::unroot(tree)
  expect_false(ape::is.rooted(loose))
  expect_equal(signal(x, loose)$estimate, exact(x, loose), tolerance = 1e-4)
  below <- tree
  below$root.edge <- 1
  expect_equal(signal(x, below), signal(x, tree))
  star <- ape::stree(120)
  star$edge.length <- rep(1, 120)
  star$tip.label <- tree$tip.label
  expect_equal(signal(x, star)[c("estimate", "status")], data.frame(estimate = NA_real_, status = "failed"))
  # Species that are not on the tree.
  more <- rbind(x, data.frame(y = 1:2, row.names = c("new1", "new2")))
  expect_message(out <- signal(more, tree), "not on the tree: 2 of 122 species \\(new1, new2\\)")
  expect_equal(out, signal(x, tree))
  zero$edge.length[1] <- -1
  expect_error(signal(x, zero), "negative branch lengths")
})

test_that("lambda of classes is that of the unseen trait, and factors of any kind work (#419)", {
  skip_if_not_installed("phylolm")
  set.seed(5)
  tree <- ape::rtree(600)
  V <- ape::vcv(tree); V <- V / mean(diag(V))
  z <- drop(sqrt(0.7) * t(chol(V)) %*% rnorm(600) + sqrt(0.3) * rnorm(600))
  form <- cut(z, c(-Inf, -0.4, 0.8, Inf), c("herb", "mixed", "woody"))
  form[1:4] <- NA
  x <- data.frame(form = factor(form, levels = c("herb", "mixed", "woody", "unused")), z = z, row.names = tree$tip.label)
  signal <- function(x, ...) suppressWarnings(suppressMessages(trait_signal(x, tree, ...)))
  one <- function(v, ...) signal(data.frame(v = v, row.names = tree$tip.label), ...)$estimate
  out <- signal(x)
  expect_equal(out$trait, c("form = herb", "form = mixed", "form = woody", "z"))
  expect_equal(out$parameter, rep("lambda", 4))
  expect_equal(out$n_obs, c(596, 596, 596, 600))
  expect_equal(out$estimate[1:3], c(one(form == "herb"), one(form == "mixed"), one(form == "woody")))
  by_order <- signal(transform(x, form = factor(form, ordered = TRUE)))
  expect_equal(by_order$trait, c("form", "z"))
  expect_equal(by_order$scale, c("ordinal", "original"))
  # Close to the lambda of the unseen trait itself. (Cuts taken from the frequencies give less.)
  expect_lt(abs(by_order$estimate[1] - by_order$estimate[2]), 0.15)
  expect_lt(abs(one(z > 0) - by_order$estimate[2]), 0.2)
  expect_lt(max(one(sample(form))), 0.15)
  # The order of rows, and turning the classes round, do not matter.
  expect_equal(signal(transform(x, form = factor(form, ordered = TRUE))[600:1, ])$estimate, by_order$estimate, tolerance = 1e-4)
  expect_equal(one(factor(form, c("woody", "mixed", "herb"), ordered = TRUE)), by_order$estimate[1], tolerance = 0.02)
  # Declared types do the same, also for text and number codes.
  expect_equal(signal(transform(x, form = as.character(form)), trait_types = c(form = "categorical")), out)
  expect_equal(signal(transform(x, form = factor(form, ordered = TRUE)), trait_types = c(form = "categorical")), out)
  expect_equal(signal(transform(x, form = as.integer(form)), trait_types = c(form = "ordinal")), by_order)
  expect_error(signal(transform(x, form = as.character(form)), trait_types = c(form = "ordinal")), "ordered factor")
  two <- factor(ifelse(z > 0, "b", "a"))
  expect_equal(one(factor(two, ordered = TRUE)), one(two))
  # A class with a handful of species says nothing.
  few <- signal(data.frame(v = seq_len(600) <= 9, row.names = tree$tip.label))
  expect_equal(few$status, "rare_class")
  expect_true(is.na(few$estimate))
  # The old measure is still there.
  old <- signal(transform(x["form"], form = factor(form, ordered = TRUE)), classes = "alpha")
  expect_equal(old$trait, c("form >= mixed", "form >= woody"))
  expect_equal(old$parameter, c("alpha", "alpha"))
  expect_equal(old$estimate, c(one(form != "herb", classes = "alpha"), one(form == "woody", classes = "alpha")))
})
