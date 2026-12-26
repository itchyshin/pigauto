# Issue 379: probabilities of binary traits and of the zi_count gate were held
# near 0.21 to 0.79 and centred at 0.5. With one row per species they are now
# read from the same fit without that limit;
# options(pigauto.binary_decode = "probit") is the earlier rule.

p379_fit <- function(d, tree, ...) {
  suppressMessages(suppressWarnings(
    impute(d, tree, gnn = FALSE, seed = 1L, verbose = FALSE, ...)))
}

# A clade in which every count is zero, no zeros elsewhere.
p379_zero_clade <- function(n = 120L) {
  set.seed(11)
  tree <- ape::rcoal(n)
  clade <- stats::cutree(stats::as.hclust(tree), 2)
  zero <- clade == which.min(table(clade))
  count <- ifelse(zero, 0L, stats::rpois(n, 40))
  hidden <- c(sample(which(zero), 5), sample(which(!zero), 8))
  d <- data.frame(count = as.integer(count), row.names = tree$tip.label)
  d$count[hidden] <- NA
  list(tree = tree, d = d, zero = hidden[1:5], other = hidden[6:13])
}

# A 5% trait without phylogenetic signal beside an unrelated numeric column.
p379_rare <- function(n = 200L) {
  set.seed(701)
  tree <- ape::rcoal(n)
  y <- sample(rep(0:1, c(0.95 * n, 0.05 * n)))
  hidden <- sample(n, 60L)
  d <- data.frame(y = factor(y, levels = 0:1), unrelated = stats::rnorm(n),
                  row.names = tree$tip.label)
  d$y[hidden] <- NA
  list(tree = tree, d = d, hidden = hidden, freq = mean(d$y == "1", na.rm = TRUE))
}

test_that("indicator decoding undoes the encoding of a 0/1 column", {
  map <- c(m0 = -0.8, m1 = 0.8)
  w <- c(0.05, 0.3, 0.5, 0.9)
  p <- decode_binary_liability(-0.8 + 1.6 * w, rep(0.2, 4), map, "indicator")$p
  expect_equal(p, w)
  expect_equal(decode_binary_liability(c(-2, 2), c(0.2, 0.2), map, "indicator")$p,
               c(0.01, 0.99))
})

test_that("the earlier decoding is still available", {
  mu <- c(-0.8, 0, 0.5)
  se <- c(0, 0.3, 0.6)
  map <- c(m0 = -0.8, m1 = 0.8)
  expect_identical(decode_binary_liability(mu, se, map, "probit")$p,
                   stats::pnorm(mu / sqrt(1 + se^2)))
  # Without the encoding there is nothing to undo.
  expect_identical(decode_binary_liability(mu, se, NULL, "indicator")$p,
                   stats::pnorm(mu / sqrt(1 + se^2)))
})

test_that("a rare trait keeps its frequency beside an unrelated column", {
  withr::local_options(pigauto.joint_model = "shared")   # about the older model
  r <- p379_rare()
  prob <- function() p379_fit(r$d, r$tree)$prediction$probabilities$y[r$hidden]
  withr::local_options(pigauto.binary_decode = "probit")
  off <- prob()
  expect_gt(mean(off), 0.2)
  withr::local_options(pigauto.binary_decode = NULL)
  on <- prob()
  expect_lt(abs(mean(on) - r$freq), 0.02)
  expect_identical(on >= 0.5, off >= 0.5)
})

test_that("a clade of zeros is filled with zeros", {
  z <- p379_zero_clade()
  run <- function() p379_fit(z$d, z$tree, trait_types = c(count = "zi_count"))
  withr::local_options(pigauto.binary_decode = "probit")
  off <- run()
  withr::local_options(pigauto.binary_decode = NULL)
  on <- run()
  expect_true(all(on$completed$count[z$zero] == 0L))
  expect_true(all(on$completed$count[z$other] > 30L))
  expect_true(all(on$prediction$probabilities$count[z$zero] < 0.05))
  expect_identical(on$fit$conformal_scores, off$fit$conformal_scores)
})

test_that("class probabilities of a categorical trait leave the cap", {
  withr::local_options(pigauto.joint_model = "shared")   # about the older model
  set.seed(2)
  tree <- ape::rcoal(150)
  y <- letters[stats::cutree(stats::as.hclust(tree), 4)]
  hidden <- sample(150L, 30L)
  d <- data.frame(y = factor(y), row.names = tree$tip.label)
  d$y[hidden] <- NA
  prob <- function() p379_fit(d, tree)$prediction$probabilities$y[hidden, ]
  withr::local_options(pigauto.binary_decode = "probit")
  off <- prob()
  withr::local_options(pigauto.binary_decode = NULL)
  on <- prob()
  expect_lt(max(off), 0.6)
  expect_gt(stats::median(apply(on, 1, max)), 0.9)
  expect_equal(unname(rowSums(on)), rep(1, 30), tolerance = 1e-8)
})

test_that("soft aggregation of repeated rows keeps the earlier decoding", {
  set.seed(5)
  tree <- ape::rcoal(40)
  sp <- rep(tree$tip.label, each = 3)
  d <- data.frame(species = sp, x = stats::rnorm(120),
                  y = factor(sample(c("n", "y"), 120, TRUE)),
                  z = factor(sample(c("a", "b", "c"), 120, TRUE)))
  d$y[sample(120, 30)] <- NA
  d$z[sample(120, 30)] <- NA
  prob <- function() p379_fit(d, tree, species_col = "species",
                               multi_obs_aggregation = "soft")$prediction$probabilities
  new <- prob()
  withr::local_options(pigauto.binary_decode = "probit")
  expect_identical(new, prob())
})
