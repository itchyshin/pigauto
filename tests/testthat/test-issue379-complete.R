# Issue 379, second round: shares of repeated rows (point 3).

test_that("species shares follow how alike rows of one species are", {
  sp <- rep(1:40, each = 4)
  # Rows of a species always agree: one row is nearly enough.
  same <- rep(rep(0:1, times = c(30, 10)), each = 4)
  y <- c(same, 1); s <- c(sp, 41L)
  p <- .pigauto_species_share(y, s, 41L)
  expect_gt(p[41], 0.9)
  expect_lt(max(p[1:30]), 0.05)
  # Rows of a species are unrelated: one row says little.
  set.seed(1)
  mixed <- stats::rbinom(160, 1, 0.25)
  p <- .pigauto_species_share(c(mixed, 1), s, 41L)
  expect_lt(p[41], 0.5)
  expect_gt(p[41], mean(mixed))
})

test_that("species shares handle missing species, one class and swapped classes", {
  expect_identical(.pigauto_species_share(c(NA, 1, 0), c(1L, 2L, 2L), 3L)[c(1, 3)],
                   c(NA_real_, NA_real_))
  expect_equal(.pigauto_species_share(c(0, 0, NA), c(1L, 2L, 3L), 3L), c(0, 0, NA))
  set.seed(2)
  y <- stats::rbinom(60, 1, 0.3)
  s <- sample(1:20, 60, TRUE)
  expect_equal(.pigauto_species_share(1 - y, s, 20L),
               1 - .pigauto_species_share(y, s, 20L))
})

i379_rows <- function(within, seed = 11) {
  set.seed(seed)
  tree <- ape::rcoal(80)
  b <- drop(crossprod(chol(stats::cov2cor(ape::vcv(tree))), stats::rnorm(80)))
  i <- rep(1:80, sample(1:5, 80, TRUE))
  l <- (b[i] + within * stats::rnorm(length(i))) / sqrt(1 + within^2)
  y <- as.integer(l > stats::qnorm(0.8))
  hidden <- sample(length(i), round(0.3 * length(i)))
  d <- data.frame(species = tree$tip.label[i], y = factor(y, 0:1),
                  x = b[i] + stats::rnorm(length(i)))
  d$y[hidden] <- NA
  p <- function() {
    r <- suppressWarnings(suppressMessages(impute(
      d, tree, species_col = "species", gnn = FALSE, seed = 1L, verbose = FALSE)))
    out <- numeric(nrow(d))
    out[r$data$input_row_order] <- r$prediction$probabilities$y
    out[hidden]
  }
  list(p = p, y = y[hidden])
}

test_that("repeated rows: probabilities are free of the old limits and not too sure", {
  withr::local_options(pigauto.joint_model = "shared")   # about the older model
  steady <- i379_rows(within = 0)
  p <- steady$p()
  expect_lt(min(p), 0.1)
  expect_gt(max(p), 0.9)
  noisy <- i379_rows(within = 3)
  q <- noisy$p()
  expect_lt(max(q), 0.9)
  expect_lt(abs(mean(q) - mean(noisy$y)), 0.1)
  withr::local_options(pigauto.binary_decode = "probit")
  old <- steady$p()
  expect_gt(mean((old - steady$y)^2), mean((p - steady$y)^2))
  expect_gt(min(old), 0.18)
})

test_that("other species are predicted from raw shares, own rows from pulled shares", {
  tree <- ape::stree(8, "balanced")
  tree$edge.length <- rep(1, nrow(tree$edge))
  y <- list(c("a", "b"), c("a", "a", "b"), c("b", "b", "a", "c"), "a", "b", "c",
            c("b", "b"), c("a", "a"))
  sp <- rep(tree$tip.label, lengths(y))
  d <- data.frame(species = sp, x = seq_along(sp) / 10, y = factor(unlist(y)))
  pd <- preprocess_traits(d, tree, species_col = "species")
  cols <- pd$trait_map$y$latent_cols
  got <- aggregate_to_species(pd)
  share <- t(vapply(y, function(v) c(table(factor(v, c("a", "b", "c")))) / length(v),
                    numeric(3)))
  expect_equal(unname(got$X_species[, cols]), unname(share))
  own <- got$own_share[, cols]
  expect_equal(unname(rowSums(own)), rep(1, 8))
  expect_true(all(own > 0 & own < 1))
  # One class column held out: the species keeps its share for the others.
  hide <- which(pd$obs_to_species == 2L) + (cols[3] - 1L) * nrow(pd$X_scaled)
  part <- aggregate_to_species(pd, splits = list(val_idx = hide, test_idx = integer(0)))
  expect_false(anyNA(part$own_share[2, cols[1:2]]))
})

# `n` species with `each` rows; the last row of every species has no class.
own_rows_table <- function(n = 40L, each = 3L, classes = c("a", "b"), numeric = FALSE) {
  withr::local_seed(4)
  tree <- ape::rcoal(n)
  species <- rep(tree$tip.label, each = each)
  truth <- rep(sample(rep_len(classes, n)), each = each)
  y <- truth
  y[seq(each, n * each, each)] <- NA
  d <- data.frame(species = species, y = factor(y, levels = classes))
  if (numeric) d$x <- stats::rnorm(n * each)
  list(d = d, tree = tree, truth = truth, hidden = is.na(y))
}

fill_table <- function(d, tree, ...) {
  suppressWarnings(suppressMessages(
    impute(d, tree, species_col = "species", gnn = FALSE, seed = 1L,
           verbose = FALSE, ...)))
}

test_that("a table with one discrete trait uses a species' own rows", {
  for (cl in list(c("a", "b"), c("a", "b", "c"))) {
    s <- own_rows_table(classes = cl)
    r <- fill_table(s$d, s$tree)
    expect_equal(as.character(r$completed$y[s$hidden]), s$truth[s$hidden])
  }
  s <- own_rows_table(classes = c("0", "6"))
  s$d$y <- as.integer(as.character(s$d$y))
  r <- fill_table(s$d, s$tree, trait_types = c(y = "zi_count"))
  expect_equal(r$completed$y[s$hidden] > 1, s$truth[s$hidden] == "6")
})

test_that("a categorical trait measured in one species still informs the others", {
  withr::local_seed(1)
  tree <- ape::rcoal(30)
  d <- data.frame(species = rep(tree$tip.label, each = 4), x = stats::rnorm(120),
                  y = factor(NA, levels = c("a", "b", "c")))
  d$y[1:3] <- c("b", "b", "a")
  r <- fill_table(d, tree)
  # (two "b" and one "a": the probability of "b" is 0.55 in the middle species, and close to even in the farthest)
  expect_gt(mean(r$completed$y[5:120] == "b"), 0.7)
  expect_gt(stats::median(r$prediction$probabilities$y[, "b"]), 0.5)
})

test_that("a species far from every measured one gets the overall share", {
  withr::local_options(pigauto.joint_model = "shared")   # about the older model
  withr::local_seed(2)
  near <- ape::rcoal(40, tip.label = paste0("n", 1:40))
  far <- ape::rcoal(3, tip.label = paste0("f", 1:3))
  near$edge.length <- near$edge.length / 100
  far$edge.length <- far$edge.length / 100
  near$root.edge <- 1
  far$root.edge <- 1
  tree <- ape::multi2di(near + far)
  y <- c(rep(c("b", "b", "b", "a"), 10), rep(NA, 3))
  d <- data.frame(y = factor(y, levels = c("a", "b")),
                  row.names = c(near$tip.label, far$tip.label))
  bl <- suppressMessages(fit_baseline(preprocess_traits(d, tree), tree))
  expect_equal(bl$path[["y"]], "label_propagation")
  expect_equal(unname(stats::plogis(bl$mu[far$tip.label, 1])), rep(0.75, 3),
               tolerance = 1e-6)
})
