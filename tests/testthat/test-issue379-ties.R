# Issue 379: with several rows per species, a species whose rows split evenly
# between classes must not favour the class that happens to be listed first or
# second.

make_tie_data <- function(n_class, seed = 1L, n = 60L) {
  withr::local_seed(seed)
  tree <- ape::rcoal(n)
  tree$tip.label <- paste0("s", seq_len(n))
  root <- t(chol(stats::cov2cor(ape::vcv(tree))))
  z <- root %*% matrix(stats::rnorm(n * n_class), n)
  noise <- function() matrix(stats::rnorm(n * n_class, sd = 0.7), n)
  # two rows per species, each with its own noise: many species tie
  k <- rbind(max.col(z + noise()), max.col(z + noise()))
  sp <- rep(tree$tip.label, each = 2L)
  list(tree = tree, species = sp, class = letters[as.vector(k)],
       x = rep(z[, 1], each = 2L) + stats::rnorm(2L * n, sd = 0.2),
       hidden = sp %in% sample(tree$tip.label, 15L))
}

fill_ties <- function(d, levels, ...) {
  y <- d$class
  y[d$hidden] <- NA
  df <- data.frame(species = d$species, x = d$x, y = factor(y, levels = levels))
  out <- suppressWarnings(suppressMessages(
    impute(df, d$tree, species_col = "species", gnn = FALSE, seed = 1L,
           missing_frac = 0, verbose = FALSE, ...)))
  p <- out$prediction$probabilities$y
  if (is.matrix(p)) p <- p[, sort(levels)]
  else if (levels[1] == "b") p <- 1 - p
  list(class = as.character(out$completed$y[d$hidden]), prob = unname(p))
}

n_tied <- function(d) {
  y <- matrix(d$class, 2L)[, !matrix(d$hidden, 2L)[1, ]]
  sum(y[1, ] != y[2, ])
}

tie_pd <- function(y, x = NULL, levels, ...) {
  n <- length(y)
  tree <- ape::stree(n, "balanced")
  tree$edge.length <- rep(1, nrow(tree$edge))
  sp <- rep(tree$tip.label, lengths(y))
  df <- data.frame(species = sp, x = seq_along(sp) / 10, y = unlist(y))
  if (!missing(levels)) df$y <- factor(df$y, levels = levels)
  preprocess_traits(df, tree, species_col = "species", ...)
}

test_that("swapping the levels of a two-class trait does not change the fills", {
  skip_on_covr()   # (minutes with the unoptimised code of a coverage run; the package checks run it)
  for (seed in 1:3) {
    d <- make_tie_data(2L, seed)
    expect_gt(n_tied(d), 5)
    a <- fill_ties(d, c("a", "b"))
    b <- fill_ties(d, c("b", "a"))
    expect_identical(a$class, b$class)
    expect_equal(a$prob, b$prob, tolerance = 1e-6)
  }
})

test_that("reordering the levels of a three-class trait does not change the fills", {
  skip_on_covr()   # (minutes with the unoptimised code of a coverage run; the package checks run it)
  for (seed in 1:3) {
    d <- make_tie_data(3L, seed)
    expect_gt(n_tied(d), 5)
    a <- fill_ties(d, c("a", "b", "c"))
    for (lv in list(c("c", "b", "a"), c("b", "c", "a"))) {
      b <- fill_ties(d, lv)
      expect_identical(a$class, b$class)
      expect_equal(a$prob, b$prob, tolerance = 1e-6)
    }
  }
})

test_that("a two-class tie sits halfway and other species keep their class", {
  # The rule used before 0.13.0: most frequent class, ties shared.
  withr::local_options(pigauto.binary_decode = "probit")
  y <- list(c("a", "b"), c("a", "a", "b"), c("b", "b", "a"), "a", "b",
            c("a", "b", "b", "a"), c("b", "b"), c("a", "a"))
  pd <- tie_pd(y, levels = c("a", "b"))
  j <- pd$trait_map$y$latent_cols
  expect_equal(unname(aggregate_to_species(pd)$X_species[, j]),
               c(0.5, 0, 1, 0, 1, 0.5, 1, 0))
  b <- build_liability_matrix(pd)
  expect_equal(unname(b$X_liab[, b$liab_cols == j]),
               sqrt(2 / pi) * c(0, -1, 1, -1, 1, 0, 1, -1))
})

test_that("a many-class tie is shared by the tied classes only", {
  # The rule used before 0.13.0: most frequent class, ties shared.
  withr::local_options(pigauto.binary_decode = "probit")
  y <- list(c("a", "b"), c("a", "b", "c"), c("a", "a", "b"), c("c", "a", "b", "b", "c"),
            "c", "b", c("b", "b"), c("a", "c", "c"))
  pd <- tie_pd(y, levels = c("a", "b", "c"))
  got <- aggregate_to_species(pd)$X_species[, pd$trait_map$y$latent_cols]
  want <- rbind(c(1, 1, 0) / 2, c(1, 1, 1) / 3, c(1, 0, 0), c(0, 1, 1) / 2,
                c(0, 0, 1), c(0, 1, 0), c(0, 1, 0), c(0, 0, 1))
  expect_equal(unname(got), want)
})

test_that("a species with as many zero as non-zero counts sits halfway", {
  # The rule used before 0.13.0: most frequent class, ties shared.
  withr::local_options(pigauto.binary_decode = "probit")
  y <- list(c(0L, 4L), c(0L, 0L, 3L), c(2L, 5L, 0L), 0L, 3L, c(0L, 0L), c(6L, 1L), 2L)
  pd <- tie_pd(y, trait_types = c(y = "zi_count"))
  j <- pd$trait_map$y$latent_cols[1]
  b <- build_liability_matrix(pd)
  expect_equal(unname(b$X_liab[, b$liab_cols == j]),
               sqrt(2 / pi) * c(0, -1, 1, -1, 1, -1, 1, 1))
})

test_that("a tie is still found when only some class columns are held out", {
  # The rule used before 0.13.0: most frequent class, ties shared.
  withr::local_options(pigauto.binary_decode = "probit")
  y <- list(c("a", "b"), c("b", "c"), "c", "a", "b", "c", "a", "b")
  pd <- tie_pd(y, levels = c("a", "b", "c"))
  cols <- pd$trait_map$y$latent_cols
  hide <- which(pd$obs_to_species == 2L) + (cols[1] - 1L) * nrow(pd$X_scaled)
  got <- aggregate_to_species(pd, splits = list(val_idx = hide, test_idx = integer(0)))
  expect_equal(unname(got$X_species[2, cols]), c(0, 0.5, 0.5))
})

test_that("a tie among five rows is found in any row order", {
  # The rule used before 0.13.0: most frequent class, ties shared.
  withr::local_options(pigauto.binary_decode = "probit")
  orders <- list(c("c", "b", "b", "a", "a"), c("a", "a", "b", "b", "c"),
                 c("a", "b", "c", "a", "b"), c("b", "a", "a", "c", "b"),
                 c("c", "a", "a", "b", "b"), "a", "b", "c")
  pd <- tie_pd(orders, levels = c("a", "b", "c"))
  got <- aggregate_to_species(pd)$X_species[1:5, pd$trait_map$y$latent_cols]
  expect_equal(unname(got), matrix(c(0.5, 0.5, 0), 5, 3, byrow = TRUE))
})
