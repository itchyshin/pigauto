# Issue 379, point 1: reversing the levels of an ordinal trait must not change the filled classes.

make_ordinal <- function(probs, n = 90L, seed = 1L) {
  withr::local_seed(seed)
  K <- length(probs)
  tree <- ape::rcoal(n)
  tree$tip.label <- paste0("s", seq_len(n))
  R <- 0.8 * stats::cov2cor(ape::vcv(tree))
  diag(R) <- 1
  Z <- t(chol(R)) %*% matrix(stats::rnorm(2L * n), n) %*% chol(matrix(c(1, 0.5, 0.5, 1), 2))
  y <- findInterval(Z[, 1], stats::quantile(Z[, 1], cumsum(probs)[-K])) + 1L
  list(tree = tree, y = y, x = Z[, 2], K = K, hidden = sample(n, 25L))
}

fill_ordinal <- function(d, reverse, ...) {
  y <- if (reverse) d$K + 1L - d$y else d$y
  y[d$hidden] <- NA
  df <- data.frame(y = factor(y, levels = seq_len(d$K), ordered = TRUE), x = d$x,
                   row.names = d$tree$tip.label)
  out <- suppressWarnings(suppressMessages(
    impute(df, d$tree, gnn = FALSE, seed = 1L, verbose = FALSE, ...)))
  z <- as.integer(as.character(out$completed$y[d$hidden]))
  if (reverse) d$K + 1L - z else z
}

test_that("reversing ordinal levels does not change the filled classes", {
  for (probs in list(rep(1 / 3, 3), c(0.15, 0.25, 0.6), rep(0.2, 5))) {
    d <- make_ordinal(probs)
    for (method in c("exact", "per_column")) {
      expect_identical(fill_ordinal(d, FALSE, predict_method = method),
                       fill_ordinal(d, TRUE, predict_method = method))
    }
  }
})

test_that("cut-points follow the class frequencies and mirror when reversed", {
  tm <- list(type = "ordinal", levels = 1:4, mean = 1.3, sd = 0.9)
  k <- c(rep(0, 10), rep(1, 20), rep(3, 10), NA)
  th <- ordinal_thresholds((k - tm$mean) / tm$sd, tm)
  expect_equal(th, stats::qnorm(c(0.25, 0.75, 0.75)))
  expect_identical(ordinal_thresholds((3 - k - tm$mean) / tm$sd, tm), -rev(th))
  # the third class was never observed, so it is never filled in
  tm$thresholds <- th
  dec <- decode_ordinal_liability(seq(-3, 3, 0.01), 0, tm)
  expect_setequal(round(dec$mu_z * tm$sd + tm$mean), c(0, 1, 3))
})

test_that("cut-points use only the cells left after masking", {
  d <- make_ordinal(rep(1 / 3, 3))
  df <- data.frame(y = factor(d$y, levels = 1:3, ordered = TRUE), x = d$x,
                   row.names = d$tree$tip.label)
  pd <- preprocess_traits(df, d$tree)
  hide <- which(as.integer(df[rownames(pd$X_scaled), "y"]) == 3L)
  b <- build_liability_matrix(pd, splits = list(val_idx = hide, test_idx = integer(0)))
  expect_identical(b$liab_thresholds[[1]][2], Inf)
  expect_true(all(is.finite(b$X_liab[-hide, 1])))
})

test_that("level order does not matter when species means fall between classes", {
  skip_on_covr()   # (minutes with the unoptimised code of a coverage run; the package checks run it)
  # two rows per species: many means lie halfway between two classes
  for (K in 3:4) {
    for (seed in 1:3) {
      d <- make_ordinal(rep(1 / K, K), n = 60L, seed = seed)
      sp <- rep(d$tree$tip.label, each = 2L)
      extra <- withr::with_seed(seed, stats::rbinom(120L, 1L, 0.5))
      y <- pmin(K, rep(d$y, each = 2L) + extra)
      x <- rep(d$x, each = 2L) + withr::with_seed(seed, stats::rnorm(120L, sd = 0.1))
      hidden <- sp %in% d$tree$tip.label[d$hidden]
      fill <- function(reverse) {
        w <- if (reverse) K + 1L - y else y
        w[hidden] <- NA
        df <- data.frame(species = sp, x = x,
                         y = factor(w, levels = seq_len(K), ordered = TRUE))
        out <- suppressWarnings(suppressMessages(
          impute(df, d$tree, species_col = "species", gnn = FALSE, seed = 1L,
                 verbose = FALSE)))
        z <- as.integer(as.character(out$completed$y[hidden]))
        if (reverse) K + 1L - z else z
      }
      # (the fills come from random draws: a cell next to a half can go either way)
      expect_gt(mean(fill(FALSE) == fill(TRUE)), 0.9)
    }
  }
})

test_that("values halfway between classes mirror when the levels are reversed", {
  tm <- list(mean = 1.2)
  back <- list(mean = 3 - 1.2)
  x <- c(0.5, 1.5, 2.5, 0.2, 2.9, NA)
  expect_identical(round_class(x, tm), c(1, 1, 2, 0, 3, NA))
  expect_equal(3 - round_class(3 - x, back), round_class(x, tm))
})

test_that("level order does not matter beside a composition", {
  d <- make_ordinal(rep(1 / 4, 4), n = 60L)
  sp <- rep(d$tree$tip.label, each = 2L)
  y <- pmin(4, rep(d$y, each = 2L) + rep(0:1, 60L))
  y[seq(1, 120, by = 7)] <- NA
  share <- withr::with_seed(1, stats::runif(120L, 0.2, 0.8))
  fill <- function(reverse) {
    df <- data.frame(species = sp, a = share, b = 1 - share,
                     y = factor(if (reverse) 5 - y else y, levels = 1:4, ordered = TRUE))
    out <- suppressWarnings(suppressMessages(
      impute(df, d$tree, species_col = "species", gnn = FALSE, seed = 1L,
             multi_proportion_groups = list(comp = c("a", "b")), verbose = FALSE)))
    z <- as.integer(as.character(out$completed$y))
    if (reverse) 5L - z else z
  }
  expect_gt(mean(fill(FALSE) == fill(TRUE)), 0.9)
})
