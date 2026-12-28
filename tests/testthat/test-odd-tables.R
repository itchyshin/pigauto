# Single unusual tables whose right answer is known. Averages over many
# simulated tables do not show faults of this kind.

odd_379 <- function(d, tree, ..., on = TRUE) {
  withr::local_options(pigauto.mar_shift = on)
  suppressMessages(suppressWarnings(
    impute(d, tree, seed = 52, gnn = FALSE, verbose = FALSE, ...)))
}
odd_table <- function(n = 24L) {
  set.seed(30)
  tr <- ape::rtree(n); x <- rnorm(n); y <- rnorm(n); x[1:2] <- NA
  list(tree = tr, d = data.frame(x, y, row.names = tr$tip.label))
}

test_that("an ordered trait is filled with its median class", {
  # two in three low: the mean is near "mid", the median is low
  o <- odd_table()
  d <- data.frame(k = ordered(c(rep("low", 13), rep("hi", 7), "mid", NA, NA, NA),
                              levels = c("low", "mid", "hi")), row.names = o$tree$tip.label)
  d$k[1:21] <- d$k[order(rep(1:7, 3))]
  p <- odd_379(d, o$tree)
  expect_false(any(p$completed$k[22:24] == "mid"))
})

test_that("a trait named like the zero part of a count keeps its own probabilities", {
  o <- odd_table()
  z <- rep(c(0L, 0L, 0L, 20L, 40L, 0L), 4); z[1:3] <- NA
  a <- transform(o$d, z = z, z_gate = factor(rep(c(NA, 1, 1, 1, 0, 1), 4)))
  b <- a; names(b)[4] <- "other"
  tt <- c(z = "zi_count")
  expect_equal(unname(odd_379(a, o$tree, trait_types = tt)$prediction$probabilities$z_gate),
               unname(odd_379(b, o$tree, trait_types = tt)$prediction$probabilities$other),
               tolerance = 5e-3)                 # (the order of the columns differs too)
})

test_that("two categorical traits with clashing column names stay apart", {
  o <- odd_table(30L)
  d <- data.frame(a = factor(rep(c("b=c", "d", "e"), 10)), `a=b` = factor(rep(c("f", "c", "g"), 10)),
                  row.names = o$tree$tip.label, check.names = FALSE)
  d[1, 2] <- NA
  e <- setNames(d, c("a", "ab"))
  expect_equal(unname(odd_379(d, o$tree)$prediction$probabilities[["a=b"]]),
               unname(odd_379(e, o$tree)$prediction$probabilities[["ab"]]), tolerance = 1e-4)
})

test_that("a composition stored as whole numbers is completed to a sum of 1", {
  o <- odd_table()
  k <- transform(o$d, k = rep(c(0L, 1L, 0L, NA), 6), j = rep(c(1L, 0L, 0L, NA), 6),
                 h = rep(c(0L, 0L, 1L, NA), 6))
  for (on in c(TRUE, FALSE)) {
    r <- odd_379(k, o$tree, on = on, multi_proportion_groups = list(g = c("k", "j", "h")))
    expect_equal(unname(rowSums(r$completed[, c("k", "j", "h")])), rep(1, 24))
  }
})

test_that("a measurement stored as whole numbers is not rounded, a count is", {
  skip_on_covr()   # (minutes with the unoptimised code of a coverage run; the package checks run it)
  o <- odd_table()
  d <- transform(o$d, i = as.integer(round(100 + y * 10))); d$i[4:6] <- NA
  r <- odd_379(d, o$tree, trait_types = c(i = "continuous"))$completed$i
  expect_true(any(r[4:6] != round(r[4:6])))
  expect_identical(as.integer(r[-(4:6)]), d$i[-(4:6)])
  expect_type(odd_379(d, o$tree, trait_types = c(i = "count"))$completed$i, "integer")
  m <- suppressMessages(multi_impute(d, o$tree, m = 3L, seed = 1, verbose = FALSE, draws_method = "joint",
                                     trait_types = c(i = "continuous")))
  expect_true(any(vapply(m$datasets, function(q) any(q$i != round(q$i)), NA)))
})

test_that("the SE of a zero-inflated count is the spread of its expected counts", {
  tm <- list(list(name = "z", type = "zi_count", latent_cols = 1:2))
  dr <- lapply(c(0.2, 0.4, 0.45), function(e) {
    list(imputed = data.frame(z = c(0L, 0L)), probabilities = list(z = c(0.3, 0.3)),
         expected_counts = list(z = c(e, 2 * e)))
  })
  expect_equal(unname(compute_mc_se(dr, tm, matrix(0, 2, 2), matrix(0, 2, 2), c("s", "t"))[, "z"]),
               sd(c(0.2, 0.4, 0.45)) * 1:2)
})

test_that("a star tree has no tree signal to report, and its fit is unique", {
  st <- ape::stree(8); st$edge.length <- rep(1, 8)
  L <- matrix(c(-3:3, NA), 8, dimnames = list(st$tip.label, "a"))
  a <- .joint_pmm_tree(L, st, lambda = 0.5); b <- .joint_pmm_tree(L, st, lambda = 0.1)
  expect_true(is.na(a$lambda) && is.na(b$lambda))
  expect_equal(a$Sigma_phy, b$Sigma_phy, tolerance = 1e-3)
})

test_that("covariate effects without information stay finite", {
  set.seed(6)
  tr <- ape::rtree(12); z <- rep(c(-1, 1), each = 6)
  # The trait is measured only where the covariate has one value.
  y <- matrix(c(rnorm(6), rep(NA, 6)), 12, dimnames = list(tr$tip.label, "a"))
  f <- .joint_pmm_tree(y, tr, design = cbind(z = z))
  expect_true(f$converged)
  expect_lt(max(f$var), 100 * var(y, na.rm = TRUE))
  # The covariate separates the two classes perfectly.
  b <- matrix(c(rep(1, 6), rep(2, 5), NA), 12, dimnames = list(tr$tip.label, "b"))
  f <- .joint_pmm_tree(b, tr, cuts = list(0), design = cbind(z = z))
  expect_true(f$converged)
  expect_lt(max(abs(f$mean)), 20)
  expect_gt(f$prob$b[12, 2], 0.8)
})

test_that("the prior of covariate effects is weak and ignores their units", {
  o <- odd_table(60L); z <- rnorm(60)
  L <- cbind(a = o$d$x + z, b = o$d$y); rownames(L) <- o$tree$tip.label
  f <- .joint_pmm_tree(L, o$tree, design = cbind(z = z))
  g <- .joint_pmm_tree(L, o$tree, design = cbind(z = 1000 * z + 5))
  expect_equal(f$mu, g$mu, tolerance = 1e-5)
  expect_equal(f$mean["z", ], 1000 * g$mean["z", ], tolerance = 1e-4)
  expect_equal(f$mean["z", "a"], 1, tolerance = 0.5)
})

test_that("draws of the covariance parameters follow the posterior", {
  # One trait on a star tree: the target can be computed on a grid.
  st <- ape::stree(8); st$edge.length <- rep(1, 8)
  f <- .joint_pmm_tree(matrix(c(-3:3, NA), 8, dimnames = list(st$tip.label, "a")), st)
  en <- f$engine; g <- seq(-12, 7, length.out = 201)
  lw <- outer(g, g, Vectorize(function(a, b) en$log_ref(c(a, b)) - en$nll(c(a, b), NULL, TRUE)))
  w <- exp(lw - max(lw)); w[!is.finite(w)] <- 0
  set.seed(4)
  v <- outer(exp(2 * g), exp(2 * g), "+")[sample(length(w), 1e5, TRUE, w)] * en$scale^2 * 8 / 7
  target <- quantile(abs(rnorm(1e5, 0, sqrt(v))), c(0.5, 0.9), names = FALSE)
  d <- vapply(.joint_pmm_tree_draws(f, 3000L), function(z) z[8, 1], 0)
  expect_equal(quantile(abs(d), c(0.5, 0.9), names = FALSE), target, tolerance = 0.12)
})

test_that("species given as large round numbers match the tree", {
  o <- odd_table(); id <- seq_len(24) * 100000
  tr <- o$tree; tr$tip.label <- sprintf("%.0f", id)
  d <- data.frame(id = id, x = o$d$x, y = o$d$y)
  expect_false(anyNA(odd_379(d, tr, species_col = "id")$completed$x))
  expect_true(check_pigauto(d, tr, species_col = "id")$ready)
})

test_that("a pair of traits never measured together is counted as such", {
  o <- odd_table(); d <- o$d; d$x[1:12] <- NA; d$y[13:24] <- NA
  f <- odd_379(d, o$tree)$fit
  pc <- f$baseline_full$joint_latent$pair_counts
  expect_equal(unname(pc), matrix(c(12, 0, 0, 12), 2))
  expect_equal(sum(f$baseline$score_val_n), length(f$splits$val_idx))
})

test_that("fractions are refused where a whole number is needed", {
  o <- odd_table()
  expect_error(multi_impute(o$d, o$tree, m = 2.9), "'m' must be a whole number")
  expect_error(impute(o$d, o$tree, seed = 1.5), "'seed' must be a whole number")
})
