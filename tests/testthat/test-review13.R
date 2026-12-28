# Findings of the thirteenth outside review.

on13 <- function(code) { withr::local_options(pigauto.mar_shift = TRUE); code }
quiet13 <- function(...) suppressWarnings(suppressMessages(impute(..., seed = 1, verbose = FALSE)))

test_that("the SE of a row has the same parts when every species has some value", {
  set.seed(8)
  n <- 24; tree <- ape::rtree(n); sp <- rep(seq_len(n), each = 2); u <- rnorm(48)
  d <- data.frame(species = tree$tip.label[sp], a = u + rnorm(n)[sp] + rnorm(48), b = u + rnorm(48))
  d$a[seq(1, 17, 2)] <- NA
  pd <- preprocess_traits(d, tree, species_col = "species", log_transform = FALSE)
  l <- on13(.fit_baseline_latent(pd, tree))
  expect_false(any(l$fit$engine$hidden))
  X <- pd$X_scaled; j <- pd$obs_to_species
  rows <- .latent_row_messages(X, j, n, vapply(1:2, function(k) .latent_rows(X[, k], j, n)$within, 0),
                               vapply(1:2, function(k) .latent_rows(X[, k], j, n)$df, 0))
  extra <- .par_row_var(l$fit, X, j, rows$W, rows$df, 1:2)
  bare <- l$fit; bare$engine$V_par <- NULL
  testthat::local_mocked_bindings(.par_row_var = function(...) matrix(0, nrow(X), 2))
  without <- on13(.fit_baseline_latent(pd, tree))
  h <- is.na(X[, 1])
  expect_true(all(extra[h, 1] > 0))
  expect_equal(unname((l$row_se_model^2 - without$row_se_model^2)[h, 1]), extra[h, 1], tolerance = 1e-5)
})

test_that("equal species means do not hide an effect within species", {
  tree <- ape::rtree(16); sp <- rep(tree$tip.label, each = 4); temp <- rep(c(-1, -1, 1, 1), 16)
  y <- 2 * temp + rep(c(-1, 1, -1, 1), 16); y[1:4] <- NA
  d <- data.frame(sp, y, b = rep(cos(1:16), each = 4))
  f <- function(d) on13(quiet13(d, tree, species_col = "sp", covariates = data.frame(temp),
                                log_transform = FALSE))
  one <- f(d); near <- f(transform(d, y = y + 1e-6 * rep(sin(1:16), each = 4)))
  expect_equal(one$completed$y[1:4], c(-2, -2, 2, 2), tolerance = 0.1)
  # (`b` has one value per species: it must not tell one empty row from another)
  expect_equal(one$completed$y[c(1, 3)], one$completed$y[c(2, 4)], tolerance = 1e-6)
  # (the fill is a mean over covariance draws, which are not the same draws for two tables)
  expect_equal(one$completed$y, near$completed$y, tolerance = 0.03)
  expect_equal(one$prediction$se[, 1], near$prediction$se[, 1], tolerance = 0.03)
})

test_that("tied values do not make the SE depend on the names of the species", {
  set.seed(5)
  tree <- ape::rtree(24); nm <- tree$tip.label; y <- rep(c(-1, 1), 12); y[1:2] <- NA
  se <- function(nm) {
    tree$tip.label <- nm
    unname(on13(quiet13(data.frame(y, row.names = nm), tree))$prediction$se[, 1])
  }
  expect_equal(se(rev(nm)), se(nm), tolerance = 1e-5)
  expect_equal(se(sort(nm)), se(nm), tolerance = 1e-5)
})

test_that(".tree_place() is the tree covariance times the values", {
  set.seed(1)
  tree <- ape::rtree(12); top <- .tree2_topology(tree); Y <- matrix(rnorm(24), 12)
  R <- ape::vcv(top$tree)
  expect_equal(.tree_place(top, Y), unname(R %*% cbind(1, Y)))
})

test_that("numbered truth without a shared species is refused", {
  skip_if_not_installed("ggplot2")
  p <- list(imputed = data.frame(mass = 1:3, row.names = as.character(1:3)),
            se = matrix(1, 3, 1, dimnames = list(NULL, "mass")))
  expect_error(plot_uncertainty(p, data.frame(mass = 1:3, row.names = 6:4), "mass"), "No row name of 'truth'")
  expect_warning(plot_uncertainty(p, data.frame(other = 1:3), "mass"), "no column 'mass'")
  # row numbers of a filtered table are not species when the species have names
  rownames(p$imputed) <- c("a", "b", "c")
  t <- data.frame(mass = 1:6)[4:6, , drop = FALSE]
  expect_equal(plot_uncertainty(p, t, "mass")$layers[[3]]$data$truth, 4:6)
})

test_that("ties in distance do not depend on the unit of the branches", {
  set.seed(9)
  tree <- ape::rtree(16); tree$edge.length <- sample(1:4, 30, replace = TRUE)
  d <- data.frame(x = c(rep(NA, 4), sin(5:16)), row.names = tree$tip.label)
  one <- far_from_relatives(quiet13(d, tree))
  for (k in c(.1, 1 / 3, 7e-5)) {
    t <- tree; t$edge.length <- t$edge.length * k
    r <- far_from_relatives(quiet13(d, t))
    expect_equal(r[c("share_closer", "far")], one[c("share_closer", "far")])
  }
})

test_that("a fill that is too large is an error, not Inf", {
  set.seed(151)
  tree <- ape::rtree(16)
  d <- data.frame(x = c(NA, 1e307 * exp(2 * sin(2:16))), row.names = tree$tip.label)
  expect_error(on13(suppressWarnings(suppressMessages(
    multi_impute(d, tree, m = 200, seed = 7, verbose = FALSE)))), "'x' is too large")
})

test_that("traits can have the names of options of rbind()", {
  tree <- ape::rtree(16)
  for (nm in c("deparse.level", "stringsAsFactors", "make.row.names")) {
    d <- stats::setNames(data.frame(c(NA, sin(2:16)), cos(1:16), row.names = tree$tip.label), c(nm, "other"))
    expect_identical(check_pigauto(d, tree)$traits$trait, c(nm, "other"))
    expect_false(anyNA(quiet13(d, tree)$completed))
  }
})

test_that("short chains have no effective sample size", {
  x <- matrix(rep(1:4, 64), 8, 32)
  expect_true(is.na(.mip_ess_bulk(x)))
  d <- .mip_diagnostics(rep(list(cbind(x[, 1], 5 - x[, 1], x[, 1] / 5, x[, 1])), 32), K = 1)
  expect_false(attr(d, "converged"))
  expect_true(is.na(.mip_rhat(matrix(c(1, 2), 1))))
})

test_that("very large branch lengths keep the joint model", {
  set.seed(2)
  tree <- ape::stree(24); tree$edge.length <- c(1, rep(.1, 23))
  d <- data.frame(a = rnorm(24), b = rnorm(24), row.names = tree$tip.label); d$a[1:3] <- NA
  one <- on13(quiet13(d, tree)); tree$edge.length <- tree$edge.length * 1e306
  big <- on13(quiet13(d, tree))
  expect_equal(big$completed, one$completed, tolerance = 1e-6)
  expect_equal(big$fit$baseline_full$path, one$fit$baseline_full$path)
})
