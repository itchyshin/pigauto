# Issue 379, version B: the SE of a gap is widened where the errors of measured
# cells like the gaps are larger than the model says (.latent_spread()).

# Two numeric traits; the second is hidden more often where the first is large.
# `wild`: how many times larger the noise of the second trait is there.
spread_data <- function(wild, n = 400L) {
  withr::local_seed(4)
  tree <- ape::rcoal(n)
  x <- drop(t(chol(stats::cov2cor(ape::vcv(tree)) + diag(1e-8, n))) %*% rnorm(n))
  x <- x + 0.5 * rnorm(n)
  up <- x > stats::median(x)
  y <- 0.6 * x + 0.3 * ifelse(up, wild, 1) * rnorm(n)
  d <- data.frame(species = tree$tip.label, x = x, y = y)
  gap <- runif(n) < ifelse(up, 0.5, 0.1)
  d$y[gap] <- NA
  data <- preprocess_traits(d, tree, species_col = "species", log_transform = FALSE)
  at <- match(data$species_names, d$species)
  tm <- data$trait_map[[2L]]
  list(data = data, tree = tree, gap = gap[at], up = up[at],
       truth = ((y - tm$mean) / tm$sd)[at])
}

test_that("intervals widen where the spread is larger, and hardly when it is not", {
  skip_on_cran()
  look <- function(wild) {
    s <- spread_data(wild)
    lat <- .fit_baseline_latent(s$data, s$tree)
    plain <- sqrt(lat$fit$var[, "y"])
    h <- s$gap & s$up
    covered <- function(se) mean(abs(s$truth - lat$mu[, "y"])[h] <= 1.96 * se[h])
    # Fills are those of the fit; only the SE of the gaps changes, and never down.
    expect_identical(lat$mu[, "y"], lat$fit$mu[, "y"])
    expect_true(all(lat$se[s$gap, "y"] >= plain[s$gap]))
    expect_equal(lat$se[!s$gap, "y"], plain[!s$gap])
    c(factor = mean(lat$se[h, "y"] / plain[h]), plain = covered(plain),
      now = covered(lat$se[, "y"]))
  }
  same <- look(1); wild <- look(4)
  expect_lt(same[["factor"]], 1.15)
  expect_gt(wild[["factor"]], 1.2)
  expect_lt(wild[["plain"]], 0.9)
  expect_gt(wild[["now"]], wild[["plain"]] + 0.03)
})

test_that("draws around the fills keep the spread of the model", {
  skip_on_cran()
  withr::local_options(pigauto.joint_model = "two_part")
  s <- spread_data(4, n = 100L)
  lat <- .fit_baseline_latent(s$data, s$tree)
  expect_equal(lat$se_model[, "y"], sqrt(lat$fit$var[, "y"]))
  b <- fit_baseline(s$data, s$tree)
  expect_identical(b$se_model, lat$se_model)
  expect_identical(b$se, lat$se)
  expect_true(any(b$se > b$se_model))
})

test_that("the widening uses no random numbers and works for one trait", {
  s <- spread_data(1, n = 60L)
  lat <- .fit_baseline_latent(s$data, s$tree)
  measured <- lat$kind == "measured"
  set.seed(1); before <- .Random.seed
  a <- .latent_spread(lat$fit, measured)
  expect_identical(.Random.seed, before)
  set.seed(2)
  expect_identical(.latent_spread(lat$fit, measured), a)
  # The same for another order of the tips.
  tree2 <- ape::read.tree(text = ape::write.tree(ape::rotate(s$tree, 61L), digits = 15))
  expect_equal(.fit_baseline_latent(s$data, tree2)$se, lat$se, tolerance = 1e-4)
  L <- matrix(s$data$X_scaled[, 2L], dimnames = list(s$data$species_names, "y"))
  b <- .latent_spread(.joint_pmm_tree(L, s$tree), TRUE)
  expect_true(all(is.finite(b)) && all(b[s$gap, ] >= 1) && all(b[!s$gap, ] == 1))
})

test_that("the two small regressions are at the top of their penalised likelihoods", {
  withr::local_seed(5)
  x <- rnorm(80); X <- cbind(1, x, rnorm(80)); y <- runif(80) < stats::plogis(x)
  eta <- .ridge_logit(X, y, 3)
  b <- qr.solve(X, eta)
  expect_equal(drop(crossprod(X, y - stats::plogis(eta))), c(0, 3, 3) * b,
               tolerance = 1e-6, ignore_attr = TRUE)
  r <- exp(0.4 * x) * stats::rchisq(80, 1)
  f <- function(b) sum(r / exp(b[1] + b[2] * x) + b[1] + b[2] * x) / 2 + b[2]^2
  expect_equal(unname(.gamma_slope(x, r)), stats::optim(c(0, 0), f, method = "BFGS",
                                                control = list(reltol = 1e-14))$par, tolerance = 1e-4)
})

test_that("with several rows per species the widening reaches the SE of each row", {
  withr::local_options(pigauto.row_model = "means")   # (the model for species means, still the way out)
  skip_on_cran()
  set.seed(12); n <- 80L
  tree <- ape::rcoal(n); C <- t(chol(ape::vcv(tree, corr = TRUE)))
  x <- drop(C %*% rnorm(n)); y <- 0.6 * x + drop(C %*% rnorm(n)) * exp(0.6 * x) + rnorm(n, 0, 0.2)
  sp <- rep(seq_len(n), rep_len(1:4, n)); N <- length(sp)
  d <- data.frame(species = tree$tip.label[sp], x = x[sp] + rnorm(N, 0, 0.2), y = y[sp] + rnorm(N, 0, 0.2))
  d$y[sp %in% order(-x)[1:25]] <- NA
  withr::local_options(pigauto.mar_shift = TRUE, pigauto.joint_model = NULL)
  r <- suppressWarnings(impute(d, tree, species_col = "species", log_transform = FALSE,
                               missing_frac = 0, seed = 1, verbose = FALSE))
  b <- r$fit$baseline
  colnames(b$row_se) <- colnames(b$row_se_model) <- colnames(b$se)
  expect_true(all(b$row_se[, "y"] >= b$row_se_model[, "y"] - 1e-12))
  k <- r$data$obs_to_species
  # by as much as the SE of the species value
  expect_equal(b$row_se^2 - b$row_se_model^2, (b$se^2 - b$se_model^2)[k, ], tolerance = 1e-8,
               ignore_attr = TRUE)
  expect_gt(max(b$row_se[, "y"] / b$row_se_model[, "y"]), 1.01)
  # and draws around the fills do not use it
  expect_equal(predict(r$fit, n_imputations = 1L)$se, r$prediction$se)
})

test_that("a group that varies more gets wider intervals, and no table without one (#422)", {
  # Sums over relatives against the distance matrix.
  withr::local_seed(8)
  tree <- ape::rtree(40)
  top <- .tree2_topology(tree)
  X <- matrix(rexp(80), 40)
  D <- ape::cophenetic.phylo(tree)[tree$tip.label, tree$tip.label]
  W <- exp(-D / 0.7); diag(W) <- 0
  expect_equal(.relatives_sum(top, X, 0.7 * sum(top$edge_length) / sum(tree$edge.length)), unname(W %*% X), tolerance = 1e-6)

  tree <- ape::rcoal(600); top <- .tree2_topology(tree)
  parts <- ape::prop.part(tree); size <- lengths(parts)
  group <- parts[[which.min(abs(size - 120))]]
  z <- rnorm(600)^2; at <- seq(1, 600, 2)
  expect_lt(mean(.clade_spread(top, at, z[at])), 1.1)
  big <- z; big[group] <- 4 * big[group]
  f <- .clade_spread(top, at, big[at])
  expect_gt(mean(f[group]), 2)
  expect_lt(mean(f[-group]), 1.3)
  expect_true(all(f >= 1))
  expect_identical(.clade_spread(top, 1:19, big[1:19]), rep(1, 600))   # too few to tell
})

test_that("the compiled sums over relatives match all pairs and leave the tip itself out", {
  withr::local_seed(425)
  for (n in c(4L, 16L, 32L)) for (star in c(FALSE, TRUE)) {
    tree <- if (star) ape::stree(n, type = "star") else ape::rtree(n)
    if (star) tree$edge.length <- runif(n, 0.5, 1)
    top <- .tree2_topology(tree)
    x <- matrix(rnorm(n * 3L), n)
    D <- ape::cophenetic.phylo(top$tree)[top$tree$tip.label, top$tree$tip.label]
    for (reach in c(0.05, 0.25, 2)) {
      W <- exp(-D / reach); diag(W) <- 0
      expect_lt(max(abs(.relatives_sum(top, x, reach) - unname(W %*% x))), 1e-12)
    }
    # a value of one tip alone does not reach its own sum
    one <- matrix(c(1, numeric(n - 1L)))
    expect_lt(abs(.relatives_sum(top, one, 2)[1L]), 1e-14)
  }
  top <- .tree2_topology(ape::rtree(5))
  expect_error(relatives_sum_cpp(top$parent, top$child[-1L], top$edge_length, matrix(0, 5L)), "Invalid tree")
  expect_error(relatives_sum_cpp(top$parent + 100L, top$child, top$edge_length, matrix(0, 5L)), "Invalid tree")
})
