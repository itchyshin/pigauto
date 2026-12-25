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
