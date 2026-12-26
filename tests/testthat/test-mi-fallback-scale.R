test_that("log-scale fallback draws agree after converting mass units", {
  set.seed(523)
  tree <- ape::rtree(40)
  mass <- c(NA_real_, exp(seq(-1, 1, length.out = 39)))
  draw_mass <- function(multiplier) {
    x <- data.frame(mass = mass * multiplier, row.names = tree$tip.label)
    fit <- multi_impute(x, tree, m = 5L, seed = 123L, verbose = FALSE,
                        draws_method = "conformal", missing_frac = 0)
    vapply(fit$datasets, function(d) d$mass[1], numeric(1)) / multiplier
  }
  kg <- draw_mass(1)
  expect_gt(sd(kg), 0)
  # (the search for the model's parameters stops at about 1e-7)
  expect_equal(draw_mass(1000), kg, tolerance = 1e-6)
})

test_that("count and proportion fallback draws use their latent SDs", {
  pred <- list(imputed = data.frame(n = 9L, p = 0.2),
               se = cbind(n = 3, p = 0.08),
               se_latent = cbind(n = 0.15, p = 0.25))
  traits <- list(list(name = "n", type = "count", mean = 0, sd = 2, latent_cols = 1L),
                 list(name = "p", type = "proportion", mean = 0, sd = 2, latent_cols = 2L))
  mask <- matrix(TRUE, 1, 2, dimnames = list(NULL, c("n", "p")))
  draw <- .sample_conformal_draw(pred, mask, traits, seed_i = 7L)
  set.seed(7)
  expect_equal(draw$n, round(expm1(rnorm(1, log1p(9), 0.3))))
  expect_equal(draw$p, plogis(rnorm(1, qlogis(0.2), 0.5)))
})

test_that("count and ordinal diagnostic draws are centred on the latent prediction", {
  lev <- c("a", "b", "c")
  # Two cells per trait that round to the same value from either side.
  n_lat <- log1p(c(0.55, 1.45))
  o_lat <- c(0.55, 1.45)
  traits <- list(
    list(name = "n", type = "count", mean = 0, sd = 1, latent_cols = 1L),
    list(name = "o", type = "ordinal", mean = 0, sd = 1, latent_cols = 2L,
         levels = lev))
  pred <- list(
    imputed = data.frame(n = c(1L, 1L),
                         o = factor(c("b", "b"), levels = lev, ordered = TRUE)),
    imputed_latent = cbind(n_lat, o_lat),
    se_latent = cbind(rep(0.3, 2), rep(0.3, 2)))
  mask <- matrix(TRUE, 2, 2, dimnames = list(NULL, c("n", "o")))
  draws <- lapply(1:400, function(i) .sample_conformal_draw(pred, mask, traits, i))
  n <- vapply(draws, function(d) d$n, integer(2))
  o <- vapply(draws, function(d) as.integer(d$o), integer(2))
  expect_gt(mean(n[1, ] == 0), mean(n[2, ] == 0) + 0.2)
  expect_gt(mean(o[1, ] == 1), mean(o[2, ] == 1) + 0.2)

  # A decoded value changed after decoding (clamping, donor matching) stays
  # the centre, because the latent prediction no longer describes it.
  pred$imputed$n <- c(20L, 20L)
  draw <- .sample_conformal_draw(pred, mask[, "n", drop = FALSE], traits[1], 5L)
  set.seed(5)
  expect_equal(draw$n, as.integer(round(expm1(rnorm(2, log1p(20), 0.3)))))
})
