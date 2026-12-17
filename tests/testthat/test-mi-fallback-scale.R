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
  expect_equal(draw_mass(1000), kg, tolerance = 1e-8)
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
