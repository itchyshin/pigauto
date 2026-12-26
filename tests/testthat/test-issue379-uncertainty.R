quietly <- function(expr) suppressWarnings(suppressMessages(expr))

mixed_fit_379 <- function(gnn = FALSE, ...) {
  set.seed(379)
  tree <- ape::rcoal(40)
  n <- 40
  z <- as.numeric(ape::rTraitCont(tree))
  d <- data.frame(
    x = z, lx = exp(z), k = stats::rpois(n, 4),
    o = factor(sample(1:3, n, TRUE), ordered = TRUE),
    p = c(rep(0, 8), rep(1, 4), stats::runif(n - 12)),
    a = stats::runif(n), b = stats::runif(n), row.names = tree$tip.label
  )
  d[c("a", "b")] <- d[c("a", "b")] / (d$a + d$b)
  for (nm in c("x", "lx", "k", "o", "p")) d[sample(n, 8), nm] <- NA
  d[sample(n, 8), c("a", "b")] <- NA
  quietly(impute(d, tree, trait_types = c(x = "continuous", p = "proportion"),
                 multi_proportion_groups = list(comp = c("a", "b")),
                 seed = 2, gnn = gnn, verbose = FALSE, ...))$fit
}

# Give the baseline the weight w in every column and the mean the rest.
set_weights_379 <- function(fit, w) {
  p <- length(fit$r_cal_bm)
  fit$r_cal_bm <- rep(w, p)
  fit$r_cal_mean <- rep(1 - w, p)
  fit$r_cal_gnn <- rep(0, p)
  fit$calibrated_gates <- rep(0, p)
  fit
}

test_that("several draws count the baseline uncertainty once", {
  fit <- mixed_fit_379()
  for (w in c(1, 0.5)) {
    fit_w <- set_weights_379(fit, w)
    one <- predict(fit_w)
    for (m in c(2L, 7L)) {
      many <- predict(fit_w, n_imputations = m)
      expect_equal(many$se_latent, one$se_latent)

      # Numeric SEs are the latent SE back-transformed at the pooled value.
      lat <- many$imputed_latent
      for (tm in many$trait_map) {
        if (tm$type == "multi_proportion") next
        j <- tm$latent_cols
        eta <- lat[, j] * tm$sd + tm$mean
        slope <- switch(tm$type,
          continuous = if (tm$log_transform) exp(eta) else 1,
          count = exp(eta),
          proportion = stats::plogis(eta) * (1 - stats::plogis(eta)),
          ordinal = 1)
        expect_equal(unname(many$se[, tm$name]),
                     unname(many$se_latent[, j] * tm$sd * slope))
      }
    }
  }
})

test_that("other sources of spread are added to the baseline SD once", {
  set.seed(4)
  w <- 0.5
  sd_bm <- matrix(2)
  noise <- lapply(seq_len(2000L), function(i) stats::rnorm(1) * sd_bm)
  alone <- lapply(noise[1:2], function(e) 7 + w * e)
  expect_equal(.draw_latent_se(alone, noise[1:2], sd_bm, w), sd_bm)
  # An independent network spread of 3 on top of the baseline SD of 2.
  both <- lapply(noise, function(e) 7 + w * e + stats::rnorm(1, 0, 3))
  expect_equal(.draw_latent_se(both, noise, sd_bm, w), matrix(sqrt(4 + 9)),
               tolerance = 0.05)
})

tree_draws_379 <- function(m, draws_method, share_gnn, seed = 5) {
  set.seed(3)
  tree <- ape::rcoal(40)
  d <- data.frame(x = as.numeric(ape::rTraitCont(tree)),
                  row.names = tree$tip.label)
  d$x[1:10] <- NA
  # Two identical trees: any difference between datasets comes from the draws.
  mi <- quietly(multi_impute_trees(
    d, list(tree, tree), m_per_tree = m, draws_method = draws_method,
    share_gnn = share_gnn, seed = seed, verbose = FALSE
  ))
  sapply(mi$datasets, function(x) x$x[1:10])
}

test_that("every tree and draw has its own random numbers", {
  # One deterministic completion per tree gives the point prediction.
  point <- tree_draws_379(1L, "mc_dropout", TRUE)[, 1]
  for (draws_method in c("conformal", "mc_dropout")) {
    for (share_gnn in c(TRUE, FALSE)) {
      # Reused random numbers give deviations that are exact multiples.
      r <- abs(stats::cor(
        tree_draws_379(3L, draws_method, share_gnn) - point
      ))
      expect_lt(max(r[upper.tri(r)]), 0.99,
                label = paste(draws_method, "share_gnn", share_gnn))
    }
  }
})

test_that("large seeds stay in the integer range", {
  big <- .Machine$integer.max - 100000L
  expect_no_error(tree_draws_379(3L, "mc_dropout", TRUE, seed = big))
  expect_no_error(tree_draws_379(30L, "conformal", TRUE,
                                 seed = .Machine$integer.max - 25L))
})

test_that("proportion intervals that reach a clipped value include 0 or 1", {
  set.seed(61)
  tree <- ape::rcoal(80)
  z <- as.numeric(scale(ape::rTraitCont(tree))) + stats::rnorm(80, 0, 0.5)
  p <- stats::plogis(z)
  p[rank(z) <= 24] <- 0
  p[rank(z) > 72] <- 1
  d <- data.frame(p = p, row.names = tree$tip.label)
  dat <- preprocess_traits(d, tree, trait_types = c(p = "proportion"))
  split <- make_missing_splits(dat$X_scaled, missing_frac = 0.4, seed = 1,
                               trait_map = dat$trait_map)
  fit <- quietly(fit_pigauto(dat, tree, splits = split, gnn = FALSE,
                             verbose = FALSE, interval_method = "conformal"))
  tm <- dat$trait_map[[1]]
  measured <- d[rownames(dat$X_scaled), "p"]
  stored <- stats::plogis(dat$X_scaled[, 1] * tm$sd + tm$mean)

  # From very narrow to very wide intervals.
  for (q in c(0, 0.05, 0.5, 1, 2, 50)) {
    fit$conformal_scores[] <- q
    pred <- predict(fit, evaluation = TRUE)
    lo <- pred$conformal_lower[, "p"]
    hi <- pred$conformal_upper[, "p"]
    expect_true(all(lo == 0 | lo > 0.001))
    expect_true(all(hi == 1 | hi < 0.999))
    covers <- function(y) unname(y >= lo - 1e-12 & y <= hi + 1e-12)
    expect_identical(covers(measured), covers(stored))
    # Filled values are not moved.
    expect_equal(pred$imputed$p, unname(stats::plogis(
      pred$imputed_latent[, 1] * tm$sd + tm$mean)))
  }
  expect_true(all(lo == 0 & hi == 1))
})

test_that("donor choice uses its own random numbers in every tree", {
  set.seed(379)
  tree <- ape::rcoal(30)
  # only traits on a log scale use donors
  d <- data.frame(x = exp(as.numeric(ape::rTraitCont(tree))), row.names = tree$tip.label)
  d$x[1:6] <- NA
  seeds <- integer(0)
  real <- pmm_impute_one_trait
  testthat::local_mocked_bindings(
    pmm_impute_one_trait = function(..., seed = NULL) {
      seeds <<- c(seeds, seed)
      real(..., seed = seed)
    })
  suppressWarnings(suppressMessages(multi_impute_trees(
    d, list(tree, tree, tree), m_per_tree = 3L, draws_method = "mc_dropout",
    share_gnn = FALSE, gnn = FALSE, match_observed = "pmm", seed = 5L,
    verbose = FALSE)))
  used <- unique(seeds)
  expect_setequal(used, 6:14)
})
