# Faults found by the fourth outside review of the code.

row_table <- function(unit = 1, seed = 3) {
  withr::local_seed(seed)
  tree <- ape::rcoal(40)
  sp <- rep(tree$tip.label, each = 4)
  u <- rnorm(40)[match(sp, tree$tip.label)]
  d <- data.frame(species = sp, a = u + rnorm(160, sd = 0.4), b = -u + rnorm(160, sd = 0.4))
  # `z` differs between the rows of a species only where `a` is hidden
  z <- 37.3 + 0.1 * match(sp, tree$tip.label)
  gap <- seq(4, 160, by = 8)
  z[gap] <- z[gap] + 2.7
  d$a[gap] <- NA
  list(d = d, tree = tree, z = data.frame(z = z * unit), gap = gap)
}

test_that("a covariate effect that the measured rows cannot show gives a wider SE, in any unit", {
  withr::local_options(pigauto.mar_shift = TRUE)
  fit <- function(unit) {
    s <- row_table(unit)
    suppressWarnings(impute(s$d, s$tree, species_col = "species", covariates = s$z, gnn = FALSE,
                            log_transform = FALSE, verbose = FALSE, seed = 1))
  }
  one <- fit(1)
  s <- row_table()
  # (the weak prior of the effect sets how wide)
  expect_true(all(is.finite(one$prediction$se)))
  expect_gt(min(one$prediction$se[s$gap, "a"]), 1.2 * max(one$prediction$se[-s$gap, "a"]))
  expect_lt(max(abs(one$completed$a)), 10)
  for (unit in c(0.1, 10, 100)) {
    other <- fit(unit)
    expect_equal(other$completed$a, one$completed$a, tolerance = 1e-5)
    expect_equal(other$prediction$se[, "b"], one$prediction$se[, "b"], tolerance = 1e-4)
  }
})

test_that(".latent_rows() ignores rounding noise and knows which rows need more", {
  sp <- rep(1:20, each = 3)
  withr::local_seed(1)
  v <- rnorm(20)[sp] + rnorm(60, sd = 0.3)
  hid <- seq(3, 60, by = 3); v[hid] <- NA
  noise <- 1e-16 * rnorm(60)
  dev <- cbind(noise); dev[hid, 1] <- 1
  r <- .latent_rows(v, sp, 20L, dev = dev)
  expect_null(r$slope)
  expect_true(all(is.na(r$slope_var[hid])))
  expect_true(all(r$slope_var[-hid] == 0))
  # a second covariate that the measured rows do show
  w <- rnorm(60); w <- w - stats::ave(w, sp)
  r2 <- .latent_rows(v + 2 * w, sp, 20L, dev = cbind(w, dev))
  expect_equal(unname(r2$slope[1]), 2, tolerance = 0.3)
  expect_equal(unname(r2$slope[2]), 0)
  expect_true(all(is.na(r2$slope_var[hid])))
  expect_true(all(is.finite(r2$slope_var[-hid])))
})

test_that("the SE of an ordered trait is the SD of its class number", {
  tm <- list(type = "ordinal", levels = c("a", "b", "c"), mean = 1, sd = 0.5,
             thresholds = c(-0.5, 0.8), latent_cols = 1L)
  mu <- c(-1, 0, 2); se <- c(0.5, 1, 0.2)
  dec <- decode_ordinal_liability(mu, se, tm)
  want <- vapply(1:3, function(i) {
    p <- diff(stats::pnorm(c(-Inf, liability_info(tm)$thresholds, Inf), mu[i], se[i]))
    sqrt(sum(p * (0:2)^2) - sum(p * 0:2)^2) / 0.5
  }, 0)
  expect_equal(dec$se_z, want, tolerance = 1e-10)

  withr::local_seed(2)
  tree <- ape::rcoal(80)
  x <- drop(t(chol(stats::cov2cor(ape::vcv(tree)))) %*% rnorm(80))
  d <- data.frame(x = x + 0.3 * rnorm(80), row.names = tree$tip.label)
  d$o <- cut(x + 0.3 * rnorm(80), c(-Inf, -0.4, 0.4, Inf), labels = c("l", "m", "h"),
             ordered_result = TRUE)
  gap <- 1:20
  d$o[gap] <- NA
  for (on in c(FALSE, TRUE)) {
    withr::local_options(pigauto.mar_shift = on)
    p <- suppressWarnings(impute(d, tree, gnn = FALSE, verbose = FALSE, seed = 1))$prediction
    at <- match(tree$tip.label, rownames(p$se))
    expect_true(all(p$se[at[gap], "o"] > 0), info = on)
    expect_true(all(p$se[at[-gap], "o"] == 0), info = on)
    expect_lt(max(p$se[, "o"]), 1.01)
  }
})

test_that("a trait with one measured value has no SE", {
  withr::local_seed(5)
  tree <- ape::rcoal(40)
  d <- data.frame(x = rnorm(40), y = NA_real_, row.names = tree$tip.label)
  d$y[7] <- 1200
  for (on in c(FALSE, TRUE)) {
    withr::local_options(pigauto.mar_shift = on)
    p <- suppressWarnings(impute(d, tree, gnn = FALSE, log_transform = FALSE, verbose = FALSE,
                                 seed = 1))$prediction
    gaps <- rownames(p$se) != tree$tip.label[7]
    expect_true(all(is.na(p$se[gaps, "y"])), info = on)
    expect_match(p$se_note, "No SE for y")
  }
})

test_that("very large and very small units change nothing but the unit", {
  expect_equal(.column_sd(c(1, 2, 4) * 1e180), stats::sd(c(1, 2, 4)) * 1e180)
  expect_equal(.column_sd(c(1, 2, 4) * 1e-180), stats::sd(c(1, 2, 4)) * 1e-180)
  expect_true(is.nan(.column_sd(c(1, Inf))) || is.na(.column_sd(c(1, Inf))))
  withr::local_seed(6)
  tree <- ape::rcoal(50)
  d <- data.frame(x = rnorm(50), y = rnorm(50), row.names = tree$tip.label)
  d$y[1:10] <- NA
  z <- data.frame(z = rnorm(50))
  run <- function(u) {
    e <- d; e$y <- e$y * u
    suppressWarnings(impute(e, tree, covariates = z * u, gnn = FALSE, log_transform = FALSE,
                            verbose = FALSE, seed = 1))
  }
  one <- run(1)
  for (u in c(1e180, 1e-180)) {
    big <- run(u)
    expect_equal(big$completed$y / u, one$completed$y, tolerance = 1e-6)
    expect_equal(big$prediction$se[, "y"] / u, one$prediction$se[, "y"], tolerance = 1e-6)
  }
  d$y[11:13] <- c(-1, 1, 1) * .Machine$double.xmax
  expect_error(preprocess_traits(d, tree, log_transform = FALSE),
               "Trait 'y' could not be scaled")
})

test_that("evaluate_imputation() refuses columns in another order", {
  tr <- matrix(rnorm(20), 10, dimnames = list(letters[1:10], c("a", "b")))
  sp <- list(val_idx = 1:20, test_idx = integer())
  expect_error(evaluate_imputation(tr, tr[, 2:1], sp), "columns of 'truth'")
  se <- abs(tr)
  expect_error(evaluate_imputation(tr, tr, sp, pred_se = se[, 2:1]), "'pred_se'")
  expect_error(evaluate_imputation(tr, tr, sp, pred_se = se[10:1, ]), "'pred_se'")
  expect_error(evaluate_imputation(tr, tr, sp, pred_se = se[, 1, drop = FALSE]), "dimensions")
  expect_equal(nrow(evaluate_imputation(tr, tr, sp, pred_se = se)), 2L)
})

test_that("the small-sample warning counts the cells that set the interval", {
  tm <- list(name = "x", type = "continuous", latent_cols = 1L)
  x <- matrix(rnorm(30)); cal <- matrix(rep(c(TRUE, FALSE), c(20, 10)))
  run <- function(conf) calibrate_gates(list(tm), x, x, x, cal, min_val_cells = 5L,
                                        gate_grid = seq(0, 0.8, 0.1), gate_cap = 0.8, gnn_trained = FALSE, val_mask_conf = conf)
  expect_warning(run(!cal), "x \\(n=10\\)")
  expect_silent(run(cal))
})

test_that("a tie counts as the second class, as in predict()", {
  tm <- list(name = "b", type = "binary", latent_cols = 1L)
  zero <- matrix(0, 4, 1)
  loss <- function(y) compute_corner_loss(0, 1:4, tm, zero, zero, matrix(y, 4, 1),
                                          safety_floor = FALSE)
  expect_equal(c(loss(1), loss(0)), c(0, 1))
  f <- decode_from_latent(zero, list(c(tm, list(levels = c("no", "yes")))), letters[1:4])
  expect_true(all(f$imputed$b == "yes"))
})

test_that("chains that do not mix are reported", {
  withr::local_seed(8)
  good <- replicate(4, matrix(rnorm(400), 200), simplify = FALSE)
  a <- .chain_agreement(good)
  expect_lt(a$rhat, 1.05); expect_gt(a$ess, 400); expect_true(.chains_ok(a, 20))
  # one chain that never moves
  stuck <- good; stuck[[2]][, 2] <- 0.3
  expect_false(.chains_ok(.chain_agreement(stuck), 20))
  expect_false(.chains_ok(.chain_agreement(lapply(good, function(x) 0 * x)), 5))
  # chains in different places
  apart <- good; apart[[1]] <- apart[[1]] + 3
  expect_gt(.chain_agreement(apart)$rhat, 1.1)
  # slow chains are worth few draws
  slow <- replicate(4, matrix(as.numeric(stats::filter(rnorm(200), 0.98, "recursive"))),
                    simplify = FALSE)
  expect_lt(.chain_agreement(slow)$ess, 60)
  drift <- lapply(good, function(x) x + seq(0, 5, length.out = 200))
  expect_gt(.chain_agreement(drift)$rhat, 1.1)
  expect_false(.chains_ok(NULL, 5))
})

test_that("draws from chains that did not settle are not recommended", {
  mi <- structure(list(datasets = list(data.frame(x = 1:3), data.frame(x = 2:4)), m = 2L,
                       draws_method = "joint", mi_workflow = "pigauto_posterior_mi_v1",
                       posterior = list(converged = TRUE,
                                        sampling = list(rhat = 1.6, ess = 3, ok = FALSE))),
                  class = c("pigauto_posterior_mi", "pigauto_mi", "list"))
  expect_warning(with_imputations(mi, function(d) lm(x ~ 1, d)), "not reliable")
})

test_that("the paths of the chains use the right score", {
  withr::local_seed(9)
  tree <- ape::rcoal(30)
  X <- matrix(rnorm(90), 30, dimnames = list(tree$tip.label, c("a", "b", "c")))
  X[1:6, 2] <- NA; X[7:9, 3] <- NA
  en <- .joint_pmm_tree(X, tree)$engine
  p <- en$par + rnorm(12, sd = 0.2)
  s <- en$score(p, en$hyper)
  num <- vapply(1:12, function(j) {
    h <- 1e-5 * (1:12 == j)
    (en$nll(p + h, en$hyper) - en$nll(p - h, en$hyper)) / 2e-5
  }, 0)
  expect_equal(s$g, num, tolerance = 1e-5)
  ref <- vapply(1:12, function(j) {
    h <- 1e-5 * (1:12 == j); (en$log_ref(p + h) - en$log_ref(p - h)) / 2e-5
  }, 0)
  expect_equal(en$score_ref(p), ref, tolerance = 1e-6)
})

test_that("a class trait counts as fixed within species only with enough repeats", {
  withr::local_seed(12)
  tree <- ape::rcoal(40); two <- rep(tree$tip.label, each = 2)
  z <- drop(ape::rTraitCont(tree)); z <- z / sd(z)
  fit <- function(cls, sp) {
    d <- data.frame(species = sp, x = z[sp] + rnorm(length(sp), sd = 0.3), k = cls)
    .fit_baseline_latent(preprocess_traits(d, tree, species_col = "species", log_transform = FALSE), tree)
  }
  k3 <- cut(z, quantile(z, c(0, 1 / 3, 2 / 3, 1)), c("a", "b", "c"), include.lowest = TRUE)
  names(k3) <- names(z)
  # 40 species with two rows, never different: certain
  out <- fit(k3[two], two)
  expect_true(all(out$within[out$kind == "class"] == 0))
  # only six such species: too few to tell
  sp <- c(tree$tip.label, tree$tip.label[1:6])
  out <- fit(k3[sp], sp)
  expect_true(all(out$within[out$kind == "class"] > 0))
  # (`converged` is not tested: with so few repeats it can be FALSE after a change of 1e-13 in the data, and then says so in a warning)
  expect_true(all(is.finite(out$fit$mu)) && all(out$fit$lambda >= 0 & out$fit$lambda <= 1))
  # "a" never differs within a species but b and c do: one answer for the trait
  mixed <- k3[two]; i <- which(mixed == "b"); mixed[i[c(TRUE, FALSE)]] <- "c"
  out <- fit(mixed, two)
  expect_true(all(out$within[out$kind == "class"] > 0))
})

test_that("a lone column in its group has no loading to pay for", {
  up <- upper.tri(diag(4)); v <- rep(0.01, 6); z <- rep(0.5, 6)
  use <- !(row(up)[up] == 4 | col(up)[up] == 4)       # column 4: no usable pair
  a <- .z_loadings(z[use], v[use], rep(TRUE, 3), 3L)
  b <- .z_loadings(z, v, use, 4L)
  expect_equal(b$price, a$price, tolerance = 1e-4)
})

test_that("covariates in tiny units give the same baseline", {
  withr::local_seed(13)
  tree <- ape::rcoal(40); k <- rnorm(40); y <- 2 * k + drop(ape::rTraitCont(tree))
  y[1:6] <- NA; R <- ape::vcv(tree, corr = TRUE)
  f <- function(u) bm_impute_col_with_cov(y, cbind(k * u), R)
  a <- f(1)
  for (u in c(1e-6, 1e-13, 1e6)) expect_equal(f(u)$mu, a$mu, tolerance = 1e-4)
})
