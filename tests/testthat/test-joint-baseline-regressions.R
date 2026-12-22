# Regression tests for joint-baseline defects found in the 2026-12-21 audit
# (items M2-4, M1-2, M2-1).

# ---- M2-4: ordinal E-step in the upper tail --------------------------------

test_that("estep_liability_ordinal is finite and accurate far in the tail (M2-4)", {
  K  <- 12L
  th <- seq_len(K - 1L) - 0.5
  # Top class: truncated N(0,1) on (10.5, Inf). Exact mean is the inverse
  # Mills ratio, computed here on the log scale.
  a <- th[K - 1L]
  exact_mean <- exp(stats::dnorm(a, log = TRUE) -
                      stats::pnorm(a, lower.tail = FALSE, log.p = TRUE))
  for (k in 8:12) {
    r <- estep_liability_ordinal(k, th, 0, 1)
    expect_true(is.finite(r$mean), info = paste("class", k))
    expect_true(is.finite(r$var), info = paste("class", k))
    # The posterior mean must lie inside the class interval (or above the
    # lower cut for the open top class), within a small tolerance.
    lo <- th[k - 1L]
    expect_gt(r$mean, lo)
    if (k < K) expect_lt(r$mean, th[k])
  }
  r12 <- estep_liability_ordinal(K, th, 0, 1)
  expect_equal(r12$mean, exact_mean, tolerance = 1e-6)
  # Class 9 is bounded by 7.5 and 8.5: its variance is small but positive.
  r9 <- estep_liability_ordinal(9L, th, 0, 1)
  expect_gt(r9$var, 0)
})

test_that("estep_liability_ordinal is unchanged where the old formula was sound (M2-4)", {
  th <- seq_len(4L) - 0.5
  r <- estep_liability_ordinal(3L, th, 0.3, 1.2)
  a <- (th[2] - 0.3) / 1.2; b <- (th[3] - 0.3) / 1.2
  Z <- stats::pnorm(b) - stats::pnorm(a)
  m <- (stats::dnorm(a) - stats::dnorm(b)) / Z
  v <- 1 + (a * stats::dnorm(a) - b * stats::dnorm(b)) / Z - m^2
  expect_equal(r$mean, 0.3 + 1.2 * m, tolerance = 1e-10)
  expect_equal(r$var, 1.2^2 * v, tolerance = 1e-10)
  # Lower tail mirrors the upper tail.
  th12 <- seq_len(11L) - 0.5
  up <- estep_liability_ordinal(12L, th12, 0, 1)
  lo <- estep_liability_ordinal(1L, rev(-th12), 0, 1)
  expect_equal(lo$mean, -up$mean, tolerance = 1e-8)
})

test_that("an ordered factor with 12 levels plus a numeric column fits (M2-4)", {
  skip_if_not_installed("Matrix")
  set.seed(3)
  n <- 40
  tr <- ape::rcoal(n); tr$tip.label <- paste0("s", seq_len(n))
  o <- factor(sample(1:12, n, TRUE), levels = 1:12, ordered = TRUE)
  df <- data.frame(o = o, x = rnorm(n)); rownames(df) <- tr$tip.label
  pd <- preprocess_traits(df, tr)
  L <- build_liability_matrix(pd)
  expect_true(all(is.finite(L$X_liab[!is.na(L$X_liab)])))
  expect_lt(max(abs(L$X_liab[, 1]), na.rm = TRUE), 20)
  b <- fit_baseline(pd, tr, splits = NULL)
  expect_true(all(is.finite(b$mu)))
  expect_true(all(is.finite(b$se)))
})

# ---- M1-2: tree tip order differs from the preprocessing tree -------------

test_that("fit_mvn_bm_inhouse is invariant to the row order of L (M1-2)", {
  skip_if_not_installed("Matrix")
  set.seed(2)
  n <- 34
  tr <- ape::rcoal(n); tr$tip.label <- paste0("t", seq_len(n))
  Y <- cbind(a = as.numeric(ape::rTraitCont(tr, "BM")),
             b = as.numeric(ape::rTraitCont(tr, "BM")))
  rownames(Y) <- tr$tip.label
  L <- Y; L[sample(length(L), 14)] <- NA
  perm <- rev(seq_len(n))
  for (pm in c("exact", "per_column")) {
    f1 <- suppressWarnings(fit_mvn_bm_inhouse(L, tree = tr, predict_method = pm))
    f2 <- suppressWarnings(fit_mvn_bm_inhouse(L[perm, ], tree = tr,
                                              predict_method = pm))
    # Results come back in the row order of the input.
    expect_equal(rownames(f2$anc_recon)[1:3], rownames(L[perm, ])[1:3])
    expect_equal(f2$anc_recon[rownames(L), ], f1$anc_recon[rownames(L), ],
                 tolerance = 1e-8, info = pm)
    expect_equal(f2$anc_var[rownames(L), ], f1$anc_var[rownames(L), ],
                 tolerance = 1e-8, info = pm)
  }
})

test_that("fit_baseline gives the matched-order answer for a reordered tree (M1-2)", {
  skip_if_not_installed("Matrix")
  set.seed(4)
  n <- 34
  tr <- ape::rcoal(n); tr$tip.label <- paste0("t", seq_len(n))
  df <- data.frame(a = as.numeric(ape::rTraitCont(tr, "BM")),
                   b = as.numeric(ape::rTraitCont(tr, "BM")),
                   row.names = tr$tip.label)
  df$a[sample(n, 7)] <- NA
  df$b[sample(n, 7)] <- NA
  pd <- preprocess_traits(df, tr)
  tr2 <- ape::read.tree(text = ape::write.tree(ape::rotate(tr, n + 1L)))
  tr2$tip.label <- tr2$tip.label
  expect_false(identical(tr$tip.label, tr2$tip.label))
  expect_setequal(tr$tip.label, tr2$tip.label)
  for (pm in c("exact", "per_column")) {
    b1 <- suppressWarnings(fit_baseline(pd, tr, splits = NULL,
                                        predict_method = pm))
    b2 <- suppressWarnings(fit_baseline(pd, tr2, splits = NULL,
                                        predict_method = pm))
    expect_equal(b2$mu[rownames(b1$mu), ], b1$mu, tolerance = 1e-6, info = pm)
    expect_equal(b2$se[rownames(b1$se), ], b1$se, tolerance = 1e-6, info = pm)
  }
})

# ---- M2-1: soft multi-obs OVR keeps other binary columns' proportions ----

test_that("soft multi-obs OVR gives other binary columns the soft E-step (M2-1)", {
  skip_if_not_installed("Matrix")
  set.seed(1)
  ns <- 30
  tr <- ape::rcoal(ns); tr$tip.label <- paste0("s", seq_len(ns))
  sp <- rep(tr$tip.label, each = 4)
  df <- data.frame(species = sp,
                   b = factor(sample(c("n", "y"), 120, TRUE)),
                   cat = factor(sample(c("A", "B", "C"), 120, TRUE)),
                   x = rnorm(120))
  pd <- preprocess_traits(df, tr, species_col = "species")

  captured <- NULL
  testthat::local_mocked_bindings(
    fit_joint_threshold_baseline = function(data, ...) {
      if (is.null(captured)) captured <<- data
      NULL
    }
  )
  fit_ovr_categorical_fits(pd, tr, trait_name = "cat", soft_aggregate = TRUE)
  expect_false(is.null(captured))

  agg <- aggregate_to_species(pd, soft_aggregate = TRUE)
  b_old <- pd$trait_map[[which(vapply(pd$trait_map, function(t) t$type, "") ==
                                 "binary")]]$latent_cols
  p <- agg$X_species[, b_old]
  expect_true(any(p > 0 & p < 1))

  L <- build_liability_matrix(captured, soft_aggregate = TRUE)
  b_new <- Filter(function(t) t$type == "binary" && !grepl("_is_", t$name),
                  captured$trait_map)[[1]]$latent_cols
  got <- L$X_liab[, which(L$liab_cols == b_new)]
  expected <- vapply(p, function(pp) {
    estep_liability_binary_soft(pp, 0, 1)$mean
  }, numeric(1))
  expect_equal(unname(got), unname(expected), tolerance = 1e-10)
})
