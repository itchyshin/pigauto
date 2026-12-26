# Findings of the sixteenth outside review.

quiet16 <- function(...) suppressWarnings(suppressMessages(impute(..., verbose = FALSE)))
off_on <- function(f) for (on in c(FALSE, TRUE)) { withr::local_options(pigauto.mar_shift = on); f(on) }

test_that("a count on the bound of its interval is inside", {
  tree <- ape::stree(90); tree$edge.length <- rep(1, 90)
  d <- data.frame(y = rep(c(1L, 1L, 4L), 30), row.names = tree$tip.label)
  off_on(function(on) {
    a <- preprocess_traits(d, tree, trait_types = c(y = "count"))
    cv <- suppressWarnings(cross_validate(a, tree, k = 3, seeds = 1L, verbose = FALSE,
                                          interval_method = "conformal"))
    expect_true(all(cv$conformal_coverage$coverage > .9))
  })
  expect_true(all(.inside(c(0.3, 4), c(0.1 + 0.2, 1), c(1, 4 * (1 - 1e-16)))))
  expect_identical(.inside(c(1, 2, 5), 1.001, c(3, Inf, 4.99)), c(FALSE, TRUE, FALSE))
})

test_that("SEs in the units of the traits are refused also when the two are close", {
  set.seed(3)
  tree <- ape::rtree(40); x <- rnorm(40); x <- x / sd(x) * 1.005; x[1:6] <- NA
  f <- quiet16(data.frame(x, row.names = tree$tip.label), tree, log_transform = FALSE, seed = 1)$fit
  p <- predict(f, evaluation = TRUE)
  expect_error(evaluate_imputation(p, f$X_scaled, f$splits, pred_se = p$se), "in the units of the traits")
  expect_no_error(evaluate_imputation(p, f$X_scaled, f$splits, pred_se = p$se_latent))
})

test_that("splits must hold whole numbers of cells", {
  tree <- ape::rtree(24)
  d <- preprocess_traits(data.frame(v = rnorm(24), row.names = tree$tip.label), tree, log_transform = FALSE)
  fit <- function(v, t) fit_pigauto(d, tree, splits = list(val_idx = v, test_idx = t, n = 24, p = 1L), verbose = FALSE)
  expect_error(fit(c(7.1, 8:12), c(7.2, 13:15)), "whole numbers")
  expect_error(fit(1:6, c(7, 25)), "from 1 to 24")
  expect_error(fit(1:6, c(7, NA)), "whole numbers")
})

test_that("a copy of a factor covariate changes nothing in the joint model", {
  withr::local_options(pigauto.mar_shift = TRUE)
  set.seed(4)
  tree <- ape::rtree(24); x <- as.numeric(1:24 <= 7); g <- factor(rep(c("a", "b", "c"), 8))
  y <- rnorm(24) + x; y[c(3, 9, 14, 20)] <- NA
  go <- function(...) {
    r <- quiet16(data.frame(y, row.names = tree$tip.label), tree, log_transform = FALSE, seed = 1, missing_frac = 0,
                 covariates = data.frame(..., row.names = tree$tip.label))
    c(r$completed$y, r$prediction$se[, "y"])
  }
  one <- go(x = factor(x))
  expect_equal(go(x = factor(x), xx = factor(x)), one, tolerance = 1e-6)
  expect_equal(go(x = factor(x), a = factor(1 - x), b = x), one, tolerance = 1e-6)
  h <- factor(c(a = "z", b = "y", c = "x")[as.character(g)])
  expect_equal(go(g = g, h = h), go(g = g), tolerance = 1e-6)
  expect_gt(max(abs(go(g = g, x = factor(x)) - go(g = g))), 1e-3)
})

test_that("rows of species outside the tree do not turn off matching by name", {
  set.seed(42)
  tree <- ape::rtree(12); sp <- rep(tree$tip.label, each = 4); rn <- as.character(101:148)
  a <- data.frame(sp = c(sp, "outside"), y = rnorm(49), row.names = c(rn, "149"))
  cv <- data.frame(sp, z = 1:48 + 0, row.names = rn)[c(4:1, 5:48), ]
  p <- suppressWarnings(preprocess_traits(a, tree, species_col = "sp", covariates = cv, log_transform = FALSE))
  o <- order(p$input_row_order)
  expect_equal(unname(p$covariates[o, 1] * p$cov_sds + p$cov_means), 1:48)
})

test_that("clades are refused for several rows per species, whatever the names", {
  tree <- ape::read.tree(text = "((1:1,2:1):1,3:2);")
  p <- preprocess_traits(data.frame(sp = rep(c("1", "2", "3"), each = 2), y = sin(1:6)), tree, species_col = "sp")
  expect_error(make_missing_splits(p$X_scaled, tree = tree, trait_map = p$trait_map, mechanism = "MAR_phylo",
                                   mechanism_args = list(n_clades = 1)), "needs species names")
})

test_that("weights for gaps do not depend on scale or unit", {
  tree <- ape::read.tree(text = "((A:1,B:1):1,C:2);")
  X <- matrix(1:3, 3, dimnames = list(LETTERS[1:3], "x"))
  w <- function(k, base = .1) generate_missing_probs(X, 3, 1, "MAR_phylo",
    list(n_clades = 1, p_clade = .7 * k, p_base = base * k), tree, NULL)
  expect_equal(w(.01) * 100, w(1)); expect_equal(w(1)[1] / w(1)[3], 7)
  expect_error(w(0), "not both 0"); expect_error(w(1, -1), "0 or more")
  for (m in c("MAR_trait", "MNAR")) {
    s <- lapply(c(1, 1e200, 1e-200), function(k)
      make_missing_splits(matrix(1:12 * k, 12), seed = 1, mechanism = m)[c("val_idx", "test_idx")])
    expect_identical(s[[2]], s[[1]]); expect_identical(s[[3]], s[[1]])
  }
})
