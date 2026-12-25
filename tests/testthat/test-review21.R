# Findings of the twenty-first outside review (of the repairs of the twentieth).

test_that("the name of a covariate decides nothing", {
  withr::local_options(pigauto.mar_shift = TRUE)
  set.seed(42); tree <- ape::rtree(24); s <- tree$tip.label
  g <- rep(c(1:4, 3, 4, 2, 1), 3)[rank(s, ties.method = "first")]
  d <- data.frame(y = 5 * (g == 3) + sin(1:24), row.names = s); d$y[which(g == 1)[1]] <- NA
  fill <- function(as, nms, ord = 1:3) {
    cv <- data.frame(factor(pmin(g, 3)), as(g %in% c(1, 3)), as(g %in% c(2, 3)), row.names = s)
    names(cv) <- nms
    r <- suppressWarnings(impute(d, tree, covariates = cv[ord], missing_frac = 0, log_transform = FALSE, seed = 1, verbose = FALSE))
    c(r$completed$y[is.na(d$y)], r$prediction$se[is.na(d$y), 1])
  }
  for (as in list(factor, as.numeric)) {
    one <- fill(as, c("a", "b", "c1"))
    expect_equal(fill(as, c("a", "z", "c1")), one, tolerance = 1e-5)
    expect_equal(fill(as, c("q", "b", "a"), 3:1), one, tolerance = 1e-5)
  }
})

test_that("rows of other species are refused with several rows per species too", {
  set.seed(42); tree <- ape::rtree(24); s <- tree$tip.label
  t2 <- tree; t2$tip.label[1:2] <- rev(s[1:2])
  t2$edge[, 2] <- c(2L, 1L, 3:max(tree$edge))[t2$edge[, 2]]
  d <- data.frame(sp = rep(s, each = 2), y = c(10, NA, NA, NA, as.double(5:48)))
  prep <- function(t) preprocess_traits(d, t, species_col = "sp", log_transform = FALSE)
  a <- prep(tree)
  f <- suppressWarnings(fit_pigauto(a, tree, splits = list(test_idx = c(1L, 5L, 6L), val_idx = 7:10), seed = 3, verbose = FALSE))
  expect_error(evaluate(f, prep(t2)), "does not match")
  expect_equal(evaluate(f, a), evaluate(f))
})
