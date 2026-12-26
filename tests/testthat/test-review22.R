# Findings of the twenty-second outside review (of the repairs of the twenty-first).

test_that("names and orders of covariates and rows decide nothing", {
  # the covariates that stay, as values in the order of the original rows
  kept <- function(sp, cv, rows, cols, nms) {
    x <- cv[rows, cols, drop = FALSE]; names(x) <- nms
    d <- data.frame(sp = sp[rows], y = 0, row.names = NULL)
    p <- suppressWarnings(suppressMessages(preprocess_traits(d, tree, species_col = "sp",
                          covariates = cbind(sp = sp[rows], x), log_transform = FALSE)))
    l <- .latent_covariates(p, p$obs_to_species, length(p$species_names), 1L)
    # (the rows in the order of the table they were made from)
    back <- match(seq_along(sp), rows[p$input_row_order])
    m <- cbind(l$dev[back, , drop = FALSE], l$design[p$obs_to_species[back], , drop = FALSE],
               l$columns[p$obs_to_species[back], , drop = FALSE])
    sort(unname(apply(m, 2L, function(v) { v <- round(v, 6); paste(v * c(1, -1)[1L + (v[v != 0][1L] %in% v[v < 0])] + 0, collapse = " ") })))
  }
  set.seed(42); tree <- ape::rtree(24); s <- tree$tip.label
  g0 <- c(3,3,1,2,2,1,4,4,1,1,2,2,2,2,1,1,3,3,3,3,4,4,4,4)
  g <- as.vector(t(matrix(rep(g0, 2), ncol = 2, byrow = TRUE)[rank(s), ])); sp <- rep(s, each = 2)
  set.seed(7)
  for (i in 1:12) {
    h <- if (i == 1) g else sample(g)
    as <- if (i %% 2) as.numeric else factor
    cv <- data.frame(factor(pmin(h, 3)), as(h %in% c(1, 3)), as(h %in% c(2, 3)))
    one <- kept(sp, cv, 1:48, 1:3, c("a", "b", "c"))
    for (k in 1:4) {
      expect_identical(kept(sp, cv, sample(48), sample(3), sample(letters, 3)), one)
    }
  }
})

test_that("truth with another structure of rows is refused", {
  set.seed(42); tree <- ape::rtree(24); s <- tree$tip.label
  t2 <- ape::rtree(48); t2$tip.label <- as.character(1:48)
  y <- c(10, NA, NA, NA, as.double(5:48))
  a <- preprocess_traits(data.frame(sp = rep(s, each = 2), y), tree, species_col = "sp", log_transform = FALSE)
  b <- preprocess_traits(data.frame(y = y[c(2, 1, 3:48)], row.names = t2$tip.label), t2, log_transform = FALSE)
  f <- suppressWarnings(fit_pigauto(a, tree, splits = list(test_idx = c(1L, 5L, 6L), val_idx = 7:10), seed = 3, verbose = FALSE))
  expect_error(evaluate(f, b), "several rows")
})

test_that("a lost difference is not hidden by another that is kept", {
  expect_identical(.n_values(c(1e-4, 2e-4, .3, .3 + 1e-15), c(1, 1, 2, 3)), c(3L, 2L))
  expect_identical(.n_values(c(1, 2, 3), c(1, 2, 3)), c(3L, 3L))
  expect_identical(.n_values(c(1, 2, 2), c(5, 5, 5)), c(2L, 1L))
  tree <- ape::stree(24); tree$edge.length <- rep(1, 24)
  d <- data.frame(x = rep(c(.0001, .0002, .3, .3 + 1e-15), 6), row.names = tree$tip.label)
  expect_warning(preprocess_traits(d, tree, trait_types = c(x = "proportion")), "The 3 different.*only 2")
})
