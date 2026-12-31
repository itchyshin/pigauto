# cross_validate(row_group = ): all rows of a group are hidden together (issue 418)

group_table <- function(n_groups = 6L, bias = 0) {
  set.seed(418)
  tree <- ape::rcoal(40)
  sp <- rep(tree$tip.label, each = 5)[sample(200)]            # rows in no order
  lab <- sample(paste0("lab", seq_len(n_groups)), 200, TRUE)
  x <- ape::rTraitCont(tree)[sp]; x <- as.numeric(x / sd(x))
  d <- data.frame(species = sp, a = x + rnorm(200, 0, 0.3), b = x + rnorm(200, 0, 0.5))
  d$a[lab == "lab1"] <- d$a[lab == "lab1"] + bias
  d$b[1:20] <- NA
  list(tree = tree, d = d, lab = lab)
}

test_that("every measured value of a group is in one fold, whatever the order of the rows", {
  z <- group_table()
  pd <- preprocess_traits(z$d, z$tree, species_col = "species", log_transform = FALSE)
  g <- pigauto:::.cv_row_group(z$lab, pd)
  expect_identical(g, z$lab[pd$input_row_order])
  # the labels still belong to the same values
  back <- pd$X_scaled[, "a"] * pd$trait_map$a$sd + pd$trait_map$a$mean
  expect_equal(unname(back), z$d$a[pd$input_row_order])
  folds <- pigauto:::.cv_group_folds(pd$X_scaled, g, 3L, 1L)
  expect_setequal(unlist(folds), which(!is.na(pd$X_scaled)))
  expect_false(anyDuplicated(unlist(folds)) > 0)
  in_fold <- lapply(folds, function(i) unique(g[((i - 1L) %% nrow(pd$X_scaled)) + 1L]))
  expect_false(anyDuplicated(unlist(in_fold)) > 0)
  expect_identical(folds, pigauto:::.cv_group_folds(pd$X_scaled, g, 3L, 1L))
})

test_that("cross_validate() scores each group, and a value of a hidden group cannot reach its fit", {
  z <- group_table()
  run <- function(d) suppressMessages(cross_validate(
    preprocess_traits(d, z$tree, species_col = "species", log_transform = FALSE), z$tree, k = 6L, seeds = 1L,
    row_group = z$lab, verbose = FALSE))
  cv <- run(z$d)
  expect_identical(cv$holdout, "group")
  expect_setequal(cv$fold_assignments$group, unique(z$lab))
  expect_equal(sum(cv$fold_assignments$rows), 200)
  b <- cv$by_group
  expect_setequal(b$group, unique(z$lab))
  n <- b[b$metric == "n_values" & b$trait == "a", ]
  expect_equal(n$value, as.numeric(table(z$lab)[n$group]))
  expect_true(all(c("rmse", "interval_coverage") %in% b$metric))
  expect_output(print(cv), "6 groups, each hidden as a whole")

  # With one group in each fold, the scores of a group are the scores of its fold.
  one <- b[b$metric == "rmse", ]; all <- cv$results[cv$results$metric == "rmse", ]
  expect_equal(one$value, all$value[match(paste(one$fold, one$trait), paste(all$fold, all$trait))])

  # Shift the values of lab1 by a constant: they are hidden when lab1 is tested, so its error grows by about that much
  # (fills that had seen them would move too).
  shifted <- z$d; shifted$a[z$lab == "lab1"] <- shifted$a[z$lab == "lab1"] + 50
  far <- run(shifted)$by_group
  mae <- function(x) x$value[x$group == "lab1" & x$trait == "a" & x$metric == "mae"]
  if (length(mae(far))) expect_gt(mae(far), 40)
  cover <- far$value[far$group == "lab1" & far$trait == "a" & far$metric == "interval_coverage"]
  expect_equal(cover, 0)
})

test_that("rows without a group are never hidden, and one row per species works", {
  z <- group_table(); z$lab[1:30] <- NA
  pd <- preprocess_traits(z$d, z$tree, species_col = "species", log_transform = FALSE)
  g <- pigauto:::.cv_row_group(z$lab, pd)
  hidden <- unique(((unlist(pigauto:::.cv_group_folds(pd$X_scaled, g, 3L, 1L)) - 1L) %% 200L) + 1L)
  expect_false(anyNA(g[hidden]))
  one <- z$d[!duplicated(z$d$species), ]; lab <- rep(c("x", "y", "z"), length.out = nrow(one))
  t1 <- data.frame(a = one$a, b = one$a + rnorm(nrow(one)), row.names = one$species)
  cv <- suppressMessages(cross_validate(preprocess_traits(t1, z$tree, log_transform = FALSE), z$tree, k = 3L, seeds = 1L,
                                        row_group = lab, verbose = FALSE))
  expect_setequal(cv$by_group$group, c("x", "y", "z"))
})

test_that("wrong group labels are refused", {
  z <- group_table()
  pd <- preprocess_traits(z$d, z$tree, species_col = "species", log_transform = FALSE)
  expect_error(cross_validate(pd, z$tree, row_group = z$lab[1:10]), "one label for each row")
  expect_error(cross_validate(pd, z$tree, row_group = data.frame(z$lab)), "must be a vector")
  expect_error(cross_validate(pd, z$tree, holdout = "clade", row_group = z$lab), "not both")
  expect_error(cross_validate(pd, z$tree, k = 7L, row_group = z$lab), "Use k = 6 or less")
  expect_error(cross_validate(pd, z$tree, k = 3L, row_group = rep(c("p", "q"), 100)), "At least three groups")
  expect_warning(pigauto:::.cv_row_group(c(z$lab, "more"), pd), "last row that pigauto uses")
})

test_that("a trait that only one group measured stops with its name and what to do", {
  z <- group_table()
  z$d$only <- ifelse(z$lab == z$lab[1], stats::rnorm(nrow(z$d)), NA)
  pd <- preprocess_traits(z$d, z$tree, species_col = "species", log_transform = FALSE)
  expect_error(cross_validate(pd, z$tree, k = 3L, row_group = z$lab, verbose = FALSE), "only.*Leave this trait out of the table")
})
