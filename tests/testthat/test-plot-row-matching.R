# plot(pred, data = ) must pair observed and predicted values by species.

pr_pred <- function(ids, values, multi = FALSE) {
  structure(list(
    imputed = data.frame(size = values,
                         row.names = if (multi) NULL else ids),
    trait_map = list(list(name = "size", type = "continuous")),
    multi_obs = multi,
    obs_species = if (multi) ids else NULL
  ), class = "pigauto_pred")
}

pr_label <- function(pred, data, ...) {
  seen <- character()
  local_mocked_bindings(
    legend = function(..., legend) seen <<- c(seen, legend), .package = "pigauto")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  plot(pred, type = "scatter", data = data, ...)
  seen
}

ids <- paste0("sp", 1:8)
truth <- c(2, 9, 4, 7, 1, 8, 3, 6)
shuffled <- c(5, 2, 8, 1, 7, 3, 6, 4)

test_that("a reordered table is matched to predictions by row name", {
  data <- data.frame(size = truth[shuffled], row.names = ids[shuffled])
  expect_identical(pr_label(pr_pred(ids, truth), data), "r = 1.00")
  expect_identical(pr_label(pr_pred(ids, truth), as.matrix(data)), "r = 1.00")
})

test_that("species_col names the key, whatever other columns hold", {
  data <- data.frame(mate = factor(ids[c(2:8, 1)]), sp = ids[shuffled],
                     size = truth[shuffled])
  expect_identical(pr_label(pr_pred(ids, truth), data, species_col = "sp"),
                   "r = 1.00")
})

test_that("columns are never guessed as the species key", {
  data <- data.frame(sp = ids[shuffled], size = truth[shuffled])
  expect_warning(out <- pr_label(pr_pred(ids, truth), data), "species_col")
  expect_false(identical(out, "r = 1.00"))
})

test_that("a supplied key that fails is an error, not pairing by position", {
  data <- data.frame(sp = paste0("x", 1:8), size = truth)
  pred <- pr_pred(ids, truth)
  expect_error(pr_label(pred, data, species_col = "sp"), "matches")
  expect_error(pr_label(pred, data, species_col = "nope"), "column")
  expect_error(pr_label(pred, as.matrix(data["size"]), species_col = "sp"),
               "column")
  twice <- data.frame(sp = c(ids, "sp1"), size = c(truth, 3))
  expect_error(pr_label(pred, twice, species_col = "sp"), "one row per species")
})

test_that("a subset of species still pairs correctly", {
  data <- data.frame(size = truth[shuffled][1:5], row.names = ids[shuffled][1:5])
  expect_identical(pr_label(pr_pred(ids, truth), data), "r = 1.00")
})

test_that("unnamed data keep the documented pairing by position", {
  expect_identical(pr_label(pr_pred(ids, truth), data.frame(size = truth)),
                   "r = 1.00")
})

test_that("names that match no species warn and pair by position", {
  data <- data.frame(size = truth, row.names = paste0("row", 1:8))
  expect_warning(out <- pr_label(pr_pred(ids, truth), data), "by position")
  expect_identical(out, "r = 1.00")
})

test_that("repeated observations are matched within species", {
  obs_sp <- c("a", "a", "b", "b", "c", "c")
  values <- c(1, 5, 2, 9, 4, 7)
  data <- data.frame(sp = obs_sp, size = values)[c(5, 3, 1, 6, 4, 2), ]
  rownames(data) <- NULL
  pred <- pr_pred(obs_sp, values, TRUE)
  expect_identical(pr_label(pred, data, species_col = "sp"), "r = 1.00")
  expect_warning(pr_label(pred, data["size"]), "species_col")
  # Which of a species' observations is missing cannot be known.
  expect_error(pr_label(pred, data[-1, ], species_col = "sp"),
               "observations")
})

test_that("matching reproduces the internal order of a repeated-species fit", {
  set.seed(8)
  tree <- ape::rcoal(10, tip.label = paste0("t", 1:10))
  traits <- data.frame(sp = sample(rep(tree$tip.label[1:9], 3)),
                       size = stats::rnorm(27))
  pd <- suppressMessages(preprocess_traits(traits, tree, species_col = "sp",
                                           log_transform = FALSE))
  tm <- pd$trait_map[[1]]
  internal <- pd$X_scaled[, 1] * tm$sd + tm$mean
  pred <- pr_pred(pd$obs_species, unname(internal), TRUE)
  aligned <- .pigauto_align_observed(pred, traits, species_col = "sp")
  expect_equal(aligned$size, unname(internal))
})

test_that("the held-out example aligns truth before using test indices", {
  set.seed(9)
  tree <- ape::rcoal(30, tip.label = paste0("t", 1:30))
  traits <- data.frame(a = stats::rnorm(30), b = stats::rnorm(30),
                       row.names = sample(tree$tip.label))
  traits$a[1:3] <- NA_real_
  result <- suppressMessages(suppressWarnings(
    impute(traits, tree, gnn = FALSE, seed = 2L, log_transform = FALSE,
           verbose = FALSE)))
  pred <- predict(result$fit, evaluation = TRUE)
  truth <- as.matrix(traits)[rownames(pred$imputed), ]
  fitted_on <- sweep(sweep(result$fit$X_scaled, 2, result$fit$norm$sds, "*"),
                     2, result$fit$norm$means, "+")
  expect_equal(unname(truth), unname(fitted_on), tolerance = 1e-8)
})

test_that("an out-of-tree ID never sends a keyed table back to position", {
  obs_sp <- c("a", "a", "b", "b", "c", "c")
  values <- c(1, 5, 2, 9, 4, 7)
  extra <- data.frame(sp = c("zz", obs_sp[c(5, 3, 1, 6, 4, 2)]),
                      size = c(100, values[c(5, 3, 1, 6, 4, 2)]))
  expect_no_warning(out <- pr_label(pr_pred(obs_sp, values, TRUE), extra,
                                    species_col = "sp"))
  expect_identical(out, "r = 1.00")
  one <- data.frame(sp = c("zz", ids[shuffled]), size = c(100, truth[shuffled]))
  expect_identical(pr_label(pr_pred(ids, truth), one, species_col = "sp"),
                   "r = 1.00")
})
