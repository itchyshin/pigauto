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

pr_label <- function(pred, data) {
  seen <- character()
  local_mocked_bindings(
    mtext = function(text, ...) seen <<- c(seen, text), .package = "pigauto")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  plot(pred, type = "scatter", data = data)
  seen
}

ids <- paste0("sp", 1:8)
truth <- c(2, 9, 4, 7, 1, 8, 3, 6)
shuffled <- c(5, 2, 8, 1, 7, 3, 6, 4)

test_that("a reordered table is matched to predictions by row name", {
  data <- data.frame(size = truth[shuffled], row.names = ids[shuffled])
  expect_identical(pr_label(pr_pred(ids, truth), data), "r = 1")
  expect_identical(pr_label(pr_pred(ids, truth), as.matrix(data)), "r = 1")
})

test_that("a species column is used when row names are automatic", {
  data <- data.frame(sp = ids[shuffled], size = truth[shuffled])
  expect_identical(pr_label(pr_pred(ids, truth), data), "r = 1")
})

test_that("a subset of species still pairs correctly", {
  data <- data.frame(size = truth[shuffled][1:5], row.names = ids[shuffled][1:5])
  expect_identical(pr_label(pr_pred(ids, truth), data), "r = 1")
})

test_that("unnamed data keep the documented pairing by position", {
  expect_identical(pr_label(pr_pred(ids, truth), data.frame(size = truth)),
                   "r = 1")
})

test_that("names that match no species warn and pair by position", {
  data <- data.frame(size = truth, row.names = paste0("row", 1:8))
  expect_warning(out <- pr_label(pr_pred(ids, truth), data), "by position")
  expect_identical(out, "r = 1")
})

test_that("repeated observations are matched within species", {
  obs_sp <- c("a", "a", "b", "b", "c", "c")
  values <- c(1, 5, 2, 9, 4, 7)
  data <- data.frame(sp = obs_sp, size = values)[c(5, 3, 1, 6, 4, 2), ]
  rownames(data) <- NULL
  expect_identical(pr_label(pr_pred(obs_sp, values, TRUE), data), "r = 1")
  expect_warning(pr_label(pr_pred(obs_sp, values, TRUE), data["size"]),
                 "by position")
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
  aligned <- .pigauto_align_observed(pred, traits)
  expect_equal(aligned$size, unname(internal))
})
