# far_from_relatives(): flags filled values whose species is far from measured relatives.

make_far_result <- function() {
  # Clade A: 12 species, all close together. Clade B: 4 species, far from A.
  # a12 (filled) sits next to measured relatives; b1-b3 (filled) have only b4 near them.
  a_len <- c(rep(0.1, 11), 0.05)
  a <- paste0("a", 1:12); b <- paste0("b", 1:4)
  nwk <- paste0("((", paste0(a, ":", a_len, collapse = ","), "):1,(",
                paste0(b, ":0.1", collapse = ","), "):1);")
  tree <- ape::read.tree(text = nwk)
  sp <- c(a, b)
  mask <- matrix(FALSE, nrow = 16, ncol = 1, dimnames = list(sp, "x"))
  mask[c("a12", "b1", "b2", "b3"), "x"] <- TRUE
  completed <- data.frame(x = seq_len(16) / 10, row.names = sp)
  structure(list(completed = completed, imputed_mask = mask, tree = tree,
                 data = list(species_names = sp, multi_obs = FALSE,
                             trait_map = list(x = list(name = "x", type = "continuous"))),
                 check = NULL),
            class = "pigauto_result")
}

test_that("a filled value with no close measured relative is marked far, one beside relatives is not", {
  res <- make_far_result()
  fr <- far_from_relatives(res)
  expect_named(fr, c("species", "trait", "value", "distance", "share_closer", "far"))
  expect_equal(sort(fr$species), c("a12", "b1", "b2", "b3"))
  expect_identical(fr$far[fr$species == "a12"], FALSE)
  expect_true(all(fr$far[fr$species %in% c("b1", "b2", "b3")]))
  expect_equal(attr(fr, "quantile"), 0.9)
  # hand check for b1: nearest measured are b4 (0.2) and four of A (2.2)
  expect_equal(fr$distance[fr$species == "b1"], (0.2 + 4 * 2.2) / 5, tolerance = 1e-8)
})

test_that("the cut-off is respected and validated", {
  res <- make_far_result()
  expect_false(any(far_from_relatives(res, quantile = 0.999)$far))
  expect_error(far_from_relatives(res, quantile = 1), "between 0 and 1")
  expect_error(far_from_relatives(res, quantile = "a"), "between 0 and 1")
  expect_error(far_from_relatives(list()), "pigauto_result")
})

test_that("it refuses results with several rows per species", {
  res <- make_far_result()
  res$data$multi_obs <- TRUE
  expect_error(far_from_relatives(res), "one row per species")
})

test_that("fewer than two measured species give NA distance and no flag", {
  res <- make_far_result()
  res$imputed_mask[, "x"] <- TRUE
  res$imputed_mask["a1", "x"] <- FALSE
  fr <- far_from_relatives(res)
  expect_true(all(is.na(fr$distance)))
  expect_true(all(is.na(fr$far)))
})

test_that("only continuous traits are listed and counted", {
  res <- make_far_result()
  res$completed$b <- factor(rep(c("no", "yes"), 8))
  res$imputed_mask <- cbind(res$imputed_mask, b = res$imputed_mask[, "x"])
  res$data$trait_map$b <- list(name = "b", type = "binary")
  expect_identical(unique(far_from_relatives(res)$trait), "x")
  expect_true(any(grepl("3 of 4 filled continuous values", capture.output(print(res)))))
})

test_that("species are matched by name, not by row order", {
  res <- make_far_result()
  ref <- far_from_relatives(res)
  ord <- c(16:9, 1:8)
  mixed <- res
  mixed$completed <- res$completed[ord, , drop = FALSE]
  mixed$imputed_mask <- res$imputed_mask[ord, , drop = FALSE]
  fr <- far_from_relatives(mixed)
  expect_equal(fr$distance[match(ref$species, fr$species)], ref$distance)
  expect_equal(fr$share_closer[match(ref$species, fr$species)], ref$share_closer)

  in_column <- mixed
  in_column$completed$species <- rownames(mixed$completed)
  rownames(in_column$completed) <- NULL
  expect_error(far_from_relatives(in_column), "matches a tip of the tree")
  expect_no_error(capture.output(print(in_column)))
  in_column$check <- list(species = list(species_col = "species"))
  expect_equal(far_from_relatives(in_column)$distance, fr$distance)
})

test_that("species outside the tree and cells without a prediction are not listed", {
  res <- make_far_result()
  res$completed["zz", "x"] <- 1
  res$imputed_mask <- rbind(res$imputed_mask, zz = TRUE)
  res$completed["b1", "x"] <- NA
  expect_equal(sort(far_from_relatives(res)$species), c("a12", "b2", "b3"))
})

test_that("equal distances are not far, and the cut-off itself is", {
  star <- make_far_result()
  star$tree <- ape::read.tree(text = paste0("(", paste0(star$tree$tip.label, ":1", collapse = ","), ");"))
  fr <- far_from_relatives(star)
  expect_equal(fr$share_closer, rep(0.5, 4))
  expect_false(any(fr$far))
  expect_true(all(far_from_relatives(star, quantile = 0.5)$far))
  expect_false(any(grepl("Far from relatives", capture.output(print(star)))))
})

test_that("it does not change the completed data or the stored prediction", {
  res <- make_far_result()
  before <- res
  invisible(far_from_relatives(res))
  expect_identical(res, before)
})

test_that("print shows one note when values are far, and none otherwise", {
  res <- make_far_result()
  out <- capture.output(print(res))
  expect_equal(sum(grepl("Far from relatives: 3 of 4 filled continuous values", out)), 1L)
  expect_true(any(grepl("Other values are not shown to be safe", out)))
  res$imputed_mask["b1", "x"] <- FALSE
  res$imputed_mask["b2", "x"] <- FALSE
  res$imputed_mask["b3", "x"] <- FALSE
  out2 <- capture.output(print(res))
  expect_false(any(grepl("Far from relatives", out2)))
})

test_that("it works on a real impute() result", {
  skip_if_not_installed("torch")
  skip_if(!torch::torch_is_installed(), "torch backend not installed")
  set.seed(11)
  tree <- ape::rcoal(40); tree$tip.label <- paste0("sp", 1:40)
  x <- as.numeric(t(chol(ape::vcv(tree) / max(ape::vcv(tree)) + diag(1e-8, 40))) %*% rnorm(40))
  df <- data.frame(t1 = x, t2 = x + rnorm(40, sd = 0.3), row.names = tree$tip.label)
  df$t1[c(3, 9, 20)] <- NA
  df$t2[c(5, 6)] <- NA
  res <- suppressWarnings(impute(df, tree, epochs = 10L, verbose = FALSE, seed = 1))
  fr <- far_from_relatives(res)
  expect_equal(nrow(fr), sum(res$imputed_mask))
  expect_true(all(fr$share_closer >= 0 & fr$share_closer <= 1, na.rm = TRUE))
  expect_type(fr$far, "logical")
})
