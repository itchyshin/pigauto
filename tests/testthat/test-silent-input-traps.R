# Inputs that used to give a wrong answer without a word.

.sit_table <- function(n = 40L) {
  set.seed(11)
  tree <- ape::rcoal(n, tip.label = paste0("sp", seq_len(n)))
  x <- as.numeric(ape::rTraitCont(tree))
  df <- data.frame(mass = exp(x), noct = ifelse(x > stats::median(x), "yes", "no"),
                   row.names = tree$tip.label)
  list(tree = tree, df = df)
}

test_that("blank text cells are reported by name and number", {
  s <- .sit_table()
  s$df$noct[1:3] <- c("", "  ", "")
  s$df$mass[4:6] <- NA
  expect_warning(preprocess_traits(s$df, s$tree), "Blank text.*noct \\(3\\)")
  chk <- suppressWarnings(check_pigauto(s$df, s$tree))
  expect_identical(chk$status, "ready_with_warnings")
  expect_true(any(grepl("noct (3)", chk$messages$text, fixed = TRUE)))
  w <- testthat::capture_warnings(
    impute(s$df, s$tree, verbose = FALSE, seed = 1L))
  expect_true(any(grepl("noct (3)", w, fixed = TRUE)))
})

test_that("a table with NA for its gaps gives no blank-cell warning", {
  s <- .sit_table()
  s$df$noct[1:3] <- NA
  w <- testthat::capture_warnings(preprocess_traits(s$df, s$tree))
  expect_false(any(grepl("Blank text", w)))
})

test_that("read_traits() returns a data.frame that keeps species names", {
  # The class of a tibble, without needing the tibble package.
  tb <- structure(data.frame(species = c("a", "b", "c"), mass = 1:3, wing = 4:6),
                  class = c("tbl_df", "tbl", "data.frame"))
  out <- read_traits(tb)
  expect_identical(class(out), "data.frame")
  expect_identical(rownames(out["mass"]), c("a", "b", "c"))
})

test_that("the scatter plot draws each prediction's own interval", {
  pred <- structure(list(
    trait_map = list(list(name = "mass", type = "continuous")),
    trait_names = "mass",
    imputed = data.frame(mass = c(1, 10, 100), row.names = c("a", "b", "c")),
    conformal_lower = matrix(c(.5, 5, 50), dimnames = list(NULL, "mass")),
    conformal_upper = matrix(c(2, 20, 200), dimnames = list(NULL, "mass"))),
    class = "pigauto_pred")
  drawn <- NULL
  testthat::local_mocked_bindings(segments = function(x0, y0, x1, y1, ...) {
    drawn <<- list(x0 = x0, y0 = y0, x1 = x1, y1 = y1)
    graphics::segments(x0, y0, x1, y1, ...)
  }, .package = "pigauto")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  plot(pred, data = data.frame(mass = c(1.5, NA, 300), row.names = c("a", "b", "c")))
  expect_equal(unname(drawn$x0), c(1.5, 300))
  expect_equal(unname(drawn$y0), c(.5, 50))
  expect_equal(unname(drawn$y1), c(2, 200))
  expect_true(graphics::par("ylog"))                # (values from 0.5 to 300)
  expect_true(10^graphics::par("usr")[4] >= 200)
})

test_that("falling back to the average because of covariates is said plainly", {
  s <- .sit_table()
  s$df <- s$df["mass"]
  s$df$mass[1:10] <- NA
  id <- data.frame(name = rownames(s$df), row.names = rownames(s$df))
  w <- testthat::capture_warnings(
    r <- impute(s$df, s$tree, covariates = id, verbose = FALSE, seed = 1L))
  expect_equal(length(unique(round(completed_data(r)$mass[1:10], 8))), 1L)
  expect_true(any(grepl("average of the measured values", w)))
  expect_false(any(grepl("were not used to predict", w)))
})

test_that("text in another encoding is not an error, and is not blank", {
  s <- .sit_table()
  s$df$noct[s$df$noct == "yes"] <- "oui\xe9"
  s$df$mass[1:3] <- NA
  w <- testthat::capture_warnings(pd <- preprocess_traits(s$df, s$tree))
  expect_s3_class(pd, "pigauto_data")
  expect_false(any(grepl("Blank text", w)))
  expect_identical(pigauto:::.is_blank_text(c("", " \t", NA, "a", "\xe9")),
                   c(TRUE, TRUE, FALSE, FALSE, FALSE))
})

test_that("a blank in a row that is not modelled is not reported", {
  s <- .sit_table()
  s$df$noct[1] <- ""
  tree <- ape::drop.tip(s$tree, rownames(s$df)[1])
  w <- testthat::capture_warnings(preprocess_traits(s$df, tree))
  expect_false(any(grepl("Blank text", w)))
})

test_that("for a zero-inflated count only the size is said to be averaged", {
  tm <- list(z = list(name = "z", type = "zi_count", latent_cols = 1:2),
             m = list(name = "m", type = "continuous", latent_cols = 3L))
  pd <- list(X_scaled = matrix(NA_real_, 2, 3), trait_map = tm, multi_obs = FALSE)
  w <- testthat::capture_warnings(.warn_unused_covariates(c(FALSE, NA, NA), pd))
  expect_match(w, "could not be used to predict: z, m", fixed = TRUE)
  expect_match(w, "For z, this applies only to the size of the count", fixed = TRUE)
})
