# Found in an independent test of version 0.15.0.
cx_birds <- function() {
  d <- avonet300[c("Mass", "Wing.Length")]
  rownames(d) <- avonet300$Species_Key
  d
}
cx_quiet <- function(e) suppressWarnings(suppressMessages(e))

test_that("cross_validate() refuses empty seeds and uses a repeated seed once", {
  pd <- cx_quiet(preprocess_traits(cx_birds(), tree300))
  expect_error(cross_validate(pd, tree300, seeds = numeric(), verbose = FALSE), "one or more whole numbers")
  expect_error(cross_validate(pd, tree300, seeds = NA_real_, verbose = FALSE), "one or more whole numbers")
  one <- cx_quiet(cross_validate(pd, tree300, k = 3L, seeds = 1L, verbose = FALSE))
  expect_warning(two <- suppressMessages(cross_validate(pd, tree300, k = 3L, seeds = c(1, 1), verbose = FALSE)), "used once")
  expect_identical(two$summary, one$summary)
  expect_identical(two$n_reps, 1L)
})

test_that("cross_validate() warns about folds without a value of a trait", {
  d <- cx_birds()
  d$Mass[5:300] <- NA
  pd <- cx_quiet(preprocess_traits(d, tree300))
  said <- testthat::capture_warnings(cv <- suppressMessages(cross_validate(pd, tree300, k = 10L, seeds = 1L, verbose = FALSE)))
  said <- grep("folds empty", said, value = TRUE)
  expect_length(said, 1L)
  scored <- length(unique(cv$results$fold[cv$results$trait == "Mass"]))
  expect_match(said, sprintf("Mass (%d of 10 folds empty)", 10L - scored), fixed = TRUE)
  expect_no_match(said, "Wing.Length")
  full <- cx_quiet(preprocess_traits(cx_birds(), tree300))
  expect_no_warning(suppressMessages(cross_validate(full, tree300, k = 3L, seeds = 1L, verbose = FALSE)), message = "folds empty")
})

test_that("messages name the real problem of the table", {
  d <- cx_birds()
  off <- rbind(d, data.frame(Mass = NA, Wing.Length = 3, row.names = "Not_there"))
  expect_error(cx_quiet(multi_impute(off, tree300, m = 2L, verbose = FALSE)), "species on the tree is observed.*cannot be filled")
  d$Mass[1:9] <- NA
  for (nm in list(c("Mass", ""), c("Mass", NA))) {
    h <- d
    names(h) <- nm
    expect_error(cx_quiet(impute(h, tree300, verbose = FALSE)), "Column 2 of `traits` has no name")
    expect_error(cx_quiet(multi_impute(h, tree300, m = 2L, verbose = FALSE)), "Column 2 of `traits` has no name")
    expect_match(paste(cx_quiet(check_pigauto(h, tree300))$messages$text, collapse = " "), "Column 2 of `traits` has no name")
  }
  names(h) <- NULL
  expect_error(cx_quiet(impute(h, tree300, verbose = FALSE)), "Column 1 of `traits` has no name")
  d$sex <- rep(1:2, 150)
  expect_error(cx_quiet(impute(d, tree300, trait_types = c(sex = "binary"), verbose = FALSE)), "numbers 1 and 2", fixed = TRUE)
  expect_error(cx_quiet(trait_signal(d, tree300, trait_types = c(sex = "binary"))), "numbers 1 and 2", fixed = TRUE)
  d$sex <- factor(d$sex, levels = c(1, 2), labels = c("no", "yes"))
  expect_no_error(cx_quiet(preprocess_traits(d, tree300)))
})
