test_that("wrong settings and trees are named in the message, without a warning about another model", {
  tree <- ape::rtree(12); d <- data.frame(a = exp(stats::rnorm(12)), b = stats::rnorm(12), row.names = tree$tip.label)
  for (bad in list(NA, NULL, c(TRUE, FALSE), "a")) {
    expect_error(preprocess_traits(d, tree, log_transform = bad), "'log_transform' must be TRUE or FALSE", fixed = TRUE)
    expect_error(impute(d, tree, log_transform = bad, verbose = FALSE), "'log_transform' must be TRUE or FALSE", fixed = TRUE)
  }
  other <- tree; other$tip.label[1:3] <- c("x1", "x2", "x3")
  expect_no_warning(expect_error(fit_baseline(preprocess_traits(d, tree), other), "not in `tree`"))
  d$o <- factor(rep(c("low", "high"), 6), ordered = TRUE)
  skip_if_not_installed("phylolm")
  expect_equal(trait_signal(d["o"], tree)$status, "too_few_tips")   # (an ordered factor is taken too, #419)
})

test_that("make_missing_splits() names a wrong fraction or driver column", {
  X <- matrix(stats::rnorm(60), 20, dimnames = list(NULL, c("a", "b", "c")))
  for (bad in list(NA, c(0.2, 0.3), 0, "a")) {
    expect_error(make_missing_splits(X, missing_frac = bad), "'missing_frac' must be", fixed = TRUE)
    expect_error(make_missing_splits(X, val_frac = bad), "'val_frac' must be", fixed = TRUE)
  }
  split <- function(col) make_missing_splits(X, seed = 1, mechanism = "MAR_trait", mechanism_args = list(driver_col = col))
  for (bad in list(0, 9, 1:2, "z", "2", NA)) expect_error(split(bad), "'driver_col' must be", fixed = TRUE)
  expect_identical(split("b")$val_idx, split(2)$val_idx)
})

test_that("numbers stored as text are reported, with the values that are not numbers", {
  withr::local_seed(4)
  tree <- ape::rcoal(40)
  d <- data.frame(mass = as.character(round(exp(rnorm(40, 3)), 1)), size = rnorm(40), row.names = tree$tip.label)
  d$mass[1:3] <- c("n/a", "1,200", NA)
  check <- check_pigauto(d, tree)
  expect_identical(check$status, "ready_with_warnings")
  note <- check$messages[check$messages$code == "numbers_as_text", ]
  expect_match(note$text, "'mass' holds mostly numbers but is stored as text.*Not a number: \"n/a\", \"1,200\"")
  expect_false("names_as_trait" %in% check$messages$code)
  expect_error(multi_impute(d, tree, m = 2L, verbose = FALSE), "'mass' holds mostly numbers.*make the column numeric")
  d$mass <- factor(d$mass)
  expect_true("numbers_as_text" %in% check_pigauto(d, tree)$messages$code)
  # Codes of classes, real classes, declared traits and numeric columns get no such note.
  d$mass <- NULL
  d$code <- factor(rep(1:8, 5)); d$diet <- rep(c("plants", "2 meals", "3", "4"), 10); d$size[2] <- NA
  expect_false("numbers_as_text" %in% check_pigauto(d, tree)$messages$code)
  d$many <- as.character(rep(1:10, 4))
  expect_true("numbers_as_text" %in% check_pigauto(d, tree)$messages$code)
  expect_false("numbers_as_text" %in% check_pigauto(d, tree, trait_types = c(many = "categorical"))$messages$code)
})

test_that("completed_data() of a multi_impute() result names the function to use", {
  expect_error(completed_data(structure(list(datasets = list(1, 2)), class = "pigauto_mi")), "holds 2 completed data sets. Use get_imputed_datasets()", fixed = TRUE)
})
