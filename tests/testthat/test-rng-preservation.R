test_that("impute scopes explicit seeds and uses the caller stream for NULL", {
  skip_on_covr()   # (minutes with the unoptimised code of a coverage run; the package checks run it)
  withr::local_preserve_seed()
  traits <- avonet300
  rownames(traits) <- traits$Species_Key
  traits$Species_Key <- NULL
  traits <- traits[c("Mass", "Beak.Length_Culmen", "Migration")]   # (three traits: quicker)

  run <- function(seed) suppressWarnings(impute(
    traits, tree300, gnn = FALSE, seed = seed, verbose = FALSE
  ))

  set.seed(5)
  before <- .Random.seed
  first <- run(7)
  expect_identical(.Random.seed, before)

  set.seed(456)
  before <- .Random.seed
  second <- run(7)
  expect_identical(.Random.seed, before)
  expect_identical(first$completed, second$completed)

  invisible(run(NULL))
  expect_false(identical(.Random.seed, before))

  rm(".Random.seed", envir = .GlobalEnv)
  invisible(run(7))
  expect_false(exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
})
