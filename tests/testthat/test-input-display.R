test_that("input check reports matches, repeated species and missing counts", {
  tree <- ape::read.tree(text = "((a:1,b:1):1,c:2);")
  traits <- data.frame(species = c("a", "a", "b"), mass = c(1, NA, 2))
  check <- check_pigauto(traits, tree, species_col = "species")
  output <- paste(capture.output(print(check)), collapse = "\n")
  expect_match(output, "Matched species: 2 of 2 in the table (3 tree tips)", fixed = TRUE)
  expect_match(output, "Repeated rows detected for 1 species", fixed = TRUE)
  expect_match(output, "mass: 1 of 3", fixed = TRUE)
})

test_that("preprocessing counts missing input values before latent encoding", {
  tree <- ape::read.tree(text = "((a:1,b:1):1,c:2);")
  traits <- data.frame(mass = c(2, NA), count = c(0L, 1L),
                       row.names = c("a", "b"))
  pd <- suppressMessages(preprocess_traits(traits, tree,
                                           trait_types = c(count = "zi_count")))
  output <- paste(capture.output(print(pd)), collapse = "\n")
  expect_match(output, "mass: 1 of 2", fixed = TRUE)
  expect_match(output, "count: 0 of 2", fixed = TRUE)
})
