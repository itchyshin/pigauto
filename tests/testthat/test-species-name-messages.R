# Messages about species that do not match the tree name them, not only count them.

names_tree <- function() ape::read.tree(text = "((a:1,b:1):1,c:2);")

warning_text <- function(expr) {
  msg <- character()
  withCallingHandlers(expr, warning = function(w) {
    msg <<- c(msg, conditionMessage(w))
    invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage"))
  msg
}

test_that("the dropped-species warning names up to five species", {
  ghosts <- paste0("ghost", 1:7)
  traits <- data.frame(x = seq_len(10), row.names = c("a", "b", "c", ghosts))
  msg <- warning_text(preprocess_traits(traits, names_tree()))
  expect_length(msg, 1L)
  expect_match(msg, "7 species in traits not found in tree", fixed = TRUE)
  expect_match(msg, "Not found: ghost1, ghost2, ghost3, ghost4, ghost5 and 2 more.",
               fixed = TRUE)
  expect_false(grepl("ghost6", msg, fixed = TRUE))
  expect_match(msg, "See the article 'Match species names' (prepR4pcm can help).",
               fixed = TRUE)
})

test_that("a species column is named the same way, once per species", {
  traits <- data.frame(species = c("a", "b", "c", "Ghost bird", "Ghost bird"),
                       x = 1:5)
  msg <- warning_text(preprocess_traits(traits, names_tree(),
                                        species_col = "species"))
  expect_match(msg, "Not found: Ghost bird. See the article", fixed = TRUE)
})

test_that("the no-overlap error names the species", {
  traits <- data.frame(x = 1:2, row.names = c("Ghost one", "Ghost two"))
  err <- tryCatch(
    suppressWarnings(preprocess_traits(traits, names_tree())),
    error = conditionMessage
  )
  expect_match(err, "0 species in common", fixed = TRUE)
  expect_match(err, "Not found: Ghost one, Ghost two.", fixed = TRUE)
  expect_match(err, "See the article 'Match species names'", fixed = TRUE)
})

test_that("check_pigauto() prints the names that are not in the tree", {
  traits <- data.frame(x = c(1, NA, 3, 4), row.names = c("a", "b", "c", "Ghost bird"))
  check <- check_pigauto(traits, names_tree())
  out <- capture.output(print(check))
  expect_true(any(out == "  Not in the tree: Ghost bird"))
  expect_true(any(grepl("See the article 'Match species names'", out, fixed = TRUE)))
})

test_that("check_pigauto() adds no line when every name matches", {
  traits <- data.frame(x = c(1, NA, 3), row.names = c("a", "b", "c"))
  out <- capture.output(print(check_pigauto(traits, names_tree())))
  expect_false(any(grepl("Not in the tree", out, fixed = TRUE)))
})
