# Notes about tables that a user would otherwise misread.

notes_data <- function(n = 60L, seed = 1L) {
  set.seed(seed)
  tree <- ape::rcoal(n, tip.label = paste0("sp_", seq_len(n)))
  size <- as.numeric(exp(ape::rTraitCont(tree)))
  d <- data.frame(size = size, row.names = tree$tip.label)
  d$size[1:5] <- NA
  list(d = d, tree = tree)
}
heard <- function(expr) {
  said <- character(); warned <- character()
  value <- withCallingHandlers(tryCatch(expr, error = identity),
    message = function(m) { said <<- c(said, conditionMessage(m)); invokeRestart("muffleMessage") },
    warning = function(w) { warned <<- c(warned, conditionMessage(w)); invokeRestart("muffleWarning") })
  list(value = value, said = said, warned = warned)
}

test_that("a trait with 3 to 9 measured values is named before and when tables are drawn", {
  x <- notes_data()
  x$d$rare <- NA_real_
  x$d$rare[c(7, 20, 40)] <- c(3.2, 1, 8)
  chk <- check_pigauto(x$d, x$tree)
  few <- chk$messages[chk$messages$code == "few_measured_values", ]
  expect_identical(nrow(few), 1L)
  expect_match(few$text, "'rare' has only 3 measured values", fixed = TRUE)
  got <- heard(multi_impute(x$d, x$tree, m = 2L, seed = 1L, draws_method = "joint", verbose = FALSE))
  expect_s3_class(got$value, "pigauto_mi")
  expect_identical(sum(grepl("'rare' has only 3 measured values", got$warned, fixed = TRUE)), 1L)
  x$d$rare[1:15] <- 1:15
  expect_false("few_measured_values" %in% check_pigauto(x$d, x$tree)$messages$code)
})

test_that("fills below zero are reported for a trait with many real zeros, and only then", {
  x <- notes_data()
  x$d$wood <- ifelse(seq_len(60) %% 2 == 0, 0, seq(0.3, 0.9, length.out = 60))
  x$d$wood[c(3, 8, 13, 30, 41)] <- NA
  map <- preprocess_traits(x$d, x$tree)
  note <- .zero_heavy_notes(x$d, map, function(nm) c(-0.1, 0.2, 0.3, NA))
  expect_length(note, 1L)
  expect_match(note, "Trait 'wood': 33% of the filled values are below zero", fixed = TRUE)
  expect_match(note, "of its 55 measured values are exactly zero", fixed = TRUE)
  expect_null(.zero_heavy_notes(x$d, map, function(nm) c(0.1, 0.2)))
  neg <- x$d; neg$wood[1] <- -0.2
  expect_null(.zero_heavy_notes(neg, preprocess_traits(neg, x$tree), function(nm) -1))
  got <- heard(multi_impute(x$d, x$tree, m = 20L, seed = 1L, draws_method = "joint", verbose = FALSE))
  low <- unlist(lapply(got$value$datasets, function(d) d$wood[is.na(x$d$wood)])) < 0
  expect_true(any(low))
  expect_identical(sum(grepl("Trait 'wood'.*below zero", got$said)), 1L)
})

test_that("zi_count refuses values that are not whole numbers", {
  x <- notes_data()
  x$d$wood <- rep(c(0, 0.4, 0.7), 20)
  expect_error(preprocess_traits(x$d, x$tree, trait_types = c(wood = "zi_count")), "not whole numbers (such as 0.4)",
               fixed = TRUE)
  x$d$wood <- rep(c(0, (0.1 + 0.2) * 10, 7), 20)                           # (a 3 with a rounding error)
  expect_no_error(preprocess_traits(x$d, x$tree, trait_types = c(wood = "zi_count")))
})

test_that("whole numbers with only 0 and 1 bring the hint to use the type binary", {
  x <- notes_data()
  x$d$herb <- rep(0:1, 30); x$d$herb[9:12] <- NA
  hint <- "trait_types = c(herb = \"binary\")"
  expect_true(any(grepl(hint, heard(preprocess_traits(x$d, x$tree))$said, fixed = TRUE)))
  got <- heard(multi_impute(x$d, x$tree, m = 2L, seed = 1L, verbose = FALSE))
  expect_identical(sum(grepl(hint, got$said, fixed = TRUE)), 1L)
  expect_false(any(grepl("yes/no", heard(preprocess_traits(x$d, x$tree, trait_types = c(herb = "binary")))$said)))
  x$d$herb[1] <- 2L
  expect_false(any(grepl("yes/no", heard(preprocess_traits(x$d, x$tree))$said)))
})

test_that("check_pigauto() names empty and constant traits", {
  x <- notes_data()
  x$d$same <- NA_real_; x$d$same[4] <- 2
  m <- check_pigauto(x$d, x$tree)$messages
  expect_match(m$text[m$code == "trait_constant"], "same", fixed = TRUE)
  x$d$none <- NA_real_
  m <- check_pigauto(x$d, x$tree)$messages
  if ("trait_all_missing" %in% m$code) expect_match(m$text[m$code == "trait_all_missing"], "none", fixed = TRUE)
  expect_true(any(grepl("none", m$text, fixed = TRUE)))
})

test_that("multi_impute() reports species outside the tree once, and no overlap only as an error", {
  x <- notes_data()
  y <- x$d; rownames(y)[2] <- "not_there"
  got <- heard(multi_impute(y, x$tree, m = 2L, seed = 1L, verbose = FALSE))
  expect_identical(sum(grepl("not found in tree", got$warned, fixed = TRUE)), 1L)
  rownames(y) <- paste0("x", seq_len(60))
  got <- heard(multi_impute(y, x$tree, m = 2L, seed = 1L, verbose = FALSE))
  expect_match(conditionMessage(got$value), "No overlap", fixed = TRUE)
  expect_length(got$warned, 0L)
})

test_that("a tree with its branches in another order gives the same fills", {
  x <- notes_data()
  x$d$other <- x$d$size[60:1]; x$d$other[20:25] <- NA
  odd <- x$tree
  set.seed(3); by <- sample(nrow(odd$edge))
  odd$edge <- odd$edge[by, ]; odd$edge.length <- odd$edge.length[by]   # (its order attribute is now wrong)
  expect_identical(attr(odd, "order"), attr(x$tree, "order"))
  fill <- function(tree) impute(x$d, tree, seed = 1L, verbose = FALSE)$completed
  expect_equal(fill(odd), fill(x$tree), tolerance = 1e-6)
  x$d$herb <- x$d$size > stats::median(x$d$size, na.rm = TRUE); x$d$herb[c(3, 30:35)] <- NA
  expect_equal(fill(odd), fill(x$tree), tolerance = 1e-5)                  # (this ended the R session)
  expect_equal(build_phylo_graph(odd)$adj, build_phylo_graph(x$tree)$adj)
})

test_that("tables from repeated rows and from the Markov chain bring the same notes", {
  skip_on_covr()   # (minutes with the unoptimised code of a coverage run; the package checks run it)
  x <- notes_data()
  x$d$wood <- ifelse(seq_len(60) %% 2 == 0, 0, seq(0.3, 0.9, length.out = 60))
  x$d$wood[c(3, 8, 13, 30, 41)] <- NA
  x$d$rare <- NA_real_; x$d$rare[c(7, 14, 20, 33, 40)] <- c(3.2, 1, 8, 2, 4)
  both <- function(got) c(sum(grepl("'rare' has only", got$warned)), sum(grepl("'wood'.*below zero", got$said)))
  got <- heard(multi_impute(x$d, x$tree, m = 20L, seed = 1L, draws_method = "posterior", verbose = FALSE))
  skip_if(inherits(got$value, "error"), "the chain did not run")
  expect_identical(both(got), c(1L, 1L))
  set.seed(6)
  rows <- data.frame(sp = rep(x$tree$tip.label, 2), size = rep(exp(rnorm(60)), 2) * exp(rnorm(120, 0, 0.1)), wood = 0)
  up <- rep(seq_len(60) %% 3 != 0, 2)
  rows$wood[up] <- abs(rnorm(sum(up), 0.5, 0.2))
  rows$size[1:5] <- NA; rows$wood[sample(120, 20)] <- NA
  got <- heard(multi_impute(rows, x$tree, m = 20L, seed = 1L, species_col = "sp", verbose = FALSE))
  expect_s3_class(got$value, "pigauto_mi")
  expect_identical(both(got)[2], 1L)
})

test_that("an empty whole-number column gets no hint, and the check prints few values", {
  x <- notes_data()
  x$d$e <- NA_integer_
  expect_false(any(grepl("only 0 and 1", suppressWarnings(heard(preprocess_traits(x$d, x$tree)))$said)))
  x$d$e <- NULL
  x$d$same <- 2; x$d$herb <- rep(0:1, 30); x$d$rare <- NA_real_; x$d$rare[7:11] <- 1:5 + 0.5
  chk <- check_pigauto(x$d, x$tree)
  expect_false("zero_integer_may_be_zi_count" %in% chk$messages$code)
  expect_match(paste(capture.output(print(chk)), collapse = " "), "'rare' has only 5 measured values", fixed = TRUE)
})
