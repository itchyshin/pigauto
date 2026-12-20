# Console messages that users reported as misleading (#318, #320).

msg_tree <- function(n = 12L) {
  set.seed(1)
  ape::rcoal(n, tip.label = paste0("sp", seq_len(n)))
}

test_that("a tree-only tip is not said to appear as an all-NA row", {
  tree <- msg_tree()
  traits <- data.frame(size = c(1:8, NA, 10), row.names = paste0("sp", 1:10))
  msg <- paste(capture_messages(preprocess_traits(traits, tree)), collapse = "")
  expect_match(msg, "2 tree tip(s) have no row in `traits`", fixed = TRUE)
  expect_match(msg, "add a row", fixed = TRUE)
  expect_false(grepl("all-NA rows", msg, fixed = TRUE))
})

test_that("check_pigauto names the repeated species and says it is allowed", {
  tree <- msg_tree()
  traits <- data.frame(sp = c(paste0("sp", 1:12), "sp1", "sp2"), size = 1:14)
  m <- check_pigauto(traits, tree, species_col = "sp")$messages
  hit <- m[m$code == "repeated_species_rows", ]
  text <- paste(unlist(hit), collapse = " ")
  expect_match(text, "2 species have more than one row (sp1, sp2)", fixed = TRUE)
  expect_match(text, "separate measurements", fixed = TRUE)
})

test_that("read_traits says how to use repeated measurements", {
  x <- data.frame(sp = c("a", "a", "b"), size = 1:3)
  expect_error(read_traits(x, species_col = "sp"), "Duplicate species names")
  expect_error(read_traits(x, species_col = "sp"), "species_col")
  expect_error(read_traits(x, species_col = "sp"), "read.csv", fixed = TRUE)
})

test_that("gnn = FALSE says that no network was trained", {
  tree <- msg_tree(30L)
  set.seed(2)
  traits <- data.frame(size = stats::rnorm(30), row.names = tree$tip.label)
  traits$size[1:3] <- NA
  msg <- capture_messages(suppressWarnings(
    impute(traits, tree, gnn = FALSE, seed = 3L, verbose = TRUE)))
  msg <- paste(msg, collapse = "")
  expect_match(msg, "Calibrated gates:", fixed = TRUE)
  expect_match(msg, "no neural network was trained", fixed = TRUE)
  expect_false(grepl("zero weight", msg, fixed = TRUE))
})

test_that("zero gates speak only of the gated GNN component", {
  tm <- list(type = "binary", latent_cols = 1L, name = "binary")
  truth <- matrix(rep(c(0, 1), 10), ncol = 1)
  mu <- matrix(ifelse(truth == 1, 2, -2), ncol = 1)
  say <- function(fixed_cal) {
    paste(capture_messages(calibrate_gates(
      list(tm), mu, -mu, truth, matrix(TRUE, 20, 1), gate_grid = c(0, 0.5, 1),
      gate_cap = 1, seed = 23, verbose = TRUE, fixed_cal = fixed_cal)),
      collapse = "")
  }
  plain <- say(NULL)
  expect_match(plain, "gated GNN component has zero weight", fixed = TRUE)
  expect_false(grepl("covariate", plain, fixed = TRUE))
  expect_match(say(matrix(0, 20, 1)),
               "linear covariate term can still contribute", fixed = TRUE)
})
