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
  expect_match(text, "in impute() and in multi_impute()", fixed = TRUE)   # (all trait types from 0.14.0)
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
  expect_false(grepl("size=0([^.]|$)", msg))    # a weight; size=0.37 is a score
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
  expect_match(plain, "A gate is the weight of the neural network", fixed = TRUE)
  expect_match(plain, "gated GNN component has zero weight", fixed = TRUE)
  expect_false(grepl("covariate", plain, fixed = TRUE))
  expect_match(say(matrix(0, 20, 1)),
               "linear covariate term can still contribute", fixed = TRUE)
})

test_that("a tip with no row can still be predicted from its relatives", {
  tree <- msg_tree()
  traits <- data.frame(size = c(1:8, NA, 10), row.names = paste0("sp", 1:10))
  msg <- paste(capture_messages(preprocess_traits(traits, tree)), collapse = "")
  expect_match(msg, "from its relatives. To get values for one, add a row", fixed = TRUE)
})

test_that("covariates with gaps are named and the fix is stated", {
  tree <- msg_tree()
  traits <- data.frame(size = stats::rnorm(12), row.names = tree$tip.label)
  cov <- data.frame(temp = stats::rnorm(12), rain = c(NA, stats::rnorm(11)),
                    row.names = tree$tip.label)
  expect_error(preprocess_traits(traits, tree, covariates = cov),
               "Column(s) with gaps: rain", fixed = TRUE)
  expect_error(preprocess_traits(traits, tree, covariates = cov),
               "move that column from `covariates` into `traits`", fixed = TRUE)
})

test_that("a tiny share is not shown as 0.0%", {
  expect_identical(.fmt_pct(3.7), "3.7%")
  expect_identical(.fmt_pct(100 * 1 / 2700), "<0.1%")
  expect_identical(.fmt_pct(0), "0.0%")
  tree <- msg_tree(30L)
  set.seed(2)
  big <- data.frame(a = stats::rnorm(30), row.names = tree$tip.label)
  big$a[1] <- NA
  res <- suppressMessages(suppressWarnings(
    impute(big, tree, gnn = FALSE, seed = 3L, verbose = FALSE)))
  txt <- paste(capture.output(print(res)), collapse = "\n")
  expect_match(txt, "1 targeted / 30 total", fixed = TRUE)
})

test_that("user-visible check text avoids internal words", {
  expect_false(grepl("Preflight", .report_contract_html(NULL, NULL)))
  mask <- matrix(FALSE, 2700L, 1L, dimnames = list(NULL, "a")); mask[1L] <- TRUE
  res <- structure(list(imputed_mask = mask), class = "pigauto_result")
  txt <- tryCatch(paste(capture.output(try(print(res), silent = TRUE)), collapse = "\n"),
                  error = function(e) "")
  expect_match(txt, "1 targeted / 2700 total (<0.1%)", fixed = TRUE)
})

test_that("results with repeated species rows show the number of rows", {
  tree <- msg_tree(30L)
  set.seed(4)
  traits <- data.frame(sp = rep(tree$tip.label, 2), size = stats::rnorm(60))
  traits$size[1:3] <- NA
  shown <- function(traits) {
    res <- suppressMessages(suppressWarnings(
      impute(traits, tree, species_col = "sp", seed = 3L, verbose = FALSE)))
    paste(capture.output(print(res)), collapse = "\n")
  }
  expect_match(shown(traits), "Rows    : 60", fixed = TRUE)
  expect_false(grepl("Rows    :", shown(traits[1:30, ]), fixed = TRUE))
  mi <- suppressMessages(suppressWarnings(multi_impute(
    traits, tree, species_col = "sp", m = 2L, draws_method = "conformal",
    seed = 3L, verbose = FALSE)))
  expect_match(paste(capture.output(print(mi)), collapse = "\n"), "Rows     : 60", fixed = TRUE)
})

test_that("impute() prints its steps, and verbose = FALSE stays silent about them", {
  tree <- msg_tree(30L)
  set.seed(2)
  traits <- data.frame(size = stats::rnorm(30), row.names = tree$tip.label)
  traits$size[1:3] <- NA
  say <- function(verbose) paste(capture_messages(suppressWarnings(
    impute(traits, tree, seed = 3L, verbose = verbose))), collapse = "")
  loud <- say(TRUE)
  expect_match(loud, "Step 1 of 3: preparing the tree (30 species).", fixed = TRUE)
  expect_match(loud, "Step 2 of 3: .*Step 3 of 3: ")
  expect_false(grepl("Step", say(FALSE), fixed = TRUE))
})

test_that("the no-overlap error names the column that holds the species", {
  tree <- msg_tree()
  traits <- data.frame(taxon = tree$tip.label, size = 1:12)
  err <- tryCatch(suppressWarnings(preprocess_traits(traits, tree)),
                  error = conditionMessage)
  expect_match(err, "Column `taxon` holds names from the tree", fixed = TRUE)
  expect_match(err, 'species_col = "taxon"', fixed = TRUE)
})

test_that("rows added with NA for tips without data are filled", {
  tree <- msg_tree(30L)
  set.seed(2)
  traits <- data.frame(size = stats::rnorm(28), diet = factor(rep(c("a", "b"), 14)),
                       row.names = tree$tip.label[1:28])
  new <- tree$tip.label[29:30]
  traits[new, ] <- NA
  out <- completed_data(suppressWarnings(
    impute(traits, tree, seed = 3L, verbose = FALSE)))
  expect_false(anyNA(out[new, ]))
})
