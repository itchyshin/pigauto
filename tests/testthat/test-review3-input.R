# Third outside review: tables that are read, matched and described.

r3_tree <- function(n = 16L, labels = paste0("t", seq_len(n)), seed = 10L) {
  withr::local_seed(seed)
  tree <- ape::rtree(n)
  tree$tip.label <- labels
  tree
}

r3_pd <- function(...) suppressMessages(preprocess_traits(..., log_transform = FALSE))

# The covariate `v` in its own units, by species.
r3_v <- function(pd) {
  v <- pd$covariates[, "v"] * pd$cov_sds[["v"]] + pd$cov_means[["v"]]
  stats::setNames(v, pd$obs_species %||% pd$species_names)
}

r3_tip_order <- function(tree) {       # same tree, tips numbered in reverse
  n <- length(tree$tip.label)
  out <- tree
  out$tip.label <- rev(tree$tip.label)
  tip <- out$edge <= n
  out$edge[tip] <- n + 1L - tree$edge[tip]
  out
}

# ---- species called "1", "2", ... --------------------------------------------

test_that("species names given as \"1\"..\"n\" pair covariates by name", {
  u <- 1:16
  tree <- r3_tree(labels = as.character(u))
  a <- data.frame(x = sin(u), row.names = as.character(u))
  cv <- data.frame(v = as.numeric(u), row.names = as.character(u))
  shuffled <- a[c(16:9, 1:8), , drop = FALSE]
  for (covs in list(cv, as.matrix(cv), cv[16:1, , drop = FALSE],
                    data.frame(v = as.numeric(u), row.names = u))) {
    expect_warning(pd <- r3_pd(shuffled, tree, covariates = covs), "were taken as species")
    expect_no_warning(r3_pd(a, tree, covariates = cv))
    expect_equal(r3_v(pd), stats::setNames(as.numeric(u), u))
  }
  # with a species column in `traits` only
  by_col <- data.frame(id = as.integer(rownames(shuffled)), x = shuffled$x)
  expect_error(r3_pd(by_col, tree, species_col = "id", covariates = cv),
               "Add the 'id' column")
  expect_no_warning(pd <- r3_pd(by_col, tree, species_col = "id",
                                covariates = data.frame(id = u, v = as.numeric(u))))
  expect_equal(r3_v(pd), stats::setNames(as.numeric(u), u))
  # model.matrix() keeps the row numbers of the table as text
  by_col$v <- as.numeric(by_col$id)
  mm <- stats::model.matrix(~v, by_col)[, "v", drop = FALSE]
  expect_error(r3_pd(by_col[c("id", "x")], tree, species_col = "id", covariates = mm),
               "species or row numbers")
  # a species without its row is an error, not a pairing by position
  tree$tip.label[16] <- "17"
  rownames(shuffled)[rownames(shuffled) == "16"] <- "17"
  expect_error(r3_pd(shuffled, tree, covariates = cv), "Unmatched species: 17")
})

test_that("the order of the traits does not change fills for such species", {
  u <- 1:16
  tree <- r3_tree(labels = as.character(u))
  a <- data.frame(x = sin(u), row.names = as.character(u))
  a$x[1] <- NA
  cv <- data.frame(v = sin(u), row.names = as.character(u))
  fill <- function(a) suppressWarnings(impute(
    a, tree, covariates = cv, seed = 3, verbose = FALSE))$completed["1", "x"]
  expect_equal(fill(a), fill(a[16:1, , drop = FALSE]))
})

test_that("row numbers follow position, and a clash is said", {
  u <- 1:16
  tree <- r3_tree(labels = as.character(u))
  a <- data.frame(x = sin(u), row.names = as.character(u))
  cv <- data.frame(v = as.numeric(u))
  expect_no_warning(r3_pd(a, tree, covariates = cv))
  expect_warning(pd <- r3_pd(a[16:1, , drop = FALSE], tree, covariates = cv),
                 "by position.*another order.*as row names, as text")
  expect_equal(unname(r3_v(pd)), as.numeric(16:1))
  # row numbers of the traits left by sorting, covariates not sorted
  tree2 <- r3_tree()
  d <- data.frame(sp = tree2$tip.label, x = sin(u))
  expect_warning(r3_pd(d[16:1, ], tree2, species_col = "sp", covariates = cv),
                 "by position.*add the 'sp' column")
  # both cut from one table: right, and silent
  d$v <- as.numeric(u)
  expect_no_warning(pd <- r3_pd(d[16:1, c("sp", "x")], tree2, species_col = "sp",
                                covariates = d[16:1, "v", drop = FALSE]))
  expect_equal(r3_v(pd)[d$sp], stats::setNames(d$v, d$sp))
})

test_that("traits without row names say how rows became species", {
  tree <- r3_tree(labels = as.character(1:16))
  expect_message(preprocess_traits(data.frame(x = sin(1:16)), tree,
                                   log_transform = FALSE), "no row names of its own")
  expect_no_message(preprocess_traits(
    data.frame(x = sin(1:16), row.names = as.character(1:16)), tree,
    log_transform = FALSE))
})

# ---- repeated rows -----------------------------------------------------------

test_that("row names that both tables share pair repeated rows", {
  tree <- r3_tree()
  d <- data.frame(sp = rep(tree$tip.label, each = 2), x = sin(1:32),
                  v = as.numeric(1:32), row.names = paste0("bird", 1:32))
  want <- d$v[order(match(d$sp, tree$tip.label))]
  o <- c(2:1, 32:3)
  expect_no_warning(pd <- r3_pd(d[c("sp", "x")], tree, species_col = "sp",
                                covariates = d[o, c("sp", "v")]))
  expect_equal(unname(r3_v(pd)), want)
  # the same row names as text, whichever table is in another order
  e <- d; rownames(e) <- as.character(1:32); attr(e, "row.names") <- as.character(1:32)
  for (k in 1:2) {
    pd <- r3_pd(e[if (k == 1) o else 1:32, c("sp", "x")], tree, species_col = "sp",
                covariates = e[if (k == 2) o else 1:32, "v", drop = FALSE])
    expect_equal(pd$X_original$x, sin(r3_v(pd)), ignore_attr = TRUE)
  }
  # row numbers may come from two files, so only a warning
  rownames(d) <- NULL
  expect_warning(r3_pd(d[c("sp", "x")], tree, species_col = "sp",
                       covariates = d[o, c("sp", "v")]), "show another order")
  expect_no_warning(r3_pd(d[c("sp", "x")], tree, species_col = "sp",
                          covariates = d[c("sp", "v")]))
})

test_that("covariate rows left over for a species are said", {
  tree <- r3_tree()
  d <- data.frame(sp = tree$tip.label, x = sin(1:16))
  cv <- data.frame(sp = tree$tip.label[c(1:16, 3)], v = c(1:16, 99))
  expect_warning(pd <- r3_pd(d, tree, species_col = "sp", covariates = cv),
                 "more rows than `traits` for: t3")
  expect_equal(r3_v(pd)[["t3"]], 3)
})

test_that("held-out cells of repeated rows do not depend on the tip order", {
  withr::local_options(pigauto.mar_shift = TRUE)
  tree <- r3_tree()
  b <- data.frame(sp = rep(tree$tip.label, each = 2), x = c(NA, 2:32) * 1.0)
  held <- function(tree, b) {
    pd <- r3_pd(b, tree, species_col = "sp")
    s <- make_missing_splits(pd$X_scaled, val_frac = 0.5, seed = 3,
                             trait_map = pd$trait_map)
    lapply(s[c("val_idx", "test_idx")], function(i) sort(pd$X_original$x[i]))
  }
  other <- r3_tip_order(tree)
  expect_equal(ape::cophenetic.phylo(other)[tree$tip.label, tree$tip.label],
               ape::cophenetic.phylo(tree))
  expect_identical(held(tree, b), held(other, b))
  # species in another order, rows within species in the same order
  expect_identical(held(tree, b), held(tree, b[as.vector(rbind(31:1, 32:2)[, c(TRUE, FALSE)]), ]))
  run <- function(tree) {
    r <- suppressWarnings(impute(b, tree, species_col = "sp", seed = 3, verbose = FALSE))
    sort(r$data$X_original$x[r$splits$test_idx])
  }
  expect_identical(run(tree), run(other))
})

# ---- species identifiers as numbers ------------------------------------------

test_that("large numeric identifiers match in covariates and row names", {
  id <- 100000 * 1:16
  tree <- r3_tree(labels = sprintf("%.0f", id))
  want <- stats::setNames(as.numeric(1:16), tree$tip.label)
  d <- data.frame(id, x = sin(1:16))
  cv <- data.frame(id, v = as.numeric(1:16))
  for (covs in list(cv, cv[16:1, ])) {
    expect_equal(r3_v(r3_pd(d, tree, species_col = "id", covariates = covs)), want)
  }
  rows <- data.frame(x = sin(1:16), row.names = as.integer(id))
  rcov <- data.frame(v = as.numeric(1:16), row.names = as.integer(id))[16:1, , drop = FALSE]
  expect_equal(r3_v(r3_pd(rows, tree, covariates = rcov)), want)
})

# ---- CSV files ---------------------------------------------------------------

r3_csv <- function(...) {
  f <- withr::local_tempfile(fileext = ".csv", .local_envir = parent.frame())
  writeLines(c(...), f)
  f
}

test_that("a CSV file with a repeated column name stops", {
  expect_error(read_traits(r3_csv("id,mass,mass", "001,3,4", "002,5,6"), "id"),
               "more than one column named 'mass'")
  expect_error(read_traits(r3_csv("id,id,mass", "001,3,4", "002,5,6"), "id"),
               "more than one column named 'id'")
})

test_that("a CSV file keeps its column names", {
  f <- r3_csv("species id,body mass,diet-type,1st", "001,3,a,1.5", "002,5,b,2.5")
  x <- read_traits(f, "species id", factor_cols = "diet-type")
  expect_named(x, c("body mass", "diet-type", "1st"))
  expect_identical(rownames(x), c("001", "002"))
  expect_s3_class(x$`diet-type`, "factor")
  # columns without a name, as write.csv() saves the row names
  f <- r3_csv(",mass,", "001,3,1", "002,5,2")
  x <- read_traits(f, "X")
  expect_identical(rownames(x), c("001", "002"))
  expect_named(x, c("mass", "X.1"))
  expect_identical(.name_blank_columns(c("", "X", "", "a")), c("X.1", "X", "X.2", "a"))
})

test_that("the package copes with names that are not R names", {
  withr::local_seed(4)
  tree <- r3_tree(40L, paste0("t", 1:40))
  tree$edge.length <- tree$edge.length + 0.01
  z <- ape::rTraitCont(tree)
  d <- data.frame(`body mass` = exp(z), `1st-toe` = z + rnorm(40, 0, 0.2),
                  `diet type` = factor(ifelse(z > stats::median(z), "a b", "c-d")),
                  check.names = FALSE, row.names = tree$tip.label)
  d[1:5, 1] <- NA; d[4:9, 2] <- NA; d[8:12, 3] <- NA
  covs <- data.frame(`mean temp` = rnorm(40), check.names = FALSE,
                     row.names = tree$tip.label)
  quiet <- function(e) suppressWarnings(suppressMessages(e))
  for (on in c(FALSE, TRUE)) {
    withr::local_options(pigauto.mar_shift = on)
    r <- quiet(impute(d, tree, seed = 1, verbose = FALSE, covariates = covs,
                      match_observed = "pmm"))
    expect_named(r$completed, names(d))
    expect_false(anyNA(r$completed))
    expect_setequal(unique(r$evaluation$trait), names(d))
    expect_output(print(r), "body mass")
    expect_output(print(summary(r)))
    expect_named(quiet(suggest_next_observation(r))[0, "trait", drop = FALSE], "trait")
    mi <- quiet(multi_impute(d, tree, m = 2L, draws_method = "conformal", seed = 1,
                             verbose = FALSE))
    expect_named(mi$datasets[[1L]], names(d))
  }
  expect_message(preprocess_traits(data.frame(`n eggs` = 1:40, check.names = FALSE,
                                              row.names = tree$tip.label), tree),
                 "setNames\\(\"continuous\", \"n eggs\"\\)")
})

test_that("a truth in another order is matched by name or refused", {
  tree <- r3_tree(60L, as.character(1:60)); withr::local_seed(8)
  z <- ape::rTraitCont(tree)[tree$tip.label]
  d <- data.frame(y = z, w = z + rnorm(60, 0, 0.3), row.names = tree$tip.label)
  full <- d; d$y[1:15] <- NA
  r <- suppressWarnings(suppressMessages(impute(d, tree, seed = 1, verbose = FALSE, log_transform = FALSE)))
  # integer row names that are species
  truth <- full[order(as.integer(rownames(full))), ]
  attr(truth, "row.names") <- as.integer(rownames(truth))
  if (.row_names_info(truth) < 0L) truth <- truth[c(2, 1, 3:60), ]
  p <- plot_uncertainty(r$prediction, truth, "y")
  shown <- subset(ggplot2::layer_data(p, length(p$layers)), is.finite(y))
  expect_equal(sort(shown$y), sort(full$y))
  # drawn in the order of the predictions, which are the measured values but for 15 gaps
  expect_gt(stats::cor(shown$x, shown$y, method = "spearman"), 0.7)
  # matrices
  X <- r$data$X_scaled; pred <- X; pred[is.na(pred)] <- 0
  split <- list(val_idx = 20L, test_idx = 21L)
  expect_error(evaluate_imputation(pred, X[60:1, ], split, trait_map = r$data$trait_map),
               "another order", fixed = TRUE)
})

test_that("fit_baseline() refuses to hide part of a class", {
  tree <- r3_tree(30L, paste0("t", 1:30))
  d <- data.frame(k = factor(rep(c("a", "b", "c"), 10)), row.names = tree$tip.label)
  pd <- suppressMessages(preprocess_traits(d, tree))
  expect_error(fit_baseline(pd, tree, splits = list(val_idx = 1L, test_idx = 2L)),
               "holds out only some")
})
