# Issue 379: input tables that used to be accepted and silently gave wrong results.

i379_data <- function(n = 12L, seed = 379L) {
  withr::local_seed(seed)
  tree <- ape::rcoal(n)
  tree$tip.label <- paste0("Genus_sp", seq_len(n))
  sp <- tree$tip.label
  list(tree = tree, sp = sp, temp = as.numeric(seq_len(n)),
       traits = data.frame(y = c(NA, stats::rnorm(n - 1L)), row.names = sp),
       by_col = data.frame(species = sp, y = c(NA, stats::rnorm(n - 1L))))
}

i379_pd <- function(x, tree, ...) {
  suppressWarnings(suppressMessages(preprocess_traits(x, tree, ...)))
}

i379_temp <- function(pd) {
  as.numeric(pd$covariates[, "temp"] * pd$cov_sds[["temp"]] +
               pd$cov_means[["temp"]])
}

i379_check <- function(x, tree, ...) {
  suppressWarnings(suppressMessages(check_pigauto(x, tree, ...)))
}

# ---- covariate row names -----------------------------------------------------

test_that("covariate row names that match no species stop with species_col", {
  d <- i379_data()
  covs <- data.frame(temp = rev(d$temp),
                     row.names = gsub("_", " ", rev(d$sp)))
  expect_error(
    i379_pd(d$by_col, d$tree, species_col = "species", covariates = covs),
    "Cannot match covariate rows to species.*Genus_sp.*\"_\" against \" \"")
  check <- i379_check(d$by_col, d$tree, species_col = "species",
                      covariates = covs)
  expect_identical(check$status, "error")
  expect_match(paste(check$messages$text, collapse = " "),
               "Cannot match covariate rows to species")
})

# As i379_pd(), but keeps the warning about row names.
i379_loud <- function(traits, tree, ...) {
  preprocess_traits(traits, tree, log_transform = FALSE, ...)
}

test_that("row numbers left by subsetting still follow row order", {
  d <- i379_data()
  # Integer row names that survive a subset, in an order other than 1..n.
  source <- data.frame(temp = rev(d$temp))
  covs <- source[rev(seq_along(d$temp)), , drop = FALSE]
  # The order of these numbers cannot show whether the rows are right, so warn.
  expect_warning(
    pd <- i379_loud(d$by_col, d$tree, species_col = "species", covariates = covs),
    "not in increasing order")
  expect_equal(i379_temp(pd), d$temp[match(pd$species_names, d$sp)])
  rownames(covs) <- NULL
  expect_no_warning(
    i379_loud(d$by_col, d$tree, species_col = "species", covariates = covs))
})

test_that("rows paired by position despite foreign row names give a warning", {
  d <- i379_data()
  long <- d$by_col[rep(seq_along(d$sp), each = 2), ]
  rownames(long) <- NULL
  covs <- data.frame(temp = rep(d$temp, each = 2))
  run <- function(covs) i379_loud(long, d$tree, species_col = "species",
                                covariates = covs)
  expect_no_warning(run(covs))
  # Names made from the species, in the order of `traits`, are consistent.
  rownames(covs) <- make.unique(long$species)
  expect_no_warning(run(covs))
  # Another spelling, or another order, is not.
  spelt <- covs
  rownames(spelt) <- paste0("x", rownames(covs))
  expect_warning(run(spelt), "do not match `traits`")
  expect_warning(run(covs[rev(seq_len(nrow(covs))), , drop = FALSE]),
                 "do not match `traits`")
  # The species column pairs them whatever the order.
  covs$species <- long$species
  expect_no_warning(
    pd <- run(covs[rev(seq_len(nrow(covs))), , drop = FALSE]))
  expect_equal(i379_temp(pd), d$temp[match(pd$obs_species, d$sp)])
})

test_that("row numbers that became text still follow row order", {
  d <- i379_data()
  want <- d$temp[match(d$tree$tip.label, d$sp)]
  source <- data.frame(temp = c(NA, NA, d$temp))
  kept <- source[!is.na(source$temp), , drop = FALSE]
  halves <- rbind(source[3:8, , drop = FALSE], source[9:14, , drop = FALSE])
  repeated <- source[c(3, 3, 4:13), , drop = FALSE]
  run <- function(covs) {
    i379_temp(i379_pd(d$by_col, d$tree, species_col = "species",
                      covariates = covs))
  }
  expect_equal(run(as.matrix(kept)), want)
  expect_equal(run(halves), want)
  expect_equal(stats::cor(run(scale(kept)), want), 1)
  expect_equal(run(repeated), repeated$temp[match(d$tree$tip.label, d$sp)])
})

test_that("row names shared with traits pair the rows", {
  d <- i379_data()
  want <- d$temp[match(d$tree$tip.label, d$sp)]
  traits <- d$by_col
  rownames(traits) <- paste0("bird", seq_along(d$sp))
  covs <- data.frame(temp = d$temp, row.names = rownames(traits))
  for (x in list(covs, covs[rev(seq_along(d$sp)), , drop = FALSE])) {
    pd <- i379_pd(traits, d$tree, species_col = "species", covariates = x)
    expect_equal(i379_temp(pd), want)
  }
})

test_that("species with numbers for names are matched by name", {
  d <- i379_data()
  tree <- d$tree
  tree$tip.label <- as.character(seq_along(d$sp))
  sp <- as.character(c(7, 3, 12, 1, 9, 5, 2, 11, 4, 10, 6, 8))
  traits <- data.frame(species = sp, y = d$by_col$y)
  temp <- as.numeric(sp)
  covs <- data.frame(temp = temp, row.names = sp)[rev(seq_along(sp)), , drop = FALSE]
  # They could be the numbers of rows too, so the species have to be named.
  expect_error(i379_pd(traits, tree, species_col = "species", covariates = covs), "Add the 'species' column")
  pd <- i379_pd(traits, tree, species_col = "species",
                covariates = data.frame(species = rownames(covs), covs))
  expect_equal(i379_temp(pd), as.numeric(pd$species_names))

  # numbers shared with traits, in another order
  traits <- d$by_col
  rownames(traits) <- 1000 + seq_along(d$sp)
  covs <- data.frame(temp = d$temp, row.names = rownames(traits))
  pd <- i379_pd(traits, d$tree, species_col = "species",
                covariates = as.matrix(covs[rev(seq_along(d$sp)), , drop = FALSE]))
  expect_equal(i379_temp(pd), d$temp[match(d$tree$tip.label, d$sp)])
})

test_that("a tree with extra species asks for named covariates", {
  d <- i379_data()
  expect_error(
    i379_pd(d$by_col[1:9, ], d$tree, species_col = "species",
            covariates = data.frame(temp = d$temp[1:9])),
    "must name its species")
})

test_that("tibbles and unnamed matrices still follow row order", {
  d <- i379_data()
  want <- d$temp[match(d$tree$tip.label, d$sp)]
  mat <- matrix(d$temp, ncol = 1L, dimnames = list(NULL, "temp"))
  pd <- i379_pd(d$by_col, d$tree, species_col = "species", covariates = mat)
  expect_equal(i379_temp(pd), want)
  pd <- i379_pd(d$by_col, d$tree, species_col = "species",
                covariates = structure(data.frame(temp = d$temp),
                                       class = c("tbl_df", "tbl", "data.frame")))
  expect_equal(i379_temp(pd), want)
})

# ---- unnamed covariate row count ---------------------------------------------

test_that("an unnamed covariate table needs one row per row of traits", {
  d <- i379_data()
  extra <- data.frame(temp = c(d$temp, 1, 2, 3))
  msg <- "`covariates` has 15 rows but `traits` has 12 rows"
  expect_error(i379_pd(d$traits, d$tree, covariates = extra), msg)
  expect_error(i379_pd(d$by_col, d$tree, species_col = "species",
                       covariates = extra), msg)
  twice <- rbind(d$by_col, d$by_col)
  expect_error(i379_pd(twice, d$tree, species_col = "species",
                       covariates = data.frame(temp = seq_len(30L))),
               "`covariates` has 30 rows but `traits` has 24 rows")
  expect_error(i379_pd(d$traits, d$tree,
                       covariates = data.frame(temp = d$temp[-1L])),
               "`covariates` has 11 rows but `traits` has 12 rows")
  check <- i379_check(d$traits, d$tree, covariates = extra)
  expect_identical(check$status, "error")
  expect_match(paste(check$messages$text, collapse = " "), msg)
})

test_that("the row count is that of traits before species are dropped", {
  d <- i379_data()
  x <- rbind(d$traits, data.frame(y = 1, row.names = "elsewhere"))
  pd <- i379_pd(x, d$tree, covariates = data.frame(temp = c(d$temp, 99)))
  expect_equal(i379_temp(pd), d$temp[match(pd$species_names, d$sp)])
  expect_error(i379_pd(x, d$tree, covariates = data.frame(temp = d$temp)),
               "`covariates` has 12 rows but `traits` has 13 rows")
})

# ---- trait values and names --------------------------------------------------

test_that("negative zi_count values stop", {
  d <- i379_data()
  x <- data.frame(z = c(-9L, 0L, seq_len(10L)), row.names = d$sp)
  expect_error(i379_pd(x, d$tree, trait_types = c(z = "zi_count")),
               "Trait 'z' .*negative.*NA")
  expect_identical(
    i379_check(x, d$tree, trait_types = c(z = "zi_count"))$status, "error")
})

test_that("duplicate trait names stop", {
  d <- i379_data()
  x <- data.frame(a = d$temp, b = d$temp, row.names = d$sp)
  names(x) <- c("x", "x")
  expect_error(i379_pd(x, d$tree), "more than one column named 'x'.*Rename")
  expect_identical(i379_check(x, d$tree)$status, "error")
  g <- data.frame(a = rep(0.5, 12L), b = 0.5, c = 0.5, d = 0.5,
                  row.names = d$sp)
  expect_error(
    i379_pd(g, d$tree, multi_proportion_groups =
              list(mix = c("a", "b"), mix = c("c", "d"))),
    "more than one group named 'mix'.*Rename")
})

test_that("infinite values stop and name the trait", {
  d <- i379_data()
  one <- function(v, type = NULL) {
    x <- data.frame(v = v, row.names = d$sp)
    i379_pd(x, d$tree, trait_types = if (!is.null(type)) c(v = type))
  }
  msg <- "Trait 'v' has infinite values.*NA"
  expect_error(one(c(-Inf, d$temp[-1L])), msg)
  expect_error(one(c(Inf, d$temp[-1L])), msg)
  expect_error(one(c(Inf, d$temp[-1L]), "count"), msg)
  expect_error(one(c(-Inf, d$temp[-1L]), "count"), msg)
  expect_error(one(c(Inf, rep(0.5, 11L)), "proportion"), msg)
  expect_error(one(c(Inf, d$temp[-1L]), "zi_count"), msg)
  expect_error(one(c(-Inf, d$temp[-1L]), "zi_count"), msg)
  g <- data.frame(a = c(Inf, rep(0.5, 11L)), b = 0.5, row.names = d$sp)
  expect_error(
    i379_pd(g, d$tree, multi_proportion_groups = list(mix = c("a", "b"))),
    "Trait 'mix' has infinite values.*NA")
  x <- data.frame(x = c(-Inf, d$temp[-1L]), row.names = d$sp)
  expect_identical(i379_check(x, d$tree)$status, "error")
})

# ---- numeric 0/1 binary with one class ---------------------------------------

test_that("a numeric binary trait with one class keeps its values", {
  d <- i379_data()
  for (value in c(0, 1)) {
    for (v in list(value, as.integer(value))) {
      x <- data.frame(z = c(rep(v, 9L), rep(v[NA], 3L)), row.names = d$sp)
      pd <- i379_pd(x, d$tree, trait_types = c(z = "binary"))
      expect_equal(sum(!is.na(pd$X_scaled)), 9L)
      expect_equal(unname(pd$X_scaled[!is.na(pd$X_scaled)]), rep(value, 9L))
      expect_equal(pd$trait_map[[1L]]$levels, c(0, 1))
    }
  }
  x <- data.frame(z = c(rep(1, 9L), rep(NA, 3L)), row.names = d$sp)
  res <- suppressWarnings(suppressMessages(impute(
    x, d$tree, trait_types = c(z = "binary"), gnn = FALSE, verbose = FALSE,
    seed = 1L)))
  expect_equal(res$completed$z, rep(1, 12L))
})

test_that("a partly observed composition slightly above 1 keeps its sum", {
  set.seed(1)
  tree <- ape::rcoal(40)
  p <- matrix(stats::rexp(120), 40)
  d <- as.data.frame(p / rowSums(p))
  names(d) <- c("a", "b", "c")
  rownames(d) <- tree$tip.label
  d[1, ] <- c(1.005, 0, NA)
  res <- suppressWarnings(impute(d, tree, seed = 1, verbose = FALSE,
                                 multi_proportion_groups = list(diet = c("a", "b", "c"))))
  expect_equal(unlist(res$completed[1, ]), c(a = 1.005, b = 0, c = 0))
})

test_that("the error for a binary trait with one class says how to name both", {
  set.seed(1)
  tree <- ape::rcoal(20)
  d <- data.frame(z = factor(rep("yes", 20)), row.names = tree$tip.label)
  expect_error(preprocess_traits(d, tree, trait_types = c(z = "binary")), "needs two levels")
  d$z <- factor(d$z, levels = c("no", "yes"))
  expect_no_error(preprocess_traits(d, tree, trait_types = c(z = "binary")))
})
