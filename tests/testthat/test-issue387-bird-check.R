# Findings of the bird data check in issue 387.

birds387 <- function() {
  e <- new.env()
  utils::data("avonet300", "tree300", package = "pigauto", envir = e)
  v <- c("Mass", "Wing.Length")
  x <- e$avonet300[match(e$tree300$tip.label, e$avonet300$Species_Key), v]
  rownames(x) <- e$tree300$tip.label
  list(x = x, tree = e$tree300)
}

# ---- 1. whole missing clades -------------------------------------------------

test_that("print points to interval_method = 'se' only where it can be used", {
  b <- birds387()
  # hide the whole clade that is furthest from all other species
  clades <- pigauto:::.cv_clades(b$tree$edge, 301L, 300L, 30L)
  D <- ape::cophenetic.phylo(b$tree)
  gap <- vapply(clades, function(i) if (length(i) < 3L) 0 else min(D[i, -i]), 0)
  gone <- b$tree$tip.label[clades[[which.max(gap)]]]
  b$x[gone, ] <- NA
  res <- suppressWarnings(impute(b$x, b$tree, seed = 1, verbose = FALSE, interval_method = "conformal"))
  out <- capture.output(print(res))
  expect_true(any(grepl("Far from relatives: [0-9]+ of", out)))
  expect_equal(sum(grepl('interval_method = "se"', out, fixed = TRUE)), 1L)

  se <- suppressWarnings(impute(b$x, b$tree, seed = 1, verbose = FALSE, interval_method = "se"))
  out <- capture.output(print(se))
  expect_true(any(grepl("Far from relatives", out)))
  expect_false(any(grepl('interval_method = "se"', out, fixed = TRUE)))

  # not available with the network, covariates or repeated rows
  for (change in list(function(r) { r$fit$model_config$gnn <- TRUE; r },
                      function(r) { r$data$covariates <- matrix(0, 300, 1); r },
                      function(r) { r$data$multi_obs <- TRUE; r },
                      function(r) { r$fit$interval_method <- "se"; r },
                      function(r) { r$fit$r_cal_mean[] <- 0.2; r })) {
    expect_length(pigauto:::.could_use_se_intervals(change(res)), 0L)
  }
  expect_setequal(pigauto:::.could_use_se_intervals(res), c("Mass", "Wing.Length"))
})

test_that("a large tree gets a short note, without the distance matrix", {
  b <- birds387()
  b$x$Mass[1:20] <- NA
  res <- suppressWarnings(impute(b$x, b$tree, seed = 1, verbose = FALSE, interval_method = "conformal"))
  res$tree <- ape::stree(2001, type = "star")
  local_mocked_bindings(far_from_relatives = function(...) stop("not for large trees"))
  out <- capture.output(print(res))
  expect_true(any(grepl("not checked, because the tree has more than 2,000 species", out)))
  expect_equal(sum(grepl('interval_method = "se"', out, fixed = TRUE)), 1L)
  # nothing to say when no continuous value was filled
  res$imputed_mask[] <- FALSE
  expect_false(any(grepl("Far from relatives", capture.output(print(res)))))
})

# ---- 2. a few zeros block the log transformation -------------------------------

test_that("one zero that blocks the log transformation is reported, with its species", {
  b <- birds387()
  b$x$Mass[1:20] <- NA
  expect_no_message(suppressWarnings(impute(b$x, b$tree, seed = 1, verbose = FALSE)),
                    message = "not log-transformed")
  b$x$Mass[21] <- 0
  sp <- rownames(b$x)[21]
  chk <- check_pigauto(b$x, b$tree)
  note <- chk$messages[chk$messages$code == "log_blocked_by_few_values", ]
  expect_equal(nrow(note), 1L)
  expect_identical(note$field, "Mass")
  expect_match(note$text, "1 of its 280 measured values is zero or negative", fixed = TRUE)
  expect_match(note$text, sp, fixed = TRUE)
  expect_identical(chk$status, "ready")
  expect_true(any(grepl("Mass' is not log-transformed", capture.output(print(chk)))))
  expect_message(suppressWarnings(impute(b$x, b$tree, seed = 1, verbose = FALSE)),
                 "'Mass' is not log-transformed")
  expect_no_message(suppressWarnings(impute(b$x, b$tree, seed = 1, verbose = FALSE,
                                            log_transform = FALSE)),
                    message = "not log-transformed")
})

test_that("the log note is only for a few values", {
  note <- pigauto:::.log_blocked_note
  sp <- paste0("s", 1:100)
  expect_null(note("x", 1:100, sp))
  expect_match(note("x", c(rep(-1, 5), 1:95), sp), "5 of its 100 .* are zero or negative \\(s1, s2, s3, s4, s5\\)")
  expect_null(note("x", c(rep(-1, 6), 1:94), sp))
  expect_match(note("x", c(0, 1, 2, NA), sp[1:4]), "1 of its 3")
  expect_null(note("x", c(0, 1), sp[1:2]))
  expect_null(note("x", rep(NA_real_, 3), sp[1:3]))
})

test_that("the log note works with species_col and appears once over several trees", {
  b <- birds387()
  d <- data.frame(species = rownames(b$x), b$x, row.names = NULL)
  d$Mass[1:20] <- NA
  d$Mass[21] <- 0
  chk <- check_pigauto(d, b$tree, species_col = "species")
  expect_match(chk$messages$text[chk$messages$code == "log_blocked_by_few_values"],
               d$species[21], fixed = TRUE)
  trees <- structure(list(b$tree, b$tree), class = "multiPhylo")
  for (share in c(TRUE, FALSE)) {
    said <- 0L
    withCallingHandlers(
      suppressWarnings(multi_impute_trees(d, trees, species_col = "species", m_per_tree = 1,
                                          draws_method = "conformal", seed = 1, gnn = FALSE,
                                          share_gnn = share,
                                          verbose = FALSE)),
      message = function(m) {
        said <<- said + grepl("is not log-transformed", conditionMessage(m))
        invokeRestart("muffleMessage")
      })
    expect_equal(said, 1L)
  }
})

# ---- 3. clade folds -----------------------------------------------------------

test_that("clade folds have similar sizes, hold complete clades and change with the seed", {
  b <- birds387()
  pd <- preprocess_traits(b$x, b$tree)
  for (k in c(3L, 5L, 10L)) {
    folds <- pigauto:::make_grouped_cv_folds(pd, b$tree, k, 1L, "clade")
    sp <- attr(folds, "species_folds")
    clade <- attr(folds, "clade_of")
    expect_setequal(unlist(sp), 1:300)
    expect_lte(diff(range(lengths(sp))), 300 / k / 5)
    expect_lte(max(table(clade)), 300 / (2 * k))
    fold <- integer(300)
    fold[unlist(sp)] <- rep(seq_len(k), lengths(sp))
    for (tips in split(1:300, clade)) {
      expect_length(unique(fold[tips]), 1L)
      if (length(tips) > 1L) {
        node <- ape::getMRCA(b$tree, tips)
        expect_setequal(ape::extract.clade(b$tree, node)$tip.label, b$tree$tip.label[tips])
      }
    }
    expect_identical(folds, pigauto:::make_grouped_cv_folds(pd, b$tree, k, 1L, "clade"))
    expect_false(identical(sp, attr(pigauto:::make_grouped_cv_folds(pd, b$tree, k, 2L, "clade"),
                                    "species_folds")))
  }
})

test_that("clades fill every fold, also when there are few of them", {
  set.seed(1)
  for (i in 1:50) {
    k <- sample(3:6, 1)
    sizes <- sample(1:20, sample(k:(k + 6), 1), replace = TRUE)
    expect_setequal(pigauto:::.cv_balance_clades(sizes, k), seq_len(k))
  }
})

test_that("coverage is also given with every value counting equally", {
  cov <- data.frame(fold = 1:2, rep = 1, trait = "x", type = "continuous",
                    coverage = c(0.5, 1), n = c(10, 90))
  s <- pigauto:::.cv_coverage_summary(cov)
  expect_equal(s$mean, 0.75)
  expect_equal(s$weighted, 0.95)
  expect_equal(s$n, 100)
  expect_null(pigauto:::.cv_coverage_summary(NULL))
})

test_that("cross_validate(holdout = 'clade') prints fold sizes and weighted coverage", {
  b <- birds387()
  pd <- preprocess_traits(b$x, b$tree)
  cv <- suppressWarnings(cross_validate(pd, b$tree, k = 3L, seeds = 1:2, holdout = "clade",
                                        gnn = FALSE, verbose = FALSE))
  out <- capture.output(print(cv))
  expect_equal(sum(grepl("^Species per fold, replicate [12]: [0-9]+, [0-9]+, [0-9]+ \\(cut into [0-9]+ clades", out)), 2L)
  expect_equal(sum(grepl("n=6; [0-9.]+ when all 600 test values of the 2 replicates count equally", out)), 2L)
  expect_named(cv$coverage_summary, c("trait", "type", "interval_method", "mean", "sd", "weighted", "n", "n_folds"))
  mass <- cv$conformal_coverage[cv$conformal_coverage$trait == "Mass", ]
  expect_equal(cv$coverage_summary$weighted[cv$coverage_summary$trait == "Mass"],
               sum(mass$coverage * mass$n) / sum(mass$n))
  # scattered cells have no species folds to print
  cell <- suppressWarnings(cross_validate(pd, b$tree, k = 3L, seeds = 1, gnn = FALSE, verbose = FALSE))
  expect_false(any(grepl("Species per fold", capture.output(print(cell)))))
})

# ---- found in review ------------------------------------------------------------

test_that("species left over after an even split are shared out one by one", {
  set.seed(1)
  for (i in 1:20) {
    expect_equal(sort(tabulate(pigauto:::.cv_balance_clades(rep(1L, 13), 4), 4)), c(3, 3, 3, 4))
    expect_equal(sort(tabulate(pigauto:::.cv_balance_clades(rep(1L, 33), 8), 8)), c(rep(4, 7), 5))
  }
})

test_that("a message says when clade folds are close to species folds", {
  tree <- ape::stree(20, type = "star")
  tree$edge.length <- rep(1, nrow(tree$edge))
  tree$root.edge <- 1
  d <- data.frame(x = seq_len(20) + 0.5, row.names = tree$tip.label)
  pd <- preprocess_traits(d, tree, log_transform = FALSE)
  expect_message(pigauto:::make_grouped_cv_folds(pd, tree, 4L, 1L, "clade"),
                 "20 of 20 species are hidden as clades of one")
  b <- birds387()
  expect_no_message(pigauto:::make_grouped_cv_folds(preprocess_traits(b$x, b$tree), b$tree,
                                                    5L, 1L, "clade"))
})

test_that("log notes never hide an error in the printed check", {
  b <- birds387()
  b$x$third <- b$x$Mass
  b$x[1, ] <- 0
  b$x$empty <- NA_real_
  chk <- check_pigauto(b$x, b$tree)
  out <- capture.output(print(chk))
  expect_equal(sum(grepl("is not log-transformed", out)), 3L)
  for (e in chk$messages$text[chk$messages$severity == "error"]) {
    expect_true(any(grepl(e, out, fixed = TRUE)))
  }
  expect_true(any(chk$messages$severity == "error"))
})

test_that("multi_impute() gives the log note on its posterior route", {
  b <- birds387()
  b$x$Mass[1:20] <- NA
  b$x$Mass[21] <- 0
  # the note comes before the chains, so they need not run
  local_mocked_bindings(.mip_fit = function(...) stop("chains not needed"))
  expect_message(
    try(multi_impute(b$x, b$tree, m = 2, seed = 1, verbose = FALSE), silent = TRUE),
    "'Mass' is not log-transformed")
})

test_that("no log note for an integer column that would be a count", {
  b <- birds387()
  b$x$eggs <- c(-9L, rep(1:3, length.out = 299))
  chk <- check_pigauto(b$x, b$tree)
  expect_false("log_blocked_by_few_values" %in% chk$messages$code)
})

# ---- negative lower limits ------------------------------------------------------

test_that("impute() says when a positive trait gets lower limits below zero", {
  b <- birds387()
  # another row order than the tree, so that the count depends on the alignment
  b$x <- b$x[rev(seq_len(300)), ]
  b$x$Mass[1:60] <- NA
  run <- function(x, ...) {
    said <- character()
    res <- withCallingHandlers(
      suppressWarnings(impute(x, b$tree, seed = 1, verbose = FALSE, ...)),
      message = function(m) { said <<- c(said, conditionMessage(m)); invokeRestart("muffleMessage") })
    list(res = res, said = grep("a lower limit below zero", said, value = TRUE))
  }
  below <- function(res) sum(res$prediction$conformal_lower[rownames(b$x)[1:60], "Mass"] < 0)

  expect_length(run(b$x)$said, 0L)

  off <- run(b$x, log_transform = FALSE)
  expect_gt(below(off$res), 0)
  expect_length(off$said, 1L)
  expect_match(off$said, paste0("'Mass': ", below(off$res), " of 60 filled values"), fixed = TRUE)
  expect_match(off$said, "although all measured values are positive. .*log_transform = TRUE keeps")

  b$x$Mass[61] <- 0
  zero <- run(b$x)
  expect_length(zero$said, 1L)
  expect_match(zero$said, paste0("'Mass': ", below(zero$res), " of 60 filled values"), fixed = TRUE)
  expect_match(zero$said, "nearly all measured values are positive. .*they prevent the log")

  both <- run(b$x, log_transform = FALSE)
  expect_length(both$said, 1L)
  expect_match(both$said, "log_transform = TRUE keeps its limits above zero, but only if none")
  expect_no_match(both$said, "they prevent the log")

  # a trait that really has negative values
  b$x$Mass <- b$x$Mass - stats::median(b$x$Mass, na.rm = TRUE)
  expect_length(run(b$x)$said, 0L)
})

test_that("multi_impute_trees() says it once for each trait, whichever tree shows it first", {
  b <- birds387()
  b$x$Mass[1:20] <- NA
  tree_no <- 0L
  local_mocked_bindings(.negative_limit_notes = function(...) {
    tree_no <<- tree_no + 1L
    if (tree_no == 1L) return(character())
    paste0("Trait 'Mass': ", tree_no, " of 20 filled values have a lower limit below zero, although")
  })
  said <- character()
  withCallingHandlers(
    suppressWarnings(multi_impute_trees(
      b$x, structure(list(b$tree, b$tree, b$tree), class = "multiPhylo"), m_per_tree = 1,
      share_gnn = FALSE,
      draws_method = "conformal", seed = 1, gnn = FALSE, verbose = FALSE)),
    message = function(m) { said <<- c(said, conditionMessage(m)); invokeRestart("muffleMessage") })
  expect_equal(tree_no, 3L)
  expect_equal(sum(grepl("a lower limit below zero", said)), 1L)
})

test_that("preprocess_traits() reports a blocked log transformation once on every route", {
  skip_on_covr()   # (minutes with the unoptimised code of a coverage run; the package checks run it)
  b <- birds387()
  b$x$Mass[1:20] <- NA
  expect_no_message(preprocess_traits(b$x, b$tree), message = "not log-transformed")
  b$x$Mass[21] <- 0
  count <- function(expr) {
    n <- 0L
    withCallingHandlers(suppressWarnings(expr), message = function(m) {
      n <<- n + grepl("is not log-transformed because", conditionMessage(m), fixed = TRUE)
      invokeRestart("muffleMessage")
    })
    n
  }
  expect_identical(count(preprocess_traits(b$x, b$tree)), 1L)
  expect_identical(count(preprocess_traits(b$x, b$tree, log_transform = FALSE)), 0L)
  expect_identical(count(preprocess_traits(b$x, b$tree, log_cols = "Wing.Length")), 0L)
  expect_identical(count(impute(b$x, b$tree, seed = 1, verbose = FALSE)), 1L)
  expect_identical(count(multi_impute(b$x, b$tree, m = 2L, draws_method = "conformal", seed = 1)), 1L)
  expect_identical(count(multi_impute(b$x, b$tree, m = 2L, draws_method = "posterior", seed = 1)), 1L)
  expect_identical(count(check_pigauto(b$x, b$tree)), 0L)
  chk <- check_pigauto(b$x, b$tree)
  expect_identical(sum(grepl("is not log-transformed because", chk$messages$text)), 1L)
  long <- cbind(species = rownames(b$x), b$x)
  expect_identical(count(preprocess_traits(long, b$tree, species_col = "species")), 1L)
})

test_that("the log note is given only when it is the reason, and hides no other message", {
  note <- pigauto:::.log_blocked_note
  expect_null(note("x", c(0, 1e15, 1e15 + 1), letters[1:3]))
  expect_match(note("x", c(0, 1, 2), letters[1:3]), "not log-transformed")
  b <- birds387()
  odd <- "x is not log-transformed because y"
  b$x[[odd]] <- rep(1:3, 100)
  chk <- check_pigauto(b$x, b$tree)
  expect_true(any(chk$messages$code == "preprocess_message" & grepl("Auto-detected", chk$messages$text)))
})
