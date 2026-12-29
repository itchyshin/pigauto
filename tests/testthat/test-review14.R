# Findings of the fourteenth outside review.

on14 <- function(code) { withr::local_options(pigauto.mar_shift = TRUE); code }
quiet14 <- function(...) suppressWarnings(suppressMessages(impute(..., seed = 1, verbose = FALSE)))

test_that("an effect within species that explains everything is used", {
  skip_on_covr()   # (minutes with the unoptimised code of a coverage run; the package checks run it)
  tree <- ape::rtree(16); sp <- rep(tree$tip.label, each = 4); temp <- rep(c(-1, -1, 1, 1), 16)
  for (e in c(0, 1e-6, 1e-4, .01)) {
    y <- 2 * temp + e * rep(c(-1, 1), 32); y[1:4] <- NA
    r <- on14(quiet14(data.frame(sp, y, b = rep(cos(1:16), each = 4)), tree, species_col = "sp",
                      covariates = data.frame(temp), log_transform = FALSE))
    expect_equal(r$completed$y[1:4], c(-2, -2, 2, 2), tolerance = 1e-3)
    expect_identical(r$fit$baseline_full$path[["y"]], "two_part")
  }
})

test_that("64-bit integers are refused", {
  tree <- ape::rtree(6)
  z <- structure(as.numeric(1:6), class = "integer64")
  d <- data.frame(x = rnorm(6), row.names = tree$tip.label)
  expect_error(preprocess_traits(d, tree, covariates = data.frame(z = I(z))), "64-bit integers")
  d$z <- z
  expect_error(preprocess_traits(d, tree), "'z' in `traits` holds 64-bit integers")
})

test_that("a composition that is already determined is not suggested", {
  set.seed(42)
  tree <- ape::rtree(16); p <- matrix(rexp(48), 16); p <- p / rowSums(p)
  d <- data.frame(a = p[, 1], b = p[, 2], c = p[, 3], row.names = tree$tip.label)
  d$a[1] <- NA; d$a[2] <- d$b[2] <- NA; d[3, ] <- NA
  r <- quiet14(d, tree, multi_proportion_groups = list(food = c("a", "b", "c")), log_transform = FALSE)
  for (m in c("ranked", "one_at_a_time")) {
    s <- suggest_next_observation(r, method = m)
    expect_setequal(s$species, tree$tip.label[2:3])
  }
  d[2:3, ] <- c(.2, .3, .3, .3, .5, .4)
  r <- quiet14(d, tree, multi_proportion_groups = list(food = c("a", "b", "c")), log_transform = FALSE)
  for (m in c("ranked", "one_at_a_time")) expect_equal(nrow(suggest_next_observation(r, method = m)), 0L)
})

test_that("a covariate that explained too little is named", {
  withr::local_options(pigauto.mar_shift = FALSE)
  set.seed(42)
  tree <- ape::rtree(16); d <- data.frame(x = c(NA, sin(2:16)), row.names = tree$tip.label)
  expect_warning(r <- impute(d, tree, covariates = data.frame(y = cos(1:16)), log_transform = FALSE,
                             seed = 1, verbose = FALSE), "not used to predict: x")
  expect_false(any(r$fit$baseline_full$covariates_used))
})

test_that("SEs in the units of the traits are refused for scoring", {
  set.seed(3)
  tree <- ape::rtree(48)
  d <- data.frame(x = c(NA, .01 * rnorm(47)), row.names = tree$tip.label)
  f <- quiet14(d, tree, log_transform = FALSE)$fit; p <- predict(f, evaluation = TRUE)
  expect_error(evaluate_imputation(p, f$X_scaled, f$splits, pred_se = p$se), "in the units of the traits")
  expect_no_error(evaluate_imputation(p, f$X_scaled, f$splits, pred_se = p$se_latent))
})

test_that("truth for a plot: one unnamed column, and one row per species", {
  skip_if_not_installed("ggplot2")
  p <- list(imputed = data.frame(mass = 1:3, row.names = letters[1:3]),
            se = matrix(1, 3, 1, dimnames = list(NULL, "mass")))
  expect_equal(plot_uncertainty(p, matrix(4:6), "mass")$layers[[3]]$data$truth, 4:6)
  expect_error(plot_uncertainty(p, matrix(1:6, 3), "mass"), "column names")
  two <- matrix(4:6, dimnames = list(c("a", "a", "c"), "mass"))
  expect_error(plot_uncertainty(p, two, "mass"), "more than one row for a")
})

test_that("a report keeps the names of the user", {
  tree <- ape::rtree(16)
  d <- data.frame(ARM_LABEL = c(NA, sin(2:16)), y = cos(1:16), row.names = tree$tip.label)
  f <- withr::local_tempfile(fileext = ".html")
  suppressMessages(pigauto_report(quiet14(d, tree, log_transform = FALSE), output_path = f,
                                  title = "ARM_LABEL study", open = FALSE))
  h <- paste(readLines(f, warn = FALSE), collapse = "\n")
  expect_match(h, "<title>ARM_LABEL study</title>", fixed = TRUE)
  expect_match(h, "<td>ARM_LABEL</td>", fixed = TRUE)
  expect_match(h, "Calibrated blend (GNN off)", fixed = TRUE)
  expect_false(grepl("@@", h, fixed = TRUE))
})

test_that("branch lengths beyond the computer's numbers are refused", {
  tree <- ape::rtree(16); tree$edge.length[] <- 1e308
  d <- data.frame(y = c(NA, rnorm(15)), row.names = tree$tip.label)
  expect_error(impute(d, tree, verbose = FALSE), "too large for the computer")
  expect_error(multi_impute(d, tree, m = 2, verbose = FALSE), "too large for the computer")
})

test_that("chains that are too short do not agree", {
  set.seed(1)
  a <- .chain_agreement(lapply(1:4, function(i) matrix(rnorm(10))))
  expect_false(.chains_ok(a, 5))
})
