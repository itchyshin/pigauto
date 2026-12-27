# Findings of the eighteenth outside review.

quiet18 <- function(...) suppressWarnings(suppressMessages(impute(..., verbose = FALSE)))

test_that("a miss of a few steps of a double is a miss", {
  expect_false(.inside(1e14 + 1.125, 1e14 - 1, 1e14 + 1))
  expect_true(.inside(1e14 + 1, 1e14 - 1, 1e14 + 1))
})

test_that("chains are compared in the parts of each variance too", {
  # the same shares and totals in all chains, but tied in another way
  set.seed(3)
  x <- lapply(1:4, function(i) {
    s <- runif(120, .2, .8); v <- exp((if (i < 3) -log(s) else -log1p(-s)) + rnorm(120, 0, .005))
    cbind(s, v)
  })
  expect_true(.chains_ok(.chain_agreement(x), 20))
  expect_false(.chains_ok(.chain_agreement(lapply(x, function(m) cbind(m, m[, 1] * m[, 2], (1 - m[, 1]) * m[, 2]))), 20))
  expect_match(paste(deparse(body(.joint_pmm_tree_draws)), collapse = " "), "lg(diag(m$Sp)), lg(diag(m$Sr))", fixed = TRUE)
})

test_that("every pair of rows with the same name and species goes together", {
  set.seed(17)
  tree <- ape::keep.tip(ape::rtree(16), paste0("t", 1:3)); sp <- rep(paste0("t", 1:3), each = 2)
  a <- data.frame(sp, y = 1:6 + 0, row.names = as.character(101:106))
  cv <- data.frame(sp = c(sp, "outside"), z = c(2, 1, 3:7) + 0,
                   row.names = c("102", "101", "103", "104", "998", "999", "105"))
  get <- function(cv) {
    p <- preprocess_traits(a, tree, species_col = "sp", covariates = cv, log_transform = FALSE)
    unname(p$covariates[order(p$input_row_order), 1] * p$cov_sds + p$cov_means)
  }
  expect_warning(expect_warning(z <- get(cv), "'105' belongs to"), "without a row of the same name")
  expect_equal(z, 1:6)
  expect_equal(suppressWarnings(get(cv[-7, ])), 1:6)
})

test_that("a large offset does not hide a covariate or a trait", {
  set.seed(17)
  tree <- ape::rtree(16); s <- tree$tip.label; z <- rep(0:1, 8)
  a <- data.frame(mass = 10 * z + sin(1:16), row.names = s); a$mass[1] <- NA
  for (on in c(FALSE, TRUE)) {
    withr::local_options(pigauto.mar_shift = on)
    r <- lapply(c(0, 1e15), function(b)
      quiet18(a, tree, covariates = data.frame(z = z + b, row.names = s), missing_frac = 0,
              log_transform = FALSE, seed = 2))
    expect_equal(r[[2]]$completed$mass, r[[1]]$completed$mass, tolerance = 1e-4)
  }
  expect_true(.is_flat(c(.1 + .2, .3))); expect_false(.is_flat(1e15 + 0:1))
})

test_that("a fill that is too small for a double is named", {
  expect_warning(v <- .exp_fill(c(-800, 0, NA), "mass"), "'mass' is above 0 but too small")
  expect_identical(v, c(0, 1, NA)); expect_no_warning(.exp_fill(c(-700, -Inf), "mass"))
})

test_that("only a baseline that saw the hidden values is reported", {
  set.seed(17)
  tree <- ape::rtree(16)
  a <- data.frame(x = c(NA, 2:16) * 1, row.names = tree$tip.label)
  cv <- data.frame(u = 1:16, row.names = tree$tip.label)
  w <- testthat::capture_warnings(impute(a, tree, covariates = cv, log_transform = FALSE, verbose = FALSE, seed = 2))
  expect_false(any(grepl("hides", w)))
  d <- preprocess_traits(a, tree, log_transform = FALSE)
  sp <- make_missing_splits(d$X_scaled, seed = 1, trait_map = d$trait_map)
  fit <- function(b) testthat::capture_warnings(fit_pigauto(d, tree, splits = sp, baseline = b, gnn = FALSE, verbose = FALSE))
  expect_true(any(grepl("was fitted to the values that 'splits' hides", fit(fit_baseline(d, tree)))))
  expect_false(any(grepl("hides", fit(fit_baseline(d, tree, splits = sp)))))
  old <- fit_baseline(d, tree); attr(old, "trained_cells") <- NULL
  expect_true(any(grepl("seems to have been", fit(old))))
})
