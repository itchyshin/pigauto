# Findings of the seventeenth outside review.

quiet17 <- function(...) suppressWarnings(suppressMessages(impute(..., verbose = FALSE)))

test_that("a real miss is a miss, whatever the width, the offset or the scale", {
  expect_false(.inside(0, 1, 2e9))
  expect_false(.inside(1e14 - 8, 1e14 - 1, 1e14 + 1.9))
  tm <- list(type = "continuous", log_transform = TRUE, sd = 10)
  expect_false(.inside_trait(2.9e-12, 7.6e-11, 8.7e9, tm))
  expect_true(.inside_trait(7.6e-11 * (1 - 1e-15), 7.6e-11, Inf, tm))
  expect_true(.inside(.3, .1 + .2, 1))
  tree <- ape::stree(60); tree$edge.length <- rep(1, 60)
  got <- lapply(c(0, 1e14), function(b) {
    d <- data.frame(y = b + c(rep(c(-1, 1), 29), -8, 8), row.names = tree$tip.label)
    suppressWarnings(cross_validate(preprocess_traits(d, tree, log_transform = FALSE), tree, k = 3, seeds = 1L,
                                    verbose = FALSE))$conformal_coverage$coverage
  })
  expect_equal(got[[2]], got[[1]])
  expect_lt(min(got[[1]]), 1)
})

test_that("the halves of the validation cells hold validation cells only", {
  m <- matrix(FALSE, 24, 2); m[24, 1] <- TRUE; m[c(5, 9), 2] <- TRUE
  for (s in 1:20) {
    h <- split_val_cal_conf(m, TRUE, 0L, s)
    expect_false(any((h$val_mask_cal | h$val_mask_conf) & !m))
    expect_true(h$val_mask_cal[24, 1] && h$val_mask_conf[24, 1])
  }
  expect_identical(.pick(24, 1), 24)
})

test_that("covariate slopes cost degrees of freedom for pairs of traits too", {
  set.seed(2)
  sp <- rep(1:24, each = 2); z <- rep(c(-1, 1), 24); V <- matrix(rnorm(96), 48)
  V[sp > 11, 1] <- NA
  dev <- matrix(z)
  expect_equal(.latent_row_messages(V, sp, 24, c(1, 1), c(23, 23))$df[1, 2], 11)
  expect_equal(.latent_row_messages(V, sp, 24, c(1, 1), c(22, 22), dev)$df[1, 2], 10)
  V[sp > 10, 1] <- NA
  expect_null(.latent_row_messages(V, sp, 24, c(1, 1), c(22, 22), dev))
})

test_that("one unknown row does not turn off matching by number", {
  set.seed(41)
  tree <- ape::rtree(12); sp <- rep(tree$tip.label, each = 4); rn <- as.character(101:148)
  a <- data.frame(sp, y = rnorm(48), row.names = c(rn[-48], "999"))
  cv <- data.frame(sp, z = 1:48 + 0, row.names = rn)[c(4:1, 5:48), ]
  expect_warning(p <- preprocess_traits(a, tree, species_col = "sp", covariates = cv, log_transform = FALSE),
                 "without a row of the same name")
  o <- order(p$input_row_order)
  expect_equal(unname(p$covariates[o, 1] * p$cov_sds + p$cov_means), 1:48)
})

test_that("row names that are no species, or repeated, are not passed over", {
  set.seed(41)
  tree <- ape::rtree(12); tree$tip.label[1:2] <- c("finch", "finch.1")
  d <- data.frame(x = c(NA, 2:12) * 1, row.names = tree$tip.label)
  expect_warning(preprocess_traits(d, tree, covariates = data.frame(z = 1:12 + 0, row.names = as.character(1:12))),
                 "are no species")
  expect_no_warning(preprocess_traits(d, tree, covariates = data.frame(z = 1:12 + 0)))
  m <- matrix(1:12 + 0, dimnames = list(tree$tip.label, "z")); rownames(m)[2] <- "finch"
  expect_error(preprocess_traits(d, tree, covariates = m), "more than one row named 'finch'")
})
