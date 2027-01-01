test_that("gaps outside the measured predictor values are marked", {
  tm <- lapply(1:3, function(j) {
    list(name = letters[j], type = "continuous", latent_cols = j)
  })
  set.seed(1)
  a <- rnorm(200)
  X <- cbind(a, b = 0.95 * a + 0.3 * rnorm(200), c = rnorm(200))
  X[1:5, 3] <- NA
  X[1:5, 1:2] <- rbind(c(0, 0), c(10, NA), c(NA, NA), c(1.8, -1.8), c(0, -12))
  d <- .beyond_range(X, NULL, tm)
  expect_true(all(is.na(d[6:200, "c"])))
  expect_equal(unname(d[c(1, 3), "c"]), c(0, 0))
  known <- X[6:200, 1]
  expect_equal(unname(d[2, "c"]), (10 - max(known)) / sd(known))
  # Each value is ordinary, the pair is not.
  expect_gt(d[4, "c"], 1)
  expect_equal(unname(.beyond_box(X[4, 1:2, drop = FALSE], X[6:200, 1:2])), 0)
  expect_gt(d[5, "c"], 5)
  # The predicted trait itself is no predictor, covariates are.
  z <- matrix(0, 200, 1)
  z[6:200] <- rnorm(195)
  z[1] <- 9
  expect_gt(.beyond_range(X, z, tm)[1, "c"], 3)
})

test_that("fills outside the range are reported and get wider intervals", {
  skip_if_no_libtorch()
  withr::local_options(pigauto.device = "cpu")
  set.seed(2)
  tree <- ape::rphylo(100L, 1, 0)
  x <- rnorm(100)
  y <- x + rnorm(100, sd = 0.5)
  y[x > 0.8] <- NA
  d <- data.frame(x = x, y = y, row.names = tree$tip.label)
  fill <- function(d) {
    suppressMessages(impute(d, tree, log_transform = FALSE, gnn = TRUE, seed = 1,
                            epochs = 20L, verbose = FALSE))
  }
  told <- testthat::capture_warnings(z <- fill(d))
  expect_equal(sum(grepl(sprintf("beyond the measured data: %d in y", sum(is.na(y))),
                         told)), 1L)
  p <- z$prediction
  o <- match(rownames(d), rownames(p$beyond_range))
  far <- unname(p$beyond_range[o, "y"])
  expect_equal(which(far > 0), which(x > 0.8))
  # Wider where the network has weight. The rest are fills of the joint model,
  # with its intervals.
  limits <- function(w, requested) {
    fit <- z$fit
    j <- match("y", colnames(fit$X_scaled))
    fit$interval_method <- requested
    fit$calibrated_gates[j] <- fit$r_cal_gnn[j] <- w
    fit$r_cal_bm[j] <- 1 - w
    fit$r_cal_mean[j] <- 0
    predict(fit)
  }
  width <- function(p) unname((p$conformal_upper - p$conformal_lower)[o, "y"])
  one <- width(limits(0.5, "conformal"))
  expect_equal(one[x > 0.8], min(one) * (1 + 1.5 * far[x > 0.8]))
  own <- limits(0, "se")
  expect_identical(own$interval_method[["y"]], "se")
  expect_equal(width(own)[x > 0.8], unname(2 * 1.96 * own$se[o, "y"])[x > 0.8])
  # Gaps at random are not worth a warning.
  d$y <- x + 0.1
  d$y[rank(abs(x)) <= 20] <- NA
  expect_false(any(grepl("beyond the measured", testthat::capture_warnings(fill(d)))))
})

test_that("the warning says which intervals were widened", {
  tm <- lapply(1:2, function(j) list(name = c("a", "b")[j], type = "continuous", latent_cols = j))
  X <- matrix(0, 50, 2)
  X[1, 1] <- X[2, 2] <- NA
  d <- matrix(NA_real_, 50, 2, dimnames = list(NULL, c("a", "b")))
  d[1, 1] <- d[2, 2] <- 3
  expect_warning(.warn_beyond(d, X, 0L, tm), "Their intervals were widened")
  expect_warning(.warn_beyond(d, X, 0L, tm, "a"), "widened for b only")
  said <- testthat::capture_warnings(.warn_beyond(d, X, 0L, tm, c("a", "b")))
  expect_no_match(said, "widened")
})

test_that("a trait with a conformal rule is told as widened", {
  tm <- lapply(c("a", "b", "c"), function(n) list(name = n))
  expect_identical(.never_widened(tm, c(a = "se", b = "conformal_se", c = "conformal")), "a")
  expect_identical(.never_widened(tm, c(a = "se", b = NA, c = "se")), c("a", "b", "c"))
  expect_identical(.never_widened(tm, NULL), c("a", "b", "c"))
})
