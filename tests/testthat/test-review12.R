# Findings of the twelfth outside review.

on12 <- function(code) { withr::local_options(pigauto.mar_shift = TRUE); code }
quiet12 <- function(...) suppressWarnings(suppressMessages(impute(..., seed = 1, verbose = FALSE)))

test_that("plot_uncertainty() pairs numbered species by number", {
  skip_if_not_installed("ggplot2")
  pred <- list(imputed = data.frame(mass = 1:3, row.names = as.character(1:3)),
               se = matrix(1, 3, 1, dimnames = list(NULL, "mass")))
  truth <- function(v) plot_uncertainty(pred, v, "mass")$layers[[3]]$data$truth
  expect_equal(truth(data.frame(mass = 104:101, row.names = 4:1)), 101:103)
  expect_equal(truth(data.frame(mass = c(103, 101), row.names = c(3L, 1L))), c(101, 103))
  expect_equal(truth(data.frame(mass = 101:103)), 101:103)
  expect_error(truth(data.frame(mass = 101:104)), "4 rows and there are 3")
})

test_that("a covariate is used whatever its name, and each column has its own", {
  tree <- ape::rtree(16)
  d <- data.frame(x = c(NA, 2:16), row.names = tree$tip.label)
  f <- function(nm) quiet12(d, tree, covariates = stats::setNames(data.frame(1:16), nm))$completed$x[1]
  expect_equal(f("deparse.level"), f("z"))
  expect_equal(f("stringsAsFactors"), f("z"))
  pd <- preprocess_traits(d, tree, covariates = data.frame(h = factor(1:16 %% 2), h.1 = 1:16))
  expect_identical(colnames(pd$covariates), c("h.0", "h.1~", "h.1"))
  expect_equal(pd$cov_means[["h.1"]], 8.5)
})

test_that("blank cells of a text column are reported", {
  f <- withr::local_tempfile(fileext = ".csv")
  writeLines(c("species,code", "001,low", "002,", "003,02"), f)
  expect_warning(d <- read_traits(f, factor_cols = "code"), "Blank cells in code")
  expect_no_warning(d <- read_traits(f, factor_cols = "code", na.strings = c("", "NA")))
  expect_identical(as.character(d$code), c("low", NA, "02"))
})

test_that("a value that swamps the others is reported", {
  tree <- ape::rtree(12)
  d <- data.frame(x = c(1e18, rnorm(11)), row.names = tree$tip.label)
  expect_warning(preprocess_traits(d, tree, log_transform = FALSE), "'x' has a value so far")
  d$x[1] <- 1e6
  expect_no_warning(preprocess_traits(d, tree, log_transform = FALSE))
})

test_that("the unit of the branch lengths does not matter", {
  set.seed(24)
  tree <- ape::rtree(16); tree$edge.length[match(1, tree$edge[, 2])] <- 50
  d <- data.frame(a = c(NA, 2:16), b = sin(1:16), row.names = tree$tip.label)
  one <- on12(quiet12(d, tree)); far <- far_from_relatives(one)
  for (k in c(1e200, 1e-200, 3)) {
    t <- tree; t$edge.length <- t$edge.length * k
    r <- on12(quiet12(d, t))
    expect_equal(r$completed, one$completed, tolerance = 1e-5)
    expect_equal(r$prediction$se, one$prediction$se, tolerance = 1e-4)
    f <- far_from_relatives(r)
    expect_equal(f$distance / k, far$distance)
    expect_equal(f[c("share_closer", "far")], far[c("share_closer", "far")])
  }
})

test_that("the sampler keeps short branches", {
  t <- ape::read.tree(text = "((a:1e-9,b:1e-9):1,c:1,d:1);")
  S <- as.matrix(Matrix::solve(.mip_build_Qc(t)$Qc))
  expect_equal((1 - stats::cov2cor(S)[1, 2]) / 1e-9, 1, tolerance = 1e-3)
})

test_that("dependent covariates with the same values at other species do not go by name", {
  set.seed(42)
  n <- 24; tree <- ape::rtree(n)
  u <- sin(1:n); v <- u[c(4:1, 5:n)]; w <- v - u
  d <- data.frame(y = 3 * u + rnorm(n), row.names = tree$tip.label); d$y[1:4] <- NA
  g <- function(cv) on12(quiet12(d, tree, covariates = cv, log_transform = FALSE))$completed$y
  one <- g(data.frame(a = u, b = v, w))
  expect_equal(g(data.frame(z = u, b = v, w)), one, tolerance = 1e-4)
  expect_equal(g(data.frame(c = w, a = v, b = u)), one, tolerance = 1e-4)
})

test_that("the SE of a row takes in the covariances for every trait it uses", {
  set.seed(42)
  n <- 24; tree <- ape::rtree(n); sp <- rep(seq_len(n), each = 3)
  x <- as.numeric(ape::rTraitCont(tree)); w <- rnorm(3 * n)
  d <- data.frame(species = tree$tip.label[sp], a = x[sp] + w, b = x[sp] + w + rnorm(3 * n, 0, .08))
  d$a[c(1:3, 4, 7, 10, 13, 16)] <- NA
  pd <- preprocess_traits(d, tree, species_col = "species", log_transform = FALSE)
  l <- on12(.fit_baseline_latent(pd, tree)); e <- l$fit$engine
  j <- pd$obs_to_species; W <- .latent_row_messages(pd$X_scaled, j, n, l$within)
  B <- W$W[1, 2] / W$W[2, 2]
  value <- function(p) {
    m <- e$mats(p); s <- e$pass(m$A, m$Sr, TRUE)$mu[order(e$ord), ] %*% diag(e$scale)
    s[, 1] - B * s[, 2]
  }
  G <- sapply(seq_along(e$par), function(i) {
    h <- (seq_along(e$par) == i) * 1e-5; (value(e$par + h) - value(e$par - h)) / 2e-5
  })
  want <- rowSums((G %*% e$V_par) * G)[j]
  got <- .par_row_var(l$fit, pd$X_scaled, j, W$W, matrix(Inf, 2, 2), 1:2)[, 1]
  h <- is.na(pd$X_scaled[, 1])
  expect_equal(got[h], want[h], tolerance = 1e-3)
})
