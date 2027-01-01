# Several rows per species: results must not depend on how the levels of a factor are named,
# or on the unit of a composition.

quiet <- function(x) suppressWarnings(suppressMessages(x))

test_that("the names of factor levels do not change the fills or intervals of repeated rows", {
  set.seed(8)
  S <- 30; tree <- ape::rtree(S); sp <- rep(seq_len(S), 3); n <- length(sp)
  lev <- sample(c("p", "q"), n, TRUE)
  hit <- c(4, 11, 18, 25, 40, 55); lev[hit] <- "r"          # no measured row has level r
  y <- stats::rnorm(S)[sp] + c(p = -2, q = 2, r = 0)[lev] + stats::rnorm(n, 0, 0.3) - 10
  y[hit] <- NA
  df <- data.frame(species = tree$tip.label[sp], t1 = y)
  fill <- function(map) {
    r <- quiet(impute(df, tree, species_col = "species", verbose = FALSE, seed = 1,
                      covariates = data.frame(f = factor(unname(map[lev])))))
    gap <- is.na(r$fit$X_scaled[, 1L])
    list(fill = r$completed$t1[hit], lower = r$prediction$interval_lower[gap, 1L],
         upper = r$prediction$interval_upper[gap, 1L])
  }
  one <- fill(c(p = "a", q = "b", r = "c"))
  # Names made a difference of 16 to 27% once. Not stricter than 1%: the tree variance is zero here, and a search that ends
  # at 1e-7 instead of 0 (as on macOS) moves these fills by up to 0.1%, a small part of their standard error of 33.
  expect_equal(fill(c(p = "a", q = "c", r = "b")), one, tolerance = 0.01)
  expect_equal(fill(c(p = "c", q = "b", r = "a")), one, tolerance = 0.01)
})

test_that("the repeated-row design keeps every level of a factor, and counts the levels as one fewer", {
  set.seed(2)
  S <- 12; tree <- ape::rtree(S); sp <- rep(seq_len(S), 3)
  f <- factor(rep(c("a", "b", "c"), length.out = 36)[sample(36)]); x <- stats::rnorm(36)
  data <- preprocess_traits(data.frame(species = tree$tip.label[sp], y = stats::rnorm(36)), tree,
                            species_col = "species", covariates = data.frame(x = x, twice = 2 * x, f = f))
  d <- .rt_data(.rt_same(data), tree)
  # the intercept, x (a copy of it is left out) and three levels, between and within species
  expect_equal(ncol(d$X), 1L + 2L * (1L + 3L))
  expect_equal(qr(d$X)$rank, 1L + 2L * (1L + 2L))
  size <- colMeans(d$X[d$use, -1L]^2)
  expect_equal(d$prior[-1L], unname((2L * 3L - 3) / 2.5^2 * size))
})

test_that("a factor with two levels is one column, as 0/1 is", {
  set.seed(4)
  S <- 12; tree <- ape::rtree(S); sp <- rep(seq_len(S), 3); v <- sample(0:1, 36, TRUE)
  design <- function(covariate) {
    data <- preprocess_traits(data.frame(species = tree$tip.label[sp], y = seq_len(36)), tree,
                              species_col = "species", covariates = data.frame(f = covariate))
    .rt_data(.rt_same(data), tree)
  }
  two <- design(factor(c("no", "yes")[v + 1L])); number <- design(v)
  expect_equal(ncol(two$X), 3L)
  expect_equal(two$prior[-1L] / colMeans(two$X[, -1L]^2), number$prior[-1L] / colMeans(number$X[, -1L]^2))
})

test_that("the unit of a composition does not change the fills of repeated rows", {
  set.seed(3)
  S <- 40; tree <- ape::rtree(S); sp <- rep(seq_len(S), 3); x <- stats::rnorm(3 * S)
  e <- cbind(stats::rnorm(S)[sp] + 0.8 * x + stats::rnorm(3 * S, 0, 0.5),
             stats::rnorm(S)[sp] - 0.5 * x + stats::rnorm(3 * S, 0, 0.5), 0)
  ratio <- function(k) {
    P <- exp(k * e); P <- P / rowSums(P); colnames(P) <- c("a", "b", "c"); P[1:12, ] <- NA
    r <- quiet(impute(data.frame(species = tree$tip.label[sp], P), tree, species_col = "species",
                      covariates = data.frame(x = x), multi_proportion_groups = list(g = c("a", "b", "c")),
                      verbose = FALSE, seed = 1))
    unname(log(r$completed$a[1:12] / r$completed$c[1:12]) / k)
  }
  expect_equal(ratio(0.1), ratio(1), tolerance = 1e-3)
})
