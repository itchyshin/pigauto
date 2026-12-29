# An unordered trait with K classes takes K - 1 yes/no columns of the joint model (.class_steps()).

test_that("steps go from the commonest class to the rarest and give back every class", {
  hot <- diag(4)[c(2, 2, 2, 1, 1, 3, 3, NA), ]
  st <- .class_steps(hot, c("b", "a", "c", "d"))
  expect_identical(st$order, c(2L, 1L, 3L))                          # (a tie goes by label: b before c; d was never seen)
  expect_equal(st$step, cbind(c(1, 1, 1, 0, 0, 0, 0, NA), c(NA, NA, NA, 1, 1, 0, 0, NA)))
  expect_equal(st$share, c(3 / 7, 1 / 2))
  yes <- st$step[1:7, ] == 1; yes[is.na(yes)] <- TRUE               # (what a hidden later step says does not matter)
  expect_identical(.step_class(yes, st$order), st$class[1:7])
  one <- .class_steps(diag(3)[c(2, 2, NA), ], letters[1:3])
  expect_identical(one$order, 2L); expect_identical(dim(one$step), c(3L, 0L))
})

test_that("class probabilities use the covariance of the steps", {
  st <- list(order = c(2L, 1L, 3L), share = c(0.4, 0.5)); m <- matrix(c(-0.3, 0.2), 1L)
  no <- .step_probs(m, array(diag(2), c(1, 2, 2)), 1:2, st, 3L)
  expect_equal(drop(no), c(pnorm(0.3) * pnorm(0.2), pnorm(-0.3), pnorm(0.3) * pnorm(-0.2)))
  r <- 0.6; p <- .step_probs(m, array(c(1, r, r, 1), c(1, 2, 2)), 1:2, st, 3L)
  # (exact: first step "no" and second step "yes")
  exact <- integrate(function(x) dnorm(x + 0.3) * pnorm((0.2 + r * (x + 0.3)) / sqrt(1 - r^2)), -Inf, 0)$value
  expect_equal(p[1L], exact, tolerance = 0.02); expect_equal(sum(p), 1)
  expect_gt(abs(no[1L] - exact), 0.05)
  # a step outside the model gets its share
  expect_equal(drop(.step_probs(m[, 1L, drop = FALSE], array(1, c(1, 1, 1)), 1L, st, 3L)), c(pnorm(0.3) / 2, pnorm(-0.3), pnorm(0.3) / 2))
})

steps_table <- function(rows = 1L, n = 60L, seed = 4L) {
  set.seed(seed); tree <- ape::rcoal(n); sp <- rep(seq_len(n), each = rows); N <- length(sp)
  z <- function() 0.8 * as.numeric(scale(ape::rTraitCont(tree)[tree$tip.label]))[sp] + 0.6 * stats::rnorm(N)
  x <- z(); d <- data.frame(x = x, yes = x + z() > 0, k = factor(c("p", "q", "r", "s")[max.col(cbind(x + z(), z(), z() - x, z() - 0.5))]))
  gap <- lapply(d, function(v) stats::runif(N) < 0.25); for (j in names(d)) d[[j]][gap[[j]]] <- NA
  if (rows > 1L) d <- data.frame(species = tree$tip.label[sp], d) else rownames(d) <- tree$tip.label
  list(d = d, tree = tree, gap = gap$k, species = if (rows > 1L) "species")
}

test_that("impute() and multi_impute() fit K - 1 columns, with one row and several rows per species", {
  skip_on_covr()   # (minutes with the unoptimised code of a coverage run; the package checks run it)
  for (rows in c(1L, 3L)) {
    s <- steps_table(rows)
    f <- suppressWarnings(suppressMessages(impute(s$d, s$tree, species_col = s$species, seed = 1L, verbose = FALSE)))
    S <- diag(f$baseline$joint_latent$Sigma_res)
    if (length(S)) expect_identical(sum(startsWith(names(S), "k") & S > 0), 3L)
    P <- as.matrix(f$prediction$probabilities$k)
    expect_equal(unname(rowSums(P)), rep(1, nrow(P)), tolerance = 1e-8)
    mi <- suppressWarnings(suppressMessages(multi_impute(s$d, s$tree, species_col = s$species, m = 60L, seed = 1L, verbose = FALSE)))
    k <- vapply(mi$datasets, function(d) as.character(d$k), character(nrow(s$d)))
    expect_false(anyNA(k)); expect_true(all(k[!s$gap, ] == as.character(s$d$k)[!s$gap]))
    share <- vapply(colnames(P), function(l) rowMeans(k[s$gap, ] == l), numeric(sum(s$gap)))
    expect_gt(stats::cor(c(share), c(P[s$gap, ])), 0.85)
  }
})

test_that("the order of the levels does not matter", {
  s <- steps_table(); e <- s$d; e$k <- factor(e$k, levels = c("s", "q", "r", "p"))
  run <- function(d) suppressWarnings(suppressMessages(impute(d, s$tree, seed = 1L, verbose = FALSE)))$prediction$probabilities$k
  a <- as.matrix(run(s$d)); b <- as.matrix(run(e))
  expect_equal(a, b[, colnames(a)], tolerance = 1e-6)
})

test_that("with several rows per species the steps of impute() are those of fit_pigauto() and cross_validate()", {
  skip_on_covr()   # (minutes with the unoptimised code of a coverage run; the package checks run it)
  s <- steps_table(3L)
  s$d$x2 <- NULL; w <- data.frame(w = stats::rnorm(nrow(s$d)))
  f <- suppressWarnings(suppressMessages(impute(s$d, s$tree, species_col = "species", covariates = w, missing_frac = 0, seed = 1L, verbose = FALSE)))
  data <- suppressMessages(preprocess_traits(s$d, s$tree, species_col = "species", covariates = w))
  g <- suppressWarnings(suppressMessages(predict(fit_pigauto(data, s$tree, verbose = FALSE, seed = 1L))))
  expect_equal(unname(as.matrix(g$probabilities$k)), unname(as.matrix(f$prediction$probabilities$k)), tolerance = 1e-8)
  b <- suppressWarnings(suppressMessages(fit_baseline(data, s$tree)))
  expect_equal(b$mu, f$baseline$mu, tolerance = 1e-8)
  expect_equal(b$row_shift, f$baseline$row_shift, tolerance = 1e-8)
})

test_that("covariances of another fit are used again only for the same steps", {
  set.seed(3); n <- 60L; tree <- ape::rcoal(n); z <- function() as.numeric(ape::rTraitCont(tree)[tree$tip.label])
  k <- factor(rep(c("A", "B", "C"), c(25, 22, 13))[rank(z())]); d <- data.frame(x = z(), k = k, row.names = tree$tip.label)
  fit <- function(d, ...) .fit_baseline_latent(suppressMessages(preprocess_traits(d, tree, log_transform = FALSE)), tree, ...)
  f <- fit(d); cv <- c(.latent_params(f$fit, NULL, "lambda")[c("Sigma_phy", "Sigma_res")], list(step_order = lapply(f$steps, `[[`, "order")))
  again <- fit(d, covariances = cv)
  expect_equal(again$fit$Sigma_phy, f$fit$Sigma_phy, tolerance = 1e-6)
  # B is now the commonest class: its column stands for something else, so the covariances are fitted anew
  e <- d; e$k[which(d$k == "A")[1:8]] <- NA
  expect_equal(fit(e, covariances = cv)$mu, fit(e)$mu, tolerance = 1e-8)
})

test_that("a trait with one class does not switch off the covariance of the steps of another", {
  set.seed(8); n <- 80L; tree <- ape::rcoal(n); z <- function() as.numeric(ape::rTraitCont(tree)[tree$tip.label])
  d <- data.frame(x = z(), k = factor(LETTERS[max.col(cbind(z(), z(), z()))]), row.names = tree$tip.label); d$k[1:15] <- NA
  p <- function(d) suppressWarnings(suppressMessages(impute(d, tree, log_transform = FALSE, seed = 1L, verbose = FALSE)))$prediction$probabilities$k
  expect_no_warning(suppressMessages(multi_impute(d, tree, m = 2L, log_transform = FALSE, seed = 1L, verbose = FALSE)), message = "could not be worked out")
  expect_equal(p(cbind(d, one = factor("u", levels = c("u", "v", "w")))), p(d), tolerance = 1e-6)
})

test_that("a zero-heavy count with fixed zeros and varying sizes keeps the other traits free of NA", {
  set.seed(6); n <- 40L; tree <- ape::rcoal(n); sp <- rep(tree$tip.label, each = 3L)
  zero <- rep(rep(c(TRUE, FALSE), n / 2L), each = 3L)
  d <- data.frame(species = sp, x = rnorm(3L * n), n = ifelse(zero, 0L, rep(c(1L, 3L, NA), n)), k = factor(sample(letters[1:3], 3L * n, TRUE)))
  d$n[seq(3L, 3L * n, 3L)] <- NA; d$k[seq(2L, 60L, 7L)] <- NA
  r <- suppressWarnings(suppressMessages(impute(d, tree, species_col = "species", trait_types = c(n = "zi_count"), seed = 1L, verbose = FALSE)))
  expect_false(anyNA(r$completed))
})

test_that("ties between classes go by label, whatever the order of the levels", {
  P <- rbind(c(0.4, 0.4, 0.2), c(0.2, 0.3, 0.5))
  expect_identical(.top_class(P, c("b", "a", "c")), c(2L, 3L))
  expect_identical(.top_class(P[, c(2, 1, 3)], c("a", "b", "c")), c(1L, 3L))
})
