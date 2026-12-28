# The prior of the correlations in the draws (dev/reml_profile/prior.md).

three_traits <- function(seed, n = 60L, kind = "numbers") {
  set.seed(seed)
  tree <- ape::rcoal(n); tree$tip.label <- paste0("s", seq_len(n))
  C <- matrix(0.6, 3, 3); diag(C) <- 1; g <- chol(C)
  V <- ape::vcv(tree); V <- stats::cov2cor(V)
  z <- (t(chol(V + diag(1e-8, n))) %*% matrix(rnorm(n * 3), n) + matrix(rnorm(n * 3), n)) %*% g / sqrt(2)
  d <- as.data.frame(z); names(d) <- c("y", "x", "w"); rownames(d) <- tree$tip.label
  if (kind == "class") d$x <- factor(ifelse(d$x > 0, "b", "a"))
  for (j in 1:3) d[sample.int(n, n %/% 4), j] <- NA
  list(d = d, tree = tree)
}
fit_three <- function(t) {
  data <- suppressMessages(preprocess_traits(t$d, t$tree, log_transform = FALSE))
  suppressMessages(suppressWarnings(.fit_baseline_latent(data, t$tree)))$fit
}

test_that("draws give each correlation of three or more traits the prior of a pair", {
  fit <- fit_three(three_traits(1)); en <- fit$engine
  expect_true(en$hyper$wide)
  # The prior alone: the difference between the two objectives is the difference of the priors.
  at <- function(par, hy) en$nll(par, hy)
  z <- function(par) { m <- en$mats(par); r <- stats::cov2cor(m$Sp + m$Sr); atanh(r[upper.tri(r)]) }
  flat <- en$hyper; flat$t <- list(m = 0, tau = NA, df = Inf)
  p2 <- en$par + 0.1 * sin(seq_along(en$par))
  fit_prior <- en$hyper; fit_prior$wide <- FALSE
  e <- environment(en$score)
  # (the pull of the tree and the non-tree matrix away from a singular one, which three traits have in the draws only)
  edge <- function(par) { m <- en$mats(par); 0.5 * sum(vapply(m[c("Sp", "Sr")], function(S) sum(log(diag(S) * diag(solve(S)))), 0)) }
  own <- function(par) e$psi_pairs((e$way * z(par) - e$off), en$hyper$mix$weight)$v
  # (nothing is added for tree minus non-tree: only two traits have another prior there)
  expect_equal((at(p2, en$hyper) - at(p2, fit_prior)) - (at(en$par, en$hyper) - at(en$par, fit_prior)),
               (sum(z(p2)^2) / 2 - own(p2) + edge(p2)) - (sum(z(en$par)^2) / 2 - own(en$par) + edge(en$par)), tolerance = 1e-6)
})

test_that("value and slope of the draws' target agree, for numbers and for classes", {
  for (kind in c("numbers", "class")) {
    en <- fit_three(three_traits(2, kind = kind))$engine
    f <- if (is.null(en$score)) en$ep else en
    p <- en$par + 0.05 * cos(seq_along(en$par))
    val <- function(q) if (is.null(en$score)) f$score(q, en$hyper, near = 1e-9)$f else f$value(q, en$hyper)
    num <- vapply(seq_along(p), function(j) {
      a <- b <- p; a[j] <- a[j] + 1e-4; b[j] <- b[j] - 1e-4; (val(a) - val(b)) / 2e-4
    }, 0)
    expect_equal(as.numeric(f$score(p, en$hyper)$g), num, tolerance = 1e-3)
  }
})

test_that("the draws of three correlated traits are less sure about the correlations than under the prior of the fit", {
  t <- three_traits(3)
  spread <- function(prior) {
    withr::local_options(pigauto.draw_prior = prior)
    fit <- fit_three(t)
    set.seed(4)
    d <- suppressMessages(.joint_pmm_tree_draws(fit, 100L, TRUE, "profile"))
    z <- apply(attr(d, "par"), 1L, function(p) {
      m <- fit$engine$mats(p); r <- stats::cov2cor(m$Sp + m$Sr); atanh(r[upper.tri(r)]) })
    list(sd = mean(apply(z, 1L, stats::sd)), mu = fit$mu)
  }
  new <- spread(NULL); old <- spread("fit")
  expect_gt(new$sd, 1.2 * old$sd)
  expect_identical(new$mu, old$mu)             # the fills of impute() are not touched
})

test_that("normal draws of a yes/no trait do not move along its scale", {
  fit <- fit_three(three_traits(5, kind = "class")); en <- fit$engine
  set.seed(1)
  P <- attr(.joint_pmm_tree_draws(fit, 200L, TRUE, "chain"), "par")
  k <- which(en$thr)
  total <- apply(P, 1L, function(p) { m <- en$mats(p); log((m$Sp + m$Sr)[k, k]) })
  expect_lt(stats::sd(total), 0.5)              # (1 with that direction left in)
})

test_that("the draws of two traits do not take the tree and the non-tree correlation as alike", {
  t <- three_traits(6); t$d$w <- NULL
  gap_sd <- function(diff) {
    withr::local_options(pigauto.draw_diff = diff)
    fit <- fit_three(t); set.seed(4)
    d <- suppressMessages(.joint_pmm_tree_draws(fit, 100L, TRUE, "profile"))
    g <- apply(attr(d, "par"), 1L, function(p) {
      m <- fit$engine$mats(p); atanh(stats::cov2cor(m$Sp)[1, 2]) - atanh(stats::cov2cor(m$Sr)[1, 2]) })
    list(sd = stats::sd(g), mu = fit$mu)
  }
  new <- gap_sd(NULL); old <- gap_sd("fit")
  expect_gt(new$sd, 1.3 * old$sd)
  expect_identical(new$mu, old$mu)             # the fills of impute() are not touched
})

test_that("one zero-heavy count, two columns of one trait, keeps the prior of the fit", {
  t <- three_traits(7); d <- data.frame(z = as.integer(pmax(round(2 * t$d$y + 1), 0)), row.names = rownames(t$d))
  data <- suppressMessages(preprocess_traits(d, t$tree, trait_types = c(z = "zi_count")))
  draw <- function(diff) {
    withr::local_options(pigauto.draw_diff = diff)
    fit <- suppressMessages(suppressWarnings(.fit_baseline_latent(data, t$tree)))$fit; set.seed(4)
    attr(suppressMessages(.joint_pmm_tree_draws(fit, 20L, TRUE, "profile")), "par")
  }
  expect_identical(draw(NULL), draw("fit"))
  expect_false(identical(draw(NULL), draw(2)))
})
