# Faults found by the review of 0.14.0 before its release.

rv_quiet <- function(e) suppressMessages(suppressWarnings(e))
rv_rows <- function(S = 30L, per = 3L) {
  set.seed(42); tree <- ape::rcoal(S); sp <- rep(tree$tip.label, each = per); n <- length(sp)
  u <- drop(t(chol(ape::vcv(tree) + diag(1e-8, S))) %*% stats::rnorm(S))[match(sp, tree$tip.label)]
  d <- data.frame(species = sp, x = u + stats::rnorm(n, sd = .5)); d$x[c(4, 15, 28)] <- NA
  list(d = d, u = u, tree = tree)
}
rv_impute <- function(d, tree, ...) rv_quiet(impute(d, tree, species_col = "species", log_transform = FALSE, missing_frac = 0, seed = 1, verbose = FALSE, ...))
rv_draw <- function(d, tree, m = 5L, ...) rv_quiet(multi_impute(d, tree, m = m, species_col = "species", log_transform = FALSE, seed = 1, ...))

test_that("the size of a zero-heavy count does not depend on whether the first count is zero", {
  x <- rv_rows(); n <- nrow(x$d); set.seed(3); e <- stats::rnorm(n)
  z <- ifelse(x$u + e > 0, pmax(1, round(exp(2.5 + .6 * (x$u + e)))), 0)
  d <- data.frame(species = x$d$species, z = as.integer(z)); d$z[seq(5, n, 4)] <- NA
  # the state of the latent values and the covariances is the same: only the coding differs
  size <- lapply(c(0L, 7L), function(first) {
    d$z[1] <- first; pd <- rv_quiet(preprocess_traits(d, x$tree, species_col = "species", trait_types = c(z = "zi_count")))
    pd$row_spec <- list(); m <- .cl_data(pd, x$tree); expect_length(m$gate, 1L)
    up <- if (first == 0L) 1 else -1                      # (turned codes: "not zero" is the low side)
    expect_identical(m$gate[[1L]][3L], if (up > 0) 2L else 1L)
    Z <- replace(m$obs, is.na(m$obs), 0); fit <- matrix(rep(c(.4 * up, .1), each = nrow(Z)), nrow(Z)); W <- matrix(c(1, .7 * up, .7 * up, 1), 2L)
    g <- which(is.na(m$obs[, 1L]))[1:5]; q <- .cl_cells(m, list(W = W), list(0, NULL), Z, fit)
    list(mean = q$mean[g, 2L], var = q$var[g, 2L])
  })
  expect_equal(size[[1L]], size[[2L]])
  set.seed(1); s <- stats::rnorm(2e5); keep <- s + .4 > 0             # the mean and variance by simulation
  l <- .1 + .7 * s + sqrt(1 - .49) * stats::rnorm(2e5)
  expect_equal(size[[2L]]$mean[1L], mean(l[keep]), tolerance = .02)
  expect_equal(size[[2L]]$var[1L], stats::var(l[keep]), tolerance = .02)
})

test_that("impute() and multi_impute() give the same size of a zero-heavy count, also when the first count is positive", {
  x <- rv_rows(40L); n <- nrow(x$d); set.seed(3); e <- stats::rnorm(n)
  z <- ifelse(x$u + e > 0, pmax(1, round(exp(2.5 + .6 * (x$u + e)))), 0); z[1] <- 9
  d <- data.frame(species = x$d$species, z = as.integer(z)); hid <- seq(5, n, 5); d$z[hid] <- NA
  r <- rv_impute(d, x$tree, trait_types = c(z = "zi_count")); tm <- r$data$trait_map[[1L]]
  one <- r$prediction$imputed_latent[match(hid, r$data$input_row_order), 2L] * tm$sd + tm$mean
  mi <- rv_draw(d, x$tree, m = 200L, trait_types = c(z = "zi_count"))
  V <- vapply(mi$datasets, function(D) as.numeric(D$z[hid]), numeric(length(hid)))
  many <- apply(V, 1L, function(v) if (sum(v > 0) >= 40L) mean(log1p(v[v > 0])) else NA)
  expect_lt(mean(abs(one - many), na.rm = TRUE), .12)
})

test_that("a table that is too large for the compiled model is refused before memory is taken", {
  d <- list(Y = matrix(stats::rnorm(6), 6, 1), X = matrix(1, 6, 1), z = numeric(6), slopes = FALSE, sp = rep(1:3, 2), grp = rep(1:2, 3),
            G = 2L, S = 3L, K = 1L, use = rep(TRUE, 6), prior = 0, top = .tree2_topology(ape::rcoal(3)))
  expect_type(.rm_plan(d), "externalptr")
  # (65,537 squared is 131,073 when it is counted with 32 bits)
  d$G <- 65535L; r <- tryCatch(.rm_plan(d), error = conditionMessage); expect_match(if (is.character(r)) r else "no error", "too large for this model")
  # (a build without the check would take more than 100 GB in the other pass)
  if (!is.character(r)) skip("the size is not checked")
  m <- list(SP = diag(1), SS = diag(1), W = diag(1), SG = diag(1)); expect_error(.rm_pass(d, m), "too large for this model")
})

test_that("class traits with one value only leave the model for numbers", {
  x <- rv_rows(); n <- nrow(x$d); lev <- c("a", "b", "c")
  d <- cbind(x$d, yes = factor(rep("no", n), c("no", "yes")), k = factor(rep("a", n), lev), o = factor(rep("a", n), lev, ordered = TRUE), z = 0L)
  for (v in c("yes", "k", "o", "z")) d[[v]][c(3, 50)] <- NA
  tt <- c(z = "zi_count")
  a <- rv_impute(x$d, x$tree); b <- rv_impute(d, x$tree, trait_types = tt)
  expect_false(is.null(b$fit$baseline_full$row_model))
  expect_equal(b$completed$x, a$completed$x); expect_equal(b$prediction$se[, "x"], a$prediction$se[, "x"])
  expect_true(all(b$completed$yes == "no") && all(b$completed$k == "a") && all(b$completed$o == "a") && all(b$completed$z == 0))
  A <- rv_draw(x$d, x$tree); B <- rv_draw(d, x$tree, trait_types = tt)
  for (i in 1:5) expect_equal(B$datasets[[i]]$x, A$datasets[[i]]$x)
  D <- B$datasets[[2L]]; expect_true(all(D$yes == "no") && all(D$k == "a") && all(D$o == "a") && all(D$z == 0))
  # a count that is never zero
  d <- data.frame(species = x$d$species, z = as.integer(1 + stats::rpois(n, 4))); d$z[c(2, 30)] <- NA
  D <- rv_draw(d, x$tree, trait_types = tt)$datasets[[1L]]; expect_true(all(D$z >= 1))
  # and the compiled entry with no class cell
  pd <- rv_quiet(preprocess_traits(x$d, x$tree, species_col = "species", log_transform = FALSE)); pd$row_spec <- list()
  m <- .rt_data(pd, x$tree); pr <- .rm_par(m); co <- .rm_coord(m, pr); int <- as.integer; v <- numeric(co$n)
  r <- row_ep_cpp(.rm_plan(m), matrix(v), matrix(0, 0L, 1L), int(pr$dims), as.numeric(co$s0), int(co$A), int(co$B), int(co$one), int(pr$hold),
                  as.numeric(pr$held), seq_along(v), integer(0), integer(0), integer(0), 0L, 1e-6, 50L, 1L)
  expect_equal(r$lp, .rm_target(m, pr, co)(v)$lp)
})

test_that("impute() counts the species behind a covariance as multi_impute() does", {
  x <- rv_rows(); n <- nrow(x$d); d <- x$d; set.seed(5); d$y <- x$u + stats::rnorm(n); d$x[1:30] <- NA; d$y[31:36] <- NA
  a <- rv_impute(d, x$tree)$fit$baseline_full$joint_latent$pair_counts; b <- rv_draw(d, x$tree, m = 2L)$posterior$pair_counts
  expect_equal(unname(a), unname(b)); expect_equal(unname(a), rbind(c(20, 18), c(18, 28)))
  P <- matrix(stats::rgamma(3L * n, 2), n); P <- P / rowSums(P); colnames(P) <- c("a", "b", "c"); P[c(3, 9), ] <- NA; P[1:6, ] <- NA
  g <- list(p = c("a", "b", "c"))
  a <- rv_impute(cbind(d, P), x$tree, multi_proportion_groups = g)$fit$baseline_full$joint_latent$pair_counts
  expect_equal(unname(diag(a)), c(20, 28, 28, 28))
})

test_that("a row with some measured parts is pooled, and gets its limits, as it is filled", {
  set.seed(3); S <- 40L; tree <- ape::rcoal(S); G <- matrix(stats::rgamma(3L * S, 2), S); P <- G / rowSums(G); colnames(P) <- c("a", "b", "c")
  d <- as.data.frame(P); rownames(d) <- tree$tip.label
  d[1, ] <- c(.5, NA, NA); d[2, ] <- c(.6, .4, NA); d[3, ] <- NA; d[4, ] <- c(NA, .3, NA); d[5, ] <- c(.5, .2, NA)
  mi <- rv_quiet(multi_impute(d, tree, m = 20L, multi_proportion_groups = list(p = c("a", "b", "c")), seed = 1))
  one <- as.matrix(mi$pooled_point[1:5, ]); all <- Reduce(`+`, lapply(mi$datasets, function(D) as.matrix(D[1:5, ]))) / 20
  expect_equal(one, all); expect_equal(unname(rowSums(one)), rep(1, 5))
  ci <- mi$posterior$cell_interval; row <- function(i, v) unlist(ci[ci$row == i & ci$trait == v, c("lower", "upper", "median")], use.names = FALSE)
  expect_identical(row(2, "c"), c(0, 0, 0)); expect_equal(row(5, "c"), rep(.3, 3))
  for (v in c("b", "c")) { b <- row(1, v); expect_true(b[1] > 0 && b[1] < b[3] && b[3] < b[2] && b[2] < .5) }
  expect_true(row(3, "a")[2] > .5)                       # (a row without any part has the whole range)
})

test_that("a fit saved by 0.13.0 keeps its rule for zero-heavy counts", {
  tm <- list(name = "z", type = "zi_count", latent_cols = 1:2, mean = 0, sd = 1, log_transform = FALSE)
  value <- function(fit, p, size) {
    map <- .fit_trait_map(fit); dec <- decode_from_latent(cbind(stats::qlogis(p), log1p(size)), map, c("a", "b"))
    .fill_likely_zeros(dec, map)$z
  }
  expect_equal(value(list(trait_map = list(tm)), c(.4, .9), c(10, .4)), c(4, 0))
  expect_equal(value(list(trait_map = list(tm), interval_requested = "auto"), c(.4, .9), c(10, .4)), c(0, 1))
})

test_that("pool_mi() keeps a standard error that is very small next to its estimate", {
  one <- function(est, se) as.data.frame(pool_mi(lapply(est, function(e) data.frame(term = "x", estimate = e, std.error = se)), tidy_fun = identity))
  r <- one(c(1e200, 1e200), 1); expect_equal(r$std.error, 1); expect_equal(r$statistic, 1e200)
  r <- one(c(1, 1), 1e-200); expect_equal(r$std.error, 1e-200); expect_equal(r$riv, 0)
  r <- one(c(1, 1.5), .2); expect_equal(r$std.error, sqrt(.04 + 1.5 * .125)); expect_equal(r$conf.high - r$estimate, stats::qt(.975, r$df) * r$std.error)
  expect_equal(one(c(1e-200, 1.5e-200), .2e-200)$std.error, r$std.error * 1e-200)
})

test_that("a zero-heavy count without gaps is no missing data", {
  x <- rv_rows(); d <- data.frame(species = x$d$species, z = rep(c(0L, 3L, 5L), length.out = nrow(x$d)))
  expect_error(rv_draw(d, x$tree, trait_types = c(z = "zi_count")), "no missing cells to impute")
  one <- data.frame(z = d$z[1:30], row.names = x$tree$tip.label)
  expect_error(rv_quiet(multi_impute(one, x$tree, m = 2L, trait_types = c(z = "zi_count"))), "no missing cells to impute")
})
