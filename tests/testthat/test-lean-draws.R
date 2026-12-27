# Less memory and time for multi_impute() without other statistics: what each change
# has to leave as it was.

lean_table <- function(n = 80L, seed = 1L, classes = TRUE, share = 0.7, r = 0.5) {
  withr::local_seed(seed)
  tree <- ape::rcoal(n); R <- stats::cov2cor(ape::vcv(tree))
  Z <- (sqrt(share) * t(chol(R + diag(1e-9, n))) %*% matrix(stats::rnorm(3 * n), n) +
          sqrt(1 - share) * matrix(stats::rnorm(3 * n), n)) %*% chol(matrix(r, 3, 3) + diag(1 - r, 3))
  d <- data.frame(a = Z[, 1], b = Z[, 2], c = Z[, 3], row.names = tree$tip.label)
  if (classes) { d$b <- factor(ifelse(d$b > 0, "yes", "no")); d$c <- cut(d$c, c(-Inf, -0.5, 0.5, Inf), c("low", "mid", "high"), ordered_result = TRUE) }
  for (k in 1:3) d[sample(n, round(0.3 * n)), k] <- NA
  list(data = d[sample(n), ], tree = tree)
}
quiet_lean <- function(x) suppressMessages(suppressWarnings(x))

test_that("tables finished one at a time are those of all draws held together", {
  s <- lean_table(); m <- 6L
  mi <- quiet_lean(multi_impute(s$data, s$tree, m = m, draws_method = "joint", seed = 3L, verbose = FALSE, log_transform = FALSE))
  # all draws at once, as before
  withr::local_seed(3L)
  data <- quiet_lean(preprocess_traits(s$data, s$tree, log_transform = FALSE))
  X <- data$X_scaled; rownames(X) <- data$species_names; miss <- is.na(X)
  lat <- quiet_lean(.fit_baseline_latent(data, s$tree))
  all <- quiet_lean(.joint_pmm_tree_draws(lat$fit, m, sampler = "profile"))
  Z <- lapply(all, function(d) { X[miss] <- .joint_draw_latent(d, lat, X, data$trait_map)[miss]; X })
  dec <- lapply(Z, function(z) decode_from_latent(z, data$trait_map, rownames(X))$imputed)
  tabs <- lapply(dec, function(q) build_completed(s$data, q, input_row_order = data$input_row_order, trait_map = data$trait_map)$completed)
  expect_equal(mi$datasets, tabs, tolerance = 1e-8)
  # interval of a number: mean and spread of the draws
  ci <- mi$posterior$cell_interval; at <- match(rownames(s$data)[ci$row], rownames(X))
  v <- vapply(dec, function(q) q$a[at], numeric(length(at)))
  half <- stats::qt(0.975, m - 1) * sqrt(1 + 1 / m) * apply(v, 1, stats::sd)
  expect_equal(ci$lower, rowMeans(v) - half, tolerance = 1e-8)
  expect_equal(ci$upper, rowMeans(v) + half, tolerance = 1e-8)
  expect_equal(mi$se[cbind(ci$row, 1L)], apply(v, 1, stats::sd), tolerance = 1e-8)
})

test_that("a draw is handed over as soon as it is made", {
  s <- lean_table(classes = FALSE); L <- as.matrix(s$data)
  fit <- .joint_pmm_tree(L, s$tree)
  set.seed(1); all <- .joint_pmm_tree_draws(fit, 4L)
  seen <- list()
  set.seed(1); out <- .joint_pmm_tree_draws(fit, 4L, each = function(d) { seen[[length(seen) + 1L]] <<- d; length(seen) })
  expect_identical(seen, all[1:4])
  expect_identical(unlist(out), 1:4)
  expect_identical(attr(out, "par"), attr(all, "par"))
})

test_that("one tree pass per table gives the draws of two", {
  gap_diff <- function(fit, m = 4L, ...) {
    set.seed(5); one <- .joint_pmm_tree_draws(fit, m, ..., one_pass = TRUE)
    set.seed(5); two <- .joint_pmm_tree_draws(fit, m, ..., one_pass = FALSE)
    expect_identical(attr(one, "par"), attr(two, "par"))
    mis <- is.na(fit$engine$L)
    a <- vapply(one, function(d) attr(d, "latent")[mis], numeric(sum(mis)))
    b <- vapply(two, function(d) attr(d, "latent")[mis], numeric(sum(mis)))
    thr <- fit$engine$thr
    if (any(thr)) expect_identical(lapply(one, function(d) c(d[, thr])), lapply(two, function(d) c(d[, thr])))
    expect_gt(stats::sd(a), 0)
    max(abs(a - b) / pmax(apply(b, 1L, stats::sd), 1e-8))
  }
  lat_of <- function(s) quiet_lean(.fit_baseline_latent(quiet_lean(preprocess_traits(s$data, s$tree, log_transform = FALSE)), s$tree))$fit
  expect_lt(gap_diff(lat_of(lean_table(classes = FALSE))), 1e-8)
  expect_lt(gap_diff(lat_of(lean_table()), sampler = "chain"), 1e-8)       # classes, normal draws
  # traits that follow the tree fully and each other nearly so: hardly any non-tree variance
  expect_lt(gap_diff(lat_of(lean_table(classes = FALSE, share = 1, r = 0.99))), 1e-5)
  # covariates in the means
  s <- lean_table(classes = FALSE); x <- cbind(x = stats::setNames(sin(seq_len(80)), rownames(s$data)), w = rep(0:1, 40))
  L <- as.matrix(s$data); f <- .joint_pmm_tree(L[s$tree$tip.label, ], s$tree, design = x[s$tree$tip.label, ])
  expect_false(is.null(f$engine$Xd))
  expect_lt(gap_diff(f), 1e-8)
})

test_that("a failed try leaves nothing behind: the next one has the same random numbers and pseudo-values", {
  s <- lean_table(classes = FALSE); fit <- .joint_pmm_tree(as.matrix(s$data), s$tree)
  # every pass fails until the covariances are those of the fit
  real <- fit$engine$score_pass; at_fit <- fit$engine$mats(fit$engine$par)$A; n_fail <- 0L
  fit$engine$score_pass <- function(A, ...) {
    if (identical(A, at_fit)) return(real(A, ...))
    n_fail <<- n_fail + 1L; stop("no")
  }
  set.seed(2); got <- .joint_pmm_tree_draws(fit, 1L)
  expect_identical(n_fail, 20L)
  expect_identical(attr(got, "par")[1L, ], fit$engine$par)
  # with classes: the fall-back uses the pseudo-values of the fit
  s <- lean_table(seed = 4L); s$data$c <- NULL
  f <- quiet_lean(.fit_baseline_latent(quiet_lean(preprocess_traits(s$data, s$tree, log_transform = FALSE)), s$tree))$fit
  Y0 <- f$engine$Y; at_fit <- f$engine$mats(f$engine$par)$A; real <- f$engine$score_pass; used <- NULL
  f$engine$score_pass <- function(A, E, value = FALSE, y, nz) {
    if (!identical(A, at_fit)) stop("no")
    used <<- nz; real(A, E, value, y, nz)
  }
  quiet_lean(.joint_pmm_tree_draws(f, 1L, sampler = "profile", control = list(size = 60L, rounds = 1L, fallback = FALSE)))
  expect_identical(used, f$engine$noise)
})

test_that("a fit for draws is the same fit without the interval widths", {
  s <- lean_table(); s$data$z <- ifelse(is.na(s$data$a), NA, pmax(0L, round(3 * s$data$a)))
  data <- quiet_lean(preprocess_traits(s$data, s$tree, log_transform = FALSE, trait_types = c(z = "zi_count")))
  full <- quiet_lean(.fit_baseline_latent(data, s$tree))
  lean <- quiet_lean(.fit_baseline_latent(data, s$tree, for_draws = TRUE))
  same <- c("Sigma_phy", "Sigma_res", "mu", "lambda", "mean", "prior", "converged", "sites")
  expect_identical(lean$fit[same], full$fit[same])
  value <- c("Y", "noise", "hidden", "ord", "par", "V_par", "fill", "cuts", "hyper")
  expect_identical(lean$fit$engine[value], full$fit$engine[value])
  expect_identical(lean[c("cols", "latent_cols", "lambda", "kind")], full[c("cols", "latent_cols", "lambda", "kind")])
  expect_true(full$fit$par_var_used); expect_false(lean$fit$par_var_used)
  # impute() keeps its widths
  spread <- 0L; real <- .latent_spread
  local_mocked_bindings(.latent_spread = function(...) { spread <<- spread + 1L; real(...) })
  quiet_lean(multi_impute(s$data[1:3], s$tree, m = 2L, draws_method = "joint", seed = 1L, verbose = FALSE))
  expect_identical(spread, 0L)
  quiet_lean(impute(s$data[1:3], s$tree, verbose = FALSE, seed = 1L))
  expect_gt(spread, 0L)
})

test_that("small coefficient tables pool to the numbers of the full fits", {
  s <- lean_table(classes = FALSE)
  mi <- quiet_lean(multi_impute(s$data, s$tree, m = 4L, seed = 1L, verbose = FALSE, log_transform = FALSE))
  full <- with_imputations(mi, function(d) stats::lm(a ~ b + c, data = d))
  small <- with_imputations(mi, function(d) {
    fit <- stats::lm(a ~ b + c, data = d); b <- summary(fit)$coefficients
    data.frame(term = rownames(b), estimate = b[, 1], std.error = b[, 2], df = stats::df.residual(fit))
  })
  one <- as.data.frame(pool_mi(small, tidy_fun = identity, df_fun = function(x) x$df[1]))
  expect_equal(one, as.data.frame(pool_mi(full, df_fun = stats::df.residual)), tolerance = 1e-10)
  expect_equal(as.data.frame(pool_mi(small, tidy_fun = identity)), as.data.frame(pool_mi(full)), tolerance = 1e-10)
  # the example of the article (gls)
  one_gls <- function(d) nlme::gls(a ~ b, data = d, method = "ML", correlation = ape::corBrownian(phy = s$tree, form = ~sp))
  g <- with_imputations(mi, function(d) { d$sp <- rownames(d); one_gls(d) })
  t <- with_imputations(mi, function(d) {
    d$sp <- rownames(d); fit <- one_gls(d)
    data.frame(term = names(coef(fit)), estimate = coef(fit), std.error = sqrt(diag(vcov(fit))), df = fit$dims$N - fit$dims$p)
  })
  expect_equal(as.data.frame(pool_mi(t, tidy_fun = identity, df_fun = function(x) x$df[1])),
               as.data.frame(pool_mi(g, df_fun = function(f) f$dims$N - f$dims$p)), tolerance = 1e-10)
  expect_identical(t[[1L]]$df[1L], 78L)
})
