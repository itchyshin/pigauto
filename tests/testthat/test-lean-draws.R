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
