# Faults of the same kind as those in issue 379: results paired or scored
# against the wrong cells without a message.

sim379 <- withr::with_seed(379, {
  tree <- ape::rcoal(40, tip.label = sprintf("sp%02d", 1:40))
  L <- t(chol(ape::vcv(tree, corr = TRUE) + diag(1e-8, 40)))
  z <- L %*% matrix(stats::rnorm(120), 40)
  df <- data.frame(a = z[, 1], b = z[, 2],
                   c = factor(ifelse(z[, 3] > stats::median(z[, 3]), "yes", "no")),
                   row.names = tree$tip.label)
  gaps <- df
  gaps$a[sample(40, 12)] <- NA
  list(tree = tree, full = df, gaps = gaps)
})
sim379_pd <- function(d) preprocess_traits(d, sim379$tree, log_transform = FALSE)
sim379_fit <- suppressMessages(suppressWarnings(
  impute(sim379$gaps, sim379$tree, gnn = FALSE, seed = 1L,
         log_transform = FALSE, verbose = FALSE)))

test_that("evaluate() refuses data that differ from the data of the fit", {
  fit <- sim379_fit$fit
  same <- sim379_pd(sim379$gaps)
  expect_equal(evaluate(fit, data = same), evaluate(fit))
  expect_error(evaluate(fit, data = sim379_pd(sim379$gaps[, c("b", "a", "c")])),
               "does not match", fixed = TRUE)
  # the table without gaps has another mean and SD
  expect_error(evaluate(fit, data = sim379_pd(sim379$full)), "does not match",
               fixed = TRUE)
  # values the fit did not see are welcome on the same scale
  more <- same
  more$X_scaled[which(is.na(more$X_scaled))[1]] <- 0.5
  expect_equal(evaluate(fit, data = more), evaluate(fit))
})

test_that("pigauto_report() refuses splits with training cells", {
  out <- withr::local_tempfile(fileext = ".html")
  other <- make_missing_splits(sim379_fit$data$X_scaled, seed = 99,
                               trait_map = sim379_fit$data$trait_map)
  expect_error(pigauto_report(sim379_fit, splits = other, output_path = out,
                              open = FALSE), "used to train", fixed = TRUE)
  expect_no_error(suppressMessages(suppressWarnings(
    pigauto_report(sim379_fit, output_path = out, open = FALSE))))
})

test_that("clade gaps need species names", {
  sp <- rep(sim379$tree$tip.label, each = 2)
  long <- data.frame(sp = sp, a = sim379$full[sp, "a"], b = sim379$full[sp, "b"])
  pd <- preprocess_traits(long, sim379$tree, species_col = "sp",
                          log_transform = FALSE)
  expect_error(
    make_missing_splits(pd$X_scaled, trait_map = pd$trait_map,
                        mechanism = "MAR_phylo", tree = sim379$tree),
    "species names", fixed = TRUE)
})

test_that("cells without a prediction are not counted as scored", {
  pd <- sim379_pd(sim379$full)
  X <- pd$X_scaled
  yes <- pd$trait_map$c$latent_cols
  pred <- X
  pred[, yes] <- ifelse(X[, yes] > 0.5, 3, -3)
  cells <- (yes - 1L) * 40L + 1:10
  splits <- list(test_idx = cells, val_idx = integer(0))
  all_scored <- evaluate_imputation(pred, X, splits, trait_map = pd$trait_map)
  expect_identical(all_scored$n, 10L)
  expect_equal(all_scored$accuracy, 1)
  pred[cells[1:4]] <- NA
  part <- evaluate_imputation(pred, X, splits, trait_map = pd$trait_map)
  expect_identical(part$n, 6L)
  expect_equal(part$accuracy, 1)
})

test_that("probabilities given as log-odds bring a warning", {
  pd <- sim379_pd(sim379$full)
  X <- pd$X_scaled
  splits <- list(test_idx = (pd$trait_map$c$latent_cols - 1L) * 40L + 1:10,
                 val_idx = integer(0))
  expect_warning(evaluate_imputation(X, X, splits, trait_map = pd$trait_map),
                 "log-odds", fixed = TRUE)
})

test_that("a graph cache of another tree is made again", {
  file <- withr::local_tempfile(fileext = ".rds")
  other <- withr::with_seed(2, ape::rcoal(40, tip.label = sim379$tree$tip.label))
  build_phylo_graph(sim379$tree, k_eigen = 4L, cache_path = file)
  expect_message(g <- build_phylo_graph(other, k_eigen = 4L, cache_path = file),
                 "another tree", fixed = TRUE)
  expect_equal(g$D, build_phylo_graph(other, k_eigen = 4L)$D)
  expect_silent(build_phylo_graph(other, k_eigen = 4L, cache_path = file))
})

test_that("a truth table paired by position brings a warning", {
  skip_if_not_installed("ggplot2")
  truth <- data.frame(species = rev(rownames(sim379$full)),
                      a = rev(sim379$full$a))
  expect_warning(plot_uncertainty(sim379_fit, truth, "a"), "by position",
                 fixed = TRUE)
})

test_that("smaller is better for the composition metrics", {
  better <- NULL
  local_mocked_bindings(.forest_panel = function(d, metric, methods,
                                                 lower_is_better, ...) {
    better <<- c(better, lower_is_better)
  })
  pdf(NULL)
  withr::defer(dev.off())
  for (m in c("aitchison", "rmse_clr", "simplex_mae", "accuracy")) {
    plot_comparison(data.frame(trait = "diet", type = "multi_proportion",
                               metric = m, method = c("baseline", "pigauto"),
                               value = 1:2), metric = m)
  }
  expect_identical(better, c(TRUE, TRUE, TRUE, FALSE))
})
