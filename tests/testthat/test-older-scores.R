# Scores, plots and reports: what they show must fit the split, data and fit.

os_tree <- function(n = 30L) {
  set.seed(1)
  ape::rcoal(n)
}

os_table <- function(tree) {
  set.seed(2)
  n <- length(tree$tip.label)
  d <- data.frame(x = ape::rTraitCont(tree)[tree$tip.label],
                  f = factor(rep(c("a", "b", "c"), length.out = n)),
                  row.names = tree$tip.label)
  d$x[1:4] <- NA
  d
}

test_that("evaluate() and the report hide all columns of a partly listed trait", {
  tree <- os_tree()
  pd <- preprocess_traits(os_table(tree), tree)
  splits <- make_missing_splits(pd$X_scaled, seed = 3, trait_map = pd$trait_map)
  fit <- fit_pigauto(pd, tree, splits = splits, verbose = FALSE, seed = 4)
  lc <- pd$trait_map[[2]]$latent_cols
  n <- nrow(pd$X_scaled)
  held <- splits$test_idx[(splits$test_idx - 1L) %/% n + 1L == lc[1]]
  part <- splits
  part$val_idx <- integer()
  part$test_idx <- held
  full <- unlist(lapply(lc - lc[1], function(k) held + k * n))

  masked <- list()
  local_mocked_bindings(predict = function(object, ...) {
    masked[[length(masked) + 1L]] <<- list(...)$.mask_observed_idx
    stats::predict(object, ...)
  }, .package = "pigauto")
  evaluate(fit, splits = part)
  expect_setequal(masked[[1L]], full)
  pigauto_report(fit, splits = part, output_path = tempfile(fileext = ".html"), open = FALSE)
  expect_setequal(masked[[length(masked)]], full)
})

os_pred <- function() {
  ids <- paste0("sp", 1:8)
  structure(list(imputed = data.frame(size = 1:8, row.names = ids),
                 trait_map = list(list(name = "size", type = "continuous")),
                 multi_obs = FALSE), class = "pigauto_pred")
}

test_that("plot(prediction, data = ) does not silently ignore `data`", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  pred <- os_pred()
  expect_error(plot(pred, data = matrix(1:5, dimnames = list(NULL, "size"))),
               "5 rows and there are 8 predictions")
  expect_error(plot(pred, data = data.frame(size = 1:12)), "12 rows")
  expect_error(plot(pred, data = matrix(1:8)), "columns are named")
  expect_error(plot(pred, data = 1:8), "columns are named")
  other <- data.frame(mass = 1:8, row.names = rownames(pred$imputed))
  expect_warning(plot(pred, data = other), "no column named size")
  expect_warning(plot(pred, type = "intervals", data = other), "no column named size")
  expect_silent(plot(pred, data = pred$imputed))
})

test_that("confusion_matrix() reads a table of one column as that column", {
  truth <- c("a", "a", "b", "b")
  got <- c("a", "b", "b", "b")
  plain <- confusion_matrix(truth, got)
  # tibble[, "x"] stays a table; so does a data.frame with drop = FALSE
  expect_identical(confusion_matrix(data.frame(t = truth), data.frame(p = got)), plain)
  expect_identical(confusion_matrix(matrix(truth), got), plain)
  if (requireNamespace("tibble", quietly = TRUE)) {
    expect_identical(confusion_matrix(tibble::tibble(t = truth), tibble::tibble(p = got)), plain)
  }
  expect_error(confusion_matrix(data.frame(truth, got), got), "one column")
})

os_fit <- function(...) {
  tree <- os_tree()
  impute(os_table(tree), tree, verbose = FALSE, seed = 5, ...)
}

os_drawn <- function(fit) {
  seen <- list(bars = NULL, text = character())
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())  # before the mocks: it would drop their cleanup
  local_mocked_bindings(
    barplot = function(height, ...) { seen$bars <<- names(height); 1 },
    text = function(x, y = NULL, labels, ...) {
      seen$text <<- c(seen$text, if (missing(labels)) as.character(y) else labels)
    },
    abline = function(...) NULL, mtext = function(...) NULL, .package = "pigauto")
  plot(fit, type = "conformal")
  seen
}

os_report <- function(result) {
  path <- tempfile(fileext = ".html")
  pigauto_report(result, output_path = path, open = FALSE)
  paste(readLines(path), collapse = "\n")
}

test_that("conformal scores are shown only where the intervals use them", {
  se <- os_fit()
  expect_identical(unname(se$prediction$interval_method["x"]), "se")
  expect_false(is.na(se$fit$conformal_scores["x"]))
  drawn <- os_drawn(se$fit)
  expect_null(drawn$bars)
  expect_match(drawn$text, "No trait uses a conformal score")
  html <- os_report(se)
  expect_match(html, "No trait uses a conformal score")
  expect_no_match(html, 'aria-label="Conformal scores')
  expect_output(summary(se$fit), "Conformal scores: not used")

  old <- os_fit(interval_method = "conformal")
  expect_identical(os_drawn(old$fit)$bars, "x")
  expect_match(os_report(old), 'aria-label="Conformal scores')
  expect_output(summary(old$fit), "Conformal Scores")
})

test_that("a fit with no network is not said to have calibrated gates", {
  res <- os_fit()
  expect_no_match(os_report(res), "Validation-calibrated gates")
})

test_that("plot_missingness() keeps the user's rows, order and names", {
  tree <- os_tree(10L)
  tips <- tree$tip.label
  given <- rev(tips[1:8])            # two tips have no row
  d <- data.frame(x = seq_along(given), row.names = given)
  d$x[c(2, 5)] <- NA
  x <- suppressMessages(preprocess_traits(d, tree))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  for (type in c("summary", "matrix", "co_missing")) {
    m <- plot_missingness(x, type)
    expect_identical(rownames(m), given)
    expect_identical(unname(m[, "x"]), is.na(d$x))
  }
  m <- plot_missingness(x, "phylo", tree)
  expect_setequal(rownames(m), given)
  expect_identical(unname(m[given, "x"]), is.na(d$x))

  long <- data.frame(sp = c(given, given), x = seq_len(16))
  long$x[c(1:3, 12)] <- NA
  x <- suppressMessages(preprocess_traits(long, tree, species_col = "sp"))
  m <- plot_missingness(x, "matrix")
  expect_identical(rownames(m), as.character(1:16))
  expect_identical(unname(m[, "x"]), is.na(long$x))
  m <- plot_missingness(x, "phylo", tree)
  expect_identical(unname(m[as.character(1:16), "x"]), is.na(long$x))
})

test_that("a data.frame pred_se is checked like a matrix", {
  truth <- matrix(c(0, 0, 0, 0), 2, dimnames = list(NULL, c("a", "b")))
  pred <- truth + 1
  splits <- list(test_idx = 1:4, val_idx = integer())
  se <- data.frame(a = c(1, 1), b = c(.1, .1))
  expect_identical(evaluate_imputation(pred, truth, splits, se),
                   evaluate_imputation(pred, truth, splits, as.matrix(se)))
  expect_error(evaluate_imputation(pred, truth, splits, -se), "negative")
  expect_error(evaluate_imputation(pred, truth, splits, se[, 2:1]), "another order")
  expect_error(evaluate_imputation(pred, truth, splits, se[, 1, drop = FALSE]), "dimensions")
  expect_error(evaluate_imputation(pred, truth, splits, c(1, 1, .1, .1)), "numeric matrix")
})

test_that("summary() and print() name a conformal score only where the intervals use it: zero-heavy counts with repeated rows", {
  set.seed(3); tree <- ape::rcoal(40); sp <- rep(tree$tip.label, each = 2)
  size <- as.numeric(scale(ape::rTraitCont(tree)[sp]))
  d <- data.frame(species = sp, zi = ifelse(stats::rnorm(80, size) > -0.4, stats::rpois(80, exp(1 + 0.4 * size)) + 1L, 0L), x = size + stats::rnorm(80, sd = 0.5))
  d$zi[c(5, 20, 33, 60)] <- NA; d$x[c(2, 40, 71)] <- NA
  r <- suppressWarnings(suppressMessages(impute(d, tree, species_col = "species", trait_types = c(zi = "zi_count"), seed = 1, verbose = FALSE)))
  skip_if_not(identical(unname(r$prediction$interval_method["zi"]), "se"))
  expect_output(summary(r$fit), "Conformal scores: not used")
  expect_false(any(grepl("Conformal scores", utils::capture.output(print(r$fit)))))
})
