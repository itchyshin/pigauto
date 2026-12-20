# Does calibrate_probabilities behave inside multi_impute()?
# DIAGNOSTIC ONLY. Conformal draws are the only draws multi_impute() allows for
# discrete traits, and they are not valid for downstream inference (see
# ?multi_impute and D-315). This measures draw accuracy, not inferential validity.
suppressMessages(devtools::load_all(quiet = TRUE))
src <- readLines("tests/testthat/test-probability-calibration.R")
eval(parse(text = src[1:(grep("^test_that", src)[1] - 1)]))
out <- list()
for (seed in 1:6) for (K in c(2L, 5L)) {
  d <- pc_data(seed, K = K, n = 150L)
  truth <- d$truth
  for (cal in c(FALSE, TRUE)) {
    mi <- suppressMessages(suppressWarnings(multi_impute(
      d$df, d$tree, m = 20L, gnn = FALSE, seed = 1L, verbose = FALSE,
      draws_method = "conformal", calibrate_probabilities = cal)))
    ids <- match(d$miss, rownames(mi$datasets[[1]]))
    draws <- vapply(mi$datasets, function(x) as.character(x$y[ids]), character(length(ids)))
    acc_each <- mean(apply(draws, 2, function(v) mean(v == truth)))
    modal <- apply(draws, 1, function(v) names(which.max(table(v))))
    agree <- mean(apply(draws, 1, function(v) max(table(v)) / length(v)))
    out[[length(out) + 1]] <- data.frame(seed, K, cal, draw_acc = acc_each,
      modal_acc = mean(modal == truth), draw_agreement = agree,
      observed_kept = all(vapply(mi$datasets, function(x)
        identical(as.character(x$y[-ids]), as.character(d$df$y[-ids])), logical(1))))
  }
}
r <- do.call(rbind, out)
print(aggregate(cbind(draw_acc, modal_acc, draw_agreement) ~ K + cal, r, mean), digits = 3)
cat("observed values kept in every draw:", all(r$observed_kept), "\n")
write.csv(r, "script/probability-cap/multi-impute-results.csv", row.names = FALSE)
