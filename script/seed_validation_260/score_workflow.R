# Score both designs and the shared measurements from the whole-species fit.
args <- commandArgs(TRUE)
stopifnot(length(args) == 3L)
prepared <- readRDS(args[1])
read_design <- function(mode) {
  fits <- lapply(51000:51003, function(seed) {
    readRDS(file.path(args[2], sprintf("%s-%d.rds", mode, seed)))
  })
  truth <- fits[[1]]$predictions[c("row_n", "species", "observed")]
  stopifnot(!anyDuplicated(truth$row_n), !anyNA(truth),
            all(is.finite(truth$observed)))
  predictions <- vapply(seq_along(fits), function(i) {
    fit <- fits[[i]]
    p <- fit$predictions
    stopifnot(identical(fit$status, "ok"), identical(fit$mode, mode),
              identical(fit$seed, 50999L + i), identical(p[names(truth)], truth),
              all(is.finite(p$predicted)))
    p$predicted
  }, numeric(nrow(truth)))
  times <- vapply(fits, function(fit) fit$elapsed_seconds, numeric(1))
  still_measured <- truth$species %in%
    prepared$data$species[!prepared$data$row_n %in% truth$row_n]
  list(truth = truth, predictions = predictions, times = times,
       still_measured = still_measured)
}

score <- function(design, scenario, idx = seq_len(nrow(design$truth))) {
  truth <- design$truth[idx, , drop = FALSE]
  predictions <- design$predictions[idx, , drop = FALSE]
  gnn <- predictions[, 2:4, drop = FALSE]
  baseline <- predictions[, 1]
  average <- rowMeans(gnn)
  still_measured <- design$still_measured[idx]
  methods <- cbind(
    baseline = baseline, gnn_51001 = gnn[, 1], gnn_51002 = gnn[, 2],
    gnn_51003 = gnn[, 3], gnn_mean = average,
    fallback = ifelse(still_measured, average, baseline)
  )
  times <- design$times
  gnn_time <- sum(times[2:4])
  fallback_time <- gnn_time * any(still_measured) + times[1] * any(!still_measured)
  error <- (methods - truth$observed)^2
  species_mse <- rowsum(error, truth$species) /
    as.vector(rowsum(rep.int(1, nrow(truth)), truth$species))
  rmse <- sqrt(colMeans(error))
  species_rmse <- sqrt(colMeans(species_mse))
  # Check the vectorized calculation against individual species groups.
  groups <- split(seq_len(nrow(truth)), truth$species)
  for (j in seq_len(ncol(methods))) {
    mse <- vapply(groups, function(i) {
      mean((methods[i, j] - truth$observed[i])^2)
    }, numeric(1))
    stopifnot(isTRUE(all.equal(unname(species_rmse[j]), sqrt(mean(mse)))))
  }
  spread <- apply(gnn, 1L, function(x) max(x) - min(x))
  list(
    metrics = data.frame(
      scenario = scenario, rows = nrow(truth), species = length(groups),
      method = colnames(methods), rmse = unname(rmse),
      species_rmse = unname(species_rmse),
      fit_seconds = c(times, gnn_time, fallback_time)
    ),
    spread = data.frame(
      scenario = scenario, median = median(spread),
      p90 = unname(quantile(spread, 0.90)), max = max(spread),
      over_3c = sum(spread > 3)
    )
  )
}

within <- read_design("within")
whole <- read_design("whole")
shared <- match(within$truth$row_n, whole$truth$row_n)
stopifnot(nrow(within$truth) == 52L, nrow(whole$truth) == 339L,
          !anyNA(shared), identical(within$truth$observed, whole$truth$observed[shared]),
          identical(within$truth$species, whole$truth$species[shared]),
          all(within$still_measured), !any(whole$still_measured))
results <- list(score(within, "within"), score(whole, "whole"),
                score(whole, "whole_matched", shared))
for (name in c("metrics", "spread")) {
  result <- do.call(rbind, lapply(results, "[[", name))
  write.csv(result, file.path(args[3], paste0(name, ".csv")), row.names = FALSE)
  print(result, row.names = FALSE)
}
cat("CTmax scoring passed\n")
