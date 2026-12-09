# Summarize exactly four matching fits for one CTmax holdout design.
paths <- commandArgs(TRUE)
if (length(paths) != 4L) stop("Supply the baseline and three seed result files")
fits <- lapply(paths, readRDS)
field <- function(name) vapply(fits, function(fit) as.character(fit[[name]]), "")
stopifnot(all(field("status") == "ok"), setequal(field("seed"), 51000:51003),
          all(vapply(c("source_sha", "input_md5", "mode", "epochs"),
                     function(name) length(unique(field(name))) == 1L, logical(1))))
fits <- fits[order(field("seed"))]
truth <- fits[[1L]]$predictions[c("row_n", "species", "observed")]
stopifnot(nrow(truth) > 0L, !anyDuplicated(truth$row_n), !anyNA(truth),
          all(is.finite(truth$observed)))
pred <- vapply(fits, function(fit) {
  d <- fit$predictions
  stopifnot(identical(d[names(truth)], truth), all(is.finite(d$predicted)))
  d$predicted
}, numeric(nrow(truth)))
gnn <- pred[, -1L, drop = FALSE]
colnames(pred) <- c("baseline", "gnn_51001", "gnn_51002", "gnn_51003")
err <- (cbind(pred, gnn_mean = rowMeans(gnn)) - truth$observed)^2
per_species <- rowsum(err, truth$species) /
  as.vector(rowsum(rep.int(1, nrow(truth)), truth$species))
print(list(
  source = fits[[1L]]$source_sha, input = fits[[1L]]$input_md5,
  mode = fits[[1L]]$mode, epochs = fits[[1L]]$epochs,
  rows = nrow(truth), species = nrow(per_species),
  rmse = rbind(by_measurement = sqrt(colMeans(err)),
               by_species = sqrt(colMeans(per_species))),
  seed_range = summary(apply(gnn, 1L, function(x) diff(range(x)))),
  elapsed_seconds = setNames(vapply(fits, function(fit) fit$elapsed_seconds, 0),
                             colnames(pred))
))
