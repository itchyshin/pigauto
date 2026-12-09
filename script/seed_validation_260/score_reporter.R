# Score the saved predictions attached to pigauto issue #260, comment 7488995169.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript score_reporter.R predictions.csv")
raw <- read.csv(args[[1L]])
seeds <- paste0("gnn_cov_seed", 1:3, "_v0110")
numeric_columns <- c("observed", "n_training_values", "baseline_cov_v0110",
                     "baseline_cov_current", seeds)
stopifnot(nrow(raw) == 427L, is.logical(raw$counted), !anyNA(raw$counted),
          !anyDuplicated(raw[c("run", "row_n")]),
          setequal(raw$row_n, raw$row_n[raw$counted]))
d <- raw[raw$counted, ]
stopifnot(nrow(d) == 375L, !anyDuplicated(d$row_n), !anyNA(d$species),
          all(nzchar(d$species)), length(unique(d$species)) == 77L,
          all(vapply(d[numeric_columns], function(x) all(is.finite(x)),
                     logical(1))))
no_training <- d$n_training_values == 0L
stopifnot(sum(no_training) == 53L, length(unique(d$species[no_training])) == 16L)
ensemble <- rowMeans(d[seeds])
methods <- data.frame(
  baseline_original = d$baseline_cov_v0110,
  baseline_refit = d$baseline_cov_current,
  gnn_average = ensemble,
  fallback_original = ifelse(no_training, d$baseline_cov_v0110, ensemble),
  fallback_refit = ifelse(no_training, d$baseline_cov_current, ensemble),
  d[seeds]
)
squared_error <- (as.matrix(methods) - d$observed)^2
score <- function(rows) {
  e <- squared_error[rows, , drop = FALSE]
  by_species <- rowsum(e, d$species[rows]) /
    as.vector(rowsum(rep.int(1, nrow(e)), d$species[rows]))
  rbind(measurement = sqrt(colMeans(e)), species = sqrt(colMeans(by_species)))
}
overall <- score(rep(TRUE, nrow(d)))
without_newt <- score(d$species != "Notophthalmus viridescens")
unmeasured <- score(no_training)
gains <- tapply(squared_error[no_training, "baseline_refit"] -
                 squared_error[no_training, "gnn_average"],
               d$species[no_training], mean)
stopifnot(identical(unname(round(overall["measurement",
  c("baseline_refit", "gnn_average", "fallback_refit")], 2)), c(2.16, 1.58, 1.63)),
  sum(gains > 0) == 12L)
print(list(overall = overall, without_eastern_newt = without_newt,
           no_training_ctmax = unmeasured, species_mse_gain = sort(gains)))
cat("Reporter metrics verified\n")
