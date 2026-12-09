# Run one job on the prepared issue #260 CTmax input.
args <- commandArgs(TRUE)
if (length(args) != 7L) {
  stop("Usage: Rscript run_workflow.R source expected_sha prepared.rds output.rds mode seed epochs")
}
source <- normalizePath(args[1])
sha <- system2("git", c("-C", shQuote(source), "rev-parse", "HEAD"), stdout = TRUE)
stopifnot(identical(sha, args[2]),
          !length(system2("git", c("-C", shQuote(source), "status", "--porcelain"), stdout = TRUE)),
          !file.exists(args[4]))
prepared <- readRDS(args[3])
mode <- match.arg(args[5], c("within", "whole"))
seed <- as.integer(args[6])
epochs <- as.integer(args[7])
stopifnot(seed %in% 51000:51003, !is.na(epochs), epochs > 0L)
d <- prepared$data
stopifnot(!anyDuplicated(d$row_n), all(is.finite(d$CTmax)),
          !anyNA(d$species), nrow(prepared$covariates) == nrow(d))
# Use the same repeated species for both tasks. Choose them by row IDs and
# the pre-existing fold labels, independently of the response values.
repeated <- names(which(table(d$species) > 1L))
first_row <- tapply(d$row_n, d$species, min)
species <- intersect(repeated, d$species[d$row_n %in% first_row &
                                         prepared$fold == 1L])
eligible <- which(d$species %in% species)
hidden <- if (mode == "whole") eligible else
  eligible[d$row_n[eligible] %in% first_row[species]]
stopifnot(length(hidden) > 0L, setequal(d$species[hidden], species))
training <- d[c("species", "CTmax")]
training$CTmax[hidden] <- NA_real_
remaining <- table(training$species[!is.na(training$CTmax)])
stopifnot(if (mode == "whole") !any(species %in% names(remaining)) else
  all(species %in% names(remaining)))

pkgload::load_all(source, quiet = TRUE)
gnn <- seed != 51000L
if (gnn) {
  torch::torch_set_num_threads(2L)
  torch::torch_set_num_interop_threads(1L)
}
start <- Sys.time()
record <- tryCatch({
  fit <- pigauto::impute(training, prepared$tree, species_col = "species",
    covariates = prepared$covariates, log_transform = FALSE,
    seed = seed, gnn = gnn, epochs = epochs, verbose = FALSE)
  prediction <- fit$completed$CTmax[hidden]
  stopifnot(length(prediction) == length(hidden), all(is.finite(prediction)))
  list(status = "ok", predictions = data.frame(
    row_n = d$row_n[hidden], species = d$species[hidden],
    observed = d$CTmax[hidden], predicted = prediction))
}, error = function(e) list(status = "failed", error = conditionMessage(e)))
record$source_sha <- sha
record$input_md5 <- unname(tools::md5sum(args[3]))
record$seed <- seed
record$epochs <- epochs
record$mode <- mode
record$elapsed_seconds <- as.numeric(difftime(Sys.time(), start, units = "secs"))
saveRDS(record, args[4])
if (record$status != "ok") stop(record$error)
cat("Finite predictions:", mode, seed, nrow(record$predictions),
    "rows in", record$elapsed_seconds, "seconds\n")
