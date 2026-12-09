# Verify saved fit provenance and holdouts against the prepared input.
args <- commandArgs(TRUE)
stopifnot(length(args) == 3L)
prepared <- readRDS(args[1])
directory <- args[2]
phase <- match.arg(args[3], c("pilot", "production"))
d <- prepared$data
stopifnot(nrow(d) == 2661L, length(unique(d$species)) == 524L)
by_species <- split(seq_len(nrow(d)), d$species)
repeated <- by_species[lengths(by_species) > 1L]
first <- vapply(repeated, function(idx) idx[which.min(d$row_n[idx])], integer(1))
within <- sort(unname(first[prepared$fold[first] == 1L]))
whole <- which(d$species %in% d$species[within])
stopifnot(length(within) == 52L, length(whole) == 339L,
          length(unique(d$species[within])) == 52L)
input_md5 <- unname(tools::md5sum(args[1]))
for (mode in c("within", "whole")) {
  idx <- if (mode == "within") within else whole
  seeds <- if (phase == "pilot") 51001L else 51000:51003
  for (seed in seeds) {
    filename <- if (phase == "pilot") paste0(mode, ".rds") else
      sprintf("%s-%d.rds", mode, seed)
    fit <- readRDS(file.path(directory, filename))
    p <- fit$predictions
    stopifnot(
      identical(fit$status, "ok"),
      identical(fit$source_sha, "7275f725e4f121f426290768144d2942d7e1ae9a"),
      identical(fit$input_md5, input_md5),
      identical(fit$mode, mode), identical(fit$seed, seed),
      identical(fit$epochs, if (phase == "pilot") 1L else 2000L),
      identical(p$row_n, d$row_n[idx]),
      identical(p$species, d$species[idx]),
      identical(p$observed, d$CTmax[idx]),
      length(p$predicted) == length(idx), all(is.finite(p$predicted)),
      length(fit$elapsed_seconds) == 1L, is.finite(fit$elapsed_seconds),
      fit$elapsed_seconds > 0
    )
    cat(sprintf("%s %d: %d aligned finite predictions, %.2f seconds\n",
                mode, seed, length(idx), fit$elapsed_seconds))
  }
}
cat("CTmax fit verification passed\n")
