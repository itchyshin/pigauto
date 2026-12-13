## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>"
)

## ----ctmax-workflow, eval=FALSE-----------------------------------------------
# observed <- traits$CTmax[hidden]
# training <- traits
# training$CTmax[hidden] <- NA_real_
# 
# fit_once <- function(gnn, seed) {
#   result <- pigauto::impute(
#     training, tree, species_col = "species", covariates = covariates,
#     log_transform = FALSE, gnn = gnn, seed = seed, epochs = 2000L,
#     verbose = FALSE
#   )
#   result$completed$CTmax[hidden]
# }
# 
# baseline <- fit_once(FALSE, 51000L)
# gnn_runs <- vapply(51001:51003, function(seed) fit_once(TRUE, seed),
#                    numeric(length(hidden)))
# stopifnot(all(is.finite(observed)), all(is.finite(baseline)),
#           all(is.finite(gnn_runs)))
# gnn_mean <- rowMeans(gnn_runs)
# measured_species <- training$species[!is.na(training$CTmax)]
# fallback <- ifelse(traits$species[hidden] %in% measured_species,
#                    gnn_mean, baseline)
# predictions <- cbind(baseline = baseline, gnn_mean = gnn_mean,
#                      fallback = fallback)
# squared_error <- (predictions - observed)^2
# species_mse <- rowsum(squared_error, traits$species[hidden]) /
#   as.vector(rowsum(rep.int(1, length(hidden)), traits$species[hidden]))
# rbind(by_measurement = sqrt(colMeans(squared_error)),
#       by_species = sqrt(colMeans(species_mse)))
# 
# seed_range <- apply(gnn_runs, 1L, function(x) diff(range(x)))
# summary(seed_range)

