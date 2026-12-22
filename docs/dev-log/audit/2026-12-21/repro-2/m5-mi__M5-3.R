suppressMessages(pkgload::load_all(".", quiet = TRUE))
set.seed(11); tr <- ape::rtree(60)
lat <- ape::rTraitCont(tr, sigma = 0.8)
Y <- data.frame(cnt = as.integer(rpois(60, exp(0.1 + 0.5 * lat))), z = lat); rownames(Y) <- tr$tip.label
miss <- c(3, 8, 14, 22, 31, 40, 47, 55); Y$cnt[miss] <- NA
res <- suppressWarnings(suppressMessages(impute(Y, tr, gnn = FALSE, verbose = FALSE, seed = 1L)))
pred <- res$prediction; tm <- res$fit$trait_map[[1]]
internal <- match(miss, res$data$input_row_order)
lat_pred <- pred$imputed_latent[internal, tm$latent_cols]
centre_used <- (log1p(pmax(as.numeric(pred$imputed$cnt[internal]), 0)) - tm$mean) / tm$sd   # what .sample_conformal_draw uses
cat("latent prediction  :", round(lat_pred, 3), "\n")
cat("centre used in draw:", round(centre_used, 3), "\n")
cat("diff (latent SD units):", round(centre_used - lat_pred, 3), "\n")
cat("conformal score (z):", pred$conformal_scores["cnt"], "\n")
# implied bias in mean count: E draw centre vs expm1(latent) on count scale
cat("expm1 of latent centre (count):", round(expm1(lat_pred * tm$sd + tm$mean), 2), "  rounded decoded:", as.numeric(pred$imputed$cnt[internal]), "\n")
mi <- suppressWarnings(suppressMessages(multi_impute(Y, tr, m = 400L, draws_method = "conformal", gnn = FALSE, verbose = FALSE, seed = 1L)))
dm <- sapply(mi$datasets, function(d) d$cnt[miss])
cat("mean of 400 draws:", round(rowMeans(dm), 2), "\n")
cat("count-scale mean implied by latent centre:", round(expm1(lat_pred * tm$sd + tm$mean), 2), "\n")
