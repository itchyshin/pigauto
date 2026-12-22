# M2-1: soft multi-obs OVR path loses is_proportion flags of OTHER binary columns.
pkgload::load_all(".", quiet = TRUE)
set.seed(2718); ns <- 32; reps <- 5
tr <- ape::rcoal(ns); tr$tip.label <- paste0("h", 1:ns)
sp <- rep(tr$tip.label, each = reps)
lat <- ape::rTraitCont(tr, "BM", sigma = 0.8)[sp]
df <- data.frame(species = sp,
                 flag  = factor(ifelse(lat + rnorm(length(sp), 0, 0.6) > 0, "y", "n")),
                 guild = factor(sample(c("a", "b", "c"), length(sp), TRUE)),
                 size  = as.numeric(lat + rnorm(length(sp), 0, 0.3)))
pd <- preprocess_traits(df, tr, species_col = "species")
agg <- aggregate_to_species(pd, soft_aggregate = TRUE)
bcol <- pd$trait_map[[which(vapply(pd$trait_map, `[[`, "", "type") == "binary")]]$latent_cols
cat("soft agg flags proportion on binary col:", agg$is_proportion_col[bcol], "\n")
# Reproduce exactly what fit_ovr_categorical_fits() builds (lines 55-66, 96, 115)
ds <- pd; ds$X_scaled <- agg$X_species; ds$multi_obs <- FALSE; ds$n_obs <- pd$n_species
ds$obs_to_species <- NULL; ds$obs_species <- NULL
tm_cat <- pd$trait_map[[which(vapply(pd$trait_map, `[[`, "", "type") == "categorical")]]
pd_k <- build_ovr_pd(ds, tm_cat, 1L, soft_proportion = TRUE)
bl <- build_liability_matrix(pd_k, soft_aggregate = TRUE)
p  <- agg$X_species[, bcol]
got  <- bl$X_liab[, colnames(pd$X_scaled)[bcol]]
want <- vapply(p, function(pp) estep_liability_binary_soft(pp, 0, 1)$mean, 0)
frac <- p > 0 & p < 1
cat(sprintf("species with fractional p: %d of %d\n", sum(frac), ns))
print(round(cbind(p = p, used = got, soft_estep = want)[frac, ][1:6, ], 3))
cat(sprintf("max |used - soft E-step| = %.3f\n", max(abs(got - want))))
# For contrast: the non-OVR joint path on the same multi-obs data does flag it
bl2 <- build_liability_matrix(pd, soft_aggregate = TRUE)
cat(sprintf("non-OVR path max |liab - soft E-step| = %.3g\n",
            max(abs(bl2$X_liab[, colnames(pd$X_scaled)[bcol]] - want))))
