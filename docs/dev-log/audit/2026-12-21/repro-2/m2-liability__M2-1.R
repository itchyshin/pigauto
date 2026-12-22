# OVR soft multi-obs: other binary column's species proportions are truncated via as.integer
suppressMessages(pkgload::load_all(".", quiet = TRUE))
set.seed(1)
tr <- ape::rcoal(30); tr$tip.label <- paste0("s", 1:30)
sp <- rep(tr$tip.label, each = 4)
df <- data.frame(species = sp,
  b = factor(sample(c("n","y"), 120, TRUE)),
  cat = factor(sample(c("A","B","C"), 120, TRUE)),
  x = rnorm(120))
pd <- preprocess_traits(df, tr, species_col = "species")
agg <- aggregate_to_species(pd, soft_aggregate = TRUE)
bcol <- pd$trait_map[[which(vapply(pd$trait_map, function(t) t$type, "") == "binary")]]$latent_cols
cat("species proportions for binary col (first 8):", round(agg$X_species[1:8, bcol], 2), "\n")
# what fit_ovr_categorical_fits sees:
data_single <- pd; data_single$X_scaled <- agg$X_species; data_single$multi_obs <- FALSE
data_single$n_obs <- pd$n_species; data_single$obs_to_species <- NULL; data_single$obs_species <- NULL
tm_cat <- Filter(function(t) t$type == "categorical", pd$trait_map)[[1]]
pd_k <- build_ovr_pd(data_single, tm_cat, 1, soft_proportion = TRUE)
b_new <- Filter(function(t) t$type == "binary" && !grepl("_is_", t$name), pd_k$trait_map)[[1]]$latent_cols
L_ovr  <- build_liability_matrix(pd_k, soft_aggregate = TRUE)
L_soft <- build_liability_matrix(pd, soft_aggregate = TRUE)
j1 <- which(L_ovr$liab_cols == b_new); j2 <- which(L_soft$liab_cols == bcol)
p <- agg$X_species[, bcol]
print(data.frame(p = round(p[1:10],2), liab_ovr = round(L_ovr$X_liab[1:10, j1],2), liab_soft_expected = round(L_soft$X_liab[1:10, j2],2)))
cat("max abs diff:", max(abs(L_ovr$X_liab[, j1] - L_soft$X_liab[, j2]), na.rm=TRUE), "\n")
